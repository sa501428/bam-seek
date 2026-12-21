// BAM Seek Visualization tab. Served by BAM Seek's loopback server, which
// provides the state (api/state), engine-side base counts (api/counts), and
// variant submission for screenshot OCR (api/variants). Relative URLs resolve
// against the token-scoped /viewer/<token>/ base.
(() => {
'use strict';

const HIST_MAX_BASES = 300;
const TESSERACT_URL = 'https://cdn.jsdelivr.net/npm/tesseract.js@5.1.1/dist/tesseract.min.js';
const HIST_COLORS = {
  dark: {A: '#86efac', C: '#93c5fd', G: '#fde68a', T: '#fca5a5', N: '#facc15', del: '#e879f9', ins: '#22d3ee'},
  light: {A: '#16a34a', C: '#2563eb', G: '#d19a00', T: '#dc2626', N: '#a16207', del: '#a21caf', ins: '#0891b2'},
};
const STACK_ORDER = ['N', 'del', 'T', 'G', 'C', 'A'];   // N/del at the bottom, visible in the 0–10% band
const LEGEND_ORDER = ['A', 'C', 'G', 'T', 'del', 'ins', 'N'];

const S = {
  state: null,
  version: -1,
  browser: null,
  creatingBrowser: null,
  browserError: '',
  trackSignature: '',
  tracks: [],                 // [{bam, track}] in BAM id order
  setId: null,
  activeKey: null,
  histBam: 0,
  lastFocusSerial: 0,
  initialSelectionDone: false,
  displayMode: 'EXPANDED',
  colorBy: 'firstOfPairStrand',
  history: [],
  historyIndex: -1,
  navigatingHistory: false,
  locus: null,                // {chr, start, end} zero-based, end exclusive, fractional
  hist: null,                 // last histogram render inputs
  histRequest: 0,
  highlightedPos: null,
  splitFrac: 0.42,
  draggingSplit: false,
};

const $ = (id) => document.getElementById(id);
const esc = (value) => String(value ?? '').replace(/[&<>"']/g, (c) => ({'&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;'}[c]));
const fmt = (n) => Number(n).toLocaleString('en-US');
const pct = (fraction, digits = 1) => `${(fraction * 100).toFixed(digits)}%`;
const theme = () => (document.documentElement.dataset.theme === 'light' ? 'light' : 'dark');
const css = (name) => getComputedStyle(document.documentElement).getPropertyValue(name).trim();

// ───────────────────────────── state ─────────────────────────────

async function refresh() {
  try {
    const response = await fetch('api/state', {cache: 'no-store'});
    if (!response.ok) throw new Error(`state request failed (${response.status})`);
    await applyState(await response.json());
  } catch (error) {
    setEmpty('Viewer unavailable', `BAM Seek did not answer: ${error.message}. Reopen the Visualization tab.`);
  }
}

async function poll() {
  if (document.hidden) return;
  try {
    const response = await fetch('api/version', {cache: 'no-store'});
    if (!response.ok) return;
    const {version} = await response.json();
    if (version !== S.version) await refresh();
  } catch (_) { /* BAM Seek closed or restarting */ }
}

async function applyState(state) {
  S.state = state;
  S.version = state.version;
  document.documentElement.dataset.theme = state.theme === 'light' ? 'light' : 'dark';
  $('genome-tag').textContent = state.genome || 'hg19';
  const f = state.filters || {};
  $('hist-filters').textContent = `mapQ ≥ ${f.mapq ?? '—'} · baseQ ≥ ${f.baseq ?? '—'}${f.duplicates ? ' · dups incl.' : ''}`;

  const sets = state.variantSets || [];
  if (!sets.some((set) => set.id === S.setId)) {
    const entered = sets.find((set) => set.id === 'entered');
    S.setId = entered && entered.variants.length ? 'entered' : (sets[0] || {}).id || null;
  }
  const bams = state.bams || [];
  if (S.histBam >= bams.length) S.histBam = 0;

  const focus = state.focus;
  const newFocus = focus && focus.serial > S.lastFocusSerial;
  if (newFocus) {
    S.lastFocusSerial = focus.serial;
    if (Number.isInteger(focus.bam) && focus.bam < bams.length) S.histBam = focus.bam;
    const target = findVariant(focus.key, focus.set);
    if (target) S.setId = target.set.id;
  }

  renderSetSelect();
  renderHistBamSelect();
  buildLegend();
  renderList();

  if (!bams.length) {
    setEmpty('No BAMs yet', 'Add BAMs in the VAF workspace. Each prepared BAM is stacked here as its own track, the current sample first.');
  } else {
    await ensureBrowser();
    if (S.browser) await syncTracks(bams, f);
  }

  if (newFocus) {
    const target = findVariant(focus.key, focus.set);
    if (target) await selectVariant(target.variant.key);
    else await gotoVariant({chr: focus.chr, pos: focus.pos, ref: focus.ref || '', alt: focus.alt || ''});
    S.initialSelectionDone = true;
  } else if (!S.initialSelectionDone && S.browser) {
    const first = currentVariants()[0];
    if (first) await selectVariant(first.key);
    S.initialSelectionDone = true;
  } else {
    renderStrip();
    scheduleHistogram(0);
  }
}

function currentSet() {
  return (S.state?.variantSets || []).find((set) => set.id === S.setId) || null;
}

function currentVariants() {
  return currentSet()?.variants || [];
}

function findVariant(key, preferredSet) {
  const sets = S.state?.variantSets || [];
  const ordered = [
    ...sets.filter((set) => set.id === preferredSet),
    ...sets.filter((set) => set.id === S.setId && set.id !== preferredSet),
    ...sets.filter((set) => set.id !== preferredSet && set.id !== S.setId),
  ];
  for (const set of ordered) {
    const variant = set.variants.find((item) => item.key === key);
    if (variant) return {set, variant};
  }
  return null;
}

function activeVariant() {
  return currentVariants().find((variant) => variant.key === S.activeKey) || null;
}

// The base whose pileup column tells the story: the first deleted base for a
// deletion, otherwise the (anchor) position itself.
function sortPosition(variant) {
  const ref = variant.ref || '';
  const alt = variant.alt || '';
  if (ref.length > alt.length && alt.length >= 1 && ref[0] === alt[0]) return variant.pos + 1;
  return variant.pos;
}

// ───────────────────────────── rendering ─────────────────────────────

function setEmpty(title, text) {
  $('empty').hidden = false;
  $('empty-title').textContent = title;
  $('empty-text').textContent = text;
  $('igv-wrap').hidden = true;
  $('hist-wrap').hidden = true;
}

function renderSetSelect() {
  const select = $('set-select');
  const sets = S.state?.variantSets || [];
  const entered = sets.filter((set) => set.id === 'entered');
  const panels = sets.filter((set) => set.id !== 'entered');
  const option = (set) => `<option value="${esc(set.id)}"${set.id === S.setId ? ' selected' : ''}>${esc(set.label)} (${set.variants.length})</option>`;
  select.innerHTML = entered.map(option).join('')
    + (panels.length ? `<optgroup label="Disease panel · GRCh37/hg19">${panels.map(option).join('')}</optgroup>` : '');
  const set = currentSet();
  const note = $('set-note');
  const issues = set?.issues ? `${set.issues} input line(s) could not be shown: they are not a single genomic REF>ALT variant.` : '';
  note.textContent = [set?.note, issues].filter(Boolean).join(' ');
  note.classList.toggle('active', Boolean(note.textContent));
}

function renderHistBamSelect() {
  const bams = S.state?.bams || [];
  $('hist-bam').innerHTML = bams.map((bam) =>
    `<option value="${bam.id}"${bam.id === S.histBam ? ' selected' : ''}>${esc(bam.name)} · ${bam.role === 'current' ? 'Current' : 'Historical'}</option>`).join('');
  const bam = bams[S.histBam];
  $('iib-bam-name').textContent = bam ? `${bam.name} (${bam.role === 'current' ? 'Current' : 'Historical'})` : '—';
}

function typeChip(type) {
  const t = (type || '').toLowerCase();
  if (!t) return '';
  if (t.includes('frameshift')) return '<span class="chip chip-fs">frameshift</span>';
  if (t.includes('missense')) return '<span class="chip chip-ms">missense</span>';
  if (t.includes('stop') || t.includes('nonsense')) return '<span class="chip chip-sg">stop</span>';
  return `<span class="chip chip-other">${esc(t.replace(/_variant$/, '').replace(/_/g, ' ').slice(0, 14))}</span>`;
}

function originChip(origin) {
  const label = {current: 'current', historical: 'historical', both: 'both', panel: 'panel'}[origin] || origin;
  return `<span class="chip chip-${esc(origin)}">${esc(label)}</span>`;
}

function shortAllele(allele) {
  return allele.length > 7 ? `${allele.slice(0, 5)}…` : allele;
}

function variantTitle(v) {
  if (v.gene) return `${v.gene}${v.aa ? ` ${v.aa}` : v.cdna ? ` ${v.cdna}` : ''}`;
  return `${v.chr}:${fmt(v.pos)}`;
}

function renderList() {
  const variants = currentVariants();
  const bams = S.state?.bams || [];
  $('ph-title').textContent = `${variants.length} variant${variants.length === 1 ? '' : 's'}`;
  if (!S.state) return;
  if (!S.state.calculated && bams.length) $('ph-status').textContent = 'VAFs not calculated yet';
  else if (!bams.length) $('ph-status').textContent = 'no BAMs';
  else $('ph-status').textContent = `${bams.length} BAM${bams.length === 1 ? '' : 's'}`;

  if (!variants.length) {
    $('vlist').innerHTML = `<div class="vempty">${S.setId === 'entered'
      ? 'Enter variants in the VAF workspace (Current or Historical), or paste a screenshot of a variant table above.'
      : 'This list has no variants.'}</div>`;
    return;
  }
  $('vlist').innerHTML = variants.map((v) => {
    const evidence = new Map((v.evidence || []).map((item) => [item.bam, item]));
    const rows = bams.map((bam) => {
      const e = evidence.get(bam.id);
      const counts = e ? `<span class="alt">${fmt(e.alt)}</span>/${fmt(e.depth)}` : '—';
      const vaf = e ? pct(e.vaf) : 'not run';
      const width = e ? Math.min(100, e.vaf * 100) : 0;
      return `<div class="vbam${bam.id === S.histBam && v.key === S.activeKey ? ' focus' : ''}" data-bam="${bam.id}"
          title="${esc(bam.name)} · ${bam.role}${e ? ` · REF ${e.ref} · ALT ${e.alt} · OTHER/N ${e.other} · ALT F/R ${e.altForward}/${e.altReverse}${e.moleculesAvailable ? ` · molecule VAF ${pct(e.moleculeVaf)}` : ''}` : ''}">
          <span class="vbam-dot ${bam.role}"></span>
          <span class="vbam-name">${esc(bam.name)}</span>
          <span class="vbam-count">${counts}</span>
          <span class="vbam-vaf${e && e.present ? '' : ' absent'}">${vaf}</span>
          <span class="vbam-bar"><i style="width:${width}%"></i></span>
        </div>`;
    }).join('');
    const coord = `${v.chr}:${fmt(v.pos)} · ${esc(shortAllele(v.ref))}→${esc(shortAllele(v.alt))}${v.cdna ? ` · ${esc(v.cdna)}` : ''}`;
    return `<div class="vrow${v.key === S.activeKey ? ' active' : ''}" data-key="${esc(v.key)}" title="${esc(v.identifier || '')}">
        <div class="vrow-top"><span class="vgene">${esc(variantTitle(v))}</span>
          <span class="chips">${typeChip(v.type)}${originChip(v.origin)}</span></div>
        <div class="vcoord">${coord}</div>
        <div class="vbams">${rows}</div>
      </div>`;
  }).join('');
}

function renderStrip() {
  const strip = $('cov-strip');
  const v = activeVariant();
  const bam = (S.state?.bams || [])[S.histBam];
  if (!v || !bam) {
    strip.classList.remove('active');
    return;
  }
  const e = (v.evidence || []).find((item) => item.bam === bam.id);
  const c = HIST_COLORS[theme()];
  let html = `<span class="cs-label">${esc(variantTitle(v))} · ${esc(bam.name)}</span>`;
  if (!e) {
    html += `<span class="cs-muted">VAF not calculated for this BAM. Click Calculate VAFs in the VAF workspace.</span>`;
  } else {
    html += `<span class="cs-seg"><span class="cs-dot" style="background:${c.C}"></span><span class="cs-muted">REF</span><span class="cs-val">${fmt(e.ref)}</span></span>`
      + `<span class="cs-seg"><span class="cs-dot" style="background:${c.A}"></span><span class="cs-muted">ALT</span><span class="cs-val">${fmt(e.alt)}</span></span>`
      + `<span class="cs-seg"><span class="cs-dot" style="background:${c.N}"></span><span class="cs-muted">OTHER/N</span><span class="cs-val">${fmt(e.other)}</span></span>`
      + `<span class="cs-muted">ALT F/R ${fmt(e.altForward)}/${fmt(e.altReverse)}</span>`
      + `<span class="cs-vaf">read VAF ${pct(e.vaf, 2)}</span>`
      + (e.moleculesAvailable ? `<span class="cs-muted">molecules ${fmt(e.altMolecules)}/${fmt(e.altMolecules + e.refMolecules)} · ${pct(e.moleculeVaf, 2)}</span>` : '');
  }
  strip.innerHTML = html;
  strip.classList.add('active');
}

function buildLegend() {
  const c = HIST_COLORS[theme()];
  $('cov-legend').innerHTML = LEGEND_ORDER.map((b) =>
    `<span class="leg-item"><span class="leg-swatch" style="background:${c[b]}"></span>${b}</span>`).join('')
    + '<span class="leg-item" title="Dashed lines mark 2% and 5%; ★ marks positions where N exceeds 5%">┄ 2% · 5% · ★ N&gt;5%</span>';
}

function toast(message, ms = 1400) {
  const t = $('toast');
  $('toast-msg').textContent = message;
  t.classList.add('show');
  clearTimeout(t.hideTimer);
  t.hideTimer = setTimeout(() => t.classList.remove('show'), ms);
}

function setSortStatus(message) {
  $('sort-status').textContent = message;
}

// ───────────────────────────── igv.js ─────────────────────────────

function absolute(url) {
  return new URL(url, location.href).href;
}

function trackName(bam) {
  return `${bam.name} · ${bam.role === 'current' ? 'Current' : 'Historical'}`;
}

function trackConfig(bam, filters, single) {
  const config = {
    type: 'alignment',
    format: 'bam',
    name: trackName(bam),
    url: absolute(bam.url),
    order: 100 + bam.id,
    height: single ? 560 : 340,
    showCoverage: true,
    showAlignments: true,
    coverageTrackHeight: 50,
    alleleFreqThreshold: 0.005,      // coverage colored when an allele exceeds 0.5%
    samplingWindowSize: 100,
    samplingDepth: 1000000000,       // never downsample
    showSoftClips: true,
    showMismatches: true,
    colorBy: S.colorBy,
    displayMode: S.displayMode,
    filter: {vendorFailed: true, duplicates: !filters.duplicates, secondary: false, supplementary: false, mq: 0},
  };
  if (bam.indexURL) config.indexURL = absolute(bam.indexURL);
  return config;
}

async function ensureBrowser() {
  if (S.browser) return;
  if (S.creatingBrowser) return S.creatingBrowser;
  $('empty').hidden = true;
  $('igv-wrap').hidden = false;
  $('hist-wrap').hidden = false;
  const first = currentVariants()[0];
  const options = {
    genome: S.state.genome || 'hg19',
    showCenterGuide: true,
    minimumBases: 40,
    tracks: [],
  };
  if (first) {
    const center = sortPosition(first);
    options.locus = `${first.chr}:${center - 20}-${center + 20}`;
  }
  S.creatingBrowser = igv.createBrowser($('igv-container'), options).then((browser) => {
    S.browser = browser;
    browser.on('locuschange', onLocusChange);
    S.browserError = '';
  }).catch((error) => {
    S.browserError = error?.message || String(error);
    setEmpty('Could not start igv.js',
      `${S.browserError}. igv.js is bundled, but the hg19 reference sequence and annotations stream from igv.org, so this view needs network access.`);
  }).finally(() => {
    S.creatingBrowser = null;
  });
  return S.creatingBrowser;
}

async function syncTracks(bams, filters) {
  const signature = JSON.stringify([bams.map((bam) => [bam.id, bam.name, bam.role, bam.url, bam.indexURL || '']),
    Boolean(filters.duplicates)]);
  if (signature === S.trackSignature) return;
  S.trackSignature = signature;
  for (const {track} of S.tracks) {
    try { S.browser.removeTrack(track); } catch (_) { /* already gone */ }
  }
  S.tracks = [];
  for (const bam of bams) {
    try {
      const track = await S.browser.loadTrack(trackConfig(bam, filters, bams.length === 1));
      S.tracks.push({bam, track});
    } catch (error) {
      toast(`Could not load ${bam.name}: ${error?.message || error}`, 5000);
    }
  }
  const variant = activeVariant();
  if (variant) sortAll(variant);
}

// igv.js 3.x wraps coverage + alignments in one BAM track whose display
// properties may be getter-only proxies for the inner alignment track.
function setTrackOption(track, name, value) {
  for (const target of [track.alignmentTrack, track, track.config]) {
    if (!target) continue;
    try { target[name] = value; } catch (_) { /* read-only proxy */ }
  }
}

function repaint(track) {
  try {
    track.trackView?.checkContentHeight?.();
    track.trackView?.repaintViews?.();
  } catch (_) { /* track was removed */ }
}

function sortAll(variant) {
  const position = sortPosition(variant);
  for (const {track} of S.tracks) {
    try {
      track.sort({chr: variant.chr, position, option: 'BASE', direction: 'ASC'});
    } catch (error) {
      console.warn('Sort failed', error);
    }
  }
  setSortStatus(`sorted by base at ${variant.chr}:${fmt(position)}`);
}

function setDisplayMode(mode) {
  S.displayMode = mode;
  for (const {track} of S.tracks) {
    setTrackOption(track, 'displayMode', mode);
    repaint(track);
  }
  $('mode-squished').classList.toggle('on', mode === 'SQUISHED');
  $('mode-expanded').classList.toggle('on', mode === 'EXPANDED');
}

function setColorBy(colorBy) {
  S.colorBy = colorBy;
  for (const {track} of S.tracks) {
    setTrackOption(track, 'colorBy', colorBy);
    repaint(track);
  }
  $('color-fop').classList.toggle('on', colorBy === 'firstOfPairStrand');
  $('color-strand').classList.toggle('on', colorBy === 'strand');
}

function sequenceTrack() {
  return S.browser?.findTracks((track) => track.type === 'sequence')[0] || null;
}

function setReversed(reversed) {
  const track = sequenceTrack();
  if (!track) return;
  track.reversed = reversed;
  track.trackView.repaintViews();
  const strand = $('iib-strand');
  strand.textContent = reversed ? '⊖ Negative strand' : '⊕ Positive strand';
  strand.className = `iib-strand ${reversed ? 'iib-rev' : 'iib-fwd'}`;
  toast(reversed ? 'R · negative strand' : 'F · positive strand');
}

function toggleTranslation() {
  const track = sequenceTrack();
  if (!track) return;
  track.frameTranslate = !track.frameTranslate;
  const height = typeof track.computePixelHeight === 'function' ? track.computePixelHeight() : (track.frameTranslate ? 115 : 25);
  for (const viewport of track.trackView.viewports) viewport.setContentHeight?.(height);
  track.trackView.setTrackHeight(height);
  track.trackView.repaintViews();
  toast(track.frameTranslate ? 'T · three-frame translation' : 'T · translation off');
}

let navigationSerial = 0;
async function gotoVariant(variant) {
  if (!S.browser) return;
  const serial = ++navigationSerial;
  const center = sortPosition(variant);
  await S.browser.search(`${variant.chr}:${center - 20}-${center + 20}`);
  // A later selection may have finished first; only the newest one sorts.
  if (serial === navigationSerial) sortAll(variant);
}

async function selectVariant(key) {
  S.activeKey = key;
  renderList();
  renderStrip();
  const row = document.querySelector(`.vrow[data-key="${CSS.escape(key)}"]`);
  row?.scrollIntoView({block: 'nearest'});
  const variant = activeVariant();
  if (variant) await gotoVariant(variant);
}

function onLocusChange(frames) {
  const frame = Array.isArray(frames) ? frames[0] : frames;
  if (!frame) return;
  S.locus = {chr: frame.chr, start: frame.start, end: frame.end};
  const label = `${frame.chr}:${Math.round(frame.start) + 1}-${Math.round(frame.end)}`;
  if (!S.navigatingHistory && S.history[S.historyIndex] !== label) {
    S.history = S.history.slice(0, S.historyIndex + 1);
    S.history.push(label);
    if (S.history.length > 200) S.history.shift();
    S.historyIndex = S.history.length - 1;
  }
  updateNavButtons();
  scheduleHistogram();
}

function updateNavButtons() {
  $('nav-back').disabled = S.historyIndex <= 0;
  $('nav-fwd').disabled = S.historyIndex >= S.history.length - 1;
}

async function navigateHistory(direction) {
  const index = S.historyIndex + direction;
  if (!S.browser || index < 0 || index >= S.history.length) return;
  S.historyIndex = index;
  updateNavButtons();
  S.navigatingHistory = true;
  try {
    await S.browser.search(S.history[index]);
  } finally {
    S.navigatingHistory = false;
  }
}

// ───────────────────────────── histogram ─────────────────────────────

let histTimer = null;
function scheduleHistogram(delay = 250) {
  clearTimeout(histTimer);
  histTimer = setTimeout(updateHistogram, delay);
}

function currentFrame() {
  const frame = S.browser?.referenceFrameList?.[0];
  if (frame) return {chr: frame.chr, start: frame.start, end: frame.end};
  return S.locus;
}

async function updateHistogram() {
  const bam = (S.state?.bams || [])[S.histBam];
  const frame = currentFrame();
  if (!S.browser || !bam || !frame) return;
  const start = Math.max(0, Math.floor(frame.start));
  const end = Math.ceil(frame.end);
  if (end - start > HIST_MAX_BASES) {
    S.hist = null;
    drawPlaceholder(`Zoom in to ${HIST_MAX_BASES} bp or fewer for per-base counts`);
    $('hist-pos-info').innerHTML = '';
    return;
  }
  const request = ++S.histRequest;
  try {
    const query = new URLSearchParams({bam: String(bam.id), chr: frame.chr, start: String(start), end: String(end)});
    const response = await fetch(`api/counts?${query}`, {cache: 'no-store'});
    const data = await response.json();
    if (request !== S.histRequest) return;
    if (!response.ok) {
      S.hist = null;
      drawPlaceholder(data.error || `Base counts unavailable (${response.status})`);
      return;
    }
    let refSeq = '';
    try {
      refSeq = ((await S.browser.genome.getSequence(frame.chr, data.start, data.end)) || '').toUpperCase();
    } catch (_) { /* reference unavailable: no REF dimming */ }
    if (request !== S.histRequest) return;
    const variant = activeVariant();
    const center = variant && sameContig(variant.chr, frame.chr) ? sortPosition(variant) - 1 : null;
    S.hist = {data, refSeq, chr: frame.chr, centerPos: center};
    drawHistogram();
    const autoPos = S.highlightedPos ?? (center !== null && center >= data.start && center < data.end
      ? center : Math.floor((frame.start + frame.end) / 2));
    showPosInfo(autoPos);
  } catch (error) {
    if (request === S.histRequest) drawPlaceholder(`Base counts unavailable: ${error.message}`);
  }
}

function sameContig(a, b) {
  return String(a).replace(/^chr/i, '').toUpperCase() === String(b).replace(/^chr/i, '').toUpperCase();
}

function canvasSetup() {
  const canvas = $('hist-canvas');
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  const width = Math.round(rect.width) || 800;
  const height = Math.round(rect.height) || 112;
  canvas.width = width * dpr;
  canvas.height = height * dpr;
  const ctx = canvas.getContext('2d');
  ctx.scale(dpr, dpr);
  return {canvas, ctx, width, height, rect};
}

function drawPlaceholder(message) {
  const {ctx, width, height} = canvasSetup();
  ctx.fillStyle = css('--hist-bg');
  ctx.fillRect(0, 0, width, height);
  ctx.fillStyle = css('--muted');
  ctx.font = '11px ui-monospace, Menlo, monospace';
  ctx.textAlign = 'center';
  ctx.fillText(message, width / 2, height / 2 + 4);
}

// Horizontal mapping that lines the bars up with igv.js's data viewport.
function plotGeometry(width, rect) {
  const frame = currentFrame();
  // igv.js 3 renders into a shadow root on the container.
  const igvRoot = $('igv-container').shadowRoot || $('igv-container');
  const viewport = igvRoot.querySelector('.igv-viewport');
  let left = 60;
  let plotWidth = width - 80;
  if (viewport) {
    const vp = viewport.getBoundingClientRect();
    left = vp.left - rect.left;
    plotWidth = vp.width;
  }
  left = Math.max(44, left);
  plotWidth = Math.max(40, Math.min(plotWidth, width - left - 4));
  const bpWidth = frame ? frame.end - frame.start : 1;
  const x = (pos) => left + ((pos - frame.start) / bpWidth) * plotWidth;
  return {left, plotWidth, x};
}

const PAD_T = 6;
const PAD_B = 20;

function columnTotals(data, i) {
  return data.A[i] + data.C[i] + data.G[i] + data.T[i] + data.N[i] + data.del[i];
}

function drawHistogram() {
  if (!S.hist) return;
  const {data, refSeq, centerPos} = S.hist;
  const {ctx, width, height, rect} = canvasSetup();
  const colors = HIST_COLORS[theme()];
  const {left, plotWidth, x} = plotGeometry(width, rect);
  const plotH = height - PAD_T - PAD_B;
  const topH = (1 - S.splitFrac) * plotH;
  const botH = S.splitFrac * plotH;
  const splitY = PAD_T + topH;
  const y = (p) => {
    const value = Math.max(0, Math.min(100, p));
    return value <= 10 ? splitY + (1 - value / 10) * botH : PAD_T + (1 - (value - 10) / 90) * topH;
  };

  ctx.fillStyle = css('--hist-bg');
  ctx.fillRect(0, 0, width, height);
  ctx.save();
  ctx.font = '9px ui-monospace, Menlo, monospace';
  ctx.textAlign = 'right';
  for (const [value, strong] of [[0, 1], [5, 0], [10, 1], [25, 0], [50, 1], [75, 0], [100, 1]]) {
    ctx.strokeStyle = strong ? css('--hist-grid-strong') : css('--hist-grid');
    ctx.beginPath();
    ctx.moveTo(left, y(value));
    ctx.lineTo(left + plotWidth, y(value));
    ctx.stroke();
    ctx.fillStyle = css('--hist-axis');
    ctx.fillText(`${value}%`, left - 4, y(value) + 3);
  }
  for (const [value, color] of [[2, '#fbbf24'], [5, '#f97316']]) {
    ctx.strokeStyle = color;
    ctx.setLineDash([4, 3]);
    ctx.beginPath();
    ctx.moveTo(left, y(value));
    ctx.lineTo(left + plotWidth, y(value));
    ctx.stroke();
  }
  ctx.setLineDash([2, 3]);
  ctx.strokeStyle = css('--muted');
  ctx.beginPath();
  ctx.moveTo(left, splitY);
  ctx.lineTo(left + plotWidth, splitY);
  ctx.stroke();
  ctx.setLineDash([]);

  ctx.beginPath();
  ctx.rect(left, 0, plotWidth, height);
  ctx.clip();
  const count = data.end - data.start;
  for (let i = 0; i < count; i++) {
    const pos = data.start + i;
    const x0 = x(pos);
    const x1 = x(pos + 1);
    const barW = x1 - x0;
    const gap = barW > 4 ? 1 : 0;
    const total = columnTotals(data, i);
    if (pos === centerPos) {
      ctx.fillStyle = 'rgba(0,216,152,0.08)';
      ctx.fillRect(x0, PAD_T, barW, plotH);
    }
    if (!total) continue;
    let cumulative = 0;
    for (const base of STACK_ORDER) {
      const n = data[base][i];
      if (!n) continue;
      const share = (n / total) * 100;
      const isRef = refSeq && base === refSeq[i] && 'ACGT'.includes(base);
      ctx.fillStyle = isRef ? css('--hist-ref') : colors[base];
      ctx.fillRect(x0 + gap, y(cumulative + share), barW - 2 * gap, y(cumulative) - y(cumulative + share));
      cumulative += share;
    }
    const insertions = data.ins[i];
    if (insertions) {
      const share = (insertions / total) * 100;
      const insW = Math.max(1.5, barW * 0.3);
      ctx.fillStyle = colors.ins;
      ctx.fillRect(x1 - insW - gap, y(share), insW, y(0) - y(share));
    }
    if (data.N[i] / total > 0.05) {
      ctx.fillStyle = css('--bright');
      ctx.font = '11px sans-serif';
      ctx.textAlign = 'center';
      ctx.fillText('★', (x0 + x1) / 2, PAD_T + plotH + 13);
    }
  }
  if (S.highlightedPos !== null && S.highlightedPos >= data.start && S.highlightedPos < data.end) {
    const x0 = x(S.highlightedPos);
    const x1 = x(S.highlightedPos + 1);
    ctx.fillStyle = 'rgba(127,127,127,0.16)';
    ctx.fillRect(x0, PAD_T, x1 - x0, plotH);
    ctx.strokeStyle = css('--bright');
    ctx.lineWidth = 1.25;
    ctx.strokeRect(x0 + 0.6, PAD_T + 0.6, x1 - x0 - 1.2, plotH - 1.2);
  }
  const frame = currentFrame();
  const centerX = left + plotWidth / 2;
  ctx.strokeStyle = 'rgba(0,216,152,0.55)';
  ctx.lineWidth = 1;
  ctx.setLineDash([3, 3]);
  ctx.beginPath();
  ctx.moveTo(centerX, PAD_T);
  ctx.lineTo(centerX, PAD_T + plotH);
  ctx.stroke();
  ctx.setLineDash([]);
  ctx.restore();

  ctx.fillStyle = css('--hist-axis');
  ctx.font = '9px ui-monospace, Menlo, monospace';
  ctx.textAlign = 'center';
  if (frame) {
    const mid = Math.floor((frame.start + frame.end) / 2);
    for (const pos of [Math.ceil(frame.start), mid, Math.floor(frame.end) - 1]) {
      ctx.fillText(fmt(pos + 1), (x(pos) + x(pos + 1)) / 2, height - 4);
    }
  }
}

function positionAt(clientX) {
  if (!S.hist) return null;
  const {width, rect} = {width: $('hist-canvas').getBoundingClientRect().width, rect: $('hist-canvas').getBoundingClientRect()};
  const {left, plotWidth} = plotGeometry(width, rect);
  const frame = currentFrame();
  const px = clientX - rect.left;
  if (!frame || px < left || px > left + plotWidth) return null;
  const pos = Math.floor(frame.start + ((px - left) / plotWidth) * (frame.end - frame.start));
  return pos >= S.hist.data.start && pos < S.hist.data.end ? pos : null;
}

function showPosInfo(pos) {
  const info = $('hist-pos-info');
  if (!S.hist || pos === null || pos < S.hist.data.start || pos >= S.hist.data.end) {
    info.innerHTML = '';
    return;
  }
  const {data, refSeq, chr} = S.hist;
  const i = pos - data.start;
  const total = columnTotals(data, i);
  const ref = refSeq ? refSeq[i] : '';
  const colors = HIST_COLORS[theme()];
  const refCount = ref && 'ACGT'.includes(ref) ? data[ref][i] : 0;
  const nonRef = total - refCount - data.N[i];
  const parts = LEGEND_ORDER.map((base) => {
    const n = data[base][i];
    const muted = base === ref || n === 0;
    return `<span style="color:${muted ? css('--muted') : colors[base]};font-weight:${muted ? 400 : 700}">${base}:${fmt(n)}</span>`;
  }).join('<span style="opacity:.4">·</span>');
  info.innerHTML = `<span style="color:var(--blue)">${esc(chr)}:${fmt(pos + 1)}</span>`
    + `<span>REF=<b style="color:var(--bright)">${ref || '?'}</b></span>${parts}`
    + `<span style="opacity:.4">|</span><span style="color:var(--accent);font-weight:700">non-ref ${total ? pct(nonRef / total) : '—'}</span>`
    + `<span>depth ${fmt(total)}</span>`
    + (data.lowQuality[i] ? `<span title="Bases below the baseQ threshold, excluded from the bars">lowQ ${fmt(data.lowQuality[i])}</span>` : '');
}

function setupHistogramInteraction() {
  const canvas = $('hist-canvas');
  const splitY = (rect) => PAD_T + (1 - S.splitFrac) * (rect.height - PAD_T - PAD_B);
  canvas.addEventListener('mousedown', (event) => {
    const rect = canvas.getBoundingClientRect();
    if (Math.abs(event.clientY - rect.top - splitY(rect)) < 8) {
      S.draggingSplit = true;
      event.preventDefault();
    }
  });
  canvas.addEventListener('mousemove', (event) => {
    const rect = canvas.getBoundingClientRect();
    const yy = event.clientY - rect.top;
    canvas.style.cursor = Math.abs(yy - splitY(rect)) < 8 || S.draggingSplit ? 'ns-resize' : 'crosshair';
    if (!S.draggingSplit) return;
    const plotH = rect.height - PAD_T - PAD_B;
    S.splitFrac = Math.max(0.15, Math.min(0.75, (PAD_T + plotH - yy) / plotH));
    drawHistogram();
  });
  document.addEventListener('mouseup', () => {
    if (S.draggingSplit) setTimeout(() => { S.draggingSplit = false; }, 0);
  });
  let clickTimer = null;
  canvas.addEventListener('click', (event) => {
    if (S.draggingSplit) return;
    const pos = positionAt(event.clientX);
    if (pos === null) return;
    clearTimeout(clickTimer);
    clickTimer = setTimeout(() => {
      S.highlightedPos = pos;
      drawHistogram();
      showPosInfo(pos);
    }, 220);
  });
  canvas.addEventListener('dblclick', (event) => {
    clearTimeout(clickTimer);
    const pos = positionAt(event.clientX);
    const frame = currentFrame();
    if (pos === null || !frame || !S.browser) return;
    const half = Math.round((frame.end - frame.start) / 2);
    S.highlightedPos = pos;
    S.browser.search(`${frame.chr}:${pos + 1 - half}-${pos + 1 + half}`);
  });
}

// ───────────────────────────── OCR ─────────────────────────────

const COLUMN_NAMES = {
  chr: 'chr', chrom: 'chr', chromosome: 'chr',
  pos: 'pos', position: 'pos', start: 'pos', coordinate: 'pos',
  gene: 'gene', symbol: 'gene',
  class: 'cls', consequence: 'cls', type: 'cls', variantclass: 'cls', effect: 'cls',
  cdna: 'cdna', c: 'cdna', hgvsc: 'cdna', coding: 'cdna',
  aa: 'aa', protein: 'aa', hgvsp: 'aa', p: 'aa',
  ref: 'ref', reference: 'ref',
  alt: 'alt', alternate: 'alt', allele: 'alt', variant: 'alt',
};
let tesseractWorker = null;

function setPasteState(state, text) {
  $('paste-zone').className = `paste-zone ${state}`;
  $('paste-txt').textContent = text;
}

function loadScript(url) {
  return new Promise((resolve, reject) => {
    const script = document.createElement('script');
    script.src = url;
    script.onload = resolve;
    script.onerror = () => reject(new Error('could not download the OCR engine (network needed)'));
    document.head.appendChild(script);
  });
}

async function ocrWorker() {
  if (tesseractWorker) return tesseractWorker;
  if (!window.Tesseract) await loadScript(TESSERACT_URL);
  tesseractWorker = await window.Tesseract.createWorker('eng', 1);
  await tesseractWorker.setParameters({tessedit_pageseg_mode: '6'});
  return tesseractWorker;
}

function nearestColumn(x, columns) {
  let best = null;
  let bestDistance = Infinity;
  for (const column of columns) {
    if (x >= column.x0 && x <= column.x1) return column.name;
    const distance = Math.min(Math.abs(x - column.x0), Math.abs(x - column.x1));
    if (distance < bestDistance) {
      bestDistance = distance;
      best = column.name;
    }
  }
  return best;
}

// Groups OCR words into rows, finds the header row, and assigns each word to
// the header column whose span contains it.
function rowsFromOcr(data) {
  const words = [];
  for (const block of data.blocks || []) for (const para of block.paragraphs || []) for (const line of para.lines || []) {
    for (const word of line.words || []) {
      const text = word.text.trim();
      if (text) words.push({text, x: (word.bbox.x0 + word.bbox.x1) / 2, y: (word.bbox.y0 + word.bbox.y1) / 2, x0: word.bbox.x0, x1: word.bbox.x1});
    }
  }
  if (!words.length) throw new Error('no text recognized in the image');
  words.sort((a, b) => a.y - b.y);
  const rows = [];
  for (const word of words) {
    const last = rows[rows.length - 1];
    if (!last || word.y - last.avgY > 12) rows.push({avgY: word.y, words: [word]});
    else {
      last.words.push(word);
      last.avgY = last.words.reduce((sum, w) => sum + w.y, 0) / last.words.length;
    }
  }
  for (const row of rows) row.words.sort((a, b) => a.x - b.x);

  const key = (text) => text.toLowerCase().replace(/[^a-z]/g, '');
  let headerIndex = rows.findIndex((row) => row.words.filter((w) => COLUMN_NAMES[key(w.text)]).length >= 3);
  let columns;
  if (headerIndex >= 0) {
    const header = rows[headerIndex].words;
    columns = header.map((w, i) => ({
      name: COLUMN_NAMES[key(w.text)] || key(w.text),
      x0: i === 0 ? 0 : (w.x0 + header[i - 1].x1) / 2,
      x1: i === header.length - 1 ? Infinity : (w.x1 + header[i + 1].x0) / 2,
    }));
  } else {
    const fixed = ['chr', 'pos', 'gene', 'cls', 'cdna', 'aa', 'ref', 'alt'];
    const first = rows[0].words;
    const step = first.length > 1 ? (first[first.length - 1].x - first[0].x) / (first.length - 1) : 100;
    columns = fixed.map((name, i) => ({name, x0: i === 0 ? 0 : first[0].x + (i - 0.5) * step,
      x1: i === fixed.length - 1 ? Infinity : first[0].x + (i + 0.5) * step}));
    headerIndex = -1;
  }

  const parsed = [];
  for (let i = headerIndex + 1; i < rows.length; i++) {
    if (rows[i].words.length < 2) continue;
    const cells = {};
    for (const w of rows[i].words) {
      const column = nearestColumn(w.x, columns);
      if (column) cells[column] = cells[column] ? `${cells[column]} ${w.text}` : w.text;
    }
    const chrRaw = (cells.chr || '').replace(/[^0-9XYMTchr]/gi, '');
    const chrBody = chrRaw.replace(/^chr/i, '').toUpperCase();
    parsed.push({
      raw: rows[i].words.map((w) => w.text).join(' '),
      chr: chrBody ? `chr${chrBody}` : '',
      pos: parseInt((cells.pos || '').replace(/[^0-9]/g, ''), 10) || 0,
      gene: (cells.gene || '').replace(/[^A-Za-z0-9-]/g, '').toUpperCase(),
      ref: (cells.ref || '').replace(/[^ACGTacgt]/g, '').toUpperCase(),
      alt: (cells.alt || '').replace(/[^ACGTacgt]/g, '').toUpperCase(),
      cdna: (cells.cdna || '').replace(/\s/g, ''),
      aa: (cells.aa || '').replace(/\s/g, ''),
    });
  }
  return parsed;
}

// BAM Seek's inline form: "GENE c.X p.Y chr:pos REF>ALT", or just the genomic part.
function variantLines(rows) {
  const lines = [];
  const skipped = [];
  for (const row of rows) {
    if (!row.chr || !row.pos) {
      if (row.gene || /\d{4,}/.test(row.raw)) skipped.push(`${row.raw}   ← chromosome/position not read`);
      continue;
    }
    if (!row.ref || !row.alt) {
      skipped.push(`${row.raw}   ← REF/ALT not read`);
      continue;
    }
    const genomic = `${row.chr}:${row.pos} ${row.ref}>${row.alt}`;
    const clinical = row.gene && row.cdna.startsWith('c.')
      ? `${row.gene} ${row.cdna}${row.aa.startsWith('p.') ? ` ${row.aa}` : ''} ` : '';
    lines.push(clinical + genomic);
  }
  return {lines, skipped};
}

async function extractFromImage(blob) {
  const thumb = URL.createObjectURL(blob);
  try {
    setPasteState('loading', 'Loading OCR engine…');
    const worker = await ocrWorker();
    setPasteState('loading', 'Reading the screenshot…');
    const {data} = await worker.recognize(blob);
    const {lines, skipped} = variantLines(rowsFromOcr(data));
    if (!lines.length && !skipped.length) throw new Error('no variant rows found; try a tighter, sharper screenshot');
    setPasteState('', `${lines.length} variant line(s) read; review them before adding`);
    $('ocr-thumb').src = thumb;
    $('ocr-text').value = [...lines, ...skipped.map((line) => `# ${line}`)].join('\n');
    $('ocr-modal').hidden = false;
    $('ocr-text').focus();
  } catch (error) {
    console.error('OCR failed', error);
    setPasteState('error', `OCR failed: ${String(error.message || error).slice(0, 70)}`);
  }
}

async function submitOcr(mode) {
  const text = $('ocr-text').value.split('\n').map((line) => line.trim())
    .filter((line) => line && !line.startsWith('#')).join('\n');
  if (!text) {
    toast('No lines to add: fix or remove the # lines first', 3000);
    return;
  }
  const target = $('ocr-target').value;
  try {
    const response = await fetch('api/variants', {
      method: 'POST',
      headers: {'Content-Type': 'application/json'},
      body: JSON.stringify({target, mode, text}),
    });
    const body = await response.json();
    if (!response.ok) throw new Error(body.error || response.status);
    $('ocr-modal').hidden = true;
    S.setId = 'entered';
    setPasteState('', body.message);
    toast(body.message, 3500);
    await refresh();
  } catch (error) {
    toast(`Could not add variants: ${error.message}`, 4000);
  }
}

// ───────────────────────────── misc actions ─────────────────────────────

async function copyVariants() {
  const bam = (S.state?.bams || [])[S.histBam];
  const text = currentVariants().map((v) => {
    const e = bam && (v.evidence || []).find((item) => item.bam === bam.id);
    return e ? `${variantTitle(v)} (${e.alt}/${e.depth} reads)` : variantTitle(v);
  }).join(', ');
  if (!text) return;
  try {
    await navigator.clipboard.writeText(text);
  } catch (_) {
    const area = document.createElement('textarea');
    area.value = text;
    document.body.appendChild(area);
    area.select();
    document.execCommand('copy');
    area.remove();
  }
  toast(bam ? `Copied with read counts from ${bam.name}` : 'Copied variant list');
}

function setHistBam(id) {
  S.histBam = id;
  S.highlightedPos = null;
  renderHistBamSelect();
  renderList();
  renderStrip();
  scheduleHistogram(0);
}

function cycleHistBam() {
  const count = (S.state?.bams || []).length;
  if (count > 1) {
    setHistBam((S.histBam + 1) % count);
    toast(`B · histogram: ${$('iib-bam-name').textContent}`);
  }
}

function moveSelection(step) {
  const variants = currentVariants();
  if (!variants.length) return;
  const index = variants.findIndex((v) => v.key === S.activeKey);
  const next = index < 0 ? 0 : Math.max(0, Math.min(variants.length - 1, index + step));
  if (variants[next].key !== S.activeKey) selectVariant(variants[next].key);
}

function onKeyDown(event) {
  if (!$('help-modal').hidden || !$('ocr-modal').hidden) {
    if (event.key === 'Escape') {
      $('help-modal').hidden = true;
      $('ocr-modal').hidden = true;
    }
    return;
  }
  const tag = event.target?.tagName;
  if (tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || event.target?.isContentEditable) return;
  if (event.metaKey || event.ctrlKey) return;
  if (event.altKey && event.key === 'ArrowLeft') { event.preventDefault(); navigateHistory(-1); return; }
  if (event.altKey && event.key === 'ArrowRight') { event.preventDefault(); navigateHistory(1); return; }
  if (event.altKey) return;
  switch (event.key) {
    case 'ArrowDown': event.preventDefault(); moveSelection(1); break;
    case 'ArrowUp': event.preventDefault(); moveSelection(-1); break;
    case 'q': case 'Q': setDisplayMode('SQUISHED'); toast('Q · squished'); break;
    case 'e': case 'E': setDisplayMode('EXPANDED'); toast('E · expanded'); break;
    case 's': case 'S': {
      const v = activeVariant();
      if (v) { sortAll(v); toast(`S · sorted at ${fmt(sortPosition(v))}`); }
      break;
    }
    case 'c': case 'C': {
      setColorBy(S.colorBy === 'firstOfPairStrand' ? 'strand' : 'firstOfPairStrand');
      toast(S.colorBy === 'strand' ? 'C · read strand' : 'C · first-of-pair strand');
      break;
    }
    case 'b': case 'B': cycleHistBam(); break;
    case 'f': case 'F': setReversed(false); break;
    case 'r': case 'R': setReversed(!sequenceTrack()?.reversed); break;
    case 't': case 'T': toggleTranslation(); break;
    case '?': $('help-modal').hidden = false; break;
    default: break;
  }
}

function wireEvents() {
  $('set-select').addEventListener('change', (event) => {
    S.setId = event.target.value;
    S.activeKey = null;
    renderSetSelect();
    renderList();
    renderStrip();
    const first = currentVariants()[0];
    if (first) selectVariant(first.key);
  });
  $('vlist').addEventListener('click', (event) => {
    const row = event.target.closest('.vrow');
    if (!row) return;
    const bamRow = event.target.closest('.vbam');
    if (bamRow) setHistBam(Number(bamRow.dataset.bam));
    if (row.dataset.key !== S.activeKey) selectVariant(row.dataset.key);
    else if (bamRow) renderList();
  });
  $('hist-bam').addEventListener('change', (event) => setHistBam(Number(event.target.value)));
  $('nav-back').addEventListener('click', () => navigateHistory(-1));
  $('nav-fwd').addEventListener('click', () => navigateHistory(1));
  $('mode-squished').addEventListener('click', () => setDisplayMode('SQUISHED'));
  $('mode-expanded').addEventListener('click', () => setDisplayMode('EXPANDED'));
  $('color-fop').addEventListener('click', () => setColorBy('firstOfPairStrand'));
  $('color-strand').addEventListener('click', () => setColorBy('strand'));
  $('sort-btn').addEventListener('click', () => { const v = activeVariant(); if (v) sortAll(v); });
  $('help-btn').addEventListener('click', () => { $('help-modal').hidden = false; });
  $('help-close').addEventListener('click', () => { $('help-modal').hidden = true; });
  $('copy-variants-btn').addEventListener('click', copyVariants);
  $('ocr-cancel').addEventListener('click', () => { $('ocr-modal').hidden = true; });
  $('ocr-append').addEventListener('click', () => submitOcr('append'));
  $('ocr-replace').addEventListener('click', () => submitOcr('replace'));
  document.addEventListener('keydown', onKeyDown);

  const zone = $('paste-zone');
  zone.addEventListener('click', () => $('image-input').click());
  zone.addEventListener('keydown', (event) => { if (event.key === 'Enter' || event.key === ' ') $('image-input').click(); });
  $('image-input').addEventListener('change', (event) => {
    const file = event.target.files?.[0];
    if (file) extractFromImage(file);
    event.target.value = '';
  });
  zone.addEventListener('dragover', (event) => { event.preventDefault(); zone.classList.add('drag'); });
  zone.addEventListener('dragleave', () => zone.classList.remove('drag'));
  zone.addEventListener('drop', (event) => {
    event.preventDefault();
    zone.classList.remove('drag');
    const file = [...(event.dataTransfer?.files || [])].find((f) => f.type.startsWith('image/'));
    if (file) extractFromImage(file);
  });
  document.addEventListener('paste', (event) => {
    if (!$('ocr-modal').hidden) return;
    for (const item of event.clipboardData?.items || []) {
      if (item.type.startsWith('image/')) {
        event.preventDefault();
        extractFromImage(item.getAsFile());
        return;
      }
    }
  });

  setupHistogramInteraction();
  let resizeTimer = null;
  window.addEventListener('resize', () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => (S.hist ? drawHistogram() : null), 120);
  });
}

window.bamSeek = {refresh};
setDisplayMode(S.displayMode);
setColorBy(S.colorBy);
wireEvents();
refresh();
setInterval(poll, 2000);
})();
