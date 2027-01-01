# BAM Seek

BAM Seek is a focused C++/Qt desktop application for calculating variant allele frequencies across a set of local or remote BAM files. It is intended for reproducible evidence review, but is not a validated diagnostic device.

**What it has been tested on:** testing on sequencing data has so far been limited to bait-based (hybrid-capture) DNA methods. RNA sequencing, amplicon panels, whole-genome sequencing, and other techniques have not been evaluated this way; some amplicon and spliced-RNA cases are covered only by simulated reads. Treat results from those data types with extra caution and confirm them in the reads.

The workspace supports persistent light and dark appearances through the small theme toggle at the upper right.

## Install

| Platform | Installer | How to get it |
|---|---|---|
| macOS (Apple silicon) | `BAM-Seek-<version>-macOS-arm64.dmg` | Build it with `./scripts/package-macos.sh` (see [macOS](#macos)), or download it from a release or the **Desktop packages** workflow run |
| Windows 10/11 (x64) | `BAM-Seek-<version>-Windows-x64.exe` (NSIS) or `.msi` (WiX) | Build it with `./scripts/package-windows.ps1 -InstallerFormat NSIS -InstallPrerequisites` (see [Windows](#windows)), or download it from a release or the **Desktop packages** workflow run |

Each installer carries everything it needs (Qt, HTSlib, and their libraries), so nothing else has to be installed. Every package comes with a `.sha256` checksum file.

The **Desktop packages** GitHub Actions workflow (`.github/workflows/packages.yml`) builds the DMG on macOS and both Windows installers on Windows. Start it from the repository's **Actions** tab (**Run workflow**) and download the installers from the run's artifacts, or push a `v*` tag to attach them to a GitHub release. This is the easiest way to produce Windows installers from a Mac.

- **macOS:** open the DMG and drag **BAM Seek** to **Applications**. The app is ad-hoc signed, not notarized, so the first launch of a downloaded copy is blocked by Gatekeeper. Control-click the app, choose **Open**, then confirm; or run `xattr -dr com.apple.quarantine "/Applications/BAM Seek.app"`.
- **Windows:** run the `.exe` or `.msi`. Both add a Start menu entry (the `.exe` can also add a desktop shortcut) and an uninstaller, and installing a newer version replaces the old one. The installers are not Authenticode signed, so SmartScreen may warn; choose **More info**, then **Run anyway**.

## Workflow

For batch variant reports and disease hotspot scans without the desktop app, see the [standalone Python and R scripts](stand-alone-scripts/README.md).

1. Add, remove, or clear local and HTTPS BAMs in the dedicated **BAM sources** panel. Check at most one prepared BAM to designate it as the **Current** sample; every unchecked BAM is **Historical**. If none is checked, all BAMs are historical. A file is added only once, also when it is given through a link or another spelling of its path; a copy of it counts as another sample.
2. BAMs are prepared asynchronously when added: BAM Seek opens the alignment, reads its header, and loads its index so later queries start quickly. It does not calculate read or molecule evidence until **Calculate VAFs** is clicked.
3. For local BAMs, BAM Seek automatically looks beside each file for a `.bai` or `.csi` index. For HTTPS BAMs, the reader performs conventional remote index discovery. There is no manual index field and the application does not create or modify indexes.
4. Enter one variant per line in either the **Current variants** or **Historical variants** box using any of these forms:

```text
chr7:140453136 A>T
chr7:g.140453136A>T
chr7 140453136 A T
chr7 140453136 . A T
BRAF c.1799T>A p.V600E chr7:140453136 A>T
IGV 9 139390861 NOTCH1 stop_gained c.7330C>T p.Q2444* G A 3.1
5 176943930 DDX41 ENST00000507955.1 MISSENSE c.17C>T p.P6L G A GTTCGXGTTCC 4.4 19 45
```

Coordinates are one-based. Clinical labels may be included for display, but must be accompanied by a genomic coordinate and REF/ALT allele; BAM Seek does not use a clinical-mapping table or a reference FASTA.

For report-style rows, `IGV` may be at the start of the row, combined with the chromosome in the first tab-separated field (for example, `IGV X`), on a separate line, or omitted. An optional transcript column is recognized before the variant type, and the protein-change column may be blank for intronic or splice variants. BAM Seek extracts chromosome, position, gene, type, coding change, protein change when present, REF, and ALT, and ignores every trailing column—including a previously reported VAF. Any REF/ALT shape is accepted. SNVs and left-anchored insertions, deletions, and duplications (the position is the shared anchor base and the inserted or deleted sequence follows it) are counted from each read's alignment events. Aligners often soft-clip a long indel near a read end instead of writing it in the alignment, so for left-anchored insertions and deletions of 3 bp or more each read is also compared, soft-clipped bases included, with the local reference and ALT sequences, in both VAF and phasing. A read that fits another insertion or deletion in the same BAM better than ALT, such as a neighboring duplication of the same length, is counted as OTHER. One that ends before the two differ fits both; it counts as ALT unless more reads spell out the other indel than ALT, in which case it is not counted. This needs a read whose alignment spells out that other indel, so duplications too long for any read to do so cannot be told apart from close neighbors. An insertion directly beside a deletion in a read's alignment replaces bases, so it does not count as either indel alone. When a repeat lets the same indel be written at several positions, a read counts as ALT whichever position its aligner chose. A read whose bases fit both equally, such as one ending inside a tandem duplication, is not counted. Without a reference FASTA, the local reference is the majority of the reads' aligned bases and of the deleted bases given by their `MD` tags. Where every read deletes a base and there are no `MD` tags, a read whose shifted indel cannot be confirmed is counted as OTHER, not REF. Other shapes, such as substitutions of two or more bases, delins (`A>CCCGAGACC`), or indels without a shared first base, are counted by comparing the read's bases between the reference bases flanking REF with REF and ALT, so it does not matter how the aligner represented the change. When an aligner shifts a gap past a flanking base, the caller tries the aligned positions beside gaps as alternate flanks. The caller can widen either side independently to leave unrelated gaps outside the comparison, and allows one mismatch, such as a nearby SNP, in the bases this adds around the variant. A read must span both flanks, and any nearby gap of the variant's net length must be included before the caller accepts REF. Lone `IGV` and `Add` lines copied from a report are ignored.

Only reads passing the alignment flag and mapping quality filters contribute bases or `MD` tags to the local reference. Aligned bases must meet the higher of Q10 and the selected base quality cutoff to contribute. For insertion REF support, the read must align across the junction and both flanking bases must pass the base quality cutoff. A read ending at the anchor alone cannot establish REF support.

For an indel or delins, REF and ALT are judged on the quality of the same number of bases, so that low-quality bases do not shift VAF with the length of the variant. For an insertion or deletion these are the last base that REF and ALT share and the base that follows it in the read: the first inserted base, the base after the deletion, or the next reference base. For a delins or a change of several bases they are the bases on either side of it and as many of its own bases as the shorter allele has; of more than three such bases, half must pass. A read that ends within a substitution of several bases is not counted, since another one can share the bases that it shows. An insertion of 3 bp or more, or a delins, may differ from the queried allele in low-quality bases as long as at least half of its bases pass the cutoff. It is not counted as ALT if it fits another allele of the same length just as well, unless ALT is the commoner of the two. Only reads that tell the two apart decide which is commoner. Where every read is low-quality at a base, the base that most of them show is taken. Soft-clipped reads take part in this comparison too, and a single read that differs from a commoner ALT is taken for a sequencing error.

A repeat lets one insertion or deletion be written at several positions. BAM Seek counts it at the leftmost one that the reads support, so a duplication gives the same result whether it is written at its left end, as in a VCF, or at its right end, as in HGVS. The report keeps the position that you entered.

Another insertion or deletion within 60 bp that the sample carries, such as a germline one, is taken into account: reads are compared with REF and ALT both with and without it, and in RNA both with and without the intron beside the variant. An insertion right after a single-base change does not hide that change. Where the other chromosome copy carries an indel that touches the variant, its reads show neither allele, so they count as OTHER and are left out of VAF. An indel touching the variant on the same copy can make it a different variant, which is then not counted as ALT; see `KNOWN_ISSUES.txt`. The card warns when at least a fifth of the reads do.

Where a fragment is shorter than its reads, the overlap of the two mates shows where it ends, and clipped bases beyond that are ignored as adapter. Reads without a mate are not trimmed.

A long deletion shows REF at two junctions and ALT at only one, and a long insertion the reverse, so counting every read that shows its allele would skew VAF. For any variant other than a single-base change, a read therefore counts for VAF only if the same read of the other allele would have been recognized too: one of the same length that starts at the same place. This also covers indels and delins at the edge of a read, whose ALT reads are clipped while REF reads are not. Reads count as coming from amplicons when many of them start at the same positions. In spliced reads, introns beside the variant are skipped, so the bases near it are those of the transcript. Reads left out are uncallable. The sample's tooltip gives the number of ALT reads among them. A duplication about as long as the reads can have such ALT reads only: its VAF is then **N/A**, and the variant is still reported as having ALT evidence.

Unmapped reads and reads marked as failed vendor/platform QC are always excluded from evidence calculations, phasing, and visualization counts, including when optional alignment categories are enabled.

Repeated variants are evaluated once. Two inputs are the same variant when chromosome (with or without `chr`), position, REF, and ALT match after removing shared padding bases, whatever their annotation. Evidence is counted on that trimmed form. Local phasing also uses the trimmed coordinates for distances and marker selection while displaying the submitted alleles.

In a repeat, multiple spellings of an indel can establish that the intervening sequence is continuous. For example, `A>AA` at positions 100, 101, and 102 on the same chromosome forms one group in any input order. BAM Seek shows the group as the current list wrote it, with its position and labels; historical entries only fill blank labels. Among several current spellings, or when only the historical list has the variant, it uses the leftmost trimmed position and prefers the least padded spelling there. When the REF alleles leave intervening bases unknown, the gene, coding notation, and transcript (ignoring its version) must also match within 1 kb. A shared protein label or coding notation alone does not merge variants. A variant entered in both boxes is labeled **Both** in the results and excluded from the comparison narrative.

The **Disease panel** tab runs on its own: click **Run disease panel** there (it is not part of **Calculate VAFs**). It checks a fixed GRCh37/hg19 hotspot set in the prepared BAMs and rejects any BAM whose panel chromosome lengths differ from GRCh37. It organizes the results under NHL, CLL/MCL, myeloma, LPL/Waldenstrom, hairy-cell leukemia, hairy-cell variant, T-LGL/neutropenia, MPN, MPN with neutrophilia, CML/Ph+ BALL on TKI, and mastocytosis/core-binding-factor leukemia/eosinophilia. Each hotspot is a variant card like those in the **By variant** results, with a row per BAM giving read and molecule VAFs as numbers and bars, strand counts, and an **Open IGV** action that shows the hotspot in the Visualization tab. Rows fill in as each BAM's result arrives, with a progress bar beside the button. Repeated hotspots are calculated once per BAM and displayed in each applicable disease group. The TP53 whole-gene item is labeled as pipeline-managed rather than represented by a misleading single hotspot. All IGV links explicitly load hg19.

The **External resources** tab follows the structured variants in the VAF workspace and opens exactly one selected variant/provider deep link at a time. It supports VarSome, Genome Nexus, OncoKB, SpliceAI Lookup, Franklin, ProtVar/AlphaMissense, the GRCh37 gnomAD v2.1.1 browser, ClinVar, cBioPortal, and PubMed literature search. The table shows the exact provider-specific identifier before it is opened. ProtVar/AlphaMissense is enabled only for an explicit missense row with a usable gene and protein change. cBioPortal uses an exact protein alteration when possible and falls back to a codon query only when the reference amino acid and position are explicit. PubMed is labeled as a literature search rather than curated variant evidence. Links never include BAM paths, filenames, sample identifiers, comments, or original input text, and the feature does not use APIs, credentials, downloads, caching, or interpretation storage.

Each BAM and variant receives a separate result row containing:

- ALT read count and informative read depth
- read VAF: `ALT reads / (REF reads + ALT reads)`
- ALT molecule count and informative molecule depth
- molecule VAF: `ALT molecules / (REF molecules + ALT molecules)`
- OTHER/N reads and ambiguous paired fragments, which are reported but excluded from the VAF denominators
- a copy-ready comparison narrative that reports ALT evidence and distinguishes zero observed ALT reads from incomplete or missing evidence. It reports zero ALT reads across all historical samples only when every sample has REF support. It makes no claim about assay noise, calling thresholds, VAF changes or when a variant arose. After the variant lists or the settings behind the VAFs are changed, a note takes its place until they match the calculation again or you click **Calculate VAFs**.

An aligned `=` in the SAM sequence counts as a match to the supplied REF base. For an indel or a change of several bases, the bases around the variant matter too, since the aligner may clip the change or place it elsewhere in a repeat. Reads that spell out their bases supply those hidden by `=`; where none does, the read is uncalled rather than counted as REF. If every read in a BAM uses `=`, such variants therefore have no callable reads there, while single-base variants are counted as usual. A CIGAR `N` that skips the queried allele or a required insertion flank leaves that read uncalled. When fitting a read to rescue an indel, ALT must have at least two fewer mismatches than REF on the same quality-passing bases with known sequence in both placements.

A read or molecule VAF is shown as **N/A** when its REF+ALT denominator is zero. This includes OTHER-only reads and entirely ambiguous molecules. Samples without informative reads are labeled **No informative evidence** in the sample table; a 0% measurement requires informative REF support. When most reads match neither REF nor ALT, the table shows **Check REF**, and the card, viewer, and narrative say so: the variant may be written for another genome build, or with a wrong position or REF allele. **Present, not in VAF** marks a variant whose only ALT reads are not comparable with REF.

Every variant row groups **Copy identifier**, **Open IGV**, and **External resources** actions. **Open IGV** switches to the **Visualization** tab, selects that variant, and focuses that row's BAM; the disease panel's **Open IGV** buttons do the same with the panel's variant list.

Each entered variant also has a **NOCALL** toggle for suppressing a variant judged to be noise. While it is on (red), the variant's card and rows are dimmed and it is left out of the comparison narrative and the **Phasing**, **Visualization**, and **External resources** tabs, including phasing results already shown. Click it again to restore the variant. NOCALL marks persist through recalculation for variants that are still entered, even if a lookup fails or you stop the run. Changing a chromosome alias or adding equivalent REF and ALT padding preserves the mark. Closing the app clears the marks.

The **Visualization** tab is a native, IGV-style viewer drawn by BAM Seek itself. It reads each BAM with the same igv-cpp reader used for VAF calculation, so anything BAM Seek can calculate on, local or HTTPS, it can also show. Every prepared BAM is stacked as its own coverage track and pileup at the same locus, current sample first, under a ruler, a RefSeq Curated gene track, and the reference sequence. Tracks follow the usual review settings: no downsampling, soft-clipped bases shown, mismatches shaded by base quality, coverage colored where any allele exceeds 0.5% of the depth, reads colored by first-of-pair strand or read strand, and a center line around the center base. Unmapped and QC-fail reads are never drawn; duplicates are drawn only when **Settings** includes them. Reads are sorted by the base at the variant (the first deleted base for a deletion), and reads appear at 30 kb or less.

- The left panel lists the structured variants from the Current and Historical boxes, or any disease-panel group, with each BAM's ALT/depth and read VAF from the last calculation. Click a BAM line to use it for the histogram. In disease-panel groups, BAMs rejected by the genome build check show the error in place of tracks and histograms.
- The **base %** histogram under the tracks shows A/C/G/T/N/deletion/insertion fractions per position for the selected BAM. They are computed with the current mapQ, baseQ, and flag filters and aligned column-for-column with the tracks (windows of 300 bp or less). Reference-matching bases are dimmed; dashed lines mark 2% and 5%; a star marks N above 5%. Click a bar for its counts, double-click to center on it, and drag the dotted split line to rescale the 0–10% band.
- Navigate by dragging or scrolling sideways, ⌘/Ctrl+scroll or pinch to zoom, double-click to zoom in, or type a locus (`chr9:5,073,770`, `chr9:5,073,700-5,073,840`) or gene symbol in the locus box. Scrolling over a BAM moves through its reads. Click a read or the coverage track for details.
- Keyboard: Up/Down variants, Q/E squished/expanded rows, S sort, C toggle strand coloring, B next histogram BAM, F/R reference strand, T three-frame translation, +/− zoom, Alt+Left/Right locus history, ? help.

Reference bases stream by byte range from IGV's hosted hg19 FASTA (`s3.amazonaws.com/igv.broadinstitute.org`), and the RefSeq Curated table (about 4.6 MB) downloads once from UCSC and is cached for later sessions; both need network access. To work offline, choose a local indexed FASTA (`.fai`) or 2bit from the tab's **Reference** menu. BAM data is never uploaded.

Calculate VAFs does not phase. Phasing has its own **Phasing** tab: it lists every entered variant as a card with a checkbox, and **Try phasing** evaluates every pair of the checked variants in every loaded BAM. **Check same-gene variants** checks every variant whose gene has another entered variant. The phasing tables report the genomic distance, number of informative independent molecules, `AB`, `Ab`, `aB`, and `ab` molecule counts, and one of four results:

- **Cis** when sufficient ALT/ALT (`AB`) molecules link both variants with no more than the configured conflict fraction.
- **Trans** when sufficient reciprocal ALT/REF (`Ab`) and REF/ALT (`aB`) molecules link both variants, and no more than the configured conflict fraction of the molecules with the rarer variant also carry the other one. Molecules of a much commoner variant therefore cannot hide that a rare one is on the same copy.
- **Indeterminate** when molecules span both loci but support is under the selected threshold, the evidence conflicts, or no molecule has a clear REF or ALT allele at both. Variants that overlap, such as two ALT alleles of one base, are reported this way: a read with one ALT allele counts as OTHER for the other variant.
- **Too far apart to phase** when no high-quality molecule directly observes both variant positions. The row tooltip gives the exact reason, so this result also makes insufficient physical linkage explicit when distance alone is not the cause.

Results open with a **Phase by sample** grid: one row per checked pair and one column per BAM (current first), each cell reading cis, trans, not resolved, or not directly phaseable, with molecule counts on hover. A summary line counts each result, and the molecule-level evidence table sits directly below for technical review. The tables show the pairs that are still entered and checked: unchecking or removing a variant hides its pairs, and checking it again brings them back. Phasing has its own Stop button, which keeps the pairs already phased.

Phasing uses the same mapQ, baseQ, alignment-flag, duplicate, and molecule-grouping rules as VAF calculation. A read pair counts as one fragment, and separate mates may jointly observe the two variants only when they form a proper pair, share a read group, and have mate coordinates that point at each other. This keeps apart reused read names in merged BAMs and alternate placements of one pair. If a tool moved read starts without updating the mates, as primer trimming can, run `samtools fixmate` first; otherwise those mates are not linked, and the row tooltip says so. A supplementary alignment needs to point only at its primary mate. A single read may also observe both. The inferred insert interval between paired reads is never treated as sequenced: each locus must have an actual high-quality REF or ALT observation. A shared molecule tag alone cannot link separate reads, including in experimental local phasing. When several linked fragments share a tag, each votes with its pair of alleles; if no pair has more than half of the votes, the molecule counts toward neither cis nor trans. The row tooltip, the interpretation, and the narrative then give the number of such molecules and their fragment counts (`AB`, `Ab`, `aB`, `ab`, and ambiguous), so you can judge them yourself. Only direct pairwise molecular phase is reported; phase is not propagated indirectly through an intermediate variant.

Checking **Also try experimental local phasing** adds a **Dev local phasing (experimental)** section, run once per contig over the checked variants. It leaves that direct method unchanged and applies separate tumor-context rules to rare and common markers. A helper marker must have at least three independent supporting molecules per required allele (or the higher configured phase-support threshold), pass at least mapQ 30 and baseQ 30, appear on both sequencing strands, and have no independently supported third allele. Low-frequency non-major alleles at 2–20% are treated as presence-only molecular barcodes: only repeated positive co-occurrence chains connecting both pathogenic ALT alleles can support cis. Common biallelic markers with a 30–50% minor-allele fraction cannot support cis, but can support trans when the two pathogenic ALT groups specifically and consistently anchor to opposite alleles across a supported common-marker haplotype chain. Target REF observations and marker absence alone carry no phase meaning. Each eligible marker can recruit overlapping reads and reveal the next marker, but every chain edge still requires actual high-quality molecular overlap; weak links, conflicting cis/trans evidence, and disconnected amplicon coverage are reported as unresolved. So is a marker result that molecules covering both variants contradict.

The evidence table labels BAM and variant roles with separate colors, displays compact BAM filenames with the complete source in a tooltip, places a selected current BAM first, and otherwise sorts BAMs and variants alphabetically. The copy-ready comparison narrative reports consensus reads as `ALT / (ALT + REF)`, evaluates current-only variants against every historical BAM, names those that were not looked up there because the current BAM has too few ALT molecules (see Settings), separates molecularly detected and absent variants, and evaluates historical-only variants against the current BAM when one is selected.

Successful evidence calculations are cached in memory by BAM, normalized genomic allele, and all calculation filters. Changing which BAM is current immediately reuses and re-labels the displayed evidence without querying any BAM again. A BAM added through the IGV receiver appears as unevaluated in the comparison until you rerun the calculation. Re-running after adding a BAM calculates only uncached BAM–variant pairs. Removing a BAM erases its cache entries, clearing the BAM panel erases the whole cache, and exiting BAM Seek destroys the cache; it is never written to disk.

By default, BAM Seek groups alignments by read name within each read group (`RG`), since merged BAMs can reuse names. In a BAM without read groups, every template needs its own name. An `MI`, `RX`, or `UB` tag is matched across read groups, because one molecule can be sequenced on several lanes. `MI` and a custom tag name a molecule by themselves. The two strands of a duplex molecule count as one: an `/A` or `/B` at the end of `MI` is ignored, and so is the order of the two halves of a dual `RX` such as `ACG-TTA`. `UB` counts together with the cell barcode `CB`, wherever the fragments of the transcript start. `RX`, or `UB` without `CB`, is a bare UMI that unrelated fragments can share, so it counts together with the position and length of the fragment. Mates that disagree on a tag remain one molecule. A REF or ALT molecule call requires a majority, more than half, of the group's callable alignments, counting OTHER; otherwise the molecule is ambiguous. If a read has neither a usable grouping tag nor a read name (SAM `*`), each alignment counts separately. This can count both mates of a fragment. The molecule grouping label flags this fallback.

The **Settings** tab contains the mapQ and baseQ controls, alignment-flag inclusion options, molecule grouping mode, minimum phase-supporting molecule count, and maximum conflicting-molecule percentage. The phasing defaults require two supporting molecules (two `AB` molecules for cis or two in each reciprocal direction for trans) and permit at most 10% conflicting molecules (for cis, of all molecules with either ALT allele; for trans, of those with the rarer ALT allele). Duplicates, secondary alignments, and supplementary alignments are excluded by default. Molecules can be paired by read name, grouped by an automatically detected `MI`, `RX`, or `UB` tag, or grouped by a user-selected two-character BAM tag. A read without the tag takes the tag of another read of its template, such as its mate; if none has it, the read is grouped by read name. These calculation settings are saved and apply to the next run. VAF, disease-panel and phasing results of earlier settings stay on screen with a note that they are outdated. Hovering over a variant or evidence count shows how many overlapping alignments were excluded by alignment/mapQ filters, lacked a callable allele, or fell below the baseQ threshold. For an insertion, baseQ is evaluated at the left anchor and the first inserted base; consequently, IGV may display an insertion alignment that is intentionally excluded from the numeric VAF at the selected baseQ threshold.

## Settings and broadcast receiver

The broadcast receiver and its activity log remain available in **Settings**, separate from the BAM and variant workspace. The receiving and IGV forwarding ports are editable and persisted; their defaults are `127.0.0.1:60151` and `127.0.0.1:60152`, respectively. BAM Seek inspects every received command for the activity log and forwards the complete byte stream unchanged to IGV. IGV's response is relayed unchanged to the original sender. For a `GET /load` request, BAM Seek also extracts only the decoded `file` value and prepares that BAM in the active BAM panel, keeping any finished results; locus, genome, index, merge, and other request fields do not change the analysis workspace, but are still forwarded to IGV.

Configure IGV's command listener for the selected forwarding port (default `60152`) in **View → Preferences → Advanced**, or launch command-line IGV with `-p PORT`. Keep callers and existing IGV links pointed at the selected receiving port (default `60151`). Both relay endpoints bind only to localhost.

## Read-only operation

VAF calculation is read-only and runs on the local machine. BAM Seek does not upload data, create indexes, modify BAMs, or export audit files. Remote servers necessarily receive HTTPS range requests while BAMs are prepared, queried, or viewed, so only approved remote sources should be used. HTTP and other BAM URL schemes are rejected. The copy-ready result paragraph is placed on the system clipboard only when requested.

## Build

Everything BAM Seek needs from igv-cpp is vendored in `third_party/igv-cpp`, so this repository builds on its own. Install these system dependencies first:

| Dependency | Version | Used for |
|---|---|---|
| CMake | 3.24+ (3.30+ for the WiX 4 `.msi`) | Build |
| C++ compiler | C++20 (Xcode 15+, or GCC 11+; on Windows, MSYS2's UCRT64 GCC) | Build |
| Qt | 6.5+ with Widgets, Concurrent, Network, and SVG | Desktop app |
| HTSlib | 1.17+ | BAM/CRAM reading (through igv-cpp) |
| zlib | any | igv-cpp |
| pkg-config | any | Locating HTSlib |
| samtools | optional | Some evidence tests; skipped when absent |

At run time the Visualization tab needs network access for the hosted hg19 reference (unless a local reference is chosen) and, the first time it opens, for the RefSeq gene table. Nothing is downloaded during the build.

### macOS

Install the Xcode Command Line Tools (`xcode-select --install`) and [Homebrew](https://brew.sh), then:

```sh
brew install cmake htslib pkg-config qt samtools
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$(brew --prefix qt)"
cmake --build build -j
ctest --test-dir build --output-on-failure
open "build/BAM Seek.app"
```

Build a self-contained DMG (including Qt and Homebrew runtime libraries) with:

```sh
./scripts/package-macos.sh
```

The DMG and its SHA-256 checksum are written to `build-package-macos/packages`.
Set `QT_ROOT`, `IGVCPP_SOURCE_DIR`, or `BAM_SEEK_BUILD_DIRECTORY` to override
the script defaults. The DMG is built for the Mac's own architecture (Apple
silicon with Homebrew under `/opt/homebrew`); build on an Intel Mac for an Intel
DMG. Check that a DMG is self-contained (every library resolves inside the app
or to macOS, and the signature verifies) with:

```sh
./scripts/check-macos-dmg.sh build-package-macos/packages/BAM-Seek-*.dmg
```

The bundle is ad-hoc signed after its libraries are fixed up so it can run
locally. Distribution outside a local or managed environment still requires
Apple Developer ID signing and notarization.

Without the script, the same DMG comes from `cpack --config build/CPackConfig.cmake -C Release -G DragNDrop` after a Release build.

### Linux

Qt 6.5 or newer is required, which Debian 13, Ubuntu 24.10, Fedora 39, and later provide. (Ubuntu 24.04 ships Qt 6.4; use the Qt online installer there and pass its prefix in `CMAKE_PREFIX_PATH`.)

Debian or Ubuntu:

```sh
sudo apt install build-essential cmake pkg-config libhts-dev zlib1g-dev libgl-dev \
  qt6-base-dev qt6-svg-dev samtools
```

Fedora:

```sh
sudo dnf install gcc-c++ cmake pkgconf-pkg-config htslib-devel zlib-devel \
  qt6-qtbase-devel qt6-qtsvg-devel samtools
```

Then build without the desktop installer rules, which target macOS and Windows:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBAM_SEEK_ENABLE_PACKAGING=OFF
cmake --build build -j
ctest --test-dir build --output-on-failure
./build/bam-seek
```

### Windows

Windows builds use [MSYS2](https://www.msys2.org)'s UCRT64 environment, which provides GCC, CMake, Ninja, Qt 6, NSIS, and an HTSlib built with HTTPS support as prebuilt packages. (vcpkg cannot be used: its HTSlib port does not support Windows and is built without HTTPS.)

**Installers, the easy way.** From PowerShell in a clone of this repository:

```powershell
./scripts/package-windows.ps1 -InstallPrerequisites                         # .exe and .msi
./scripts/package-windows.ps1 -InstallPrerequisites -InstallerFormat NSIS   # .exe only
```

The first run with `-InstallPrerequisites` installs MSYS2 (with winget) and the MSYS2 packages; for the `.msi` it also installs the .NET 8 SDK (with winget) and the WiX 4 tool. Later runs can drop the switch. If PowerShell refuses to run the script, allow local scripts for this session first: `Set-ExecutionPolicy -Scope Process RemoteSigned`. Pass `-Msys2Root` if MSYS2 is not in `C:\msys64`, and `-BuildDirectory` to build elsewhere. The installers and their SHA-256 checksums are written to `build-package-windows/packages`.

Each installer contains `bam-seek.exe`, the Qt, HTSlib, libcurl, OpenSSL, and GCC runtime DLLs, the Qt Windows platform and style plugins, and `ca-bundle.crt`, the certificate bundle HTSlib uses for HTTPS BAMs and the hosted reference (the app points HTSlib at it on startup unless `CURL_CA_BUNDLE` is already set).

**From an MSYS2 UCRT64 shell.** Install the packages once, then build the app, or the installers with the same script the PowerShell wrapper runs:

```sh
pacman -S --needed mingw-w64-ucrt-x86_64-{gcc,cmake,ninja,pkgconf,qt6-base,qt6-svg,htslib,zlib,ca-certificates,nsis}
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
./build/bam-seek.exe

./scripts/package-windows.sh          # .exe, plus .msi if WiX is on PATH
./scripts/package-windows.sh NSIS     # .exe only
./scripts/package-windows.sh WIX      # .msi only
```

For the `.msi`, install the WiX 4 tool from PowerShell (`dotnet tool install --global wix --version 4.0.4`, then `wix extension add --global WixToolset.UI.wixext/4.0.4`) and start the MSYS2 shell with the Windows `PATH` inherited (`MSYS2_PATH_TYPE=inherit`) so `wix` is found. A `build/bam-seek.exe` run from outside the MSYS2 shell needs `C:\msys64\ucrt64\bin` on `PATH`; the installers do not.

The generated installers are not Authenticode signed, so public distribution may trigger a Microsoft Defender SmartScreen warning until a trusted signing certificate is added.

### Build options

- `-DIGVCPP_SOURCE_DIR=/path/to/igv-cpp` builds against another igv-cpp checkout instead of the vendored copy (see `third_party/igv-cpp/VENDORED.md`).
- `-DBAM_SEEK_BUILD_GUI=OFF` builds only the core library and its tests, without Qt.
- `-DBUILD_TESTING=OFF` skips the tests.
- `-DBAM_SEEK_ENABLE_SANITIZERS=ON` enables AddressSanitizer and UndefinedBehaviorSanitizer on Clang or GCC.

## About

BAM Seek is written by Muhammad Shamim (msshamim@pm.me). Code was written with the use of AI coding assistants (Claude, OpenAI).

Released under the [MIT License](LICENSE). The vendored igv-cpp in `third_party/igv-cpp` keeps its own MIT license.
