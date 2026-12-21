# BAM Seek

BAM Seek is a focused C++/Qt desktop application for calculating variant allele frequencies across a set of local or remote BAM files. It is intended for reproducible evidence review, but is not a validated diagnostic device.

The workspace supports persistent light and dark appearances through the small theme toggle at the upper right.

## Workflow

1. Add, remove, or clear local and HTTPS BAMs in the dedicated **BAM sources** panel. Check at most one prepared BAM to designate it as the **Current** sample; every unchecked BAM is **Historical**. If none is checked, all BAMs are historical.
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

For report-style rows, `IGV` may be at the start of the row, combined with the chromosome in the first tab-separated field (for example, `IGV X`), on a separate line, or omitted. An optional transcript column is recognized before the variant type, and the protein-change column may be blank for intronic or splice variants. BAM Seek extracts chromosome, position, gene, type, coding change, protein change when present, REF, and ALT, and ignores every trailing column—including a previously reported VAF. Insertions, deletions, and duplications must use left-anchored REF/ALT alleles: the position is the shared normal anchor base, and the inserted or deleted sequence follows it. Equal-length substitutions and delins alleles are processed as listed.

Repeated variants are evaluated once. BAM Seek considers annotations duplicates when their gene matches and either their coding or protein notation matches; unannotated genomic inputs fall back to chromosome, position, REF, and ALT. A variant entered in both boxes is labeled **Both** in the results and excluded from the comparison narrative.

The **Disease panel** tab is always included in a run, even when the current and historical variant boxes are empty. It checks a fixed GRCh37/hg19 hotspot set and organizes the results under NHL, CLL/MCL, myeloma, LPL/Waldenstrom, hairy-cell leukemia, hairy-cell variant, T-LGL/neutropenia, MPN, MPN with neutrophilia, CML/Ph+ BALL on TKI, and mastocytosis/core-binding-factor leukemia/eosinophilia. Each row reports read VAF, ALT and total informative molecules, molecule VAF, detection status, and an **Open IGV** action that shows the hotspot in the Visualization tab. Repeated hotspots are calculated once per BAM and displayed in each applicable disease group. The TP53 whole-gene item is labeled as pipeline-managed rather than represented by a misleading single hotspot. All IGV links explicitly load hg19.

The **External resources** tab follows the structured variants in the VAF workspace and opens exactly one selected variant/provider deep link at a time. It supports VarSome, Genome Nexus, OncoKB, SpliceAI Lookup, Franklin, ProtVar/AlphaMissense, the GRCh37 gnomAD v2.1.1 browser, ClinVar, cBioPortal, and PubMed literature search. The table shows the exact provider-specific identifier before it is opened. ProtVar/AlphaMissense is enabled only for an explicit missense row with a usable gene and protein change. cBioPortal uses an exact protein alteration when possible and falls back to a codon query only when the reference amino acid and position are explicit. PubMed is labeled as a literature search rather than curated variant evidence. Links never include BAM paths, filenames, sample identifiers, comments, or original input text, and the feature does not use APIs, credentials, downloads, caching, or interpretation storage.

Each BAM and variant receives a separate result row containing:

- ALT read count and informative read depth
- read VAF: `ALT reads / (REF reads + ALT reads)`
- ALT molecule count and informative molecule depth
- molecule VAF: `ALT molecules / (REF molecules + ALT molecules)`
- OTHER/N reads and ambiguous paired fragments, which are reported but excluded from the VAF denominators
- a copy-ready current-versus-historical comparison narrative

Every variant row groups **Copy identifier**, **Open IGV**, and **External resources** actions. **Open IGV** switches to the **Visualization** tab, selects that variant, and focuses that row's BAM; the disease panel's **Open IGV** buttons do the same with the panel's variant list.

The **Visualization** tab embeds igv.js (3.8.10, compiled into BAM Seek, so it does not depend on a CDN) in Qt WebEngine. Every prepared BAM is stacked as its own coverage and alignment track at the same locus, current sample first. Tracks follow the usual review settings: no downsampling, soft-clipped and mismatched bases shown, coverage colored when an allele exceeds 0.5% (allele-fraction threshold 0.005), coloring by first-of-pair strand or read strand, center guide visible, duplicate (unless included in **Settings**) and vendor-failed reads hidden, and alignments sorted by the base at the variant (the first deleted base for a deletion).

- The left panel lists the structured variants from the Current and Historical boxes, or any disease-panel group, with each BAM's ALT/depth and read VAF from the last calculation. Click a BAM line to focus it.
- The **base %** histogram under the tracks shows A/C/G/T/N/deletion/insertion fractions per position for the selected BAM, computed by BAM Seek's own reader with the current mapQ, baseQ, and flag filters, and aligned column-for-column with igv.js (windows of 300 bp or less). Reference-matching bases are dimmed; dashed lines mark 2% and 5%; a star marks N above 5%. Click a bar for its counts, double-click to center on it, and drag the split line to rescale the 0–10% band.
- Keyboard: Up/Down variants, Q/E squished/expanded rows, S sort, C toggle strand coloring, B next histogram BAM, F/R reference strand, T three-frame translation, Alt+Left/Right locus history, ? help.
- Pasting (or dropping) a screenshot of a variant table runs Tesseract OCR in the page and shows the extracted `GENE c.… p.… chr:pos REF>ALT` lines in an editable box. Rows it could not read fully appear as `#` lines. Nothing is added until you choose to replace or append the Current or Historical variants, after which VAFs are recalculated. OCR mistakes change what is calculated, so check every line against the screenshot.

Local BAMs and indexes reach the embedded page through a token-scoped URL on a loopback-only HTTP server inside BAM Seek; they are not uploaded, and local paths never appear in the page. HTTPS BAMs remain remote and must permit browser cross-origin range requests. The hg19 reference sequence and annotation tracks stream from igv.org, and the OCR engine (tesseract.js 5.1.1) downloads from jsDelivr the first time an image is pasted, so those parts need network access. **↗ browser** opens the same view in the system browser.

When a named gene contains two or more distinct variants, BAM Seek also evaluates every pair automatically in every loaded BAM. The read-based phasing table and copy-ready narrative report the genomic distance, number of informative independent molecules, `AB`, `Ab`, `aB`, and `ab` molecule counts, and one of four results:

- **Cis** when sufficient ALT/ALT (`AB`) molecules link both variants with no more than the configured conflict fraction.
- **Trans** when sufficient reciprocal ALT/REF (`Ab`) and REF/ALT (`aB`) molecules link both variants with no more than the configured conflict fraction.
- **Indeterminate** when molecules span both loci but support is under the selected threshold or the evidence conflicts.
- **Too far apart to phase** when no high-quality molecule directly observes both variant positions. The row tooltip gives the exact reason, so this result also makes insufficient physical linkage explicit when distance alone is not the cause.

The Results view begins its phasing area with a plain-language **Phasing findings** overview. It groups resolved cis and trans pairs ahead of unresolved and not-directly-phaseable pairs, summarizes the number in each category, and lists the sample, gene, variant pair, and interpretation. The molecule-level evidence table remains directly below it for technical review.

Phasing uses the same mapQ, baseQ, alignment-flag, duplicate, and molecule-grouping rules as VAF calculation. A read pair counts as one fragment, and separate mates may jointly observe the two variants only when they form a proper pair. A single read may also observe both. The inferred insert interval between paired reads is never treated as sequenced: each locus must have an actual high-quality REF or ALT observation. MI/RX/UB or a selected molecule tag is honored when configured. Only direct pairwise molecular phase is reported; phase is not propagated indirectly through an intermediate variant.

An additional **Dev local phasing (experimental)** section leaves that direct method unchanged and applies separate tumor-context rules to rare and common markers. A helper marker must have at least three independent supporting molecules per required allele (or the higher configured phase-support threshold), pass at least mapQ 30 and baseQ 30, appear on both sequencing strands, and have no independently supported third allele. Low-frequency non-major alleles at 2–20% are treated as presence-only molecular barcodes: only repeated positive co-occurrence chains connecting both pathogenic ALT alleles can support cis. Common biallelic markers with a 30–50% minor-allele fraction cannot support cis, but can support trans when the two pathogenic ALT groups specifically and consistently anchor to opposite alleles across a supported common-marker haplotype chain. Target REF observations and marker absence alone carry no phase meaning. Each eligible marker can recruit overlapping reads and reveal the next marker, but every chain edge still requires actual high-quality molecular overlap; weak links, conflicting cis/trans evidence, and disconnected amplicon coverage are reported as unresolved.

The evidence table labels BAM and variant roles with separate colors, displays compact BAM filenames with the complete source in a tooltip, places a selected current BAM first, and otherwise sorts BAMs and variants alphabetically. The copy-ready comparison narrative reports consensus reads as `ALT / (ALT + REF)`, evaluates current-only variants against every historical BAM, separates molecularly detected and absent variants, and evaluates historical-only variants against the current BAM when one is selected.

Successful evidence calculations are cached in memory by BAM, normalized genomic allele, and all calculation filters. Changing which BAM is current immediately reuses and re-labels the displayed evidence without querying any BAM again. Re-running after adding a BAM calculates only uncached BAM–variant pairs. Removing a BAM erases its cache entries, clearing the BAM panel erases the whole cache, and exiting BAM Seek destroys the cache; it is never written to disk.

Molecules are paired fragments, not UMI families. Alignments with the same read name are grouped together, and a REF or ALT molecule call requires an unambiguous majority among that fragment's callable alignments. Ties and conflicting calls are counted as ambiguous molecules.

The **Settings** tab contains the mapQ and baseQ controls, alignment-flag inclusion options, molecule grouping mode, minimum phase-supporting molecule count, and maximum conflicting-molecule percentage. The phasing defaults require two supporting molecules (two `AB` molecules for cis or two in each reciprocal direction for trans) and permit at most 10% conflicting alternate-bearing molecules. Duplicates, secondary alignments, and supplementary alignments are excluded by default. Molecules can be paired by read name, grouped by an automatically detected `MI`, `RX`, or `UB` tag, or grouped by a user-selected two-character BAM tag. These calculation settings are saved and apply to the next run. Hovering over a variant or evidence count shows how many overlapping alignments were excluded by alignment/mapQ filters, lacked a callable allele, or fell below the baseQ threshold. For an insertion, baseQ is evaluated across the left anchor and every inserted base; consequently, IGV may display an insertion alignment that is intentionally excluded from the numeric VAF at the selected baseQ threshold.

## Settings and broadcast receiver

The broadcast receiver and its activity log remain available in **Settings**, separate from the BAM and variant workspace. The receiving and IGV forwarding ports are editable and persisted; their defaults are `127.0.0.1:60151` and `127.0.0.1:60152`, respectively. BAM Seek inspects every received command for the activity log and forwards the complete byte stream unchanged to IGV. IGV's response is relayed unchanged to the original sender. For a `GET /load` request, BAM Seek also extracts only the decoded `file` value and prepares that BAM in the active BAM panel; locus, genome, index, merge, and other request fields do not change the analysis workspace, but are still forwarded to IGV.

Configure IGV's command listener for the selected forwarding port (default `60152`) in **View → Preferences → Advanced**, or launch command-line IGV with `-p PORT`. Keep callers and existing IGV links pointed at the selected receiving port (default `60151`). Both relay endpoints bind only to localhost.

## Read-only operation

VAF calculation is read-only and runs on the local machine. BAM Seek does not upload data, create indexes, modify BAMs, or export audit files. The Visualization tab's server binds only to `127.0.0.1`, uses an unguessable per-run path, and streams local BAM/index byte ranges only while BAM Seek is running. Remote servers necessarily receive HTTPS range requests while BAMs are prepared, queried, or reviewed in igv.js, so only approved remote sources should be used. HTTP and other BAM URL schemes are rejected. The copy-ready result paragraph is placed on the system clipboard only when requested.

## Build

Everything BAM Seek needs from igv-cpp is vendored in `third_party/igv-cpp`, and igv.js is bundled in `resources/viewer/vendor`, so this repository builds on its own. Install these system dependencies first:

| Dependency | Version | Used for |
|---|---|---|
| CMake | 3.24+ (3.30+ for the scripted WiX 4 `.msi`) | Build |
| C++ compiler | C++20 (Xcode 15+, GCC 11+, or Visual Studio 2022) | Build |
| Qt | 6.5+ with Widgets, Concurrent, Network, SVG, and **WebEngine** | Desktop app and Visualization tab |
| HTSlib | 1.17+ | BAM/CRAM reading (through igv-cpp) |
| zlib | any | igv-cpp |
| pkg-config | any | Locating HTSlib |
| samtools | optional | Some evidence tests; skipped when absent |

Qt WebEngine is a separate Qt module. Homebrew's `qt` includes it; with the Qt online installer, tick **Qt WebEngine** (and its **Qt Positioning** and **Qt WebChannel** dependencies) for your compiler. On Windows it is available only for the MSVC build of Qt, not MinGW.

At run time the Visualization tab needs network access for the hg19 reference and annotation tracks (igv.org) and, the first time a screenshot is pasted, for the OCR engine (jsDelivr). Nothing else is downloaded during the build. The DMG and Windows installers rely on Qt's deployment tools to bundle WebEngine's helper process and resources; check a packaged build's Visualization tab before distributing it.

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
the script defaults. The bundle is ad-hoc signed after its libraries are fixed
up so it can run locally. Distribution outside a local or managed environment
still requires Apple Developer ID signing and notarization.

### Linux

Qt 6.5 or newer is required, which Debian 13, Ubuntu 24.10, Fedora 39, and later provide. (Ubuntu 24.04 ships Qt 6.4; use the Qt online installer there and pass its prefix in `CMAKE_PREFIX_PATH`.)

Debian or Ubuntu:

```sh
sudo apt install build-essential cmake pkg-config libhts-dev zlib1g-dev libgl-dev \
  qt6-base-dev qt6-svg-dev qt6-webengine-dev samtools
```

Fedora:

```sh
sudo dnf install gcc-c++ cmake pkgconf-pkg-config htslib-devel zlib-devel \
  qt6-qtbase-devel qt6-qtsvg-devel qt6-qtwebengine-devel samtools
```

Then build without the desktop installer rules, which target macOS and Windows:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBAM_SEEK_ENABLE_PACKAGING=OFF
cmake --build build -j
ctest --test-dir build --output-on-failure
./build/bam-seek
```

### Windows

Install Visual Studio 2022 (with **Desktop development with C++**), CMake, Git, [vcpkg](https://github.com/microsoft/vcpkg), and Qt 6.5+ for **MSVC 2022 64-bit** including the **Qt WebEngine** module. Then, from a Developer PowerShell with `VCPKG_ROOT` set:

```powershell
vcpkg install htslib:x64-windows zlib:x64-windows pkgconf:x64-windows
cmake -S . -B build -G "Visual Studio 17 2022" -A x64 `
  -DCMAKE_TOOLCHAIN_FILE="$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake" `
  -DPKG_CONFIG_EXECUTABLE="$env:VCPKG_ROOT/installed/x64-windows/tools/pkgconf/pkgconf.exe" `
  -DCMAKE_PREFIX_PATH="C:/Qt/6.x.x/msvc2022_64"
cmake --build build --config Release
ctest --test-dir build -C Release --output-on-failure
```

The executable will be under `build/Release`. To produce a self-contained NSIS
`.exe` installer, a WiX `.msi`, or both, install the packaging tool(s):

```powershell
choco install nsis
dotnet tool install --global wix --version 4.0.4
wix extension add --global WixToolset.UI.wixext/4.0.4
```

Then run one of:

```powershell
./scripts/package-windows.ps1                         # both .exe and .msi
./scripts/package-windows.ps1 -InstallerFormat NSIS  # .exe only
./scripts/package-windows.ps1 -InstallerFormat WIX   # .msi only
```

Set `QT_ROOT` to the Qt MSVC directory (for example,
`C:/Qt/6.8.3/msvc2022_64`) and `VCPKG_ROOT` to the vcpkg checkout first. The
installer(s) and SHA-256 checksums are written to
`build-package-windows/packages`. The install step collects HTSlib and its
vcpkg runtime DLLs, while Qt's deployment helper adds the required Qt DLLs,
platform plugin, image handlers, and TLS backends. CMake 3.30 or newer is required for the scripted WiX 4 build; CMake
3.24–3.29 can instead use an installed WiX 3 toolset. The generated Windows
installers are not Authenticode signed, so public distribution may trigger a
Microsoft Defender SmartScreen warning until a trusted signing certificate is
added.

The same packages can be generated without the helper scripts after configuring
and building:

```sh
cpack --config build/CPackConfig.cmake -C Release -G DragNDrop  # macOS
```

```powershell
cpack --config build/CPackConfig.cmake -C Release -G NSIS  # Windows .exe
cpack --config build/CPackConfig.cmake -C Release -G WIX   # Windows .msi
```

### Build options

- `-DIGVCPP_SOURCE_DIR=/path/to/igv-cpp` builds against another igv-cpp checkout instead of the vendored copy (see `third_party/igv-cpp/VENDORED.md`).
- `-DBAM_SEEK_BUILD_GUI=OFF` builds only the core library and its tests, without Qt.
- `-DBUILD_TESTING=OFF` skips the tests.
- `-DBAM_SEEK_ENABLE_SANITIZERS=ON` enables AddressSanitizer and UndefinedBehaviorSanitizer on Clang or GCC.
