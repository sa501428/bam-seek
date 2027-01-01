# Standalone BAM Seek reports

Use the variant-report scripts for your own variant lists. Use the disease-panel scripts to scan the desktop panel’s **15 unique GRCh37/hg19 hotspots across 11 disease groups**.

Like the desktop app, these scripts have so far been tested on bait-based (hybrid-capture) DNA data. RNA sequencing, amplicon panels, and other methods have not been evaluated beyond simulated reads.

## Setup

Put `samtools` 1.10 or later on your `PATH` and use Python 3.10+ or R 4.0+ (`Rscript`). Each script is self-contained, so you can copy just the `.py` or `.R` file for the workflow you want. The Python scripts use the standard library, and the R scripts use base R. Neither workflow requires a BAM Seek build.

Use coordinate-sorted BAMs with neighboring BAI or CSI indexes. Indexed HTTPS BAMs also work when supported by your `samtools` installation; their indexes are downloaded to a temporary directory for each BAM and removed afterwards. Use one genome build throughout a run and enter variants on that build. **The fixed disease panel requires GRCh37/hg19 BAMs.** It stops with an error when a panel chromosome in the BAM header does not have its GRCh37 length.

The examples assume you are at the repository root. Replace the sample paths with your own, and create an output directory first.

```sh
mkdir -p reports
```

Every run uses a fresh `--out-prefix`. The scripts write a tab-separated `PREFIX.tsv` and a plain-text `PREFIX.narrative.txt`. The output directory must already exist.

## Report on your own variants

Pass a file of variants with `--current-variants` or `--historical-variants`. Each file can hold multiple variants, one per line, with a one-based genomic position and explicit REF and ALT alleles. Plain genomic lines, genomic HGVS, copied BAM Seek report rows, and uncompressed biallelic VCF records are supported. See the [desktop input formats](../README.md#workflow) for other accepted examples.

### One BAM and one variant

Save this line as `one-variant.txt`. The coordinate is GRCh37/hg19.

```text
JAK2 c.1849G>T p.V617F chr9:5073770 G>T
```

**Python**

```sh
python3 stand-alone-scripts/python/bam_seek_report.py \
  --bam samples/prior-2024.bam \
  --variants one-variant.txt \
  --out-prefix reports/one-variant-python
```

**R**

```sh
Rscript stand-alone-scripts/R/bam_seek_report.R \
  --bam samples/prior-2024.bam \
  --variants one-variant.txt \
  --out-prefix reports/one-variant-r
```

These commands produce one counts row and a narrative that looks for the supplied current variant in the historical BAM. `--bam` is shorthand for `--historical-bam`, and `--variants` is shorthand for `--current-variants`. Give each BAM once: the scripts stop if two arguments name the same file, also through a link or another spelling of its path. A copy of a BAM is not recognized, so leave copies of the current sample out of the historical BAMs. For a counts-only check in a single current sample, use `--current-bam` with `--current-variants`. The narrative then records that there are no comparison observations.

### One current BAM, two historical BAMs, and multiple variants

Save the following GRCh37/hg19 examples as `current-variants.txt` and `historical-variants.txt`. Each historical variant applies to the comparison as a whole. Both lists are evaluated against every BAM.

**`current-variants.txt`**

```text
JAK2 c.1849G>T p.V617F chr9:5073770 G>T
BRAF c.1799T>A p.V600E chr7:140453136 A>T
chr3 38182641 . T C
```

**`historical-variants.txt`**

```text
JAK2 c.1849G>T p.V617F chr9:5073770 G>T
SF3B1 c.2098A>G p.K700E chr2:198266834 T>C
MPL c.1544G>T p.W515L chr1:43815009 G>T
```

**Python**

```sh
python3 stand-alone-scripts/python/bam_seek_report.py \
  --current-bam samples/current-2025.bam \
  --historical-bam "samples/prior 2023.bam" \
  --historical-bam samples/prior-2024.bam \
  --current-variants current-variants.txt \
  --historical-variants historical-variants.txt \
  --out-prefix reports/longitudinal-python
```

**R**

```sh
Rscript stand-alone-scripts/R/bam_seek_report.R \
  --current-bam samples/current-2025.bam \
  --historical-bam "samples/prior 2023.bam" \
  --historical-bam samples/prior-2024.bam \
  --current-variants current-variants.txt \
  --historical-variants historical-variants.txt \
  --out-prefix reports/longitudinal-r
```

Expect **15 data rows** from five distinct variants × three BAMs. JAK2 has origin `both` and contributes counts only. The narrative checks BRAF and the chr3 variant against both historical BAMs, and checks SF3B1 and MPL against the current BAM. To run the retrospective comparison across historical BAMs alone, omit `--current-bam` and `--historical-variants` and keep the current variant list and repeated historical BAMs.

### Repeated and unusable variants

Two lines are the same variant when chromosome (with or without `chr`), position, REF, and ALT match after removing shared padding bases. Reads are counted on that trimmed form.

In a repeat, the scripts use all submitted spellings of an indel to check whether their REF bases establish the same sequence. For example, if the current file contains `chr1 100 A AA` and `chr1 102 A AA` and the historical file contains `chr1 101 A AA`, the middle position connects the other two. The counts contain one row per evaluated BAM at position 100 with `variant_origin=both`. The scripts show the position and labels from the current file; historical entries only fill blank labels. Among several current spellings, or when only the historical file has the variant, they use the leftmost trimmed position and prefer the least padded spelling there. Distinct variants stay in first appearance order.

When the REF alleles leave intervening bases unknown, the gene, coding notation, and transcript (ignoring its version) must also match within 1 kb. Variants that share only a protein label such as `p.?`, or only their coding notation, stay separate.

A line that cannot be parsed, such as a multiallelic VCF record, a clinical name without a genomic allele, or text that is not UTF-8, is skipped. So is a variant whose contig is missing from a BAM or whose position is outside it; that BAM–variant pair has no TSV row. Each skipped input is printed as a warning and listed under **Not evaluated** at the end of the narrative, so check that section before relying on a report. The run fails if nothing can be evaluated, or if a BAM cannot be read.

### Read the variant-report output

The TSV includes REF, ALT, and OTHER read and molecule counts, total and informative depths, REF and ALT strand counts, and alignment-filter counts. VAFs are fractions from 0 to 1, with `NA` for zero informative depth. The `bam` column identifies the supplied path or URL. The narrative uses file names, and adds parent folders when two BAMs have the same file name, such as `2023/tumor.bam` and `2024/tumor.bam`.

The narrative reports prior ALT evidence for current-only variants. It reports zero ALT reads across all historical samples only when every historical BAM has REF support and no ALT reads. When coverage is incomplete, the report identifies unassessable BAMs. If every historical lookup fails, it says that no previous sample could be evaluated. With a current BAM, it also summarizes evidence for historical-only variants in that BAM. When most reads match neither REF nor ALT, it says **Check before use**: the variant may be written for another genome build, or with a wrong position or REF allele. The report makes no claim about assay noise, calling thresholds, VAF changes or when a variant arose.

For example, show the columns for alternate read and molecule counts alongside the BAM and locus.

**Python**

```python
import csv

with open("reports/longitudinal-python.tsv", newline="", encoding="utf-8") as source:
    for row in csv.DictReader(source, delimiter="\t"):
        print(row["bam"], row["contig"], row["position"], row["alt_reads"], row["alt_molecules"])
```

**R**

```r
counts <- read.delim("reports/longitudinal-r.tsv")
counts[c("bam", "contig", "position", "alt_reads", "alt_molecules")]
```

## Scan the fixed disease panel

The panel scripts take BAMs and apply the built-in hotspot list automatically. They calculate shared hotspots once per BAM and put all of each hotspot’s disease groups in the same row. The CLL or MCL group includes a note that TP53 whole-gene review is handled by the separate pipeline.

### One BAM, all 15 hotspots

**Python**

```sh
python3 stand-alone-scripts/python/bam_seek_disease_panel.py \
  --bam samples/sample-hg19.bam \
  --out-prefix reports/hotspots-single-python
```

**R**

```sh
Rscript stand-alone-scripts/R/bam_seek_disease_panel.R \
  --bam samples/sample-hg19.bam \
  --out-prefix reports/hotspots-single-r
```

Both commands produce 15 data rows. Use `--current-bam` instead of `--bam` to label the sample as current.

### One current BAM and two historical BAMs

**Python**

```sh
python3 stand-alone-scripts/python/bam_seek_disease_panel.py \
  --current-bam samples/current-2025.bam \
  --historical-bam "samples/prior 2023.bam" \
  --historical-bam samples/prior-2024.bam \
  --out-prefix reports/hotspots-longitudinal-python
```

**R**

```sh
Rscript stand-alone-scripts/R/bam_seek_disease_panel.R \
  --current-bam samples/current-2025.bam \
  --historical-bam "samples/prior 2023.bam" \
  --historical-bam samples/prior-2024.bam \
  --out-prefix reports/hotspots-longitudinal-r
```

Both commands produce **45 data rows**. To scan a batch without a current sample, specify each BAM with a separate `--bam` argument. The table labels those samples as historical.

### Read the disease-panel output

The panel TSV includes the usual counts, plus `genome_build`, `disease_groups`, and `status`. The text report summarizes statuses per BAM and lists hotspots with ALT reads alongside their ALT/informative read counts and ALT molecule counts.

| Status | Meaning |
| --- | --- |
| `alt_reads_observed` | At least one read supported ALT under the selected filters. |
| `no_alt_reads` | At least one read supported REF, and zero supported ALT. |
| `other_only` | The counted reads supported neither REF nor ALT. |
| `no_callable_reads` | Zero REF, ALT, or OTHER reads passed the counting rules. |
| `contig_unavailable` | The BAM header lacks the contig or its aliases are ambiguous. Count fields are `NA`. |

For example, select rows with observed ALT reads while keeping the complete TSV for coverage review.

**Python**

```python
import csv

with open("reports/hotspots-longitudinal-python.tsv", newline="", encoding="utf-8") as source:
    for row in csv.DictReader(source, delimiter="\t"):
        if row["status"] == "alt_reads_observed":
            print(row["bam"], row["gene"], row["protein_change"], row["alt_reads"], row["disease_groups"])
```

**R**

```r
hotspots <- read.delim("reports/hotspots-longitudinal-r.tsv")
subset(hotspots, status == "alt_reads_observed",
       select = c(bam, gene, protein_change, alt_reads, disease_groups))
```

### Hotspots included

| Gene | Protein change | GRCh37 position | Genomic REF>ALT |
| --- | --- | --- | --- |
| BRAF | p.V600E | 7:140453136 | A>T |
| MYD88 | p.L265P | 3:38182641 | T>C |
| NOTCH1 | p.P2514fs*4 | 9:139390648 | CAG>C |
| SF3B1 | p.K700E | 2:198266834 | T>C |
| MAP2K1 | p.K57N | 15:66727455 | G>T |
| MAP2K1 | p.P124S | 15:66729162 | C>T |
| STAT3 | p.Y640F | 17:40474482 | T>A |
| STAT3 | p.D661Y | 17:40474420 | C>A |
| JAK2 | p.V617F | 9:5073770 | G>T |
| JAK2 (ex12) | p.N542_E543del | 9:5070034 | AAATGAA>A |
| MPL | p.W515L | 1:43815009 | G>T |
| CALR (ex9) | p.L367fs*46 | 19:13054571 | GCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGG>G |
| CSF3R | p.T618I | 1:36933434 | G>A |
| ABL1 | p.T315I | 9:133748283 | C>T |
| KIT | p.D816V | 4:55599321 | A>T |

## Filters for either workflow

All four scripts use the same flags. Add these to any of the commands above as needed.

The alignment flag and mapping quality filters apply before the scripts build the local reference for indel calls. Only retained reads supply `MD` tags, and aligned bases must meet the higher of Q10 and `--min-baseq` to contribute to the local reference. For insertion REF support, a read must align across the junction with both flanking bases passing `--min-baseq`. Reads ending at the anchor alone cannot establish REF support. An insertion directly beside a deletion in a read's alignment replaces bases, so it does not count as either indel alone.

For an indel or delins, REF and ALT are judged on the quality of the same number of bases, so that low-quality bases do not shift VAF with the length of the variant. For an insertion or deletion these are the last base that REF and ALT share and the base that follows it in the read: the first inserted base, the base after the deletion, or the next reference base. For a delins or a change of several bases they are the bases on either side of it and as many of its own bases as the shorter allele has; of more than three such bases, half must pass. A read that ends within a substitution of several bases is not counted, since another one can share the bases that it shows. An insertion of 3 bp or more, or a delins, may differ from the queried allele in low-quality bases as long as at least half of its bases pass the cutoff. It is not counted as ALT if it fits another allele of the same length just as well, unless ALT is the commoner of the two. Only reads that tell the two apart decide which is commoner. Where every read is low-quality at a base, the base that most of them show is taken. Soft-clipped reads take part in this comparison too, and a single read that differs from a commoner ALT is taken for a sequencing error.

A repeat lets one insertion or deletion be written at several positions. Each script counts it at the leftmost one that the reads support, so a duplication gives the same result whether it is written at its left end, as in a VCF, or at its right end, as in HGVS. The report keeps the position that you entered.

Another insertion or deletion within 60 bp that the sample carries, such as a germline one, is taken into account: reads are compared with REF and ALT both with and without it, and in RNA both with and without the intron beside the variant. An insertion right after a single-base change does not hide that change. Where the other chromosome copy carries an indel that touches the variant, its reads show neither allele, so they count as OTHER and are left out of VAF. An indel touching the variant on the same copy can make it a different variant, which is then not counted as ALT; see `KNOWN_ISSUES.txt`. The narrative says so when most reads do.

Where a fragment is shorter than its reads, the overlap of the two mates shows where it ends, and clipped bases beyond that are ignored as adapter. Reads without a mate are not trimmed.

A long deletion shows REF at two junctions and ALT at only one, and a long insertion the reverse, so counting every read that shows its allele would skew VAF. For any variant other than a single-base change, a read therefore counts for VAF only if the same read of the other allele would have been recognized too: one of the same length that starts at the same place. This also covers indels and delins at the edge of a read, whose ALT reads are clipped while REF reads are not. Reads count as coming from amplicons when many of them start at the same positions. In spliced reads, introns beside the variant are skipped, so the bases near it are those of the transcript. Reads left out are uncallable. The `alt_reads_outside_vaf` column gives the number of ALT reads among them. A duplication about as long as the reads can have such ALT reads only: its VAF is then **N/A**, and the variant is still reported as having ALT evidence.

| Option | Default | Example |
| --- | --- | --- |
| `--min-mapq` | 20 | `--min-mapq 30` |
| `--min-baseq` | 20 | `--min-baseq 25` |
| `--include-duplicates` | Exclude duplicates | Add `--include-duplicates` to include them. |
| `--include-secondary` | Exclude secondary alignments | Add `--include-secondary` to include them. |
| `--include-supplementary` | Exclude supplementary alignments | Add `--include-supplementary` to include them. |
| `--molecule-tag` | Group fragments by read name | `--molecule-tag auto` checks MI, RX, and UB. `--molecule-tag MI` selects MI explicitly. |

For example, append `--min-mapq 30 --min-baseq 25 --molecule-tag MI` to require those quality thresholds and use MI for molecule grouping. Reads without the selected tag are counted in `reads_missing_molecule_tag`. Such a read takes the tag of another read of its template, such as its mate, and falls back to read-name grouping if none has it. `MI` and a custom tag name a molecule by themselves. The two strands of a duplex molecule count as one: an `/A` or `/B` at the end of `MI` is ignored, and so is the order of the two halves of a dual `RX` such as `ACG-TTA`. `UB` counts together with the cell barcode `CB`, wherever the fragments of the transcript start. `RX`, or `UB` without `CB`, is a bare UMI that unrelated fragments can share, so it counts together with the position and length of the fragment. Mates that disagree on a tag remain one molecule. Run any script with `--help` to see its options.

Read names are matched within each read group (`RG`), since merged BAMs can reuse names. In a BAM without read groups, every template needs its own name.

If a read has neither a usable grouping tag nor a read name (SAM `*`), each alignment counts separately. This can count both mates of a fragment. The molecule grouping label flags this fallback.

An aligned `=` in the SAM sequence counts as a match to the supplied REF base. For an indel or a change of several bases, the bases around the variant matter too, since the aligner may clip the change or place it elsewhere in a repeat. Reads that spell out their bases supply those hidden by `=`; where none does, the read is uncalled rather than counted as REF. If every read in a BAM uses `=`, such variants therefore have no callable reads there, while single-base variants are counted as usual. A CIGAR `N` that skips the queried allele or a required insertion flank leaves that read uncalled. When fitting a read to rescue an indel, ALT must have at least two fewer mismatches than REF on the same quality-passing bases with known sequence in both placements.

Unmapped reads and reads marked as failed vendor/platform QC are always excluded, even when `--include-duplicates`, `--include-secondary`, or `--include-supplementary` is enabled.
