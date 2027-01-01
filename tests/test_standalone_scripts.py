"""Runs the standalone Python scripts, and the R scripts when Rscript is given,
on the indel test BAM and on small made-up BAMs, and checks that both languages
write the same reports.
Usage: python3 test_standalone_scripts.py INDEL_BAM [RSCRIPT]"""
import csv
from itertools import count
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

SCRIPTS = Path(__file__).resolve().parent.parent / "stand-alone-scripts"
INDEL_BAM = os.path.abspath(sys.argv[1])
RUNS = count()
LANGUAGES = {"python": [sys.executable]}
if len(sys.argv) > 2:
    LANGUAGES["R"] = [sys.argv[2], "--vanilla"]


def run(name, *args, env=None):
    """Runs one script in each language; returns (status, rows, narrative, stderr) after checking they agree."""
    results, running = {}, {}
    for language, command in LANGUAGES.items():
        prefix = f"{language}-{next(RUNS)}"
        script = SCRIPTS / language / f"{name}.{'py' if language == 'python' else 'R'}"
        running[language] = prefix, subprocess.Popen(
            [*command, str(script), *args, "--out-prefix", prefix], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            encoding="utf-8", env={**os.environ, **(env or {})})
    for language, (prefix, process) in running.items():
        _, stderr = process.communicate()
        table = Path(prefix + ".tsv")
        results[language] = (process.returncode, table.read_text(encoding="utf-8") if table.exists() else "",
                             Path(prefix + ".narrative.txt").read_text(encoding="utf-8") if table.exists() else "")
    first = results["python"]
    for language, result in results.items():
        assert result[0] == first[0], f"{name} {args}: {language} exit status {result[0]}: {stderr}"
        assert result[1:] == first[1:], f"{name} {args}: {language} and Python reports differ"
    return first[0], list(csv.DictReader(first[1].splitlines(), delimiter="\t")), first[2], stderr


def write_bam(name, text):
    subprocess.run(["samtools", "view", "-b", "-o", name, "-"], input=text, check=True)
    subprocess.run(["samtools", "index", name], check=True)


def check_alleles():
    write_bam("alleles.bam", (SCRIPTS.parent / "tests/fixtures/alleles.sam").read_bytes())
    Path("alleles.txt").write_text(
        "edge 100 ACCGTGATGCA A\nedge 100 ACCGTG A\nedgeN 100 ACCGTGATGCA A\n"
        "skip 100 ACCGTGATGCA A\nquality 100 ACCGTGATGCA A\nblank 100 A T\n"
        "chr9 5070034 AAATGAA A\nchr9 5073770 G T\n")
    args = ("--bam", "alleles.bam", "--variants", "alleles.txt")
    status, rows, narrative, _ = run("bam_seek_report", *args)
    assert status == 0 and len(rows) == 8, rows
    # Neither random clips nor Ns supply a deletion junction. A reference skip
    # and clips where only Q0 bases discriminate ALT must also stay uncalled.
    for row in rows[:5]:
        assert row["alt_reads"] == "0" and row["uncallable_alignments"] == "1", row
        assert row["ref_reads"] == ("1" if row["contig"] in ("skip", "quality") else "0"), row
    assert rows[5]["ref_molecules"] == "4" and rows[5]["alt_molecules"] == "2", rows[5]
    assert "unnamed reads" in rows[5]["molecule_tag"]
    # ACCC>ATTT written as an insertion beside a deletion is neither of the two.
    Path("replace.txt").write_text("replace 100 ACCC ATTT\nreplace 100 A ATTT\nreplace 103 C CTTT\nreplace 100 ACCC A\n")
    _, replaced, _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "replace.txt")
    found = {(row["ref"], row["alt"]): (row["alt_reads"], row["ref_reads"], row["other_reads"]) for row in replaced}
    assert found == {("ACCC", "ATTT"): ("4", "4", "0"), ("A", "ATTT"): ("0", "4", "3"),
                     ("C", "CTTT"): ("0", "4", "0"), ("ACCC", "A"): ("0", "4", "3")}, found
    # Two read groups reuse the same read names, one with REF and one with ALT.
    Path("shared.txt").write_text("shared 100 A T\n")
    for mode in ("read-name", "auto", "MI"):
        _, (shared,), _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "shared.txt", "--molecule-tag", mode)
        assert (shared["ref_molecules"], shared["alt_molecules"], shared["molecule_vaf"]) == ("2", "2", "0.5"), shared
    # A mate without the tag belongs to the molecule of its tagged mate.
    Path("half_tag.txt").write_text("half_tag 100 A T\n")
    for tag in ("MI", "RX", "UB"):
        _, (pair,), _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "half_tag.txt", "--molecule-tag", tag)
        assert [pair[key] for key in ("alt_reads", "alt_molecules", "reads_missing_molecule_tag", "molecule_tag")] == [
            "2", "1", "1", tag], pair
    # SEQ = must not hide a shifted insertion as REF, unless other reads supply the bases.
    Path("equals.txt").write_text("eq_hidden 107 G GCAG\neq_hidden 107 G T\neq_known 107 G GCAG\n")
    _, equals, _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "equals.txt")
    assert [[row[key] for key in ("alt_reads", "ref_reads", "other_reads", "uncallable_alignments")] for row in equals] == [
        ["0", "0", "0", "4"], ["0", "4", "0", "0"], ["2", "5", "0", "0"]], equals
    # In both families ALT has 4 of 8 reads, ahead of REF and OTHER but not a majority.
    Path("half.txt").write_text("plurality 150 A T\n")
    _, (half,), _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "half.txt", "--molecule-tag", "MI")
    assert (half["alt_reads"], half["alt_molecules"], half["other_molecules"], half["molecule_vaf"]) == ("8", "0", "2", "NA"), half
    # One wrong low-quality base inside a long allele must not remove the read, for either
    # allele; a low-quality base at the junction must.
    Path("balance.txt").write_text("quality_del 100 GGTAAACCAGGTCTCTCCGCC G\nquality_ins 100 G GGATTACAGGCATCCGTAACT\n"
                                   "quality_delins 100 GGTAAACCAGGTCTCT TG\n")
    _, balance, _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "balance.txt")
    for row in balance:
        assert [row[key] for key in ("ref_reads", "alt_reads", "other_reads", "low_base_quality_alignments")] == [
            "2", "2", "0", "2"], row
    # Reads of a similar allele are not ALT where a low-quality base hides the difference.
    Path("relative.txt").write_text("relative_ins 100 G GGATTACAGGCATCCGTAACT\nrelative_delins 100 GG TGATTACAGGCATCCGTAACT\n")
    _, relatives, _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "relative.txt")
    assert [[row[key] for key in ("ref_reads", "alt_reads", "other_reads")] for row in relatives] == [["2", "0", "3"]] * 2, relatives
    # Reads that are low-quality at the only base where alleles differ fit all four, but only T
    # is in the sample, also where every read is low-quality or clipped.
    inserted = "GATTACAGGCA{}CCGTAACT"
    for contig, ref, alt in (("absent_ins", "G", "G" + inserted), ("absent_low", "G", "G" + inserted), ("absent_clip", "G", "G" + inserted),
                             ("absent_ins2", "G", "GC{}"), ("absent_delins", "GG", "T" + inserted), ("absent_repeat", "G", "GCA{}T")):
        Path("absent.txt").write_text("".join(f"{contig} 100 {ref} {alt.format(base)}\n" for base in "ACGT"))
        _, absent, _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "absent.txt")
        found = [(row["alt_reads"], row["ref_reads"]) for row in absent]
        assert found == [("0", "2")] * 3 + [("7", "2")], (contig, found)
    # Mates that disagree on their tag are still one molecule.
    Path("clash.txt").write_text("umi_clash 100 A T\n")
    for tag in ("read-name", "auto", "MI", "RX"):
        _, (clash,), _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "clash.txt", "--molecule-tag", tag)
        assert (clash["alt_molecules"], clash["ref_molecules"], clash["molecule_vaf"]) == ("1", "4", "0.2"), (tag, clash)
    # Each contig holds one molecule: fragments of one cell's transcript, a pair with an
    # outdated mate position, or both strands of a duplex molecule.
    for contig, tags in (("umi_cell", ("UB", "auto")), ("umi_stale", ("RX", "auto")), ("umi_duplex", ("MI", "RX", "auto"))):
        Path("umi.txt").write_text(f"{contig} 100 A T\n")
        for tag in tags:
            _, (row,), _, _ = run("bam_seek_report", "--bam", "alleles.bam", "--variants", "umi.txt", "--molecule-tag", tag)
            assert (row["alt_molecules"], row["ref_molecules"], row["other_molecules"]) == ("1", "0", "0"), row
    # Reads that were all filtered do not leave the position without reads.
    Path("filtered.txt").write_text("G NM_1:c.5A>T umi_cell:100 A>T\nG NM_2:c.5A>T umi_cell:110 A>T\n")
    for role, variants in (("--bam", "--current-variants"), ("--current-bam", "--historical-variants")):
        _, (row, _), wording, _ = run("bam_seek_report", role, "alleles.bam", variants, "filtered.txt", "--min-mapq", "61")
        assert row["filtered_alignments"] == "3" and "o usable reads in " in wording, wording
        # Two transcripts can give different variants one gene and coding change.
        assert "G c.5A>T at umi_cell:100 A>T and G c.5A>T at umi_cell:110 A>T" in wording, wording
    _, tagged, _, _ = run("bam_seek_report", *args, "--molecule-tag", "MI")
    assert tagged[5]["ref_molecules"] == tagged[5]["alt_molecules"] == "1", tagged[5]
    _, relaxed, _, _ = run("bam_seek_report", *args, "--min-baseq", "0")
    assert relaxed[4]["alt_reads"] == "1", relaxed[4]
    status, panel, summary, _ = run("bam_seek_disease_panel", "--bam", "alleles.bam")
    assert status == 0 and len(panel) == 15
    hits = {row["position"]: row for row in panel}
    for deletion, snv in ((rows[6], rows[7]), (hits["5070034"], hits["5073770"])):
        assert deletion["alt_reads"] == "0" and deletion["read_vaf"] == "NA", deletion
        assert (snv["ref_reads"], snv["alt_reads"], snv["other_reads"]) == ("9", "1", "0"), snv
        assert snv["read_vaf"] == snv["molecule_vaf"] == "0.1", snv
    assert hits["5070034"]["status"] == "no_callable_reads"
    assert "1/10 consensus reads" in summary and "1/10 consensus reads" in narrative


def main():
    check_alleles()
    shifted = {
        "shift_del 1003 AAATGAA A": (20, 20, 0),
        "shift_del 1002 GAAATGA G": (20, 20, 0),
        "shift_ins 1007 G GCAG": (20, 20, 0),
        "shift_hom 1006 TT T": (20, 0, 0),
        "shift_nomd 1006 TT T": (0, 0, 20),
        "not_shift 1003 TCATGAA T": (0, 20, 0),  # A different deletion; its anchor base is gone.
        # The bases around the site decide these; see context_reads in generate_indel_sam.py.
        "delins 1001 TTAAGAGAAG C": (20, 20, 0),
        "long_dup 1036 T TGTTGTCTATGCCAGGGCGACGACATTGCGGGTAGTT": (20, 20, 0),
        "long_repeat 1000 TCAG T": (20, 20, 0),
        "neighbor 1003 C CAGCGTGGAC": (20, 20, 0),
        "neighbor 1009 G GGCCAGCGTG": (0, 20, 20),  # Another duplication of the same size.
        "other_gap 1000 G GATA": (0, 40, 0),
        "hom_repeat 1042 GCAG G": (20, 0, 0),
        # The alignment does not spell these out, or not in every read; see aligned_reads.
        "block_sub 1001 AGAGTT TAGTAA": (20, 20, 0),
        "block_sub 1001 AGAGTT TACTAA": (0, 20, 20),  # One base from the sample's variant.
        "block_sub_snp 1001 AAGGTCCG CTTCATAC": (20, 20, 0),
        "dup_error 1001 G GAGACAATGTAGATTCAAGGAACTCCCCAAACGTTC": (19, 20, 1),
        "delins_nearby 100 A CC": (1, 1, 1),
        "delins_shifted_nearby 100 A CC": (1, 1, 0),
        f"long_ref_only 100 A{'C' * 100} A": (0, 0, 0),  # Nothing known beside it.
    }
    # The first two are one variant, so they go in separate lists to count both spellings.
    for spellings in (list(shifted)[:1], list(shifted)[1:]):
        Path("shifted.txt").write_text("\n".join(spellings) + "\n")
        _, rows, _, _ = run("bam_seek_report", "--bam", INDEL_BAM, "--variants", "shifted.txt")
        found = [tuple(int(row[f"{allele}_reads"]) for allele in ("alt", "ref", "other")) for row in rows]
        assert found == [shifted[spelling] for spelling in spellings], f"shifted indels: {found}"

    # Simulated samples of a known VAF that once gave a wrong result; see test_indel_calling.cpp.
    data = SCRIPTS.parent / "tests/fixtures"
    subprocess.run(["samtools", "sort", "-o", "neighbor.bam", str(data / "neighbor_indels.sam")], check=True, capture_output=True)
    subprocess.run(["samtools", "index", "neighbor.bam"], check=True)
    with open(data / "neighbor_indels.tsv", encoding="utf-8") as table:
        expected = list(csv.DictReader(table, delimiter="\t"))
    keys = ("contig", "position", "ref", "alt", "alt_reads", "ref_reads", "other_reads")
    Path("neighbor.txt").write_text("".join(" ".join(row[key] for key in keys[:4]) + "\n" for row in expected))
    _, rows, _, _ = run("bam_seek_report", "--bam", "neighbor.bam", "--variants", "neighbor.txt")
    assert [[row[key] for key in keys] for row in rows] == [[row[key] for key in keys] for row in expected], rows
    # The panel scripts carry the same calling code.
    calling = ("complex_quality", "call_complex", "call_cigar", "indel_events", "neighbor_contexts", "leftmost_spelling",
               "may_be_rival", "rival_alleles", "rival_haplotypes", "place_rivals",
               "local_haplotypes", "fit_indel", "fit_complex", "comparable", "call_read", "trim_adapters", "count_variant",
               "read_variant_counts", "distinct_bams")
    for language, start in (("python", "def {}("), ("R", "{} <- function(")):
        report, panel = ((SCRIPTS / language / f"bam_seek_{name}.{'py' if language == 'python' else 'R'}").read_text(encoding="utf-8")
                         for name in ("report", "disease_panel"))
        for name in calling:
            body = report[report.index("\n" + start.format(name)):]
            body = body[:re.search(r"\n\n(?=\S)|\Z", body).start()]
            assert body in panel, f"{language}: {name} differs between the two scripts"

    # Each contig holds both alleles equally, with fragments that start at every position of
    # either haplotype or at primers. Neither allele may be counted more often.
    calr = "GCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGG"
    Path("mixtures.txt").write_text(
        f"mix_deletion 1001 {calr} G\nmix_primers 1001 {calr} G\n"
        f"mix_pooled 1001 {calr} G\nmix_spliced 1001 {calr} G\n"
        "mix_insertion 1001 G GTTCATCAGGTACCATTGCAGAACT\n"
        "mix_duplication 1001 G GGGGTTTTCCGCA\nmix_shorter 1001 GACGTAGTACGCGGTAACATGCGCACGCAG TA\n"
        "mix_longer 1001 GC TACCATTGCAGAACTTGGCA\n")
    _, mixtures, _, _ = run("bam_seek_report", "--bam", INDEL_BAM, "--variants", "mixtures.txt")
    for row in mixtures:
        assert int(row["alt_reads"]) >= 16 and row["read_vaf"] == row["molecule_vaf"] == "0.5", row
    # The intron beside the variant must not make a REF read look like ALT.
    Path("spliced.txt").write_text("spliced_ref 1001 G GG\n")
    _, (spliced,), _, _ = run("bam_seek_report", "--bam", INDEL_BAM, "--variants", "spliced.txt")
    assert int(spliced["ref_reads"]) > 50 and spliced["alt_reads"] == spliced["alt_reads_outside_vaf"] == "0", spliced
    # Reads cannot give the VAF of a duplication longer than they are, but must not deny it.
    Path("long.txt").write_text("mix_too_long 1001 G GTTTCCTTAGTTCTCATCCCTACGCATTCCTAGCAATGATTGCTAGAGAGAGAGGGGTTGG\n")
    for role, variants in (("--bam", "--current-variants"), ("--current-bam", "--historical-variants")):
        _, (long,), narrative, _ = run("bam_seek_report", role, INDEL_BAM, variants, "long.txt")
        assert long["read_vaf"] == "NA" and int(long["alt_reads_outside_vaf"]) > 0, long
        assert "ALT evidence" in narrative and "ALT reads not comparable with REF" in narrative, narrative

    # End-of-read, clipped, spanning, explicit ALT and low-quality right flanks.
    Path("boundary.txt").write_text("chr9 100 A AT\nchr9 139390648 CAG C\n")
    status, rows, _, _ = run("bam_seek_report", "--bam", INDEL_BAM, "--variants", "boundary.txt")
    assert status == 0 and len(rows) == 2, rows
    assert [rows[0][key] for key in ("ref_reads", "alt_reads", "uncallable_alignments",
                                    "low_base_quality_alignments")] == ["1", "1", "2", "1"], rows[0]
    # Only the retained deletion's MD tag should supply the two missing bases.
    status, panel, _, _ = run("bam_seek_disease_panel", "--bam", INDEL_BAM)
    assert status == 0 and len(panel) == 15, panel
    notch = next(row for row in panel if row["gene"] == "NOTCH1")
    assert notch["status"] == "alt_reads_observed", notch
    for row in (rows[1], notch):
        assert [row[key] for key in ("alt_reads", "ref_reads", "overlapping_alignments",
                                     "filtered_alignments")] == ["1", "0", "6", "4"], row

    # Strong ALT evidence is stated with its counts, never as noise or below a threshold.
    for role, variants, expected in (
            ("--bam", "--current-variants", "finds prior ALT evidence for the "),
            ("--current-bam", "--historical-variants", " mutations have ALT evidence in the current sample.")):
        _, _, narrative, _ = run("bam_seek_report", role, INDEL_BAM, variants, "shifted.txt")
        assert expected in narrative and "20/40 consensus reads" in narrative, narrative
        assert not any(claim in narrative for claim in ("noise", "threshold", "abundance", "de novo")), narrative

    header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr9\tLN:141213431\n@CO\tcaf\xe9\n"
    read = b"r1\t0\tchr9\t101\t60\t50M\t*\t0\t0\t" + b"A" * 50 + b"\t" + b"I" * 50 + b"\n"
    write_bam("small.bam", header + read)

    # Reads that match neither allele, as on another genome build, must not pass for absence.
    write_bam("build.bam", b"@SQ\tSN:chr9\tLN:141213431\n" + b"".join(
        f"b{i}\t0\tchr9\t101\t60\t20M\t*\t0\t0\t{'A' * 9}{'C' if i == 0 else 'A'}{'A' * 10}\t{'I' * 20}\n".encode() for i in range(6)))
    Path("build.txt").write_text("chr9 110 C T\nchr9 115 A T\n")
    for role, variants in (("--bam", "--current-variants"), ("--current-bam", "--historical-variants")):
        _, _, narrative, _ = run("bam_seek_report", role, "build.bam", variants, "build.txt")
        assert ("Check before use — Most reads match neither REF nor ALT for chr9:110 C>T in build.bam (5 of 6 reads). "
                "The genome build, position, or REF allele may be wrong") in narrative, narrative

    # Failed vendor/platform QC is always excluded, including when all optional
    # alignment categories are enabled. Reports and panel scans must agree.
    qc_header = b"@SQ\tSN:chr9\tLN:141213431\n"
    qc_reads = []
    for index in range(4):
        sequence = bytearray(b"A" * 50)
        sequence[20] = ord("T" if index >= 2 else "G")
        qc_reads.append(f"qc{index}\t{512 if index >= 2 else 0}\tchr9\t5073750\t60\t50M\t*\t0\t0\t".encode()
                        + sequence + b"\t" + b"I" * 50 + b"\n")
    write_bam("qc.bam", qc_header + b"".join(qc_reads))
    Path("qc.txt").write_text("chr9 5073770 G T\nchr9 5073770 A C\nchr9 5000000 G T\n")
    for flags in ((), ("--include-duplicates", "--include-secondary", "--include-supplementary")):
        status, rows, _, _ = run("bam_seek_report", "--bam", "qc.bam", "--variants", "qc.txt", *flags)
        assert status == 0 and len(rows) == 3, rows
        assert [rows[0][key] for key in ("ref_reads", "alt_reads", "ref_molecules", "alt_molecules",
                                        "filtered_alignments", "read_vaf")] == ["2", "0", "2", "0", "2", "0"], rows
        assert all(rows[i][key] == "NA" for i in (1, 2) for key in ("read_vaf", "molecule_vaf")), rows
        status, rows, _, _ = run("bam_seek_disease_panel", "--bam", "qc.bam", *flags)
        jak2 = next(row for row in rows if row["gene"] == "JAK2")
        assert status == 0 and [jak2[key] for key in ("ref_reads", "alt_reads", "filtered_alignments", "status")] == [
            "2", "0", "2", "no_alt_reads"], jak2

    # Unusable inputs are reported and skipped; a shared protein label does not merge variants.
    Path("mixed.txt").write_text("chr9 105 . A G,T\nTP53 c.1+1G>A p.? 9:110 A>G\nTP53 c.9+1G>A p.? 9:120 A>G\n"
                                 "chr9 110 A G\nchrX 5 A G\nchr9 142000000 A G\n")
    for environment in ({}, {"LC_ALL": "C"}):
        status, rows, narrative, _ = run("bam_seek_report", "--bam", "small.bam", "--variants", "mixed.txt",
                                         env=environment)
        assert status == 0 and [row["position"] for row in rows] == ["110", "120"], rows
        assert "No prior ALT reads observed — " in narrative and "Not evaluated — " in narrative, narrative
        assert "new mutation" not in narrative and "were not present" not in narrative, narrative
        assert narrative.count("\n- ") == 3 and "mixed.txt:1: " in narrative, narrative
        status, rows, narrative, _ = run("bam_seek_disease_panel", "--bam", "small.bam", env=environment)
        assert status == 0 and len(rows) == 15 and "(GRCh37/hg19) — 15 hotspots" in narrative, narrative
    # The first three lines name one variant, whichever is read first; padding does not change the reads counted.
    lines = ["9:100 CA>CG", "chr9:101 A>G", "chr9:101 AA>GA"]
    for order in (lines, lines[::-1]):
        Path("padded.txt").write_text("\n".join(order) + "\n")
        _, rows, _, _ = run("bam_seek_report", "--bam", "small.bam", "--variants", "padded.txt")
        assert [row["ref_reads"] for row in rows] == ["1"], rows

    # Each adjacent pair proves one shift. The two endpoints alone do not.
    start, middle, end = "chr9 100 A AA", "GENE c.2dup 9:101 A>AA", "chr9 102 A AA"
    # The leftmost current spelling is shown.
    for a, b, c, position in ((start, end, middle, "100"), (middle, start, end, "100"), (end, middle, start, "101")):
        Path("current.txt").write_text(f"{a}\n{b}\n")
        Path("historical.txt").write_text(f"{c}\n")
        status, rows, narrative, _ = run("bam_seek_report", "--bam", "small.bam", "--variants", "current.txt",
                                         "--historical-variants", "historical.txt")
        assert status == 0 and len(rows) == 1, rows
        assert (rows[0]["position"], rows[0]["variant_origin"], rows[0]["gene"]) == (position, "both", "GENE"), rows
        assert "No comparison-specific narrative was generated." in narrative, narrative

    Path("current.txt").write_text("GENE NM_2.1:c.30dup chr9:101 A>AA\n")
    Path("historical.txt").write_text("GENE NM_1.1:c.12dup chr9:100 A>AA\n")
    _, rows, _, _ = run("bam_seek_report", "--bam", "small.bam", "--variants", "current.txt",
                        "--historical-variants", "historical.txt")
    assert [(row["position"], row["transcript"], row["coding_change"], row["variant_origin"]) for row in rows] == [
        ("101", "NM_2.1", "c.30dup", "both")], rows

    # Same coding notation is not enough to merge indels whose bases differ or whose transcripts conflict.
    Path("indels.txt").write_text("G NM_1:c.5del 9:110 AA>A\nG NM_1:c.5del 9:115 AA>A\nG NM_2:c.5del 9:120 AA>A\n"
                                  "G NM_1:c.5del 9:300 CG>C\nG c.5del 9:125 AA>A\n"
                                  "chr9 5000 G GCAG\nchr9 5001 C CAGC\n9 5002 A ACAG\n")
    _, rows, _, _ = run("bam_seek_report", "--bam", "small.bam", "--variants", "indels.txt")
    assert [row["position"] for row in rows] == ["110", "120", "300", "125", "5000", "5002"], rows

    # Samples that cannot be assessed limit the conclusion.
    write_bam("other.bam", b"@SQ\tSN:chrZ\tLN:500\n")
    Path("one.txt").write_text("chr9 110 A G\nchr9 5000 A G\n")
    _, _, narrative, _ = run("bam_seek_report", "--bam", "small.bam", "--bam", "other.bam", "--variants", "one.txt")
    assert "No prior ALT reads observed" not in narrative and "across 1 of 2 historical samples" in narrative, narrative
    assert "not assessable in other.bam" in narrative and "chr9:5000 A>G (not evaluated in other.bam)" in narrative, narrative
    _, _, narrative, _ = run("bam_seek_report", "--current-bam", "small.bam", "--bam", "other.bam",
                             "--variants", "one.txt")
    assert "No previous sample could be evaluated" in narrative and "not evaluated in other.bam" in narrative, narrative
    assert "No read" not in narrative and "No prior ALT reads observed" not in narrative, narrative
    Path("unresolved.txt").write_text("shift_nomd 1006 TT T\n")
    _, _, narrative, _ = run("bam_seek_report", "--bam", INDEL_BAM, "--variants", "unresolved.txt")
    assert "20 reads supporting neither allele" in narrative and "No prior ALT reads observed" not in narrative, narrative
    _, _, narrative, _ = run("bam_seek_report", "--current-bam", INDEL_BAM, "--historical-variants", "unresolved.txt")
    assert "support neither REF nor ALT" in narrative and "NOT identify" not in narrative, narrative
    _, _, narrative, _ = run("bam_seek_report", "--current-bam", "other.bam", "--bam", "small.bam",
                             "--historical-variants", "one.txt")
    assert "could not be evaluated in the current sample" in narrative, narrative

    # The panel positions mean nothing on another genome build, whatever the reads there show.
    grch38 = b"@SQ\tSN:7\tLN:159345973\n@SQ\tSN:9\tLN:138394717\n"
    write_bam("grch38.bam", grch38 + b"r1\t0\t7\t140453101\t60\t50M\t*\t0\t0\t" + b"A" * 50 + b"\t" + b"I" * 50 + b"\n")
    for bams in (["--bam", "grch38.bam"], ["--current-bam", "small.bam", "--bam", "grch38.bam"]):
        status, rows, _, stderr = run("bam_seek_disease_panel", *bams)
        assert status == 1 and not rows and "grch38.bam: the disease panel requires a GRCh37/hg19 BAM" in stderr, stderr
        assert "9 is 138394717 bases long" in stderr or "7 is 159345973 bases long" in stderr, stderr

    # BAMs with the same file name are told apart by their folders.
    for folder, text in (("p23", header + read), ("p24", header)):
        for parent in (folder, f"{folder}/s"):
            Path(parent).mkdir()
            write_bam(f"{parent}/a.bam", text)
    Path("single.txt").write_text("chr9 110 A G\n")
    for bams, missing in ((["p23/a.bam", "p24/a.bam"], "p24/a.bam"), (["p23/s/a.bam", "p24/s/a.bam"], "p24/s/a.bam"),
                          (["small.bam", "./p24/a.bam"], "a.bam"), (["p23/a.bam", os.path.abspath("p24/a.bam")], "p24/a.bam")):
        flags = [part for bam in bams for part in ("--bam", bam)]
        _, rows, narrative, _ = run("bam_seek_report", *flags, "--variants", "single.txt")
        assert f"not assessable in {missing})" in narrative and [row["bam"] for row in rows] == bams, narrative
        _, _, narrative, _ = run("bam_seek_disease_panel", *flags)
        assert f"\n{missing} (historical)\n" in narrative, narrative

    # A line that is not UTF-8 is skipped without losing the others.
    Path("latin.txt").write_bytes(b"\xef\xbb\xbf# caf\xe9\nG\xe9ne c.1A>G chr9:105 A>G\n\xe9 nocall\nchr9 110 A G\r\nG\xc3\xa9ne c.2A>G chr9:112 A>G\n")
    status, rows, narrative, _ = run("bam_seek_report", "--bam", "small.bam", "--variants", "latin.txt")
    assert status == 0 and [(row["position"], row["gene"]) for row in rows] == [("110", ""), ("112", "G\u00e9ne")], rows
    assert narrative.count("\n- ") == 1 and "\n- latin.txt:2: the line is not valid UTF-8 text" in narrative, narrative
    Path("latin.txt").write_bytes(b"\xe9\n")
    assert run("bam_seek_report", "--bam", "small.bam", "--variants", "latin.txt")[0] == 1

    # Cleaning up must not expand wildcards in the output prefix.
    for language, command in LANGUAGES.items():
        for name in ("bam_seek_report", "bam_seek_disease_panel"):
            other = Path(f"{language}1{name}.bam-seek-tmp")
            other.mkdir()
            script = SCRIPTS / language / f"{name}.{'py' if language == 'python' else 'R'}"
            variants = ["--variants", "one.txt"] if name == "bam_seek_report" else []
            prefix = f"{language}[1]{name}"
            subprocess.run([*command, str(script), "--bam", "small.bam", *variants, "--out-prefix", prefix],
                           check=True, capture_output=True)
            assert other.is_dir() and not Path(prefix + ".bam-seek-tmp").exists(), f"{language} {name} cleanup"

    # Tags may hold bytes that are not UTF-8; molecule tags with such bytes still group reads.
    reads = [(name, tag) for name, tag in ((b"t1", b"MI:Z:m\xe9"), (b"t2", b"MI:Z:m\xe9"), (b"t3", b"MI:Z:m\xe8"))]
    write_bam("latin.bam", header + b"".join(
        name + b"\t0\tchr9\t101\t60\t50M\t*\t0\t0\t" + b"A" * 50 + b"\t" + b"I" * 50 + b"\t" + tag +
        b"\tCO:Z:caf\xe9\n" for name, tag in reads))
    status, rows, _, _ = run("bam_seek_report", "--bam", "latin.bam", "--variants", "one.txt", "--molecule-tag", "MI")
    assert status == 0 and (rows[0]["ref_reads"], rows[0]["ref_molecules"]) == ("3", "2"), rows
    status, rows, _, _ = run("bam_seek_disease_panel", "--bam", "latin.bam")
    assert status == 0 and len(rows) == 15, rows

    # Options may be written --flag=value, and a transcript may carry a prefix before its c. notation.
    Path("prefixed.txt").write_text("GENE GRCh37:NM_000001.1:c.10A>T chr9:110 A>G\n")
    status, rows, _, _ = run("bam_seek_report", "--bam=small.bam", "--variants=prefixed.txt", "--min-mapq=0")
    assert status == 0 and [(row["transcript"], row["coding_change"]) for row in rows] == [
        ("GRCh37:NM_000001.1", "c.10A>T")], rows
    assert run("bam_seek_disease_panel", "--bam=small.bam", "--molecule-tag=auto")[0] == 0
    # Usage errors exit with 2 in both languages.
    assert run("bam_seek_report", "--bam", "small.bam", "--variants", "one.txt", "--unknown")[0] == 2
    assert run("bam_seek_report", "--bam", "small.bam", "--variants", "one.txt", "--include-secondary=1")[0] == 2
    assert run("bam_seek_disease_panel", "--bam=small.bam", "--min-baseq=300")[0] == 2

    # The current BAM is only current, and a file listed twice as historical counts once, also through
    # a link or another spelling of its path.
    Path("linked.bam").symlink_to("small.bam")
    for name, variants in (("bam_seek_report", ("--variants", "one.txt")), ("bam_seek_disease_panel", ())):
        for bams, note in ((("--current-bam", "small.bam", "--bam", "other.bam"), "is the current BAM, so it is not used as historical"),
                           (("--current-bam", "small.bam"), "is the current BAM, so it is not used as historical"),
                           (("--bam", "small.bam", "--bam", "other.bam"), "is listed more than once, so it is used once")):
            expected = run(name, *bams, *variants)
            assert expected[0] == 0 and " BAM, so " not in expected[3], expected[3]
            again = ("small.bam", "./small.bam", "p23/../small.bam", os.path.abspath("small.bam"), "linked.bam")
            repeated = run(name, *bams, *(part for bam in again for part in ("--bam", bam)), *variants)
            assert repeated[:3] == expected[:3] and all(f": {bam} {note}" in repeated[3] for bam in again), repeated

    Path("unusable.txt").write_text("chrX 5 A G\n")
    assert run("bam_seek_report", "--bam", "small.bam", "--variants", "unusable.txt")[0] != 0
    assert run("bam_seek_report", "--current-bam", "small.bam", "--current-bam", "small.bam",
               "--variants", "mixed.txt")[0] != 0
    print("standalone script tests passed:", ", ".join(LANGUAGES))


with tempfile.TemporaryDirectory() as directory:
    os.chdir(directory)
    try:
        main()
    finally:
        os.chdir(SCRIPTS)
