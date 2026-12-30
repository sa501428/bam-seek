"""Runs the standalone Python scripts, and the R scripts when Rscript is given,
on the indel test BAM and on small made-up BAMs, and checks that both languages
write the same reports.
Usage: python3 test_standalone_scripts.py INDEL_BAM [RSCRIPT]"""
import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile

SCRIPTS = Path(__file__).resolve().parent.parent / "stand-alone-scripts"
INDEL_BAM = os.path.abspath(sys.argv[1])
LANGUAGES = {"python": [sys.executable]}
if len(sys.argv) > 2:
    LANGUAGES["R"] = [sys.argv[2], "--vanilla"]


def run(name, *args, env=None):
    """Runs one script in each language; returns (status, rows, narrative, stderr) after checking they agree."""
    results = {}
    for language, command in LANGUAGES.items():
        prefix = f"{language}-{len(os.listdir())}"
        script = SCRIPTS / language / f"{name}.{'py' if language == 'python' else 'R'}"
        done = subprocess.run([*command, str(script), *args, "--out-prefix", prefix], capture_output=True,
                              encoding="utf-8", env={**os.environ, **(env or {})})
        table = Path(prefix + ".tsv")
        results[language] = (done.returncode, table.read_text(encoding="utf-8") if table.exists() else "",
                             Path(prefix + ".narrative.txt").read_text(encoding="utf-8") if table.exists() else "")
        stderr = done.stderr
    first = results["python"]
    for language, result in results.items():
        assert (result[0] == 0) == (first[0] == 0), f"{name} {args}: {language} exit status {result[0]}: {stderr}"
        assert result[1:] == first[1:], f"{name} {args}: {language} and Python reports differ"
    return first[0], list(csv.DictReader(first[1].splitlines(), delimiter="\t")), first[2], stderr


def write_bam(name, text):
    subprocess.run(["samtools", "view", "-b", "-o", name, "-"], input=text, check=True)
    subprocess.run(["samtools", "index", name], check=True)


def main():
    shifted = {
        "shift_del 1003 AAATGAA A": (20, 20, 0),
        "shift_del 1002 GAAATGA G": (20, 20, 0),
        "shift_ins 1007 G GCAG": (20, 20, 0),
        "shift_hom 1006 TT T": (20, 0, 0),
        "shift_nomd 1006 TT T": (0, 0, 20),
        "not_shift 1003 TCATGAA T": (0, 20, 0),  # A different deletion; its anchor base is gone.
    }
    Path("shifted.txt").write_text("\n".join(shifted) + "\n")
    _, rows, _, _ = run("bam_seek_report", "--bam", INDEL_BAM, "--variants", "shifted.txt")
    found = [tuple(int(row[f"{allele}_reads"]) for allele in ("alt", "ref", "other")) for row in rows]
    assert found == list(shifted.values()), f"shifted indels: {found}"

    header = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr9\tLN:6000000\n@CO\tcaf\xe9\n"
    read = b"r1\t0\tchr9\t101\t60\t50M\t*\t0\t0\t" + b"A" * 50 + b"\t" + b"I" * 50 + b"\n"
    write_bam("small.bam", header + read)

    # Unusable inputs are reported and skipped; a shared protein label does not merge variants.
    Path("mixed.txt").write_text("chr9 105 . A G,T\nTP53 c.1+1G>A p.? 9:110 A>G\nTP53 c.9+1G>A p.? 9:120 A>G\n"
                                 "chr9 110 A G\nchrX 5 A G\nchr9 7000000 A G\n")
    for environment in ({}, {"LC_ALL": "C"}):
        status, rows, narrative, _ = run("bam_seek_report", "--bam", "small.bam", "--variants", "mixed.txt",
                                         env=environment)
        assert status == 0 and [row["position"] for row in rows] == ["110", "120"], rows
        assert "Completely new variants — " in narrative and "Not evaluated — " in narrative, narrative
        assert narrative.count("\n- ") == 3 and "mixed.txt:1: " in narrative, narrative
        status, rows, narrative, _ = run("bam_seek_disease_panel", "--bam", "small.bam", env=environment)
        assert status == 0 and len(rows) == 15 and "(GRCh37/hg19) — 15 hotspots" in narrative, narrative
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
