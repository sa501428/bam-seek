#!/usr/bin/env python3
"""Scan all 15 BAM Seek disease-panel hotspots on GRCh37/hg19."""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
from contextlib import contextmanager
from copy import copy
from dataclasses import dataclass, replace
from functools import partial
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from urllib.parse import urlsplit


CIGAR = re.compile(r"([0-9]+)([MIDNSHP=X])")
METADATA = ("gene", "transcript", "coding_change", "protein_change", "variant_type")
TABLE_FIELDS = (
    "bam", "bam_role", "variant_origin", "contig", "position", "ref", "alt", *METADATA,
    "ref_reads", "alt_reads", "other_reads", "total_read_depth", "informative_read_depth",
    "read_vaf", "ref_forward_reads", "ref_reverse_reads", "alt_forward_reads", "alt_reverse_reads",
    "ref_molecules", "alt_molecules", "other_molecules", "total_molecule_depth",
    "informative_molecule_depth", "molecule_vaf", "overlapping_alignments", "filtered_alignments",
    "uncallable_alignments", "alt_reads_outside_vaf", "low_base_quality_alignments", "molecule_tag", "reads_missing_molecule_tag",
)


# Keep the genomic alleles and disease assignments in sync with src/disease_panel.cpp.
DISEASE_GROUPS = (
    "NHL",
    "CLL or MCL",
    "Myeloma",
    "LPL / Waldenstrom",
    "Hairy cell leukemia",
    "Hairy cell variant",
    "T-LGL or neutropenia",
    "MPN",
    "MPN with neutrophilia",
    "CML or Ph+ BALL on TKI",
    "Mastocytosis, core-binding-factor leukemia, or eosinophilia",
)
# Disease indices are one-based to match the R panel.
HOTSPOTS = (
    ("7", 140453136, "A", "T", "BRAF", "c.1799T>A", "p.V600E", "hotspot", (1, 2, 3, 5)),
    ("3", 38182641, "T", "C", "MYD88", "c.794T>C", "p.L265P", "hotspot", (1, 2, 4)),
    ("9", 139390648, "CAG", "C", "NOTCH1", "c.7541_7542delCT", "p.P2514fs*4", "frameshift deletion", (2,)),
    ("2", 198266834, "T", "C", "SF3B1", "c.2098A>G", "p.K700E", "hotspot", (2,)),
    ("15", 66727455, "G", "T", "MAP2K1", "c.171G>T", "p.K57N", "hotspot", (6,)),
    ("15", 66729162, "C", "T", "MAP2K1", "c.370C>T", "p.P124S", "hotspot", (6,)),
    ("17", 40474482, "T", "A", "STAT3", "c.1919A>T", "p.Y640F", "hotspot", (7,)),
    ("17", 40474420, "C", "A", "STAT3", "c.1981G>T", "p.D661Y", "hotspot", (7,)),
    ("9", 5073770, "G", "T", "JAK2", "c.1849G>T", "p.V617F", "hotspot", (8, 9)),
    ("9", 5070034, "AAATGAA", "A", "JAK2 (ex12)", "c.1624_1629delAATGAA", "p.N542_E543del", "in-frame deletion", (8, 9)),
    ("1", 43815009, "G", "T", "MPL", "c.1544G>T", "p.W515L", "hotspot", (8, 9)),
    ("19", 13054571, "GCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGG", "G", "CALR (ex9)",
     "c.1092_1143del52", "p.L367fs*46", "frameshift deletion", (8, 9)),
    ("1", 36933434, "G", "A", "CSF3R", "c.1853C>T", "p.T618I", "hotspot", (9,)),
    ("9", 133748283, "C", "T", "ABL1", "c.944C>T", "p.T315I", "hotspot", (10,)),
    ("4", 55599321, "A", "T", "KIT", "c.2447A>T", "p.D816V", "hotspot", (11,)),
)
# The panel's contigs in GRCh37/hg19. Other genome builds have other lengths.
GRCH37_LENGTHS = {
    "1": 249250621, "2": 243199373, "3": 198022430, "4": 191154276, "7": 159138663,
    "9": 141213431, "15": 102531392, "17": 81195210, "19": 59128983,
}
PANEL_FIELDS = (*TABLE_FIELDS, "genome_build", "disease_groups", "status")


# Keep the embedded evidence and output code in sync with bam_seek_report.py.
class UnusableVariant(ValueError):
    """A variant that cannot be evaluated in one BAM; the rest of the report continues."""


@dataclass
class Variant:
    contig: str
    position: int  # One-based, as in the input and output.
    ref: str
    alt: str
    gene: str = ""
    transcript: str = ""
    coding_change: str = ""
    protein_change: str = ""
    variant_type: str = ""
    origin: str = ""

    @property
    def start(self):
        return self.position - 1


def trimmed(variant):
    """The same variant without the bases REF and ALT share at the end, then the start, keeping one of each."""
    position, ref, alt = variant.position, variant.ref, variant.alt
    while min(len(ref), len(alt)) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while min(len(ref), len(alt)) > 1 and ref[0] == alt[0]:
        position, ref, alt = position + 1, ref[1:], alt[1:]
    return replace(variant, position=position, ref=ref, alt=alt)


def samtools_view(samtools, workdir, bam, *args):
    # Separate option parsing from file names, including paths beginning with a hyphen.
    command = [samtools, "view"]
    if not args:
        command.append("-H")
    # Headers may hold comments in other encodings; none of that text is reported.
    result = subprocess.run([*command, "--", bam, *args], capture_output=True, encoding="utf-8",
                            errors="surrogateescape", cwd=workdir)
    if result.returncode:
        raise ValueError(result.stderr.strip() or f"samtools view exited with status {result.returncode}")
    return result.stdout.removesuffix("\n").split("\n") if result.stdout else []


@contextmanager
def open_samtools(samtools, bam):
    """Yield view(*args), which returns the lines of samtools view for this BAM."""
    if not bam.startswith("https://"):
        yield partial(samtools_view, samtools, None, bam)
        return
    # samtools saves a remote index in its working directory and reuses it by file
    # name, so BAMs that share a name must not share a directory.
    with tempfile.TemporaryDirectory(prefix="bam-seek-") as workdir:
        yield partial(samtools_view, samtools, workdir, bam)


def read_contigs(view, bam):
    if "://" in bam and not bam.startswith("https://"):
        raise ValueError("BAM URLs must use HTTPS")
    contigs = {}
    for line in view():
        if line.startswith("@SQ\t"):
            tags = dict(field.split(":", 1) for field in line.split("\t")[1:])
            contigs[tags["SN"]] = int(tags["LN"])
    return contigs


def resolve_contig(name, contigs, *, required=True):
    if name in contigs:
        return name

    def key(contig):
        contig = contig.lower().removeprefix("chr")
        return "mt" if contig == "m" else contig

    aliases = [contig for contig in contigs if key(contig) == key(name)]
    if len(aliases) != 1:
        if required:
            raise UnusableVariant(f"contig is not present or is ambiguous in the alignment header: {name}")
        return None
    return aliases[0]


class Alignment:
    def __init__(self, line):
        fields = line.split("\t")
        self.name, flag, self.contig, pos, mapq, cigar, mate, mate_pos, length, seq, qual = fields[:11]
        self.flag, self.start, self.mapq = int(flag), int(pos) - 1, int(mapq)
        self.mate_start = int(mate_pos) - 1 if mate in ("=", self.contig) and int(mate_pos) > 0 else self.start
        self.template_length = abs(int(length))
        self.sequence = "" if seq == "*" else seq.upper()
        self.qualities = [0] * len(self.sequence) if qual == "*" else [ord(base) - 33 for base in qual]
        self.tags = {field[:2]: field[5:] for field in fields[11:]}
        self.bases, self.insertions, self.deletions = {}, {}, []
        self.insertion_events = []
        self.indels = []  # Operation, reference position, length, read position.
        self.blocks = []  # Reference and read position of each run of aligned bases.
        ref_pos, read_pos = self.start, 0
        self.leading_clip = 0
        operations = [(int(length), op) for length, op in CIGAR.findall(cigar)]
        first = next((item for item in operations if item[1] != "H"), (0, ""))
        if first[1] == "S":
            self.leading_clip = first[0]
        for length, op in operations:
            if op in "DN" or op == "I" and ref_pos > self.start:
                self.indels.append((op, ref_pos, length, read_pos))
            if op in "M=X":
                self.blocks.append((ref_pos, read_pos))
                for offset in range(min(length, len(self.sequence) - read_pos)):
                    self.bases[ref_pos + offset] = read_pos + offset
            elif op == "I" and length:
                self.insertion_events.append((ref_pos, length))
                if read_pos < len(self.sequence) and ref_pos > self.start:
                    self.insertions[ref_pos - 1] = (
                        self.sequence[read_pos:read_pos + length], self.qualities[read_pos:read_pos + length]
                    )
            elif op in "DN":
                self.deletions.append((ref_pos, ref_pos + length, op))
            if op in "M=XDN":
                ref_pos += length
            if op in "M=XIS":
                read_pos += length
        self.end = max(self.start + 1, ref_pos)
        self.spliced = line if any(op == "N" for _, op in operations) else ""

    def segment(self, start, length):
        indices = [self.bases.get(pos) for pos in range(start, start + length)]
        if None in indices:
            return None, None
        return "".join(self.sequence[i] for i in indices), min(self.qualities[i] for i in indices)

    def deleted_bases(self):
        # The reference bases under each D operation, from the MD tag.
        deletions = [(start, length) for op, start, length, _ in self.indels if op == "D"]
        runs = re.findall(r"\^([A-Za-z]*)", self.tags.get("MD", ""))
        if [len(run) for run in runs] != [length for _, length in deletions]:
            return {}
        return {start + i: base for (start, _), run in zip(deletions, runs) for i, base in enumerate(run.upper())}

    def template(self):
        """What the reads of one template share, or None for an unnamed read."""
        # Read names are unique only within a read group: merged BAMs can reuse them.
        return f"pair|{self.name} RG={self.tags.get('RG', '')}" if self.name and self.name != "*" else None

    def placement(self):
        """Where the read says its fragment lies, which sorts primary alignments first."""
        return bool(self.flag & (256 | 2048)), self.contig, min(self.start, self.mate_start), self.template_length

    def tag_key(self, tag, shared):
        """The molecule that the tag names. A read without it takes the tag of its template, and
        mates that disagree count under both tags together.

        MI and a custom tag name the molecule by themselves, and so do the cell and UMI of
        CB and UB: the fragments of one tagged transcript start at different positions. RX,
        or UB without a CB, is a bare UMI that unrelated fragments can share, so it counts
        together with the position of the fragment.
        """
        template = self.template()

        def find(name):
            return "+".join(sorted(shared[name].get(template, ()))) or molecule_tag(self, name)

        value = find(tag)
        if not value or tag not in ("RX", "UB"):
            return value or None
        cell = find("CB") if tag == "UB" else None
        if cell:
            return f"{cell}|{value}"
        _, contig, start, length = shared["placement"].get(template) or self.placement()
        return f"{value}|{contig}:{start}|{length}"


def molecule_tag(read, name):
    """The tag without the strand of a duplex molecule: before duplex consensus, MI ends in
    /A or /B, and RX gives the two UMIs in opposite orders."""
    value = read.tags.get(name)
    if value and name == "MI" and len(value) > 2 and value.endswith(("/A", "/B")):
        return value[:-2]
    if value and name == "RX" and value.count("-") == 1:
        return "-".join(sorted(value.split("-")))
    return value


def shared_tags(reads, tag):
    """The tags (and for UB the CBs) of each template, and its placement: the first of its
    reads' answers, primary alignments before others, so that outdated mate fields or a
    supplementary alignment cannot split it."""
    shared = {tag: {}, "CB": {}, "placement": {}}
    for read in reads:
        template = read.template()
        if not template:
            continue
        for name in {tag, "CB"}:
            value = molecule_tag(read, name)
            if value:
                shared[name].setdefault(template, set()).add(value)
        shared["placement"][template] = min(shared["placement"].get(template, read.placement()), read.placement())
    return shared


def without_introns(read, variant):
    """The read placed as if the introns beside the variant did not exist, so that the bases near
    it are those of the transcript. An intron over the variant stays: such a read does not show it."""
    if not read.spliced:
        return read
    fields = read.spliced.split("\t")
    end = variant.start + len(variant.ref) + int(variant.alt.startswith(variant.ref))
    start = pos = read.start
    kept = []
    for length, op in CIGAR.findall(fields[5]):
        size = int(length)
        before = pos + size <= variant.start
        if op != "N" or not before and pos < end:
            kept.append(length + op)
        elif before:
            start += size
        if op in "M=XDN":
            pos += size
    fields[3], fields[5] = str(start + 1), "".join(kept)
    return Alignment("\t".join(fields))


def anchored(variant):
    return variant.ref.startswith(variant.alt) or variant.alt.startswith(variant.ref)


def agrees(actual, qualities, expected, min_baseq):
    """Whether bases may be the expected ones: they differ only where the quality is below the
    cutoff, and at least half of them pass it."""
    usable = [i for i, quality in enumerate(qualities) if quality >= min_baseq]
    return (len(actual) == len(expected) and len(usable) * 2 >= len(expected)
            and all(actual[i] == expected[i] for i in usable))


def call_complex(read, variant, haplotypes, min_baseq, observed=None):
    """Compare the read between aligned flanks with REF and ALT.

    When the aligner shifts a gap, try the aligned positions beside gaps as
    alternative flanks. Each flank can move independently of the other. The
    bases between such flanks and the variant may include one mismatch, such as
    a nearby SNP; the variant's own bases may not. observed receives the read's own
    bases in place of an ALT that changes the length by as much as the read does.
    """
    window, _, change, reference, _, rivals = haplotypes
    start, end = variant.start, variant.start + len(variant.ref)
    judged = min(len(variant.ref), len(variant.alt))

    def same_allele(first, bases):
        # The change in length already tells REF from ALT of a delins, so a low-quality base
        # that differs does not rule out either.
        if not change:
            return read.sequence[first:first + len(bases)] == bases
        return agrees(read.sequence[first:first + len(bases)], read.qualities[first:first + len(bases)], bases, min_baseq)

    def compare(left, first, right, last, allow_reference, need_other):
        if first is None or last is None or last <= first:
            return None, 0
        observed_change = (last - first) - (right - left)
        before, after = reference[left + 1 - window:start - window], reference[end - window:right - window]
        junction = first + len(before)
        for allele, bases, net, allowed in (("alt", variant.alt, change, True), ("ref", variant.ref, 0, allow_reference)):
            resume = junction + 1 + len(bases)
            if not allowed or observed_change != net:
                continue
            around = read.sequence[first + 1:junction + 1] + read.sequence[resume:last]
            if sum(actual != expected for actual, expected in zip(around, before + after)) > 1:
                continue
            if allele == "alt":
                own = read_bases(read, junction + 1, resume, min_baseq)
                if observed is not None:
                    observed.append(own)
                # ALT may not as well be another allele that as many reads carry.
                if any(agree(own[0], rival) for rival in rivals):
                    continue
            if same_allele(junction + 1, bases):
                # The bases on either side of the allele, and as many of its own as the shorter allele has.
                return allele, min(*read.qualities[junction:junction + judged + 1], read.qualities[resume])
        return ("other", min(read.qualities[first:last + 1])) if need_other else (None, 0)

    left, right = start - 1, end
    called = compare(left, read.bases.get(left), right, read.bases.get(right), True, True)
    if called[0] == "alt":
        return called

    left_positions, right_positions = {left}, {right}
    reference_left, reference_right = left, right
    # Each gap by the aligned positions on either side of it, and its net length.
    gaps = [(pos - 1, pos, length) for pos, length in read.insertion_events]
    gaps += [(start - 1, end, start - end) for start, end, op in read.deletions if op == "D"]
    for before, after, size in gaps:
        if window - 1 <= before < left:
            left_positions.add(before)
        if right < after <= window + len(reference):
            right_positions.add(after)
        distance = max(left - after, before - right)
        if size == change and 0 <= distance < 10:
            reference_left = min(reference_left, before)
            reference_right = max(reference_right, after)
    # A nearby gap of the variant's net length must be included before accepting REF.
    if called[0] == "ref" and (reference_left < left or reference_right > right):
        called = "other", called[1]
    if len(left_positions) == len(right_positions) == 1:
        return called

    left_flanks = [(pos, read.bases[pos]) for pos in sorted(left_positions, reverse=True) if pos in read.bases]
    right_flanks = [(pos, read.bases[pos]) for pos in sorted(right_positions) if pos in read.bases]
    for first_pos, first in left_flanks:
        for last_pos, last in right_flanks:
            if first_pos == left and last_pos == right:
                continue
            allow_reference = first_pos <= reference_left and last_pos >= reference_right
            widened = compare(first_pos, first, last_pos, last, allow_reference and called[0] != "ref", called[0] is None)
            if widened[0] == "alt":
                return widened
            if widened[0] is not None:
                called = widened
    return called


def call_cigar(read, variant):
    """Call the read's allele from its CIGAR.

    REF and ALT of an indel are judged on the qualities of the same number of bases, or
    low-quality reads would be lost from one allele more often than from the other and VAF
    would shift with the length of the indel: the last shared base, and the base that
    follows it in the read (the first inserted base, the base after the deletion, or the
    next reference base).
    """
    start, ref, alt = variant.start, variant.ref, variant.alt
    anchor = start + len(ref) - 1
    if start not in read.bases and not any(a <= start < b for a, b, _ in read.deletions):
        return None, 0
    first_quality = read.qualities[read.bases[start]] if start in read.bases else 0
    sequence, quality = read.segment(start, len(ref))
    inserted = min((quals[0] for pos, (_, quals) in read.insertions.items() if start <= pos <= anchor), default=None)

    if len(ref) == len(alt):
        if sequence is None:
            return "other", first_quality
        if inserted is not None:
            return "other", min(quality, inserted)
        return ("alt" if sequence == alt else "ref" if sequence == ref else "other"), quality

    def next_to(shared_base, next_base):
        return min(read.qualities[read.bases[pos]] for pos in (shared_base, next_base) if pos in read.bases)

    if len(alt) > len(ref):
        insertion = read.insertions.get(anchor)
        expected = alt[len(ref):]
        # An insertion beside a deletion replaces bases: a delins, not this insertion.
        replaced = any(a <= anchor + 1 < b for a, b, _ in read.deletions)
        if sequence == ref and not replaced:
            if insertion and insertion[0] == expected:
                return "alt", min(read.qualities[read.bases[anchor]], insertion[1][0])
            if insertion is None:
                # REF support requires aligned bases on both sides of the junction.
                return ("ref", next_to(anchor, anchor + 1)) if anchor + 1 in read.bases else (None, 0)
        quality = quality if sequence == ref else first_quality
        if insertion:
            bases, qualities = insertion
            quality = min(quality, qualities[0])
            if len(bases) == len(expected) and bases != expected:
                # Low-quality bases alone cannot tell this insertion from ALT.
                quality = min(quality, max(qual for base, qual, wanted in zip(bases, qualities, expected) if base != wanted))
        return "other", quality

    prefix, prefix_quality = read.segment(start, len(alt))
    last_shared = start + len(alt) - 1
    deletion = (last_shared + 1, anchor + 1, "D") in read.deletions
    if prefix == alt and deletion and inserted is None:
        return "alt", next_to(last_shared, anchor + 1)
    if sequence == ref and inserted is None:
        return "ref", next_to(last_shared, last_shared + 1)
    quality = quality if sequence == ref else prefix_quality if prefix == alt else first_quality
    return "other", min(quality, inserted) if inserted is not None else quality


def may_be_rival(read, haplotypes, min_baseq):
    """Whether the read's insertion may as well be another one that at least as many reads
    carry, since they differ only where the read is low-quality."""
    _, _, change, reference, alternate, rivals = haplotypes
    rivals = [rival for rival, net, _, as_common in rivals if as_common and net == change > 0]
    return bool(rivals) and any(
        net == change and agree(bases, alternate[start:start + len(bases)])
        and any(agree(with_event(reference, start, net, bases), rival) for rival in rivals)
        for start, net, bases, _ in indel_events(read, haplotypes, min_baseq))


def low_quality_alternate(read, variant, haplotypes, min_baseq):
    """The ALT call of a read whose insertion differs from ALT only in low-quality bases, or
    None. It may not as well be another insertion that as many reads carry."""
    anchor = variant.start + len(variant.ref) - 1
    if (haplotypes[2] < 0 or anchor not in read.insertions or any(a <= anchor + 1 < b for a, b, _ in read.deletions)
            or read.segment(variant.start, len(variant.ref))[0] != variant.ref):
        return None
    bases, qualities = read.insertions[anchor]
    if (not agrees(bases, qualities, variant.alt[len(variant.ref):], min_baseq)
            or may_be_rival(read, haplotypes, min_baseq)):
        return None
    return "alt", min(read.qualities[read.bases[anchor]], qualities[0])


def shifted_indel_call(read, variant, haplotypes):
    # A repeat lets the same indel be written at several positions. Compare the read's
    # bases from its own placement to the submitted one with the ALT haplotype.
    window_start, anchor, change, _, alternate, _ = haplotypes
    shared = min(len(variant.ref), len(variant.alt))
    expected = variant.start + shared
    unresolved = None
    for chosen, (op, pos, length, read_index) in enumerate(read.indels):
        if op != ("I" if change > 0 else "D") or length != abs(change) or pos == expected:
            continue
        low, high = min(variant.start, pos), max(expected, pos) + max(0, -change)
        if any(other != chosen and start <= high and start + (0 if kind == "I" else size) >= low
               for other, (kind, start, size, _) in enumerate(read.indels)):
            continue
        junction = read_index + expected - pos
        first = min(read_index, junction - shared)
        last = max(read_index, junction) + max(0, change)
        offset = anchor + 1 - junction
        if first < 0 or last > len(read.sequence) or first + offset < 0 or last + offset > len(alternate):
            continue
        pairs = list(zip(read.sequence[first:last], alternate[first + offset:last + offset]))
        if any(base != "N" and base != actual for actual, base in pairs):
            continue
        # The two bases that call_cigar would judge at the submitted placement.
        quality = min(read.qualities[junction - 1:junction + 1])
        if all(base != "N" for _, base in pairs):
            return "alt", quality
        # Unknown reference bases: the read has some indel here, so it is not REF.
        unresolved = unresolved or ("other", quality)
    return unresolved


def agree(left, right):
    """Whether two sequences are the same as far as both are known."""
    return len(left) == len(right) and all(a == b or "N" in (a, b) for a, b in zip(left, right))


def read_bases(read, first, last, min_baseq):
    """The read's bases [first, last) twice: with N for those below the quality cutoff, and as read."""
    raw = "".join(base if base in "ACGT" else "N" for base in read.sequence[first:last])
    known = "".join(base if quality >= min_baseq else "N" for base, quality in zip(raw, read.qualities[first:last]))
    return known, raw


def half_known(bases):
    return bases.count("N") * 2 <= len(bases)


def half_shown_known(known, raw):
    """Whether at least half of the bases that the read shows are known. A clipped read may end
    within an insertion."""
    missing = raw.count("N")
    return not raw or missing < len(raw) and (known.count("N") - missing) * 2 <= len(raw) - missing


def spelled_alternate(alternate, reads):
    """ALT's own bases as the reads that agree with it spell them, from (offset from the start
    of those bases, known bases, raw bases, count) of each.

    A base that is low-quality in every read is ALT's only if more than half of them still show
    it; otherwise it is another base that they show. An allele that no read shows is then not taken from reads
    that merely cannot rule it out.
    """
    shown, confirmed = [Counter() for _ in alternate], set()
    for offset, known, raw, count in reads:
        for position, (base, quality_base) in enumerate(zip(raw, known), offset):
            if 0 <= position < len(alternate):
                if quality_base != "N":
                    confirmed.add(position)
                elif base != "N":
                    shown[position][base] += count
    spelled = list(alternate)
    for position, counts in enumerate(shown):
        total, own = sum(counts.values()), counts.pop(alternate[position], 0)
        if position not in confirmed and total and own * 2 <= total:
            spelled[position] = max((base for base in "ACGT" if base != alternate[position]), key=lambda base: counts[base])
    return "".join(spelled)


def tell_apart(count, alternates, same):
    """How many of the reads of ALT, given as (allele, count), are not the same as another
    allele, counted no further than needed to compare them with that allele's own count."""
    alternate_count = 0
    for alternate, reads in alternates:
        if alternate_count > count:
            break
        if not same(alternate):
            alternate_count += reads
    return alternate_count


def rival_alleles(reads, variant, haplotypes, min_baseq):
    """For a delins with a longer ALT, the other alleles of its length that at least as many
    reads spell out.

    Only the first bases of a longer ALT are judged on their quality, so a read of a
    similar allele could otherwise pass for ALT where they differ. As in
    rival_haplotypes, only reads that tell the two apart are compared.
    """
    alleles = Counter()
    for read in reads if len(variant.alt) > len(variant.ref) else ():
        observed = []
        call_complex(read, variant, haplotypes, min_baseq, observed)
        alleles.update(observed[:1])
    alternates, others = [], []
    for bases, raw in sorted(alleles, key=lambda allele: (allele[0].count("N"), allele)):
        count = alleles[bases, raw]
        if agree(bases, variant.alt):
            alternates.append((0, bases, raw, count))
        elif half_known(bases):
            known = next((item for item in others if agree(item[0], bases)), None)
            if known:
                known[1] += count
            else:
                others.append([bases, count])
    counted = [(bases, count) for _, bases, _, count in alternates]
    rivals = [bases for bases, count in others if count >= tell_apart(count, counted, partial(agree, bases))]
    spelled = spelled_alternate(variant.alt, alternates)
    return rivals + [spelled] if spelled != variant.alt else rivals


def indel_events(read, haplotypes, min_baseq):
    """The read's insertions (or deletions) as long as the variant's, or long enough to be
    fitted: start of the read's bases there in the local reference with the event applied,
    change in length, and those bases from read_bases.

    An insertion beside a deletion is one event: neither is ALT by itself. A repeat lets the
    aligner put an insertion elsewhere than the variant list does, so the bases of one as
    long as the variant's reach from the one place to the other, unless another gap lies
    between. Of those outside the insertion, a base that differs from the reference is a
    nearby variant and does not count, except to make up ALT.
    """
    start, anchor, change, reference, alternate, _ = haplotypes
    place = anchor + 1
    gaps = []  # Reference position, deleted length, read position, inserted length.
    for op, pos, length, index in read.indels:
        if op == "N":
            continue
        if not gaps or (pos, index) != (gaps[-1][0] + gaps[-1][1], gaps[-1][2] + gaps[-1][3]):
            gaps.append([pos, 0, index, 0])
        gaps[-1][3 if op == "I" else 1] += length
    events = []
    for pos, deleted, read_index, size in gaps:
        index = pos - start
        if ((size if change > 0 else deleted) < min(3, abs(change)) or read_index + size > len(read.sequence)
                or not 0 < index < len(reference) - deleted):
            continue
        offset, first, last = index - read_index, index, index + size
        if size - deleted == change > 0 and not any(
                other[0] != pos and other[0] - start <= max(index, place) and sum(other[:2]) - start >= min(index, place)
                for other in gaps):
            first = max(offset, min(first, place))
            last = min(offset + len(read.sequence), max(last, place + change))
        known, raw = read_bases(read, first - offset, last - offset, min_baseq)
        if size - deleted == change > 0 and not agree(known, alternate[first:last]):
            usual = reference[first:index] + known[index - first:index + size - first] + reference[index + size - change:last - change]
            known = "".join(base if "N" in (base, other) else other for base, other in zip(known, usual))
        events.append((first, size - deleted, known, raw))
    return events


def with_event(reference, start, net, bases):
    return reference[:start] + bases + reference[start + len(bases) - net:]


def same_event(left, right):
    """Whether two events, given as (start, change in length, known bases, haplotype), are one."""
    if left[1] != right[1]:
        return False
    first, last = min(left[0], right[0]), max(event[0] + len(event[2]) for event in (left, right))
    return agree(left[3][first:last], right[3][first:last])


def fitted_insertion(read, haplotypes, min_baseq):
    """The insertion of a read that fits ALT but whose own alignment does not show it, mostly
    because it is clipped there, as from indel_events. Bases beyond the read's end are N."""
    start, anchor, change, *_ = haplotypes
    first, last = start + anchor - 25, start + anchor + 25
    # Most reads align straight through the site and need no fit.
    if change < 1 or (first in read.bases and last in read.bases
                      and not any(first < pos <= last for _, pos, _, _ in read.indels)):
        return []
    offsets = []
    if fit_indel(read, haplotypes, min_baseq, offsets=offsets)[0] != "alt":
        return []
    offset, end = offsets[0], anchor + 1 + change
    first = min(max(offset, anchor + 1), end)
    last = min(max(offset + len(read.sequence), first), end)
    return [(anchor + 1, change, *("N" * (first - anchor - 1) + bases + "N" * (end - last)
                                   for bases in read_bases(read, first - offset, last - offset, min_baseq)))]


def rival_haplotypes(reads, haplotypes, min_baseq):
    """The local reference with each other insertion (or deletion) that the reads carry, its net
    length, and whether more reads, or at least as many, spell it out than ALT.

    Neighboring duplications, say, can differ from each other by a single base, so a
    read of one fits the other far better than REF. Much rarer ones may be errors.
    ALT and a rival are compared by the reads that tell them apart: one that is
    low-quality where they differ supports neither.
    """
    _, anchor, change, reference, alternate, _ = haplotypes
    events = Counter()
    for read in reads:
        events.update(indel_events(read, haplotypes, min_baseq) or fitted_insertion(read, haplotypes, min_baseq))
    alternates, spelled, others = [], [], []
    # Take events with the best known bases first, so that they stand for the others.
    for event in sorted(events, key=lambda event: (event[2].count("N"), event)):
        (start, net, bases, raw), count = event, events[event]
        own = start, net, bases, with_event(reference, start, net, bases)
        if net == change and agree(own[3], alternate):
            alternates.append((own, count))
            spelled.append((start - anchor - 1, bases, raw, count))
        elif half_shown_known(bases, raw):
            known = next((item for item in others if same_event(item[0], own)), None)
            if known:
                known[1] += count
            else:
                others.append([own, count])
    commonest = max((count for _, count in others), default=0)
    alternate_total = sum(count for _, count in alternates)
    rivals = []
    for own, count in others:
        alternate_count = tell_apart(count, alternates, partial(same_event, own))
        # Many reads of ALT may be too poor to tell it from a rival that is as common.
        as_common = count >= alternate_count
        # A single read that differs from better known ALT bases is ALT with an error.
        if not as_common and count == 1 and own[1] == change > 0:
            continue
        if count * 10 >= max(commonest, 0 if as_common else alternate_total):
            rival, (first, net, bases, _) = own[3], own
            # What the reads do not show of an insertion at ALT's own place is taken from ALT.
            if net == change > 0 and first == anchor + 1:
                last = first + len(bases)
                filled = "".join(other if base == "N" else base for base, other in zip(rival[first:last], alternate[first:last]))
                rival = rival[:first] + filled + rival[last:]
            rivals.append((rival, net, count > alternate_count, as_common))
    if change > 0:
        own = alternate[anchor + 1:anchor + 1 + change]
        shown = spelled_alternate(own, spelled)
        if shown != own:
            rivals.append((alternate[:anchor + 1] + shown + alternate[anchor + 1 + change:], change, True, True))
    return rivals


def local_haplotypes(variant, reads, min_baseq):
    # Build the local reference from aligned bases, then apply the submitted alleles.
    ref, alt = variant.ref, variant.alt
    change = len(alt) - len(ref)
    if len(ref) == len(alt) == 1:
        return None
    start = max(0, variant.start - 400)
    end = variant.start + len(ref) + 400
    votes = defaultdict(Counter)
    minimum_vote_quality = max(10, min_baseq)
    for read in reads:
        # In a read that writes its matches as '=', the bases spelled out are its mismatches.
        for pos, index in read.bases.items() if "=" not in read.sequence else ():
            if start <= pos < end and read.qualities[index] >= minimum_vote_quality and read.sequence[index] in "ACGT":
                votes[pos][read.sequence[index]] += 1
        # When most reads carry a deletion, the bases it removes are known from them.
        for pos, base in read.deleted_bases().items():
            if start <= pos < end and base in "ACGT":
                votes[pos][base] += 1
    consensus = ["N"] * (end - start)
    for pos, counts in votes.items():
        consensus[pos - start] = max("ACGT", key=lambda base: counts[base])
    index = variant.start - start
    consensus[index:index + len(ref)] = ref
    reference = "".join(consensus)
    alternate = reference[:index] + alt + reference[index + len(ref):]
    haplotypes = (start, index + min(len(ref), len(alt)) - 1, change, reference, alternate, [])
    if not anchored(variant):
        rivals = rival_alleles(reads, variant, haplotypes, min_baseq)
    else:
        rivals = rival_haplotypes(reads, haplotypes, min_baseq)
    return *haplotypes[:-1], rivals


def fit_indel(read, haplotypes, min_baseq, near=True, offsets=None):
    """Compare the read's bases near the indel with REF, ALT and their rivals. offsets receives
    the index in ALT's haplotype of the first base of a read that fits ALT."""
    start, anchor, change, reference, alternate, rivals = haplotypes
    expected = read.start - read.leading_clip - start
    # Place the read by its bases at the site, which another gap before it has moved.
    # A gap of this indel's own size may be the indel, which the fit near it allows for.
    own = ("I" if change > 0 else "D", abs(change))
    first, last = read.leading_clip, max(read.bases.values(), default=-1) + 1
    for op, pos, length, index in read.indels:
        if near and (op, length) == own:
            continue
        if pos <= start + anchor:
            expected += -length if op == "I" else length
            first = index + (length if op == "I" else 0)
        else:
            last = min(last, index)
    if near:
        first = max(0, anchor - 25 - expected)
        last = min(len(read.sequence), anchor + abs(change) + 26 - expected)
    else:
        # All the aligned bases around the site, as far as the read's first gap on each side.
        first, last = max(first, -expected), min(last, len(reference) - expected)
    if last - first < 2:
        return None, 0

    usable = [i for i in range(first, last) if read.sequence[i] in "ACGT" and read.qualities[i] >= min_baseq]

    def best_fit(haplotype, shifts):
        best, placement = float("inf"), 0
        # A read aligned past the indel may need to move by its length in ALT.
        for jitter in range(-3, 4):
            for shift in shifts:
                offset = expected + jitter + shift
                mismatches = compared = 0
                for index in usable:
                    if mismatches >= best:
                        break
                    pos = offset + index
                    if 0 <= pos < len(haplotype) and haplotype[pos] != "N":
                        compared += 1
                        mismatches += read.sequence[index] != haplotype[pos]
                if compared * 2 >= last - first and mismatches < best:
                    best, placement = mismatches, offset
        return best, placement

    ref_mismatch, ref_offset = best_fit(reference, (0,))
    alt_mismatch, alt_offset = best_fit(alternate, (0, change))

    def quality(offset, second_junction):
        # The two bases on either side of a junction, as in call_cigar. REF of a deletion and ALT
        # of an insertion have a second one, for a read that starts beyond the first. A read inside
        # a long allele reaches neither, so two bases from its middle stand for it.
        for index in (anchor - offset, second_junction - offset, first + (last - first) // 2 - 1):
            if first <= index and index + 1 < last:
                break
        return min(read.qualities[index:index + 2])

    if min(ref_mismatch, alt_mismatch) > max(3, (last - first) // 10):
        return ("poor" if near else None), 0
    # Unknown sequence on one side cannot count as a better fit. Compare
    # both winning placements on the same quality-qualified, known bases.
    if alt_mismatch < ref_mismatch:
        if ref_mismatch == float("inf"):
            return None, 0
        advantage = 0
        for i in usable:
            r, a = ref_offset + i, alt_offset + i
            if 0 <= r < len(reference) and 0 <= a < len(alternate) and "N" not in (reference[r], alternate[a]):
                advantage += (read.sequence[i] != reference[r]) - (read.sequence[i] != alternate[a])
        if advantage < 2:
            return fit_indel(read, haplotypes, min_baseq, False, offsets) if near else (None, 0)
    if alt_mismatch + 2 <= ref_mismatch:
        # The read must also fit ALT better than another indel that the sample carries. A read that
        # ends before the two differ fits both: it still supports ALT unless the other is commoner,
        # since a rarer one may be ALT itself with a sequencing error, or is an insertion of the
        # same length that is as common, as in may_be_rival.
        fits = [(best_fit(rival, (0, net))[0], commoner or as_common and net == change > 0)
                for rival, net, commoner, as_common in rivals]
        rival_mismatch = min((fit for fit, possible in fits if possible or fit != alt_mismatch), default=float("inf"))
        if rival_mismatch == alt_mismatch:
            return None, 0
        allele = "alt" if alt_mismatch < rival_mismatch else "other"
        if offsets is not None:
            offsets.append(alt_offset)
        return allele, quality(alt_offset, anchor + max(0, change))
    if ref_mismatch < alt_mismatch:
        return "ref", quality(ref_offset, anchor + max(0, -change))
    # In a long repeat only bases farther away, where the read leaves it, can decide.
    return fit_indel(read, haplotypes, min_baseq, False, offsets) if near else (None, 0)


def needed_bases(read, variant):
    """The reference interval whose bases decide a read's call: around the variant, and as
    far as a gap of its size that the aligner may have placed elsewhere."""
    margin = 30
    net = len(variant.alt) - len(variant.ref)
    first, last = variant.start - margin, variant.start + max(len(variant.ref), len(variant.alt)) + margin
    for op, pos, length, _ in read.indels:
        if (op, length) == ("I" if net > 0 else "D", abs(net)):
            first, last = min(first, pos - 1), max(last, pos + (length if op == "D" else 0) + 1)
    return first, last


def fit_complex(read, variant, haplotypes, min_baseq):
    """The call of a read that is clipped at, or ends within, a delins or a substitution of
    several bases. As in call_complex, the variant's own bases must match."""
    start, _, change, reference, alternate, rivals = haplotypes
    first = variant.start - start
    last, end = first + len(variant.alt), first + len(variant.ref)
    others = [(reference[:first] + rival + reference[end:], change, False, True) for rival in rivals]
    offsets = []
    allele, quality = fit_indel(read, (*haplotypes[:-1], others), min_baseq, offsets=offsets)
    if allele not in ("ref", "alt"):
        return None, 0
    if allele == "alt" and any(
            read.qualities[pos - offsets[0]] >= min_baseq and read.sequence[pos - offsets[0]] != alternate[pos]
            for pos in range(max(first, offsets[0]), min(last, offsets[0] + len(read.sequence)))):
        return None, 0
    return allele, quality


def distinguishing_sites(haplotypes):
    """Where REF differs from ALT and ALT from REF when both are aligned at their left ends, and
    the same at their right ends. No read may show the other allele's base, as just outside an
    amplicon: it counts as different."""
    if haplotypes is None:
        return None
    _, _, change, reference, alternate, _ = haplotypes

    def differ(left, right, shift):
        first = max(0, -shift)
        return [pos for pos, (base, other) in enumerate(zip(left[first:], right[first + shift:]), first)
                if base != other and base != "N"]

    return (differ(reference, alternate, 0), differ(alternate, reference, 0),
            differ(reference, alternate, change), differ(alternate, reference, -change))


def fixed_starts(reads):
    """Whether reads start at primers rather than anywhere: at least 3 of them share the position
    of their first sequenced base, and so do one in 50 of all pairs of reads. Up to about 50
    primers, or offsets of primers, reach that; random fragments share far fewer starts."""
    starts = Counter()
    for read in reads:
        if read.blocks:
            reverse = bool(read.flag & 16)
            (first, first_index), (last, last_index) = read.blocks[0], read.blocks[-1]
            starts[reverse, last - last_index + len(read.sequence) if reverse else first - first_index] += 1
    total = sum(starts.values())
    pairs = sum(count * (count - 1) for count in starts.values())
    return max(starts.values(), default=0) >= 3 and pairs * 50 >= total * (total - 1)


def comparable(read, allele, haplotypes, sites, fixed, min_baseq):
    """Whether a read of either allele would be told apart from the other allele here.

    A long deletion leaves REF two junctions to show and ALT only one, and an insertion the
    reverse, so counting every read that shows its allele would favor one of them. A read
    counts for VAF only if the same read of the other allele would count too: one of the same
    length with the same first sequenced base or, for a pair from random fragments, from a
    fragment with the same start and length. Each needs two known bases that differ from the
    other allele, whether that is aligned with its left or its right end.
    """
    start, anchor, change, reference, alternate, _ = haplotypes
    size = len(read.sequence)
    usable = [base in "ACGT=" and quality >= min_baseq for base, quality in zip(read.sequence, read.qualities)]
    before = [block for block in read.blocks if block[0] <= start + anchor][-1:]
    after = [block for block in read.blocks if block[0] > start + anchor][:1]
    offsets = {pos - index - start for pos, index in before + after}
    haplotype = reference
    if allele == "alt":
        haplotype = alternate
        offsets |= {offset + change for offset in offsets}

    def matches(offset):
        first, last = max(0, offset), max(0, min(len(haplotype), offset + size))
        return sum(map(str.__eq__, haplotype[first:last], read.sequence[first - offset:last - offset]))

    own = max(sorted(offsets), key=matches) if len(offsets) > 1 else min(offsets)
    # The first sequenced base of a reverse read is its last one here.
    moved = change if read.flag & 16 and (fixed or not read.flag & 1) else 0
    in_reference, in_alternate = (own, own + moved) if allele == "ref" else (own - moved, own)

    def told_apart(positions, offset):
        found = 0
        for slot in range(bisect_left(positions, offset), len(positions)):
            index = positions[slot] - offset
            if index >= size or found == 2:
                break
            found += usable[index]
        return found == 2

    def known_flanks(haplotype, length, offset):
        # At least half of the bases beside the variant where a read lies, on each side of it:
        # fit_indel cannot place a read that is clipped there otherwise.
        for start in (anchor - 24, anchor + 1 + length):
            flank = haplotype[max(0, offset, start):max(0, min(offset + size, start + 25))]
            if flank.count("N") * 2 > len(flank):
                return False
        return True

    left_reference, left_alternate, right_reference, right_alternate = sites
    return (known_flanks(reference, max(0, -change), in_reference)
            and known_flanks(alternate, max(0, change), in_alternate)
            and told_apart(left_reference, in_reference) and told_apart(left_alternate, in_alternate)
            and told_apart(right_reference, in_reference) and told_apart(right_alternate, in_alternate))


def call_read(read, variant, haplotypes, min_baseq):
    end = variant.start + len(variant.ref)
    required_end = end + int(variant.alt.startswith(variant.ref))
    if any(op == "N" and a < required_end and b > variant.start for a, b, op in read.deletions):
        return None, 0
    # SAM SEQ '=' stands for the reference base at its aligned position. The variant supplies
    # REF, and other reads the bases around it, which can show an indel that is clipped or placed
    # elsewhere. Where they stay unknown near the variant, the read is not called: it could be an
    # ALT read that looks like REF. An exact ALT is not called either, or VAF would count only ALT reads.
    if "=" in read.sequence:
        read = copy(read)
        sequence = list(read.sequence)
        known_start, known = (variant.start, variant.ref) if haplotypes is None else (haplotypes[0], haplotypes[3])
        needed_start, needed_end = needed_bases(read, variant)
        for pos, i in read.bases.items():
            if known_start <= pos < known_start + len(known) and sequence[i] == "=":
                sequence[i] = known[pos - known_start]
                if sequence[i] == "N" and needed_start <= pos < needed_end and not variant.start <= pos < end:
                    return None, 0
        read.sequence = "".join(sequence)
    if haplotypes is not None and not anchored(variant):
        allele, quality = call_complex(read, variant, haplotypes, min_baseq)
        return (allele, quality) if allele else fit_complex(read, variant, haplotypes, min_baseq)
    allele, quality = call_cigar(read, variant)
    if haplotypes is not None and allele == "alt" and may_be_rival(read, haplotypes, min_baseq):
        return None, 0
    if haplotypes is None or allele == "alt":
        return allele, quality
    shifted = shifted_indel_call(read, variant, haplotypes)
    if shifted and (shifted[0] == "alt" or allele == "ref"):
        return (None, 0) if shifted[0] == "alt" and may_be_rival(read, haplotypes, min_baseq) else shifted
    if allele == "other":
        start, end = variant.start, variant.start + len(variant.ref)
        if any(start <= pos < end for pos in read.insertions) or any(
            op == "D" and left <= end and right > start for left, right, op in read.deletions
        ):
            return low_quality_alternate(read, variant, haplotypes, min_baseq) or (allele, quality)
    fitted, fit_quality = fit_indel(read, haplotypes, min_baseq)
    # A fitted reference cannot supply a missing insertion flank.
    if fitted == "poor" or (fitted == "ref" and (haplotypes[2] > 0 or allele == "ref")):
        return allele, quality
    return fitted, fit_quality


def count_variant(reads, variant, options):
    counts = Counter(overlapping_alignments=len(reads))
    excluded_flags = 4 | 512  # Unmapped and failed vendor/platform QC are always excluded.
    for flag, include in ((1024, options.include_duplicates), (256, options.include_secondary),
                          (2048, options.include_supplementary)):
        if not include:
            excluded_flags |= flag
    retained = [read for read in reads if not (read.flag & excluded_flags) and read.mapq >= options.min_mapq]
    counts["filtered_alignments"] = len(reads) - len(retained)
    placed = [without_introns(read, variant) for read in retained]
    haplotypes = local_haplotypes(variant, [read for read in placed if not read.spliced], options.min_baseq)
    sites = distinguishing_sites(haplotypes)
    fixed = sites is not None and fixed_starts(retained)
    callable_reads = []
    for read, exons in zip(retained, placed):
        allele, quality = call_read(exons, variant, haplotypes, options.min_baseq)
        if allele is None:
            counts["uncallable_alignments"] += 1
        elif quality < options.min_baseq:
            counts["low_base_quality_alignments"] += 1
        elif sites and allele != "other" and not comparable(exons, allele, haplotypes, sites, fixed, options.min_baseq):
            counts["uncallable_alignments"] += 1
            counts["alt_reads_outside_vaf"] += allele == "alt"
        else:
            callable_reads.append((read, allele))
            counts[f"{allele}_reads"] += 1
            if allele != "other":
                strand = "reverse" if read.flag & 16 else "forward"
                counts[f"{allele}_{strand}_reads"] += 1

    tag = options.molecule_tag
    if tag == "read-name":
        tag = ""
    elif tag == "auto":
        tag = next((candidate for candidate in ("MI", "RX", "UB") if callable_reads and
                    sum(bool(read.tags.get(candidate)) for read, _ in callable_reads) * 10 >= len(callable_reads) * 9), "")
    shared = shared_tags(retained, tag) if tag else {}
    molecules = defaultdict(Counter)
    anonymous = fallback = False
    for index, (read, allele) in enumerate(callable_reads):
        if tag and not read.tags.get(tag):
            counts["reads_missing_molecule_tag"] += 1
        key = read.tag_key(tag, shared) if tag else None
        if key is None:
            fallback = bool(tag)
            key = read.template()
            if key is None:
                key = f"read|{index}"
                anonymous = True
        molecules[key][allele] += 1
    for votes in molecules.values():
        ref, alt, other = (votes[allele] for allele in ("ref", "alt", "other"))
        # More than half of the molecule's reads must agree.
        call = "ref" if ref > alt + other else "alt" if alt > ref + other else "other"
        counts[f"{call}_molecules"] += 1
    counts["molecule_tag"] = tag or "paired fragments by read name"
    if fallback:
        counts["molecule_tag"] += " + pair fallback"
    if anonymous:
        counts["molecule_tag"] += " + unnamed reads counted individually"
    for unit, vaf in (("read", "read_vaf"), ("molecule", "molecule_vaf")):
        informative = counts[f"ref_{unit}s"] + counts[f"alt_{unit}s"]
        counts[f"informative_{unit}_depth"] = informative
        counts[f"total_{unit}_depth"] = informative + counts[f"other_{unit}s"]
        counts[vaf] = format(counts[f"alt_{unit}s"] / informative, ".15g") if informative else "NA"
    return counts


def annotated_name(variant):
    name = " ".join(part for part in (variant.gene, variant.coding_change or variant.protein_change) if part)
    return name or f"{variant.contig}:{variant.position} {variant.ref}>{variant.alt}"


def variant_label(variant):
    name = annotated_name(variant)
    return f"{name} ({variant.protein_change})" if variant.coding_change and variant.protein_change else name


def evidence_item(variant, counts):
    details = []
    if variant.coding_change and variant.protein_change:
        details.append(variant.protein_change)
    alt = counts["alt_reads"]
    details.append(f"{alt}/{counts['informative_read_depth']} consensus reads")
    if alt:
        molecules = counts["alt_molecules"]
        details.append(f"{molecules} " + ("molecule" if molecules == 1 else "molecules"))
    elif counts["alt_reads_outside_vaf"]:
        # Such as a duplication about as long as the reads, which no read can show to be absent.
        outside = counts["alt_reads_outside_vaf"]
        details.append(f"{outside} ALT read{'' if outside == 1 else 's'} not comparable with REF")
    return f"{annotated_name(variant)} ({', '.join(details)})"


def bam_labels(bams):
    """The file name of each BAM, with as many parent folders as it takes to tell different BAMs apart."""
    paths = []
    for bam in bams:
        url = urlsplit(bam) if bam.startswith("https://") else None
        parts = (f"{url.hostname}{url.path}" if url else Path(bam).as_posix()).split("/")
        paths.append(tuple(part for i, part in enumerate(parts) if part or i == 0))

    def label(path):
        for size in range(1, len(path)):
            if all(other == path or other[-size:] != path[-size:] for other in paths):
                return "/".join(path[-size:])
        return "/".join(path)

    return [label(path) for path in paths]


def read_variant_counts(view, variant, target, contig_length, options):
    end = variant.start + len(variant.ref)
    if end > contig_length:
        raise UnusableVariant("query is outside the contig bounds")
    # Padding must not change which reads are callable.
    variant = trimmed(variant)
    end = variant.start + len(variant.ref)
    region = f"{{{target}}}:{max(1, variant.position - 8)}-{min(contig_length, end + 8)}"
    reads = [Alignment(line) for line in view(region)]
    return count_variant(reads, variant, options)


def variant_row(bam, is_current, variant):
    row = {"bam": bam, "bam_role": "current" if is_current else "historical", "variant_origin": variant.origin}
    row.update({field: getattr(variant, field) for field in ("contig", "position", "ref", "alt", *METADATA)})
    return row


def find_samtools():
    samtools = shutil.which("samtools")
    if samtools is None:
        raise ValueError("samtools is required on PATH")
    return os.path.abspath(samtools)


def write_reports(out_prefix, fields, write_counts):
    counts_path = Path(out_prefix + ".tsv")
    narrative_path = Path(out_prefix + ".narrative.txt")
    stage = Path(out_prefix + ".bam-seek-tmp")
    stage.mkdir()
    try:
        for path in (counts_path, narrative_path):
            if path.exists() or path.is_symlink():
                raise ValueError(f"report already exists: {path}")
        with (stage / "counts").open("w", encoding="utf-8", newline="") as output:
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            writer.writerow(fields)
            narrative = write_counts(writer)
        (stage / "narrative").write_text(narrative + "\n", encoding="utf-8", newline="\n")
        (stage / "counts").rename(counts_path)
        try:
            (stage / "narrative").rename(narrative_path)
        except OSError:
            counts_path.unlink()
            raise
    finally:
        shutil.rmtree(stage)
    print(f"Counts: {counts_path}\nNarrative: {narrative_path}")


class StoreOnce(argparse.Action):
    def __call__(self, parser, namespace, value, option_string=None):
        if getattr(namespace, self.dest) is not None:
            parser.error(f"{option_string} may only be specified once")
        setattr(namespace, self.dest, value)


def parse_options():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--current-bam", action=StoreOnce, metavar="BAM")
    parser.add_argument("--historical-bam", "--bam", action="append", default=[], metavar="BAM")
    parser.add_argument("--out-prefix", action=StoreOnce, required=True, metavar="PATH")
    parser.add_argument("--min-mapq", type=int, default=20, metavar="INT")
    parser.add_argument("--min-baseq", type=int, default=20, metavar="INT")
    for flag in ("duplicates", "secondary", "supplementary"):
        parser.add_argument(f"--include-{flag}", action="store_true")
    parser.add_argument("--molecule-tag", default="read-name", metavar="MODE",
                        help="read-name (default), auto, or a two-character BAM tag")
    options = parser.parse_args()
    if not options.current_bam and not options.historical_bam:
        parser.error("provide at least one BAM")
    if not options.out_prefix:
        parser.error("--out-prefix requires a nonempty path")
    if not all(0 <= quality <= 255 for quality in (options.min_mapq, options.min_baseq)):
        parser.error("quality thresholds must be between 0 and 255")
    if options.molecule_tag not in ("auto", "read-name") and not re.fullmatch(r"[a-zA-Z][a-zA-Z0-9]", options.molecule_tag):
        parser.error("a selected BAM tag must contain exactly two valid tag characters")
    return parser, options


def hotspot_status(counts):
    if counts["alt_reads"] or counts["alt_reads_outside_vaf"]:
        return "alt_reads_observed"
    if counts["ref_reads"]:
        return "no_alt_reads"
    if counts["other_reads"]:
        return "other_only"
    return "no_callable_reads"


def check_genome_build(contigs):
    """Refuse a BAM on another build: its reads at these positions say nothing about the hotspots."""
    for name, expected in GRCH37_LENGTHS.items():
        target = resolve_contig(name, contigs, required=False)
        if target is not None and contigs[target] != expected:
            raise ValueError(f"the disease panel requires a GRCh37/hg19 BAM, but {target} is {contigs[target]} bases long "
                             f"in this BAM and {expected} in GRCh37")


def scan_bam(samtools, bam, label, current, options, writer):
    statuses, alternate_items = Counter(), []
    queried = False
    try:
        with open_samtools(samtools, bam) as view:
            contigs = read_contigs(view, bam)
            if not contigs:
                raise ValueError("BAM header has no reference contigs")
            check_genome_build(contigs)
            for contig, pos, ref, alt, gene, coding, protein, variant_type, group_ids in HOTSPOTS:
                query = Variant(contig, pos, ref, alt, gene=gene, coding_change=coding,
                                protein_change=protein, variant_type=variant_type, origin="panel")
                target = resolve_contig(contig, contigs, required=False)
                groups = " | ".join(DISEASE_GROUPS[group - 1] for group in group_ids)
                counts = None
                if target is None:
                    status = "contig_unavailable"
                else:
                    counts = read_variant_counts(view, query, target, contigs[target], options)
                    queried = True
                    status = hotspot_status(counts)
                    if status == "alt_reads_observed":
                        alternate_items.append(f"- {evidence_item(query, counts)}")
                statuses[status] += 1
                row = variant_row(bam, current, query)
                row.update(genome_build="GRCh37", disease_groups=groups, status=status)
                if counts is None:
                    writer.writerow([row.get(field, "NA") for field in PANEL_FIELDS])
                else:
                    writer.writerow([row[field] if field in row else counts[field] for field in PANEL_FIELDS])
            if not queried:
                # Even a BAM without panel contigs must be indexed.
                view(f"{{{next(iter(contigs))}}}:1-1")
    except (OSError, ValueError) as error:
        raise ValueError(f"{label}: {error}") from error

    role = "current" if current else "historical"
    title = f"{label} ({role})"
    summary = (
        f"Hotspots with ALT reads: {statuses['alt_reads_observed']}; "
        f"REF reads and zero ALT reads: {statuses['no_alt_reads']}; OTHER reads only: {statuses['other_only']}; "
        f"no callable reads: {statuses['no_callable_reads']}; contig unavailable: {statuses['contig_unavailable']}."
    )
    return "\n".join([title, summary, *alternate_items])


def run_panel(options):
    samtools = find_samtools()

    def write_counts(writer):
        summaries = [f"BAM Seek disease panel (GRCh37/hg19) — {len(HOTSPOTS)} hotspots, {len(DISEASE_GROUPS)} disease groups."]
        bams = [(bam, True) for bam in (options.current_bam,) if bam] + [(bam, False) for bam in options.historical_bam]
        for (bam, is_current), label in zip(bams, bam_labels([bam for bam, _ in bams])):
            summaries.append(scan_bam(samtools, bam, label, is_current, options, writer))
        summaries.append("TP53 whole-gene review is pipeline-managed and is not a manual hotspot check.")
        return "\n\n".join(summaries)

    write_reports(options.out_prefix, PANEL_FIELDS, write_counts)


def main():
    parser, options = parse_options()
    try:
        run_panel(options)
    except (OSError, ValueError) as error:
        parser.exit(1, f"bam_seek_disease_panel.py: {error}\n")


if __name__ == "__main__":
    main()
