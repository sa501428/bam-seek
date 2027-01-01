#!/usr/bin/env python3
"""Count variant evidence in indexed BAMs using samtools and the Python standard library."""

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
import sys
import tempfile
from urllib.parse import urlsplit


METADATA = ("gene", "transcript", "coding_change", "protein_change", "variant_type")
TABLE_FIELDS = (
    "bam", "bam_role", "variant_origin", "contig", "position", "ref", "alt", *METADATA,
    "ref_reads", "alt_reads", "other_reads", "total_read_depth", "informative_read_depth",
    "read_vaf", "ref_forward_reads", "ref_reverse_reads", "alt_forward_reads", "alt_reverse_reads",
    "ref_molecules", "alt_molecules", "other_molecules", "total_molecule_depth",
    "informative_molecule_depth", "molecule_vaf", "overlapping_alignments", "filtered_alignments",
    "uncallable_alignments", "alt_reads_outside_vaf", "low_base_quality_alignments", "molecule_tag", "reads_missing_molecule_tag",
)
TRANSCRIPT = re.compile(r"^(?:ENST|ENSMUST|[NX][MR]_|LRG_)", re.I)
CIGAR = re.compile(r"([0-9]+)([MIDNSHP=X])")
MAXIMUM_SHIFT = 1000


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


def parse_variant(line, allow_annotation=True):
    words = line.split()
    if not words:
        raise ValueError("expected a genomic coordinate and explicit REF and ALT alleles")
    columns = [field.strip() for field in line.split("\t")] if "\t" in line else words
    if columns[0].upper().startswith("IGV "):
        columns = ["IGV", columns[0][4:].strip(), *columns[1:]]
    igv = columns[0].upper() == "IGV"
    report = columns[int(igv):]

    def variant(contig, position, ref, alt, **metadata):
        position = position.replace(",", "")
        if not re.fullmatch(r"[0-9]+", position) or not 0 < int(position) < 2**63 - 20000:
            raise ValueError("expected a positive one-based position")
        ref, alt = ref.upper(), alt.upper()
        if ref == alt or any(not re.fullmatch(r"[ACGTN]{1,10000}", allele) for allele in (ref, alt)):
            raise ValueError("REF and ALT must be different A/C/G/T/N alleles")
        return Variant(contig, int(position), ref, alt, **metadata)

    if allow_annotation:
        coding = next((i for i in range(3, len(report)) if report[i].lower().startswith("c.")), None)
        if igv or (coding is not None and re.fullmatch(r"[0-9,]+", report[1])):
            if coding is None or coding < 4:
                raise ValueError("expected IGV report columns with c. notation, REF, and ALT")
            contig, position, gene = report[:3]
            types = report[3:coding]
            transcript = types.pop(0) if TRANSCRIPT.match(types[0]) else ""
            alleles = report[coding + 1:]
            protein = alleles.pop(0) if alleles and (not alleles[0] or alleles[0].lower().startswith("p.")) else ""
            if not types or len(alleles) < 2:
                raise ValueError("expected variant type, REF, and ALT in report row")
            return variant(contig, position, *alleles[:2], gene=gene, transcript=transcript,
                           coding_change=report[coding], protein_change=protein, variant_type=" ".join(types))

        if len(words) > 1:
            gene = words[0]
            index = 1
            transcript = ""
            if ":c." in words[index]:
                # Split where the c. notation starts, as BAM Seek does, so a prefixed
                # transcript such as GRCh37:NM_000001.1:c.10A>T keeps its whole name.
                transcript, coding = words[index].split(":c.", 1)
                coding = "c." + coding
            else:
                if len(words) > 2 and words[2].startswith("c."):
                    transcript = words[index]
                    index += 1
                coding = words[index]
            if coding.startswith("c."):
                remaining = words[index + 1:]
                protein = remaining.pop(0) if remaining and remaining[0].startswith("p.") else ""
                result = parse_variant(" ".join(remaining), False)
                result.gene, result.transcript = gene, transcript
                result.coding_change, result.protein_change = coding, protein
                return result

    match = re.fullmatch(r"([^\s:]+):(?:g\.)?([0-9,]+)\s*([A-Za-z]+)\s*>\s*([A-Za-z]+)", line)
    if match:
        return variant(*match.groups())
    if len(words) == 4:
        return variant(*words)
    if len(words) >= 5:
        return variant(*words[:2], *words[3:5])
    raise ValueError("expected a genomic coordinate and explicit REF and ALT alleles")


def contig_key(contig):
    contig = contig.lower().removeprefix("chr")
    return "mt" if contig == "m" else contig


def trimmed(variant):
    """The same variant without the bases REF and ALT share at the end, then the start, keeping one of each."""
    position, ref, alt = variant.position, variant.ref, variant.alt
    while min(len(ref), len(alt)) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while min(len(ref), len(alt)) > 1 and ref[0] == alt[0]:
        position, ref, alt = position + 1, ref[1:], alt[1:]
    return replace(variant, position=position, ref=ref, alt=alt)


def same_indel(left, right):
    """Whether two trimmed alleles are one indel written at two positions of a repeat.

    That needs the reference between them to repeat the inserted or deleted sequence.
    The REF alleles give some of it: a base that breaks the repeat rules it out
    (returns "no"), a fully known stretch proves it ("proven"), otherwise "possible".
    """
    if right.position < left.position:
        left, right = right, left
    shift = right.position - left.position
    insertion = len(left.alt) > len(left.ref)
    units = []
    for item in (left, right):
        shorter, longer = (item.ref, item.alt) if insertion else (item.alt, item.ref)
        if len(shorter) != 1 or len(longer) < 2 or longer[0] != shorter:
            return "no"
        units.append(longer[1:])
    unit, other_unit = units
    size = len(unit)
    if not 1 <= shift <= MAXIMUM_SHIFT or other_unit != "".join(unit[(shift + i) % size] for i in range(size)):
        return "no"
    known = {}
    for item in (left, right):
        for pos, base in enumerate(item.ref, item.position):
            if known.setdefault(pos, base) != base:
                return "no"
    bases = [known.get(left.position + 1 + i) for i in range(shift + (0 if insertion else size))]
    if any(base is not None and base != unit[i % size] for i, base in enumerate(bases)):
        return "no"
    return "possible" if None in bases else "proven"


def sequence_match(a, b):
    if contig_key(a.contig) != contig_key(b.contig):
        return "no"
    if (a.position, a.ref, a.alt) == (b.position, b.ref, b.alt):
        return "proven"
    if len(a.ref) == len(a.alt) or len(b.ref) == len(b.alt):
        return "no"
    return same_indel(a, b)


def matching_annotation(a, b):
    names = [(item.gene.upper(), item.coding_change.upper(), item.transcript.upper().split(".")[0]) for item in (a, b)]
    return all(names[0]) and names[0] == names[1]


def classify_variants(variants):
    # Prefer the leftmost trimmed allele, then the least padded spelling.
    alleles = [trimmed(item) for item in variants]
    first = sorted(range(len(variants)), key=lambda i: (
        alleles[i].position, len(variants[i].ref), variants[i].position,
        variants[i].contig, variants[i].ref, variants[i].alt))
    queries = [variants[i] for i in first]
    alleles = [alleles[i] for i in first]

    # Retain every spelling. A middle one may prove two shifts even when
    # the endpoints alone cannot establish that the repeat is continuous.
    group = list(range(len(queries)))
    for i, a in enumerate(alleles):
        for j in range(i + 1, len(queries)):
            if alleles[j].position - a.position > MAXIMUM_SHIFT:
                break
            if group[i] != group[j] and sequence_match(a, alleles[j]) == "proven":
                keep, remove = sorted((group[i], group[j]))
                group = [keep if entry == remove else entry for entry in group]

    def merge_metadata(target, source):
        for field in METADATA:
            if not getattr(target, field):
                setattr(target, field, getattr(source, field))

    # The annotation known for each group, held by its leftmost spelling.
    known = [replace(query) for query in queries]
    for i, representative in enumerate(group):
        if i != representative:
            merge_metadata(known[representative], known[i])

    # Only compare representatives across gaps in the known sequence.
    representatives = []
    for i in range(len(queries)):
        if group[i] != i:
            continue
        for j in representatives:
            if (alleles[i].position - alleles[j].position <= MAXIMUM_SHIFT
                    and matching_annotation(known[j], known[i])
                    and sequence_match(alleles[j], alleles[i]) == "possible"):
                merge_metadata(known[j], known[i])
                group = [j if entry == i else entry for entry in group]
                break
        else:
            representatives.append(i)

    # Show each group as the current list wrote it, so that a historical
    # spelling never replaces a current position or label.
    shown, order = {}, {}
    for i in sorted(range(len(queries)), key=lambda i: queries[i].origin != "current"):
        target = shown.setdefault(group[i], replace(queries[i]))
        merge_metadata(target, queries[i])
        if target.origin != queries[i].origin:
            target.origin = "both"
        order[group[i]] = min(order.get(group[i], first[i]), first[i])
    return [shown[i] for i in sorted(shown, key=order.__getitem__)]


def load_variants(current, historical, skipped):
    variants = []
    for origin, path in (("current", current), ("historical", historical)):
        if not path:
            continue
        # Bytes that are not UTF-8 become surrogates, so that they spoil only their own line.
        with open(path, encoding="utf-8-sig", errors="surrogateescape") as source:
            for number, raw_line in enumerate(source, 1):
                line = raw_line.strip()
                if not line or line.startswith("#") or "NOCALL" in line.upper() or line.upper() in ("IGV", "ADD"):
                    continue
                try:
                    if re.search("[\ud800-\udfff]", line):
                        raise ValueError("the line is not valid UTF-8 text")
                    query = parse_variant(line)
                except ValueError as error:
                    skipped.append(f"{path}:{number}: {error}")
                    continue
                query.origin = origin
                variants.append(query)
    if not variants:
        raise ValueError("\n".join(["no usable variants found in the input lists", *skipped]))
    return classify_variants(variants)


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
    aliases = [contig for contig in contigs if contig_key(contig) == contig_key(name)]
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
        self.line = line
        self.operations = operations
        self.spliced = any(op == "N" for _, op in operations)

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
    fields = read.line.split("\t")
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


def complex_quality(read, variant, junction, size):
    """The quality on which a read's allele of a delins or a substitution of several bases is
    judged: the lowest of the bases beside it and of the bases that tell REF from ALT.

    Of more than three such bases only half must be good, or few reads would be left where
    qualities are low. REF and ALT are judged on the same number of bases: see call_cigar.
    Bases beyond the ends of the read do not count. junction is the index in the read of the
    base before the allele, and size the length of the allele.
    """
    same_length = len(variant.ref) == len(variant.alt)
    own = [junction + 1 + i for i, (ref, alt) in enumerate(zip(variant.ref, variant.alt)) if not same_length or ref != alt]
    own, beside = ([read.qualities[i] for i in indices if 0 <= i < len(read.sequence)]
                   for indices in (own, (junction, junction + size + 1)))
    if own:
        beside.append(sorted(own, reverse=True)[max(min(3, len(own)), (len(own) + 1) // 2) - 1])
    return min(beside, default=0)


def call_complex(read, variant, haplotypes, min_baseq, observed=None):
    """Compare the read between aligned flanks with REF and ALT.

    When the aligner shifts a gap, try the aligned positions beside gaps as
    alternative flanks. Each flank can move independently of the other. The
    bases between such flanks and the variant may include one mismatch, such as
    a nearby SNP; the variant's own bases may not. observed receives the read's own
    bases in place of an ALT that changes the length by as much as the read does.
    """
    window, _, change, reference, _, _, rivals = haplotypes
    start, end = variant.start, variant.start + len(variant.ref)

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
                if any(agree(own[0], rival) for *_, rival in rivals):
                    continue
            # A low-quality base that differs does not rule out either allele: complex_quality
            # tells whether enough others are good.
            if agrees(read.sequence[junction + 1:resume], read.qualities[junction + 1:resume], bases, min_baseq):
                return allele, complex_quality(read, variant, junction, len(bases))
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
        # An insertion beside the base is another variant: the read still shows this one.
        if sequence is None:
            return "other", first_quality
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
    _, _, change, reference, alternate, _, rivals = haplotypes
    rivals = [forms[0][0] for forms, net, _, as_common, _ in rivals if as_common and net == change > 0]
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
    window_start, anchor, change, _, alternate, *_ = haplotypes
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
    """For a delins or a substitution of several bases, the other alleles that change the length
    as much and that at least as many reads spell out.

    Not every base of ALT needs a good quality, so a read of a similar allele could
    otherwise pass for ALT where they differ. As in rival_haplotypes, only reads that
    tell the two apart are compared.
    """
    alleles = Counter()
    for read in reads:
        observed = []
        call_complex(read, variant, haplotypes, min_baseq, observed)
        alleles.update(observed[:1])
    alternates, others = [], []
    for bases, raw in sorted(alleles, key=lambda allele: (allele[0].count("N"), allele)):
        count = alleles[bases, raw]
        if agree(bases, variant.alt):
            alternates.append((0, bases, raw, count))
        elif half_known(bases) and not agree(bases, variant.ref):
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
    """The read's insertions and deletions, of any size: next to a duplication, even a read with
    one inserted base can fit ALT better than REF by chance. Each is given as the start of the
    read's bases there in the local reference with the event applied, the change in length, and
    those bases from read_bases.

    An insertion beside a deletion is one event: neither is ALT by itself. A repeat lets the
    aligner put an insertion elsewhere than the variant list does, so the bases of one as
    long as the variant's reach from the one place to the other, unless another gap lies
    between. Of those outside the insertion, a base that differs from the reference is a
    nearby variant and does not count, except to make up ALT.
    """
    start, anchor, change, reference, alternate, *_ = haplotypes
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
        if read_index + size > len(read.sequence) or not 0 < index < len(reference) - deleted:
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
    first, last = start + anchor - 25, start + anchor + change + 25
    # Most reads align straight through the site and need no fit. A read of a duplication aligns
    # through the first copy, and is clipped only after it.
    if change < 1 or (first in read.bases and last in read.bases
                      and not any(first < pos <= last for _, pos, _, _ in read.indels)):
        return []
    allele, _, offset, _ = fit_indel(read, haplotypes, min_baseq)
    if allele != "alt":
        return []
    end = anchor + 1 + change
    first = min(max(offset, anchor + 1), end)
    last = min(max(offset + len(read.sequence), first), end)
    return [(anchor + 1, change, *("N" * (first - anchor - 1) + bases + "N" * (end - last)
                                   for bases in read_bases(read, first - offset, last - offset, min_baseq)))]


def neighbor_contexts(reads, haplotypes, min_baseq, first, last, is_anchored):
    """REF and ALT with each insertion or deletion near the variant that enough reads carry not
    to be an error, its change in length, how far it moves the variant, and the start and end
    of the reference bases that it replaces.

    One at the place of a submitted insertion or deletion is another allele of it instead (see
    rival_haplotypes). first and last bound the submitted REF in the local reference.
    """
    start, _, change, reference, alternate, *_ = haplotypes
    events = Counter(event for read in reads for event in indel_events(read, haplotypes, min_baseq))
    contexts = []
    for event, count in sorted(events.items(), key=lambda item: (-item[1], item[0])):
        begin, net, bases, _ = event
        end = begin + len(bases) - net  # In the reference.
        # Only a neighbor within the compared bases can disturb the comparison.
        before = first - 60 <= end <= first
        after = last + int(is_anchored) <= begin <= last + 60
        if "N" in bases or count < 3 or not (before or after):
            continue
        if count * 20 < sum(read.start < start + begin < read.end for read in reads):
            continue
        applied = with_event(reference, begin, net, bases)
        # Aligners write a delins as mismatches and an indel. That indel is part of ALT, from
        # which REF with it differs only in the replaced bases.
        if not is_anchored and net == change and sum(
                left != right and "N" not in (left, right) for left, right in zip(applied, alternate)
        ) <= min(last - first, last - first + change):
            continue
        contexts.append((applied,
                         with_event(alternate, begin + (change if after else 0), net, bases), net, net if before else 0, begin, end))
        if len(contexts) == 4:
            break
    return contexts


def rival_haplotypes(reads, haplotypes, min_baseq):
    """The local reference with each other insertion or deletion that the reads carry, its net
    length, whether more reads, or at least as many, spell it out than ALT, and the start and
    number of its own bases.

    Neighboring duplications, say, can differ from each other by a single base, so a
    read of one fits the other far better than REF. Much rarer ones may be errors.
    ALT and a rival are compared by the reads that tell them apart: one that is
    low-quality where they differ supports neither.
    """
    _, anchor, change, reference, alternate, *_ = haplotypes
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
            rivals.append((rival, net, count > alternate_count, as_common, first, len(bases)))
    if change > 0:
        own = alternate[anchor + 1:anchor + 1 + change]
        shown = spelled_alternate(own, spelled)
        if shown != own:
            rivals.append((alternate[:anchor + 1] + shown + alternate[anchor + 1 + change:], change, True, True, anchor + 1, change))
    return rivals


def place_rivals(rivals, alternate, contexts):
    """Each rival with its own bases, in the local reference and in the sample's other contexts.

    REF and ALT are compared with and without a nearby insertion or deletion, so a read that
    carries a rival and that nearby one would otherwise fit ALT best, which differs from it by
    less. A rival and a nearby change that make up ALT together are ALT, as an aligner may
    split it.
    """
    alternates = [alternate] + [context[1] for context in contexts]
    placed = []
    for rival, net, commoner, as_common, start, length in rivals:
        own, end = rival[start:start + length], start + length - net
        forms = [(rival, 0)]
        for reference, _, context_net, _, first, last in contexts:
            if context_net and first <= end and last >= start:
                continue
            applied = with_event(reference, start + (context_net if last <= start else 0), net, own)
            if not any(agree(applied, other) for other in alternates):
                forms.append((applied, context_net))
        placed.append((forms, net, commoner, as_common, own))
    return placed


def reference_votes(reads, start, end, min_baseq):
    """How many reads show each base at each reference position. Soft-clipped bases never vote,
    nor do low-quality ones."""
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
    return votes


def commonest_base(counts):
    return max("ACGT", key=lambda base: counts[base])


def commonest_bases(reads, start, end, min_baseq):
    consensus = ["N"] * (end - start)
    for pos, counts in reference_votes(reads, start, end, min_baseq).items():
        consensus[pos - start] = commonest_base(counts)
    return "".join(consensus)


def leftmost_spelling(variant, reads, min_baseq):
    """The same insertion or deletion at the leftmost position that the reads' bases allow, or
    None if that is where it is.

    A repeat lets one indel be written at several positions, and a long duplication written at
    its right end is mostly clipped out of the reads near that position: they show it at its
    left end. The bases where most reads disagree with REF are left alone, and so is an indel
    beside an intron, whose other side is not next to it in the genome. The last base that REF
    and ALT share is not put on a nearby SNP.
    """
    insertion = len(variant.alt) > len(variant.ref)
    shorter, longer = (variant.ref, variant.alt) if insertion else (variant.alt, variant.ref)
    if len(shorter) != 1 or len(longer) < 2 or longer[0] != shorter:
        return None
    start = max(0, variant.start - 400)
    limit = max([start, *(end for read in reads for _, end, op in read.deletions if op == "N" and end <= variant.start)])
    votes = reference_votes(reads, start, variant.start + 1, min_baseq)
    if variant.start in votes and commonest_base(votes[variant.start]) != shorter:
        return None
    unit, base, position, leftmost = longer[1:], shorter, variant.start, None
    while position > limit and base == unit[-1] and position - 1 in votes:
        counts = votes[position - 1]
        unit, base, position = base + unit[:-1], commonest_base(counts), position - 1
        if counts[base] * 5 >= sum(counts.values()) * 4:
            ref, alt = (base, base + unit) if insertion else (base + unit, base)
            leftmost = replace(variant, position=position + 1, ref=ref, alt=alt)
    return leftmost


def local_haplotypes(variant, reads, spliced_reads, min_baseq):
    """The local reference, built from aligned bases, and the same with ALT applied.

    contexts are other sequences that the sample shows around the variant, each with REF and
    with ALT: with a nearby insertion or deletion, or with an intron spliced out or retained.
    A read of either allele may come from any of them.
    """
    ref, alt = variant.ref, variant.alt
    change = len(alt) - len(ref)
    if len(ref) == len(alt) == 1:
        return None
    start = max(0, variant.start - 400)
    end = variant.start + len(ref) + 400
    index = variant.start - start

    def applied(sequence, allele):
        return sequence[:index] + allele + sequence[index + len(ref):]

    everything = reads + spliced_reads
    reference = applied(commonest_bases(everything, start, end, min_baseq), ref)
    haplotypes = (start, index + min(len(ref), len(alt)) - 1, change, reference, applied(reference, alt), [], [])
    contexts = neighbor_contexts(everything, haplotypes, min_baseq, index, index + len(ref), anchored(variant))
    haplotypes = *haplotypes[:-2], contexts, []
    if not anchored(variant):
        rivals = [(applied(reference, allele), change, True, True, index, len(allele))
                  for allele in rival_alleles(everything, variant, haplotypes, min_baseq)]
    else:
        rivals = rival_haplotypes(everything, haplotypes, min_baseq)
    # The commonest bases follow one form of a transcript. Reads of the other are compared with their own.
    forms = []
    for own in (reads, spliced_reads) if reads and spliced_reads else ():
        # Reads that end at the exon's edge leave the bases beyond it unknown, which any read would fit.
        bases = zip(commonest_bases(own, start, end, min_baseq), reference)
        form = applied("".join(other if base == "N" else base for base, other in bases), ref)
        if form != reference:
            forms.append((form, applied(form, alt), 0, 0, 0, 0))
    contexts += forms
    return *haplotypes[:-2], contexts, place_rivals(rivals, haplotypes[4], contexts)


def has_neighbor(haplotypes):
    """Whether the sample carries another insertion or deletion near the variant. An aligner may
    then write the two as one gap, which shows neither."""
    return any(context[2] for context in haplotypes[5])


def fit_indel(read, haplotypes, min_baseq, near=True):
    """Compare the read's bases near the indel with REF, ALT and their rivals. Returns the
    allele, its quality, the index in its haplotype of the read's first base, and the number of
    mismatches with it."""
    start, anchor, change, reference, alternate, contexts, rivals = haplotypes
    undecided = None, 0, 0, 0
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
        return undecided

    usable = [i for i in range(first, last) if read.sequence[i] in "ACGT" and read.qualities[i] >= min_baseq]

    def best_fit(haplotype, shifts, moved=0):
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
        return best, placement, haplotype, moved

    def closest(allele, shifts):
        fits = [best_fit(haplotypes[3 + allele], shifts)]
        for context in contexts:
            net, moved = context[2:4]
            fits.append(best_fit(context[allele], shifts + tuple(shift + net for shift in shifts) if net else shifts, moved))
        return min(fits, key=lambda fit: fit[0])

    ref_mismatch, ref_offset, ref_haplotype, ref_moved = closest(0, (0,))
    alt_mismatch, alt_offset, alt_haplotype, alt_moved = closest(1, (0, change) if change else (0,))

    def quality(offset, second_junction):
        # The two bases on either side of a junction, as in call_cigar. REF of a deletion and ALT
        # of an insertion have a second one, for a read that starts beyond the first. A read inside
        # a long allele reaches neither, so two bases from its middle stand for it.
        for index in (anchor - offset, second_junction - offset, first + (last - first) // 2 - 1):
            if first <= index and index + 1 < last:
                break
        return min(read.qualities[index:index + 2])

    if min(ref_mismatch, alt_mismatch) > max(3, (last - first) // 10):
        return ("poor", *undecided[1:]) if near else undecided
    # Unknown sequence on one side cannot count as a better fit. Compare
    # both winning placements on the same quality-qualified, known bases.
    if alt_mismatch < ref_mismatch:
        if ref_mismatch == float("inf"):
            return undecided
        advantage = 0
        for i in usable:
            r, a = ref_offset + i, alt_offset + i
            if 0 <= r < len(ref_haplotype) and 0 <= a < len(alt_haplotype) and "N" not in (ref_haplotype[r], alt_haplotype[a]):
                advantage += (read.sequence[i] != ref_haplotype[r]) - (read.sequence[i] != alt_haplotype[a])
        if advantage < 2:
            return fit_indel(read, haplotypes, min_baseq, False) if near else undecided
    if alt_mismatch + 2 <= ref_mismatch:
        # Clipped bases that belong to neither allele, such as adapter, differ from both, and by
        # chance somewhat less from ALT.
        if ref_mismatch < 3 * alt_mismatch:
            return undecided
        # The read must also fit ALT better than another indel that the sample carries. A read that
        # ends before the two differ fits both: it still supports ALT unless the other is commoner,
        # since a rarer one may be ALT itself with a sequencing error, or is an insertion of the
        # same length that is as common, as in may_be_rival.
        fits = [(min(best_fit(rival, (0, net, other, net + other) if other else (0, net))[0] for rival, other in forms),
                 commoner or as_common and net == change > 0)
                for forms, net, commoner, as_common, _ in rivals]
        rival_mismatch = min((fit for fit, possible in fits if possible or fit != alt_mismatch), default=float("inf"))
        if rival_mismatch == alt_mismatch:
            return undecided
        offset = alt_offset - alt_moved
        return "alt" if alt_mismatch < rival_mismatch else "other", quality(offset, anchor + max(0, change)), offset, alt_mismatch
    if ref_mismatch < alt_mismatch:
        offset = ref_offset - ref_moved
        return "ref", quality(offset, anchor + max(0, -change)), offset, ref_mismatch
    # In a long repeat only bases farther away, where the read leaves it, can decide.
    return fit_indel(read, haplotypes, min_baseq, False) if near else undecided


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


def fit_complex(read, variant, haplotypes, min_baseq, exact=False):
    """The call of a read that is clipped at, or ends within, a delins or a substitution of
    several bases. As in call_complex, the variant's own bases must match, and it is judged on
    the quality of the same bases. With exact, at most one base near the variant may differ. A
    read that ends within a substitution is not called: another one can share the bases it shows."""
    start, _, change, _, alternate, *_ = haplotypes
    first = variant.start - start
    last = first + len(variant.alt)
    allele, _, offset, mismatches = fit_indel(read, haplotypes, min_baseq)
    if allele not in ("ref", "alt") or exact and mismatches > 1:
        return None, 0
    if change == 0 and (offset > first or offset + len(read.sequence) < last):
        return None, 0
    if allele == "alt" and any(
            read.qualities[pos - offset] >= min_baseq and read.sequence[pos - offset] != alternate[pos]
            for pos in range(max(first, offset), min(last, offset + len(read.sequence)))):
        return None, 0
    return allele, complex_quality(read, variant, first - 1 - offset, len(variant.ref if allele == "ref" else variant.alt))


def distinguishing_sites(haplotypes):
    """Where REF differs from ALT and ALT from REF when both are aligned at their left ends, and
    the same at their right ends. No read may show the other allele's base, as just outside an
    amplicon: it counts as different."""
    if haplotypes is None:
        return None
    _, _, change, reference, alternate, *_ = haplotypes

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
    start, anchor, change, reference, alternate, *_ = haplotypes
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
        called = call_complex(read, variant, haplotypes, min_baseq)
        if called[0] is None:
            return fit_complex(read, variant, haplotypes, min_baseq)
        if called[0] == "other" and has_neighbor(haplotypes):
            fitted = fit_complex(read, variant, haplotypes, min_baseq, True)
            return fitted if fitted[0] else called
        return called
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
            called = low_quality_alternate(read, variant, haplotypes, min_baseq)
            if called or not has_neighbor(haplotypes):
                return called or (allele, quality)
            fitted, fit_quality, _, mismatches = fit_indel(read, haplotypes, min_baseq)
            return (fitted, fit_quality) if fitted in ("ref", "alt") and mismatches <= 1 else (allele, quality)
    fitted, fit_quality, *_ = fit_indel(read, haplotypes, min_baseq)
    # A fitted reference cannot supply a missing insertion flank.
    if fitted == "poor" or (fitted == "ref" and (haplotypes[2] > 0 or allele == "ref")):
        return allele, quality
    return fitted, fit_quality


def trim_adapters(reads):
    """The reads without the sequencing adapter in their clipped ends.

    Where a fragment is shorter than its two reads, each runs through it into adapter, and a few
    such bases can fit ALT by chance. The start of the forward read is then the end of the
    reverse one, which gives the length of the fragment whatever the adapter.
    """
    def clip(read, end):
        size, op = read.operations[end] if len(read.operations) > 1 else (0, "")
        return size if op == "S" else 0

    pairs = defaultdict(dict)
    for index, read in enumerate(reads):
        # Paired, and neither unmapped, secondary nor supplementary.
        if read.flag & (1 | 4 | 256 | 2048) == 1 and read.name not in ("", "*") and "=" not in read.sequence:
            reverse = bool(read.flag & 16)
            if clip(read, 0 if reverse else -1):
                pairs[read.name][reverse] = index
    trimmed_reads = list(reads)
    for pair in pairs.values():
        if len(pair) < 2:
            continue
        forward, reverse = reads[pair[False]], reads[pair[True]]
        sizes = len(forward.sequence), len(reverse.sequence)
        clips = clip(forward, -1), clip(reverse, 0)
        # Overlaps shorter than 20 bases can be chance or a repeat. The first adapter bases may
        # match the reference and be aligned.
        shortest = max(20, *(size - clipped - 5 for size, clipped in zip(sizes, clips)))
        for length in range(min(sizes), shortest - 1, -1):
            if sum(map(str.__ne__, forward.sequence[:length], reverse.sequence[sizes[1] - length:])) * 10 <= length:
                for index, size, clipped, end in ((pair[False], sizes[0], clips[0], -1), (pair[True], sizes[1], clips[1], 0)):
                    trimmed_reads[index] = without_clip(reads[index], min(clipped, size - length), end)
                break
    return trimmed_reads


def without_clip(read, count, end):
    """The read without this many of the soft-clipped bases at its start (0) or end (-1)."""
    if not count:
        return read
    fields = read.line.split("\t")
    operations = list(read.operations)
    operations[end] = operations[end][0] - count, "S"
    fields[5] = "".join(f"{size}{op}" for size, op in operations if size or op != "S")
    kept = slice(count, None) if end == 0 else slice(None, -count)
    fields[9] = fields[9][kept]
    if fields[10] != "*":
        fields[10] = fields[10][kept]
    return Alignment("\t".join(fields))


def included(read, options):
    excluded_flags = 4 | 512  # Unmapped and failed vendor/platform QC are always excluded.
    for flag, include in ((1024, options.include_duplicates), (256, options.include_secondary),
                          (2048, options.include_supplementary)):
        if not include:
            excluded_flags |= flag
    return not (read.flag & excluded_flags) and read.mapq >= options.min_mapq


def count_variant(reads, variant, options):
    counts = Counter(overlapping_alignments=len(reads))
    retained = [read for read in reads if included(read, options)]
    counts["filtered_alignments"] = len(reads) - len(retained)
    placed = [without_introns(read, variant) for read in retained]
    forms = [], []  # Reads that retain the introns beside the variant, and spliced ones.
    for read, exons in zip(retained, placed):
        if not exons.spliced:
            forms[read.spliced].append(exons)
    haplotypes = local_haplotypes(variant, *forms, options.min_baseq)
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


def natural_list(items):
    if len(items) < 3:
        return " and ".join(items)
    return ", ".join(items[:-1]) + ", and " + items[-1]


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


def informative(counts):
    # OTHER reads support neither allele, so they cannot show that a variant is absent.
    return counts is not None and counts["informative_read_depth"] > 0


def alternate_seen(counts):
    return counts["alt_reads"] > 0 or counts["alt_molecules"] > 0 or counts["alt_reads_outside_vaf"] > 0


def mostly_neither_allele(counts):
    """Whether more reads show neither allele than show REF or ALT: a sign that the variant was
    written for another genome build, or with a wrong position or REF."""
    return counts["other_reads"] >= 3 and counts["other_reads"] > counts["informative_read_depth"]


def historical_paragraph(groups):
    absent, detected, uncovered, unsupported, unevaluated = [], [], [], [], []
    for variant, counts in groups:
        if counts is None:
            unevaluated.append(variant_label(variant))
        elif not counts["total_read_depth"] and not alternate_seen(counts):
            uncovered.append(variant_label(variant))
        elif alternate_seen(counts):
            detected.append(evidence_item(variant, counts))
        elif not informative(counts):
            unsupported.append(variant_label(variant))
        else:
            absent.append(evidence_item(variant, counts))

    def mutations(labels):
        return natural_list(labels) + (" mutations" if len(labels) > 1 else " mutation")

    def pronoun(labels):
        return "they" if len(labels) > 1 else "it"

    def opening(word):
        return word.capitalize() if sentences else f"On automated investigation in BAM-Seek, {word}"

    sentences = []
    if absent:
        sentences.append("An automated investigation in BAM-Seek does NOT identify the previously reported "
                         + mutations(absent) + ".")
    if detected:
        verb = "have" if len(detected) > 1 else "has"
        sentences.append(f"{opening('the')} previously reported {mutations(detected)} {verb} ALT evidence in the current sample.")
    if uncovered:
        sentences.append(f"{opening('no')} usable reads in the current sample cover the previously reported {mutations(uncovered)}, "
                         f"so {pronoun(uncovered)} could not be assessed.")
    if unsupported:
        sentences.append(f"{opening('the')} reads in the current sample support neither REF nor ALT for the previously reported "
                         f"{mutations(unsupported)}, so {pronoun(unsupported)} could not be assessed.")
    if unevaluated:
        sentences.append(f"{opening('the')} previously reported {mutations(unevaluated)} could not be evaluated in the current sample.")
    return "Historical variants not currently called — " + " ".join(sentences)


def partial_item(variant, previous):
    assessed = [counts for _, counts in previous if informative(counts)]
    others = [name for name, counts in previous if not informative(counts)]
    reads = sum(counts["ref_reads"] for counts in assessed)
    return (f"{annotated_name(variant)} (0 ALT reads across {len(assessed)} of {len(previous)} historical samples; "
            f"{reads} total REF reads; not assessable in {natural_list(others)})")


def unsupported_item(variant, previous):
    details = []
    reads = sum(counts["other_reads"] for _, counts in previous if counts is not None)
    if reads:
        details.append(f"{reads} read{'' if reads == 1 else 's'} supporting neither allele")
    unevaluated = [name for name, counts in previous if counts is None]
    if unevaluated:
        details.append(f"not evaluated in {natural_list(unevaluated)}")
    return f"{annotated_name(variant)} ({'; '.join(details)})"


def distinct_names(variants):
    """Copies of the variants, with the position and alleles added to any name that several
    share, as when transcripts give different variants the same coding change."""
    names = Counter(annotated_name(variant).upper() for variant in variants)
    named = []
    for variant in variants:
        field = next((field for field in ("coding_change", "protein_change", "gene") if getattr(variant, field)), None)
        if field and names[annotated_name(variant).upper()] > 1:
            location = f"{variant.contig}:{variant.position} {variant.ref}>{variant.alt}"
            variant = replace(variant, **{field: f"{getattr(variant, field)} at {location}"})
        named.append(variant)
    return named


def comparison_narrative(variants, observations):
    # Counts are None where a variant could not be evaluated in a BAM.
    variants = distinct_names(variants)
    paragraphs, lost, detected, absent, partial = [], [], [], [], []
    uncovered, unsupported, unevaluated = [], [], []
    for variant, samples in zip(variants, observations):
        if variant.origin == "historical":
            lost.extend((variant, counts) for _, current, counts in samples if current)
        if variant.origin != "current":
            continue
        previous = [(name, counts) for name, current, counts in samples if not current]
        if not previous:
            continue
        supporting = [f"{name}: {evidence_item(variant, counts)}" for name, counts in previous
                      if counts is not None and alternate_seen(counts)]
        assessed = sum(informative(counts) for _, counts in previous)
        if supporting:
            detected.append(supporting[0] if len(supporting) == 1
                            else f"{annotated_name(variant)} [{natural_list(supporting)}]")
        elif assessed == len(previous):
            reads = sum(counts["ref_reads"] for _, counts in previous)
            samples_label = "sample" if assessed == 1 else "samples"
            absent.append(f"{annotated_name(variant)} (0 ALT reads across {assessed} historical {samples_label}; "
                          f"{reads} total REF reads)")
        elif assessed:
            partial.append(partial_item(variant, previous))
        elif all(counts is None for _, counts in previous):
            unevaluated.append(unsupported_item(variant, previous))
        elif all(counts is not None and not counts["total_read_depth"] for _, counts in previous):
            uncovered.append(variant_label(variant))
        else:
            unsupported.append(unsupported_item(variant, previous))

    if lost:
        paragraphs.append(historical_paragraph(lost))
    if detected:
        # State the evidence only: no calling threshold or change in VAF is assessed here.
        ending = (" variants" if len(detected) > 1 else " variant") + " reported in the current sample."
        paragraphs.append("Current variants with prior ALT evidence — An automated review in BAM-Seek of sequence reads from "
                          "previous samples from this patient finds prior ALT evidence for the " + natural_list(detected) + ending)
    if absent:
        paragraphs.append("No prior ALT reads observed — BAM-Seek found REF reads and no ALT reads in every historical sample for "
                          + natural_list(absent) + ".")
    if partial:
        paragraphs.append("Incomplete historical evidence — BAM-Seek found no ALT reads in the assessable historical samples for "
                          + natural_list(partial) + ".")
    sentences = []
    for opening, labels in (("No usable reads in any previous sample from this patient cover the ", uncovered),
                            ("No read in the evaluated previous samples supports REF or ALT for the ", unsupported),
                            ("No previous sample could be evaluated for the ", unevaluated)):
        if labels:
            ending = (
                " variants reported in the current sample, so whether they were present previously could not be assessed."
                if len(labels) > 1 else
                " variant reported in the current sample, so whether it was present previously could not be assessed."
            )
            sentences.append(opening + natural_list(labels) + ending)
    if sentences:
        paragraphs.append("Not assessable in previous samples — " + " ".join(sentences))
    # With no REF or ALT read at all, the paragraphs above say so.
    mismatched = [f"{annotated_name(variant)} in {name} ({counts['other_reads']} of {counts['total_read_depth']} reads)"
                  for variant, samples in zip(variants, observations) for name, _, counts in samples
                  if informative(counts) and mostly_neither_allele(counts)]
    if mismatched:
        paragraphs.append("Check before use — Most reads match neither REF nor ALT for " + natural_list(mismatched)
                          + ". The genome build, position, or REF allele may be wrong, or the sample may carry "
                          "another variant there.")
    return "\n\n".join(paragraphs) or "No comparison-specific narrative was generated."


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

    def nearby_reads():
        end = min(contig_length, variant.start + len(variant.ref) + 8)
        return trim_adapters([Alignment(line) for line in view(f"{{{target}}}:{max(1, variant.position - 8)}-{end}")])

    reads = nearby_reads()
    for _ in range(10):
        # The reads at the new position may show that the repeat goes on.
        moved = leftmost_spelling(variant, [read for read in reads if included(read, options)], options.min_baseq)
        if moved is None:
            break
        variant = moved
        reads = nearby_reads()
    return count_variant(reads, variant, options)


def variant_row(bam, is_current, variant):
    row = {"bam": bam, "bam_role": "current" if is_current else "historical", "variant_origin": variant.origin}
    row.update({field: getattr(variant, field) for field in ("contig", "position", "ref", "alt", *METADATA)})
    return row


def evaluate_bam(samtools, bam, label, is_current, variants, observations, skipped, writer, options):
    try:
        with open_samtools(samtools, bam) as view:
            contigs = read_contigs(view, bam)
            for variant, samples in zip(variants, observations):
                try:
                    target = resolve_contig(variant.contig, contigs)
                    counts = read_variant_counts(view, variant, target, contigs[target], options)
                except UnusableVariant as error:
                    skipped.append(f"{label}: {variant_label(variant)}: {error}")
                    samples.append((label, is_current, None))
                    continue
                samples.append((label, is_current, counts))
                row = variant_row(bam, is_current, variant)
                writer.writerow([row[field] if field in row else counts[field] for field in TABLE_FIELDS])
    except (OSError, ValueError) as error:
        raise ValueError(f"{label}: {error}") from error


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


def run_report(options):
    samtools = find_samtools()
    historical_bams, notes = distinct_bams(options.current_bam, options.historical_bam)
    for note in notes:
        print(f"bam_seek_report.py: {note}", file=sys.stderr)
    skipped = []
    variants = load_variants(options.current_variants, options.historical_variants, skipped)
    observations = [[] for _ in variants]

    def write_counts(writer):
        bams = [(bam, True) for bam in (options.current_bam,) if bam] + [(bam, False) for bam in historical_bams]
        for (bam, is_current), label in zip(bams, bam_labels([bam for bam, _ in bams])):
            evaluate_bam(samtools, bam, label, is_current, variants, observations, skipped, writer, options)
        if all(counts is None for samples in observations for _, _, counts in samples):
            raise ValueError("\n".join(["no variant could be evaluated", *skipped]))
        narrative = comparison_narrative(variants, observations)
        if skipped:
            narrative += "\n\n" + "\n".join(["Not evaluated — these inputs were skipped:",
                                             *(f"- {problem}" for problem in skipped)])
        return narrative

    write_reports(options.out_prefix, TABLE_FIELDS, write_counts)
    for problem in skipped:
        print(f"bam_seek_report.py: skipped: {problem}", file=sys.stderr)


class StoreOnce(argparse.Action):
    def __call__(self, parser, namespace, value, option_string=None):
        if getattr(namespace, self.dest) is not None:
            parser.error(f"{option_string} may only be specified once")
        setattr(namespace, self.dest, value)


def distinct_bams(current, historical):
    """The historical BAMs to use, and a note on each one left out: the current BAM is only current, and a file
    counts once, also through a link or another spelling of its path."""
    def same(first, second):
        return first == second or (os.path.exists(first) and os.path.exists(second) and os.path.samefile(first, second))

    kept, notes = [], []
    for bam in historical:
        if current and same(bam, current):
            notes.append(f"{bam} is the current BAM, so it is not used as historical")
        elif any(same(bam, other) for other in kept):
            notes.append(f"{bam} is listed more than once, so it is used once")
        else:
            kept.append(bam)
    return kept, notes


def parse_options(description, *, variant_inputs=True):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--current-bam", action=StoreOnce, metavar="BAM")
    parser.add_argument("--historical-bam", "--bam", action="append", default=[], metavar="BAM")
    if variant_inputs:
        parser.add_argument("--current-variants", "--variants", action=StoreOnce, metavar="FILE")
        parser.add_argument("--historical-variants", action=StoreOnce, metavar="FILE")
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
    if variant_inputs and not options.current_variants and not options.historical_variants:
        parser.error("provide at least one variant list")
    if not options.out_prefix:
        parser.error("--out-prefix requires a nonempty path")
    if not all(0 <= quality <= 255 for quality in (options.min_mapq, options.min_baseq)):
        parser.error("quality thresholds must be between 0 and 255")
    if options.molecule_tag not in ("auto", "read-name") and not re.fullmatch(r"[a-zA-Z][a-zA-Z0-9]", options.molecule_tag):
        parser.error("a selected BAM tag must contain exactly two valid tag characters")
    return parser, options


def main():
    parser, options = parse_options(__doc__)
    try:
        run_report(options)
    except (OSError, ValueError) as error:
        parser.exit(1, f"bam_seek_report.py: {error}\n")


if __name__ == "__main__":
    main()
