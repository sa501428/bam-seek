"""Writes tests/data/indel_clips.sam: reads around 49 bp insertions and
deletions, aligned the way a short-read aligner would. A read gets the indel
in its CIGAR only when both flanks are long; otherwise it is soft-clipped
where it stops matching the reference. Bases carry 1% sequencing errors, which
the aligner model tolerates when the read keeps matching after them.
Four contigs, each with 25% ALT reads:
  dup     - the inserted bases duplicate the next 49 reference bases
  novel   - the inserted bases are unrelated to the reference
  del     - 49 bases after the anchor are deleted
  delrep  - one copy of a 49 bp tandem repeat after the anchor is deleted
Each read's name records its true allele: <contig>_<alt|ref>_<n>.
Five more contigs hold 20 ALT reads whose CIGAR places the indel elsewhere in
a repeat than the query does, and (except shift_hom and shift_nomd) 20 REF reads:
  shift_del  - a 6 bp deletion placed 1 base to the left
  shift_ins  - a 3 bp insertion placed 6 bases to the left
  shift_hom  - a 1 bp homopolymer deletion 4 bases to the left, in every read,
               so that only the MD tag gives the deleted reference base
  shift_nomd - the same without MD tags: the reads cannot be resolved
  not_shift  - the "ALT" reads delete 6 different bases just left of the site
Six more contigs hold 20 "alt" reads and (except hom_repeat) 20 REF reads that
need the bases around the site to be told apart:
  delins      - EGFR p.L747_A750delinsP; the CIGAR deletes the base before REF
  long_dup    - a 36 bp tandem duplication, inserted at its first base
  long_repeat - one CAG deleted from a repeat of 15
  neighbor    - EGFR p.S768_D770dup, one base away from p.A767_V769dup
  other_gap   - an unrelated 5 bp deletion just left of an ATA repeat
  hom_repeat  - as long_repeat in every read, one of them misaligned by a base
The mix_ contigs hold equal numbers of both alleles, so every VAF must be exactly 50%: pairs
from fragments that start at every position of either haplotype (mix_primers: at primers).
mix_too_long is a duplication longer than the reads, whose VAF they cannot give. mix_pooled
has 5 overlapping amplicons, and the exon of mix_spliced ends 5 bases after REF. The reads of
spliced_ref are spliced likewise, but all are REF.
The chr9 records cover an insertion boundary and a shifted panel deletion.
The final synthetic cases exercise nearby unrelated gaps and a missing ALT fit.
Usage: python3 tests/generate_indel_sam.py tests/data/indel_clips.sam"""
import random
import re, sys

L, P, CONTIG_LEN, READ_LEN, N, ALT_FRACTION = 49, 1000, 1600, 150, 120, 0.25
FLANK_FOR_INSERTION = 50

def scenario(name, seed, duplicate):
    rng = random.Random(seed)
    ref = "".join(rng.choice("ACGT") for _ in range(CONTIG_LEN))
    ins = ref[P + 1:P + 1 + L] if duplicate else "".join(rng.choice("ACGT") for _ in range(L))
    alt = ref[:P + 1] + ins + ref[P + 1:]
    return name, ref, ins, alt, rng, L

def deletion_scenario(name, seed, repeat):
    rng = random.Random(seed)
    ref = "".join(rng.choice("ACGT") for _ in range(CONTIG_LEN))
    if repeat:
        ref = ref[:P + 1 + L] + ref[P + 1:P + 1 + L] + ref[P + 1 + 2 * L:]
    alt = ref[:P + 1] + ref[P + 1 + L:]
    return name, ref, ref[P + 1:P + 1 + L], alt, rng, -L

def align(read, hap_start, is_alt, ref, ins, shift):
    """Returns (ref_start, cigar) for a read taken from hap_start. shift is
    +L for an insertion, -L for a deletion."""
    if not is_alt:
        return hap_start, f"{len(read)}M"
    inserted = max(shift, 0)
    left_flank = P + 1 - hap_start                             # read bases before the indel
    right_flank = hap_start + len(read) - (P + 1 + inserted)   # read bases after it
    if left_flank >= FLANK_FOR_INSERTION and right_flank >= FLANK_FOR_INSERTION:
        middle = f"{L}I" if shift > 0 else f"{L}D"
        return hap_start, f"{left_flank}M{middle}{right_flank}M"
    if left_flank >= right_flank:
        # Anchor on the left flank and extend while the read matches the reference.
        start = hap_start
        matched = 0
        while matched < len(read) and start + matched < len(ref):
            if read[matched] != ref[start + matched]:
                ahead = sum(1 for k in range(1, 9) if matched + k < len(read) and start + matched + k < len(ref)
                            and read[matched + k] == ref[start + matched + k])
                if ahead < 7:
                    break
            matched += 1
        if matched == len(read):
            return start, f"{matched}M"
        return start, f"{matched}M{len(read) - matched}S"
    # Anchor on the right flank: its first base sits at reference P + 1, or
    # just past the deleted bases.
    first_right = len(read) - right_flank
    ref_pos = P + 1 + max(-shift, 0)
    begin = first_right
    while begin > 0 and ref_pos - 1 >= 0:
        if read[begin - 1] != ref[ref_pos - 1]:
            ahead = sum(1 for k in range(2, 10) if begin - k >= 0 and ref_pos - k >= 0 and read[begin - k] == ref[ref_pos - k])
            if ahead < 7:
                break
        begin -= 1
        ref_pos -= 1
    return ref_pos, (f"{begin}S" if begin else "") + f"{len(read) - begin}M"

def shifted_reads():
    """Header lines and reads for indels whose CIGAR placement differs from the query's."""
    rng = random.Random(15)
    header, reads = [], []
    # contig, bases around position P, query anchor offset, CIGAR event offset and operation, inserted bases.
    # Offsets count from P; the event starts at P + offset.
    cases = [
        ("shift_del", "CGAAATGAAGCTT", 2, 6, "D", "", True, True),
        ("shift_ins", "TCAGCAGTACGTT", 1, 3, "I", "CAG", True, True),
        ("shift_hom", "GCTTTTTGACGTC", 2, 1, "D", "", False, True),
        ("shift_nomd", "GCTTTTTGACGTC", 2, 1, "D", "", False, False),
        ("not_shift", "CGTCATGAAGCTT", 2, 6, "D", "", True, True),
    ]
    for name, site, event, size, operation, inserted, with_reference, with_md in cases:
        ref = "".join(rng.choice("ACGT") for _ in range(P)) + site
        ref += "".join(rng.choice("ACGT") for _ in range(CONTIG_LEN - len(ref)))
        at = P + event
        header.append(f"@SQ\tSN:{name}\tLN:{len(ref)}")
        for i in range(20):
            left = 50 + i
            start, right = at - left, 100 - left
            after = at + (size if operation == "D" else 0)
            sequence = ref[start:at] + inserted + ref[after:after + right]
            md = f"\tMD:Z:{left}^{ref[at:after]}{right}" if operation == "D" and with_md else ""
            reads.append(f"{name}_alt_{i}\t{16 if i % 2 else 0}\t{name}\t{start + 1}\t60\t"
                         f"{left}M{size}{operation}{right}M\t*\t0\t0\t{sequence}\t{'I' * len(sequence)}{md}")
            if with_reference:
                sequence = ref[start:start + 100]
                reads.append(f"{name}_ref_{i}\t{16 if i % 2 else 0}\t{name}\t{start + 1}\t60\t100M\t*\t0\t0\t"
                             f"{sequence}\t{'I' * len(sequence)}")
    return header, reads

def context_reads():
    """Header lines and reads for calls that depend on the bases around the site."""
    rng = random.Random(16)
    header, reads = [], []
    random_bases = lambda count: "".join(rng.choice("ACGT") for _ in range(count))
    unit = random_bases(36)
    # contig, bases from position P, event offset and size (negative for a deletion), inserted
    # bases, bases the read has in place of the reference right after the event, REF reads.
    # The bases before P are random but for those given first.
    cases = [
        ("delins", "ATCAAGGAA", "TTAAGAGAAGCAACATCTCC", -1, -9, "", "AC", True),
        ("long_dup", "", unit, 0, 36, unit, "", True),
        ("long_repeat", "", "CAG" * 15 + "TTC", 0, -3, "", "", True),
        ("neighbor", "GTGATG", "GCCAGCGTGGACAACCCCCACGTG", 3, 9, "AGCGTGGAC", "", True),
        ("other_gap", "TGCCAGGACGCAAACTCGCCG", "ATA" * 11 + "TCCC", -18, -5, "", "", True),
        ("hom_repeat", "TTT", "CAG" * 15 + "TTC", 0, -3, "", "", False),
    ]
    for name, before, site, event, size, inserted, replaced, with_reference in cases:
        ref = random_bases(P - len(before)) + before + site
        ref += random_bases(CONTIG_LEN - len(ref))
        header.append(f"@SQ\tSN:{name}\tLN:{len(ref)}")
        for i in range(20):
            left, at = 30 + i, P + event
            right = 150 - left - len(inserted)
            if name == "hom_repeat" and i == 0:
                at -= 2  # The gap two bases early, so that wrong bases align in the repeat.
            start, after = P + event - left, at + max(0, -size)
            sequence = ref[start:P + event] + inserted + replaced + ref[P + event + max(0, -size) + len(replaced):][:right - len(replaced)]
            aligned = at - start
            right = len(sequence) - aligned - len(inserted)
            # The MD tag: matches, mismatched reference bases and deleted ones.
            pairs = list(zip(sequence[:aligned], ref[start:at]))
            tail = list(zip(sequence[aligned + len(inserted):], ref[after:after + right]))
            md, run = "", 0
            for part, deleted in ((pairs, ref[at:after]), (tail, "")):
                for base, expected in part:
                    if base == expected:
                        run += 1
                    else:
                        md, run = md + f"{run}{expected}", 0
                if deleted:
                    md, run = md + f"{run}^{deleted}", 0
            reads.append(f"{name}_alt_{i}\t{16 if i % 2 else 0}\t{name}\t{start + 1}\t60\t{aligned}M{abs(size)}"
                         f"{'I' if size > 0 else 'D'}{right}M\t*\t0\t0\t{sequence}\t{'I' * len(sequence)}\tMD:Z:{md}{run}")
            if with_reference:
                sequence = ref[start:start + 150]
                reads.append(f"{name}_ref_{i}\t{16 if i % 2 else 0}\t{name}\t{start + 1}\t60\t150M\t*\t0\t0\t"
                             f"{sequence}\t{'I' * len(sequence)}\tMD:Z:150")
    return header, reads

def aligned_reads():
    """Header lines and reads whose CIGAR does not spell out the queried allele, aligned as BWA-MEM would."""
    rng = random.Random(17)
    header, reads = [], []
    random_bases = lambda count: "".join(rng.choice("ACGT") for _ in range(count))

    def add(name, label, start, cigar, sequence):
        index = len(reads)
        reads.append(f"{name}_{label}_{index}\t{16 if index % 2 else 0}\t{name}\t{start + 1}\t60\t{cigar}\t*\t0\t0\t"
                     f"{sequence}\t{'I' * len(sequence)}")

    # Substitutions of several bases, written as a deletion and an insertion. In
    # the second, the ALT copy also has a SNP (C>T) between the variant and the insertion.
    for name, before, site, alt, after, alt_after, first, middle, last in (
        ("block_sub", "GGGGTGAG", "AGAGTT", "TAGTAA", "CTGGACTT", "CTGGACTT", "1D", 4, "1I"),
        ("block_sub_snp", "CAAACGAT", "AAGGTCCG", "CTTCATAC", "TTCCAGCT", "TTTCAGCT", "7D", 4, "7I"),
    ):
        left, right = random_bases(P - len(before)) + before, random_bases(800)
        ref, haplotype = left + site + after + right, left + alt + alt_after + right
        header.append(f"@SQ\tSN:{name}\tLN:{len(ref)}")
        for i in range(20):
            start, inserted = P - 40 - i, int(last[:-1])
            add(name, "ref", start, "150M", ref[start:start + 150])
            add(name, "alt", start, f"{40 + i}M{first}{middle}M{last}{110 - i - middle - inserted}M",
                haplotype[start:start + 150])

    # A duplication that two reads spell out, and a third with a wrong first base. The
    # other reads start after that base, inside the first copy, so they are clipped there.
    unit = "AGACAATGTAGATTCAAGGAACTCCCCAAACGTTC"
    ref = random_bases(P) + "G" + unit + "T" + random_bases(800)
    header.append(f"@SQ\tSN:dup_error\tLN:{len(ref)}")
    for i in range(20):
        start = P - 60 - i
        add("dup_error", "ref", start, "150M", ref[start:start + 150])
        if i < 3:
            inserted = ("T" if i == 2 else "A") + unit[1:]
            sequence = ref[start:P + 1] + inserted + ref[P + 1:]
            add("dup_error", "alt", start, f"{61 + i}M{len(unit)}I{89 - i - len(unit)}M", sequence[:150])
        else:
            clip = 12 + i
            add("dup_error", "alt", P + 1, f"{clip}S{150 - clip}M", unit[-clip:] + ref[P + 1:P + 151 - clip])
    return header, reads

CALR = "GCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGG"
MIXTURES = {}  # Contig: REF and ALT at position 1001.

def spliced(position, cigar, edge, intron):
    """The placement of a read on a reference with an intron before position `edge`."""
    placed, at = "", position
    for length, op in re.findall(r"(\d+)(\D)", cigar):
        size = int(length)
        if op in "MD":
            if at < edge < at + size:
                length = f"{edge - at}{op}{intron}N{at + size - edge}"
            elif at == edge > position:
                length = f"{intron}N{length}"
            at += size
        placed += length + op
    return position + (intron if position >= edge else 0), placed


def mixture_reads(read_length=50, fragment=76):
    rng = random.Random(16)
    dna = lambda length: "".join(rng.choice("ACGT") for _ in range(length))
    header, reads = [], []
    for name in ("mix_deletion", "mix_insertion", "mix_duplication", "mix_shorter", "mix_longer", "mix_primers", "mix_too_long",
                 "mix_pooled", "mix_spliced", "spliced_ref"):
        ref = dna(P) + "G" + dna(CONTIG_LEN - P - 1)
        if name in ("mix_deletion", "mix_primers", "mix_pooled", "mix_spliced"):  # The CALR exon 9 deletion of the disease panel.
            ref, before, after = ref[:P] + CALR + ref[P + len(CALR):], CALR, "G"
        elif name == "mix_insertion":
            before, after = "G", "GTTCATCAGGTACCATTGCAGAACT"
        elif name == "mix_duplication":
            before, after = "G", ref[P:P + 13]
        elif name == "mix_too_long":  # No read spans a copy, so none can be told to be REF.
            before, after = "G", ref[P:P + 61]
        elif name == "spliced_ref":
            before = after = "G"
        elif name == "mix_shorter":
            before, after = ref[P:P + 30], "TA"
        else:
            before, after = ref[P:P + 2], "TACCATTGCAGAACTTGGCA"
        MIXTURES[name] = before, after
        edge = P + len(before) + 5
        intron = 200 if name in ("mix_spliced", "spliced_ref") else 0
        header.append(f"@SQ\tSN:{name}\tLN:{len(ref) + intron}")
        shared = 1 if before[0] == after[0] else 0
        left = P + shared                               # Bases before the change.
        gone, new = len(before) - shared, len(after) - shared
        alt = ref[:P] + after + ref[P + len(before):]
        for allele, haplotype, change in (("ref", ref, 0), ("alt", alt, new - gone))[:1 if name == "spliced_ref" else 2]:
            if name == "mix_primers":
                fragments = [(P - 30, P + len(CALR) + 15 + change)] * 8
            elif name == "mix_pooled":
                fragments = [(P - before_site, P + len(CALR) + after_site + change)
                             for before_site, after_site in ((20, 40), (35, 25), (42, 33), (28, 47), (24, 18)) for _ in range(8)]
            else:
                fragments = [(start, start + fragment) for start in range(P - 80, P + (len(after) if allele == "alt" else len(before)) + 5)]
            for number, (start, end) in enumerate(fragments):
                placed = []
                for first in (start, end - read_length):
                    bases, last = haplotype[first:first + read_length], first + read_length
                    before_change, after_change = left - first, last - left - new
                    # The last: within the added copy of a long duplication.
                    if allele == "ref" or before_change >= read_length or (before_change <= 0 and after_change <= 0):
                        position, cigar = first, f"{read_length}M"
                    elif before_change <= 0 and first >= left + new:
                        position, cigar = first - change, f"{read_length}M"
                    elif before_change >= 15 and after_change >= 15:
                        gaps = (f"{new}I" if new else "") + (f"{gone}D" if gone else "")
                        position, cigar = first, f"{before_change}M{gaps}{after_change}M"
                    elif before_change >= after_change:
                        position, cigar = first, f"{before_change}M{read_length - before_change}S"
                    else:
                        position, cigar = left + gone, f"{read_length - after_change}S{after_change}M"
                    near = P - 90 < position < P + 90
                    placed.append((*(spliced(position, cigar, edge, intron) if intron else (position, cigar)), bases, near))
                for mate, (position, cigar, bases, near) in enumerate(placed):
                    if near:
                        reads.append(f"{allele}{number}\t{147 if mate else 99}\t{name}\t{position + 1}\t60\t{cigar}\t=\t"
                                     f"{placed[1 - mate][0] + 1}\t{(start - end) if mate else end - start}\t{bases}\t{'I' * read_length}")
    return header, reads

def main():
    out = ["@HD\tVN:1.6\tSO:unsorted"]
    scenarios = [scenario("dup", 11, True), scenario("novel", 12, False),
                 deletion_scenario("del", 13, False), deletion_scenario("delrep", 14, True)]
    for name, ref, *_ in scenarios:
        out.append(f"@SQ\tSN:{name}\tLN:{len(ref)}")
    shifted_header, shifted = shifted_reads()
    context_header, context = context_reads()
    aligned_header, aligned = aligned_reads()
    mixture_header, mixture = mixture_reads()
    out += shifted_header + context_header + aligned_header + mixture_header
    out.extend(f"@SQ\tSN:{name}\tLN:1000" for name in ("delins_nearby", "delins_shifted_nearby", "long_ref_only"))
    out.append("@SQ\tSN:chr9\tLN:141213431")
    # A>AT at 100 requires the right flank for REF. For the shifted NOTCH1
    # deletion, only the MD tag supplies the deleted AG after filtering.
    out.extend([
        "anchor_end\t0\tchr9\t91\t60\t10M\t*\t0\t0\tCGTGCTGCTA\tIIIIIIIIII",
        "anchor_clip\t0\tchr9\t91\t60\t10M1S\t*\t0\t0\tCGTGCTGCTAT\tIIIIIIIIIII",
        "anchor_ref\t0\tchr9\t91\t60\t14M\t*\t0\t0\tCGTGCTGCTAGCTG\tIIIIIIIIIIIIII",
        "anchor_alt\t0\tchr9\t91\t60\t10M1I4M\t*\t0\t0\tCGTGCTGCTATGCTG\tIIIIIIIIIIIIIII",
        "anchor_low\t0\tchr9\t91\t60\t14M\t*\t0\t0\tCGTGCTGCTAGCTG\tIIIIIIIIII!III",
        "shifted_notch\t0\tchr9\t139390642\t60\t9M2D6M\t*\t0\t0\tTCACTCCAGTTTGCA\tIIIIIIIIIIIIIII\tMD:Z:9^AG6",
        "duplicate\t1024\tchr9\t139390651\t60\t2M\t*\t0\t0\tCC\tII",
        "secondary\t256\tchr9\t139390651\t60\t2M\t*\t0\t0\tCC\tII",
        "supplementary\t2048\tchr9\t139390651\t60\t2M\t*\t0\t0\tCC\tII",
        "low_mapq\t0\tchr9\t139390651\t5\t2M\t*\t0\t0\tCC\tII",
        "low_baseq\t0\tchr9\t139390651\t60\t2M\t*\t0\t0\tCC\t00",
    ])
    for name, ref, ins, alt, rng, shift in scenarios:
        truth = {"alt": 0, "ref": 0}
        for i in range(N):
            is_alt = rng.random() < ALT_FRACTION
            hap = alt if is_alt else ref
            # The last haplotype base that differs from the other allele.
            hap_end_of_site = P + 1 + (L if is_alt == (shift > 0) else 0)
            # Reads that overlap the site, from fully left of it to fully right of it.
            start = rng.randint(P - READ_LEN + 2, hap_end_of_site - 1)
            read = list(hap[start:start + READ_LEN])
            for k in range(len(read)):
                if rng.random() < 0.01:
                    read[k] = rng.choice([b for b in "ACGT" if b != read[k]])
            read = "".join(read)
            ref_start, cigar = align(read, start, is_alt, ref, ins, shift)
            flag = 16 if i % 2 else 0
            truth["alt" if is_alt else "ref"] += 1
            out.append(f"{name}_{'alt' if is_alt else 'ref'}_{i}\t{flag}\t{name}\t{ref_start + 1}\t60\t{cigar}\t*\t0\t0\t{read}\t{'I' * len(read)}")
        change = f"{ref[P]}>{ref[P]}{ins}" if shift > 0 else f"{ref[P]}{ins}>{ref[P]}"
        print(f"{name}: anchor {name}:{P + 1} {change}  reads alt={truth['alt']} ref={truth['ref']}")
    out += shifted + context + aligned + mixture
    for name, alleles in MIXTURES.items():
        print(f"{name}: {name}:{P + 1} {'>'.join(alleles)}")
    # Exact and shifted A>CC alleles remain identifiable despite an unrelated nearby gap.
    for contig, cigar, ref, alt in (
        ("delins_nearby", "10M1I6M1I14M", "GTAATGGTTAACATACCAATGGCCTTGTAC", "GTAATGGTTCCACATACGCAATGGCCTTGTAC"),
        ("delins_shifted_nearby", "7M1D6M1I16M", "TATACTACGACCCCCTCTGGGGCAGTTGCG", "TATACTAGCCCCCCCTCTGGGGCAGTTGCG"),
    ):
        out.append(f"{contig}_ref\t0\t{contig}\t91\t60\t30M\t*\t0\t0\t{ref}\t{'I' * len(ref)}")
        out.append(f"{contig}_alt\t0\t{contig}\t91\t60\t{cigar}\t*\t0\t0\t{alt}\t{'I' * len(alt)}")
        if contig == "delins_nearby":
            # The isolated nearby insertion cannot prove REF or ALT for A>CC.
            other = ref[:16] + "G" + ref[16:]
            out.append(f"delins_nearby_other\t0\t{contig}\t91\t60\t16M1I14M\t*\t0\t0\t{other}\t{'I' * len(other)}")
    # One read spells out the entire REF allele, with no known bases left to fit ALT.
    out.append(f"long_ref_only\t0\tlong_ref_only\t100\t60\t101M\t*\t0\t0\tA{'C' * 100}\t{'I' * 101}")
    open(sys.argv[1], "w").write("\n".join(out) + "\n")

main()
