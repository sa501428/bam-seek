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
The chr9 records cover an insertion boundary and a shifted panel deletion.
The final synthetic cases exercise nearby unrelated gaps and a missing ALT fit.
Usage: python3 tests/generate_indel_sam.py tests/data/indel_clips.sam"""
import random, sys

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

def main():
    out = ["@HD\tVN:1.6\tSO:unsorted"]
    scenarios = [scenario("dup", 11, True), scenario("novel", 12, False),
                 deletion_scenario("del", 13, False), deletion_scenario("delrep", 14, True)]
    for name, ref, *_ in scenarios:
        out.append(f"@SQ\tSN:{name}\tLN:{len(ref)}")
    shifted_header, shifted = shifted_reads()
    out += shifted_header
    out.extend(f"@SQ\tSN:{name}\tLN:1000" for name in ("delins_nearby", "delins_shifted_nearby", "long_ref_only"))
    out.append("@SQ\tSN:chr9\tLN:141213431")
    # A>AT at 100 requires the right flank for REF. For the shifted NOTCH1
    # deletion, only the MD tag supplies the deleted AG after filtering.
    out.extend([
        "anchor_end\t0\tchr9\t97\t60\t4M\t*\t0\t0\tAAAA\tIIII",
        "anchor_clip\t0\tchr9\t97\t60\t4M1S\t*\t0\t0\tAAAAT\tIIIII",
        "anchor_ref\t0\tchr9\t97\t60\t5M\t*\t0\t0\tAAAAA\tIIIII",
        "anchor_alt\t0\tchr9\t97\t60\t4M1I1M\t*\t0\t0\tAAAATA\tIIIIII",
        "anchor_low\t0\tchr9\t97\t60\t5M\t*\t0\t0\tAAAAA\tIIII!",
        "shifted_notch\t0\tchr9\t139390648\t60\t3M2D3M\t*\t0\t0\tCAGTTT\tIIIIII\tMD:Z:3^AG3",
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
    out += shifted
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
