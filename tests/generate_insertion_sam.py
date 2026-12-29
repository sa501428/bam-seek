"""Writes tests/data/insertion_clips.sam: reads around a 49 bp insertion,
aligned the way a short-read aligner would. A read gets the insertion in its
CIGAR only when both flanks are long; otherwise it is soft-clipped where it
stops matching the reference. Bases carry 1% sequencing errors, which the
aligner model tolerates when the read keeps matching after them.
Two contigs, each with 25% ALT reads:
  dup   - the inserted bases duplicate the next 49 reference bases
  novel - the inserted bases are unrelated to the reference
Each read's name records its true allele: <contig>_<alt|ref>_<n>.
Usage: python3 tests/generate_insertion_sam.py tests/data/insertion_clips.sam"""
import random, sys

L, P, CONTIG_LEN, READ_LEN, N, ALT_FRACTION = 49, 1000, 1600, 150, 120, 0.25
FLANK_FOR_INSERTION = 50

def scenario(name, seed, duplicate):
    rng = random.Random(seed)
    ref = "".join(rng.choice("ACGT") for _ in range(CONTIG_LEN))
    ins = ref[P + 1:P + 1 + L] if duplicate else "".join(rng.choice("ACGT") for _ in range(L))
    alt = ref[:P + 1] + ins + ref[P + 1:]
    return name, ref, ins, alt, rng

def align(read, hap_start, is_alt, ref, ins):
    """Returns (ref_start, cigar) for a read taken from hap_start."""
    if not is_alt:
        return hap_start, f"{len(read)}M"
    left_flank = P + 1 - hap_start                      # read bases before the inserted segment
    right_flank = hap_start + len(read) - (P + 1 + L)   # read bases after it
    if left_flank >= FLANK_FOR_INSERTION and right_flank >= FLANK_FOR_INSERTION:
        return hap_start, f"{left_flank}M{L}I{right_flank}M"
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
    # Anchor on the right flank: its first base sits at reference P + 1.
    first_right = len(read) - right_flank
    ref_pos = P + 1
    begin = first_right
    while begin > 0 and ref_pos - 1 >= 0:
        if read[begin - 1] != ref[ref_pos - 1]:
            ahead = sum(1 for k in range(2, 10) if begin - k >= 0 and ref_pos - k >= 0 and read[begin - k] == ref[ref_pos - k])
            if ahead < 7:
                break
        begin -= 1
        ref_pos -= 1
    return ref_pos, (f"{begin}S" if begin else "") + f"{len(read) - begin}M"

def main():
    out = ["@HD\tVN:1.6\tSO:unsorted"]
    scenarios = [scenario("dup", 11, True), scenario("novel", 12, False)]
    for name, ref, *_ in scenarios:
        out.append(f"@SQ\tSN:{name}\tLN:{len(ref)}")
    for name, ref, ins, alt, rng in scenarios:
        truth = {"alt": 0, "ref": 0}
        for i in range(N):
            is_alt = rng.random() < ALT_FRACTION
            hap = alt if is_alt else ref
            hap_end_of_site = P + 1 + (L if is_alt else 0)
            # Reads that overlap the site, from fully left of it to fully right of it.
            start = rng.randint(P - READ_LEN + 2, hap_end_of_site - 1)
            read = list(hap[start:start + READ_LEN])
            for k in range(len(read)):
                if rng.random() < 0.01:
                    read[k] = rng.choice([b for b in "ACGT" if b != read[k]])
            read = "".join(read)
            ref_start, cigar = align(read, start, is_alt, ref, ins)
            flag = 16 if i % 2 else 0
            truth["alt" if is_alt else "ref"] += 1
            out.append(f"{name}_{'alt' if is_alt else 'ref'}_{i}\t{flag}\t{name}\t{ref_start + 1}\t60\t{cigar}\t*\t0\t0\t{read}\t{'I' * len(read)}")
        print(f"{name}: anchor {name}:{P + 1} {ref[P]}>{ref[P]}{ins}  reads alt={truth['alt']} ref={truth['ref']}")
    open(sys.argv[1], "w").write("\n".join(out) + "\n")

main()
