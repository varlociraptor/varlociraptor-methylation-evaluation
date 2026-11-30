import sys

import numpy as np
import pysam

sys.stderr = open(snakemake.log[0], "w")

# Random C/G positions without a known variant (true negatives). A C is listed as C>T, a G as G>A (the conversion of
# the C on the reverse strand). CpG: C followed by G, or G preceded by C.
chrom = snakemake.params["chromosome"]
per_group = snakemake.params["per_group"]
rng = np.random.default_rng(snakemake.params["seed"])

with pysam.FastaFile(snakemake.input["fasta"]) as fasta:
    seq = np.frombuffer(fasta.fetch(chrom).upper().encode(), dtype=np.uint8)
is_c, is_g = seq == ord("C"), seq == ord("G")
next_g = np.append(is_g[1:], False)
prev_c = np.insert(is_c[:-1], 0, False)

# Exclude every position covered by a known variant (reference allele span)
known = np.zeros(len(seq), dtype=bool)
with pysam.VariantFile(snakemake.input["truth"]) as truth:
    for record in truth:
        if record.chrom == chrom:
            known[record.start : record.start + len(record.ref)] = True

groups = {
    "CpG": (is_c & next_g) | (is_g & prev_c),
    "non-CpG": (is_c & ~next_g) | (is_g & ~prev_c),
}
records = []
for name, mask in groups.items():
    # Transform the boolean mask with all positions to a list of real positions without a known variant ([F, T, F, T, T] > [1, 3, 4])
    candidates = np.flatnonzero(mask & ~known)
    chosen = rng.choice(candidates, size=min(per_group, len(candidates)), replace=False)
    records.extend(chosen.tolist())

header = pysam.VariantHeader()
header.contigs.add(chrom, length=len(seq))
with pysam.VariantFile(snakemake.output[0], "wb", header=header) as out:
    for start in sorted(records):
        ref = chr(seq[start])
        alt = "T" if ref == "C" else "A"
        out.write(out.new_record(contig=chrom, start=start, alleles=(ref, alt)))
