import sys

import numpy as np
import pysam

sys.stderr = open(snakemake.log[0], "w")

# Candidate set: the known variants plus random C/G positions without a known variant (true negatives), per_group each at CpG and non-CpG positions. The negatives carry their group as ID ("negative_CpG", "negative_non-CpG")
chrom = snakemake.params["chromosome"]
rng = np.random.default_rng(snakemake.params["seed"])

with pysam.FastaFile(snakemake.input["fasta"]) as fasta:
    seq = fasta.fetch(chrom).upper()

# Known variants: kept as candidates. Every position they cover (the reference allele) must not be sampled.
known_sites = []
known = set()
with pysam.VariantFile(snakemake.input["truth"]) as truth:
    for record in truth:
        known_sites.append((record.start, record.alleles, None))
        known.update(range(record.start, record.stop))

# Sort every C and G without a known variant into CpG and non-CpG.
# CpG: a C followed by a G, or a G preceded by a C.
cpg, non_cpg = [], []
for pos, base in enumerate(seq):
    if base not in ("C", "G") or pos in known:
        continue
    if (base == "C" and seq[pos + 1 : pos + 2] == "G") or (base == "G" and seq[pos - 1 : pos] == "C"):
        cpg.append(pos)
    else:
        non_cpg.append(pos)

# Draw per_group positions of each group
negative_sites = []
for group, positions in [("negative_CpG", cpg), ("negative_non-CpG", non_cpg)]:
    for pos in rng.choice(positions, size=snakemake.params["per_group"], replace=False):
        ref = seq[pos]
        alt = "T" if ref == "C" else "A"
        negative_sites.append((int(pos), (ref, alt), group))

# Write all candidates as sites-only BCF (no samples), sorted by position
header = pysam.VariantHeader()
header.contigs.add(chrom, length=len(seq))
with pysam.VariantFile(snakemake.output[0], "wb", header=header) as out:
    for start, alleles, site_id in sorted(known_sites + negative_sites):
        out.write(out.new_record(contig=chrom, start=start, alleles=alleles, id=site_id))
