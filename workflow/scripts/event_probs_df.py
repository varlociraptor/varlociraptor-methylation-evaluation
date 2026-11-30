import sys

import pandas as pd
import pysam

sys.stderr = open(snakemake.log[0], "w")


rows = []
with pysam.VariantFile(snakemake.input[0]) as calls:
    for record in calls:
        phred = record.info["PROB_PRESENT"][0]
        if phred is None:
            continue
        rows.append(
            {
                "chromosome": record.chrom,
                "position": record.pos,
                "ref": record.ref,
                "alt": record.alts[0],
                "prob_present": 10 ** (-phred / 10),
                # Non-GIAB sites
                "negative": record.id.removeprefix("negative_") if record.id else None,
            }
        )
df = pd.DataFrame(rows)

# Overlapping scatter slices can call the same site twice; keep the most confident call
df = df.sort_values("prob_present").drop_duplicates(["chromosome", "position", "ref", "alt"], keep="last").sort_values(["chromosome", "position", "ref", "alt"])

df.to_parquet(snakemake.output[0], index=False)
