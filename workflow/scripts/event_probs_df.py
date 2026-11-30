import sys
import pysam
import numpy as np
import pandas as pd

sys.stderr = open(snakemake.log[0], "w")

pd.set_option("display.max_columns", None)
pd.set_option("display.max_rows", 200)



def phred_to_prob(value: str) -> float:
    """PHRED-scaled probability -> linear probability. Missing -> NaN."""
    if value is None or value in (".", ""):
        return np.nan
    return 10.0 ** (-float(value) / 10.0)


def parse_info(info: str) -> dict:
    out = {}
    for item in info.split(";"):
        if "=" in item:
            key, val = item.split("=", 1)
            out[key] = val
        else:
            out[item] = True
    return out





records = []
sample_names: list[str] = []

with open(snakemake.input["calls"]) as handle:
    for line in handle:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            sample_names = line.rstrip("\n").split("\t")[9:]
            continue
        if line.startswith("#") or not line.strip():
            continue

        parts = line.rstrip("\n").split("\t")
        if len(parts) < 8:
            continue
        chrom, pos, _id, ref, alt, _qual, _filter, info = parts[:8]
        fmt = parts[8].split(":") if len(parts) > 8 else []
        event_probs = parse_info(info)

        prob_event = phred_to_prob(event_probs.get("PROB_PRESENT"))
        prob_absent = phred_to_prob(event_probs.get("PROB_ABSENT"))
        prob_artifact = phred_to_prob(event_probs.get("PROB_ARTIFACT"))

        if np.isnan(prob_event):
            print(f"no PROB_PRESENT at {chrom}:{pos}, skipped", file=sys.stderr)
            continue
        c_to_t = ref == "C" and alt == "T"
        row = {
            "chromosome": chrom,
            "position": int(pos),
            "ref": ref,
            "alt": alt,
            "c_to_t": c_to_t,
            "prob_present": float(np.clip(prob_event, 0.0, 1.0)),
            "prob_absent": prob_absent,
            "prob_artifact": prob_artifact,
        }

        af_i = fmt.index("AF") if "AF" in fmt else None
        afs = []
        for name, sample_field in zip(sample_names, parts[9:]):
            af_val = np.nan
            if af_i is not None:
                values = sample_field.split(":")
                if af_i < len(values):
                    try:
                        af_val = float(values[af_i])
                    except ValueError:
                        af_val = np.nan
            # row[f"af_{name}"] = af_val
            afs.append(af_val)
        row["af_mean"] = float(np.nanmean(afs)) if afs else np.nan
        records.append(row)

df = pd.DataFrame.from_records(records)





df["significant"] = np.maximum(
    df["prob_present"], df["prob_absent"] + df["prob_artifact"]
) >= (1 - float(snakemake.params["alpha"]))


df = df.sort_values(["chromosome", "position"]).reset_index(drop=True)



# CpG context: the candidates carry the position of the C of a CpG. On the reverse strand the conversion shows up as G>A at the G, one position further.
cpg_vcf = pysam.VariantFile(snakemake.input["cg_candidates"])
cpg_positions = {(record.chrom, record.pos) for record in cpg_vcf}
on_c = [(c, p) in cpg_positions for c, p in zip(df["chromosome"], df["position"])]
on_g = [(c, p - 1) in cpg_positions for c, p in zip(df["chromosome"], df["position"])]
df["cpg"] = ((df["ref"] == "C") & on_c) | ((df["ref"] == "G") & on_g)


# Sampled positions without a known variant (rule sample_negative_candidates): every call there is a false positive
with pysam.VariantFile(snakemake.input["negatives"]) as negatives:
    negative_sites = {(r.chrom, r.pos, r.ref, r.alts[0]) for r in negatives}
df["negative"] = [
    (c, p, r, a) in negative_sites
    for c, p, r, a in zip(df["chromosome"], df["position"], df["ref"], df["alt"])
]


df.to_parquet(snakemake.output[0], engine="pyarrow", compression="snappy")
df.to_csv(snakemake.output[1], sep="\t", index=False)
