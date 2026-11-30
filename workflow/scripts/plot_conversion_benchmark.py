import sys

import altair as alt
import pandas as pd

sys.stderr = open(snakemake.log[0], "w")

alt.data_transformers.disable_max_rows()

# Input key -> method (legend label)
INPUTS = {
    "untreated": "Untreated",
    "emseq": "EMSeq: naive model",
    "emseq_with": "EMSeq: conversion-aware model",
    "methylseq": "MethylSeq: naive model",
    "methylseq_with": "MethylSeq: conversion-aware model",
}
# Colorblind-safe palette (#D81B60, #1E88E5, #FFC107): one hue per data type, light = naive, full = conversion-aware
METHOD_COLORS = dict(zip(INPUTS.values(), ["#FFC107", "#EC8DB0", "#D81B60", "#8FC4F2", "#1E88E5"]))
# SNVs whose alleles are both unchanged by the conversion (no C/G allele turns into another allele on either strand)
UNAFFECTED = ["A>T", "T>A", "C>A", "G>T"]
AFFECTED = ["A>C", "T>G", "C>G", "G>C", "A>G", "T>C"]
# Group -> axis label lines: substitution(s), which sites, why they are examined
GROUP_LABELS = {
    "negative CpG": ["C>T, G>A", "non-variant CpG", "conversion creates false calls"],
    "negative non-CpG": ["C>T, G>A", "non-variant non-CpG", "conversion creates false calls"],
    "conversion": ["C>T, G>A", "GIAB variants", "conversion mimics the variant"],
    "affected": [", ".join(AFFECTED), "GIAB variants", "conversion hides the variant"],
    "unaffected": [", ".join(UNAFFECTED), "GIAB variants", "no conversion effect"],
}
LABEL_EXPR = " : ".join(
    [f"datum.value == '{group}' ? {lines}" for group, lines in GROUP_LABELS.items()] + ["datum.label"]
)
SITE = ["chromosome", "position", "ref", "alt"]


def variant_group(df: pd.DataFrame) -> pd.Series:
    """Variant group of each SNV; indels, MNVs, "*" and N alleles get None."""
    snv = df["ref"].isin(list("ACGT")) & df["alt"].isin(list("ACGT"))
    substitution = df["ref"] + ">" + df["alt"]
    conversion = substitution.isin(["C>T", "G>A"])
    group = pd.Series(None, index=df.index, dtype=object)
    group[snv & substitution.isin(UNAFFECTED)] = "unaffected"
    group[snv & substitution.isin(AFFECTED)] = "affected"
    group[snv & conversion] = "conversion"
    return group


alpha = snakemake.params["alpha"]
methods = list(METHOD_COLORS)

dfs = []
for key, method in INPUTS.items():
    df = pd.read_parquet(
        snakemake.input[key], columns=SITE + ["prob_present", "negative"]
    )
    df["method"] = method
    df["group"] = variant_group(df)
    dfs.append(df[df["group"].notna()])
df = pd.concat(dfs, ignore_index=True)
# Varlociraptor writes no record for a candidate without usable reads in a sample. To compare all methods on the same sites, every site with a record in any method counts for every method; a missing record counts as not called.
sites = df.drop_duplicates(SITE)[SITE + ["negative", "group"]]
df = sites.merge(pd.DataFrame({"method": methods}), how="cross").merge(
    df[SITE + ["method", "prob_present"]], on=SITE + ["method"], how="left"
)
df["called"] = df["prob_present"].fillna(0) >= 1 - alpha
# Positions without a known variant (false positive analysis) get their own groups by CpG context
is_negative = df["negative"].notna()
df["metric"] = is_negative.map({True: "False positive rate", False: "Sensitivity"})
df.loc[is_negative, "group"] = "negative " + df.loc[is_negative, "negative"]

bars = (
    df.groupby(["metric", "group", "method"])
    .agg(called=("called", "mean"), n=("called", "size"))
    .reset_index()
)

chart = (
    alt.Chart(bars)
    .mark_bar()
    .encode(
        x=alt.X(
            "group:N",
            title=None,
            sort=list(GROUP_LABELS),
            axis=alt.Axis(labelAngle=0, labelLimit=0, labelExpr=LABEL_EXPR),
        ),
        xOffset=alt.XOffset("method:N", sort=methods),
        y=alt.Y(
            "called:Q",
            title=f"Fraction with P(present) ≥ {1 - alpha:g}",
            axis=alt.Axis(format="%"),
            scale=alt.Scale(domain=[0, 1]),
        ),
        color=alt.Color(
            "method:N",
            title="Method",
            scale=alt.Scale(domain=methods, range=list(METHOD_COLORS.values())),
            legend=alt.Legend(labelLimit=0),
        ),
    )
    .properties(
        width=900,
        height=250,
        title={
            "text": "Called sites per variant group",
        },
    )
)
chart.save(snakemake.output[0], embed_options={"actions": False})
