import pandas as pd
from pathlib import Path
from functools import reduce
import altair as alt
import polars as pl
import sys

# sys.stderr = open(snakemake.log[0], "w")

# Sicherheitsnetz: das Facet-Grid ist Methoden x Panels x Bins gross und reisst
# Altairs Default-Limit von 5000 Zeilen, sobald mehr Methoden oder feinere Bins
# dazukommen.
alt.data_transformers.disable_max_rows()

pl.Config.set_tbl_rows(-1)  # show all rows
pl.Config.set_tbl_cols(-1)  # show all columns
pd.set_option("display.max_rows", None)
pd.set_option("display.max_columns", None)
files = snakemake.input

name_to_method = {
    "MethylSeq_HG002_LAB01_REP01": "MethylSeq",
    "MethylSeq_HG002_LAB01_REP01_with": "MethylSeq with conversion",
    "EMSeq_HG002_LAB01_REP01": "EMSeq",
    "EMSeq_HG002_LAB01_REP01_with": "EMSeq with conversion",
    # "MethylSeq_HG002_LAB01_REP01_no_prior": "MethylSeq no Prior",
    # "EMSeq_HG002_LAB01_REP01_no_prior": "EMSeq no Prior",
    # "ceta_multi": "Common",
    # "conversion_multi_all": "Common all",
    # "conversion_multi_all_with": "Common all with conversion",

    # "conversion_multi_emseq_untreated": "Common emseq untreated",
    # "conversion_multi_emseq_methylseq": "Common emseq methylseq",
    # "ceta_multi_untr": "Common untreated",
    # "ceta_multi_no_untreated": "Common no untreated",
    "untreated": "Untreated",
    # "untreated_with": "Untreated with conversion",
    # "untreated_no_prior": "Untreated no Prior",
}


colorblind_safe_palette = [
    "#76EEC6",
    "#458B74",
    "#836FFF",
    # "#14F8CE",
    # "#26FAEC",
    "#473C8B",
    # "#E05387",
    # "#386791",
    "#1E90FF",
    # "#B89B46",
    "#104E8B",
]
dfs = []

for f in files:
    method = name_to_method.get(Path(f).parts[-3], "Unknown")

    # Load parquet
    df = pl.scan_parquet(f)
    df = df.with_columns(pl.lit(method).alias("method"))
    dfs.append(df)

df = pl.concat(dfs)

bases = ["A", "C", "G", "T"]
# Die 12 SNV-Substitutionen, dazu drei Sammel-Panels fuer die laengeren Varianten.
# Bei 3 Spalten bilden Insertion/Deletion/MNV damit genau die letzte Zeile.
substitutions = [f"{ref}>{alt}" for ref in bases for alt in bases if ref != alt]
variant_classes = substitutions + ["Insertion", "Deletion", "MNV"]

bin_size = 20
intervals = [i / bin_size for i in range(bin_size)]
interval_labels = ["no coverage"] + [
    f"{i/ bin_size} - {(i+1)/ bin_size}" for i in range(bin_size)
]

df = df.with_columns(
    pl.col("prob_present")
    .cut(intervals, labels=interval_labels, left_closed=True)
    .alias("prob_present_bin"),
    pl.col("prob_absent")
    .cut(intervals, labels=interval_labels, left_closed=True)
    .alias("prob_absent_bin"),
    pl.col("prob_artifact")
    .cut(intervals, labels=interval_labels, left_closed=True)
    .alias("prob_artifact_bin"),
    # SNVs bekommen ihr eigenes Panel je Basenwechsel, laengere Varianten werden
    # pro Klasse zusammengefasst. "*" (Allel faellt einer ueberlappenden Deletion
    # zum Opfer) und Records mit ref="N" bleiben null und damit aussen vor.
    pl.when(pl.col("alt") == "*")
    .then(pl.lit(None, dtype=pl.String))
    .when(
        pl.col("ref").is_in(bases)
        & pl.col("alt").is_in(bases)
        & (pl.col("ref") != pl.col("alt"))
    )
    .then(pl.concat_str([pl.col("ref"), pl.lit(">"), pl.col("alt")]))
    .when(pl.col("alt").str.len_chars() > pl.col("ref").str.len_chars())
    .then(pl.lit("Insertion"))
    .when(pl.col("ref").str.len_chars() > pl.col("alt").str.len_chars())
    .then(pl.lit("Deletion"))
    .when(pl.col("ref").str.len_chars() > 1)
    .then(pl.lit("MNV"))
    .alias("variant_class"),
)
# Erste Facet-Reihe: alle drei Wahrscheinlichkeiten ueber saemtliche Varianten
# zusammen. Darunter je Varianten-Klasse ein prob_present-Panel.
overall_panels = {
    category: f"prob_{category} (all variants)"
    for category in ["present", "absent", "artifact"]
}
panels = list(overall_panels.values()) + variant_classes

parts = [
    df.group_by(["method", f"prob_{category}_bin"])
    .len()
    .select(
        "method",
        pl.lit(panel).alias("panel"),
        pl.col(f"prob_{category}_bin").cast(pl.String).alias("bin"),
        pl.col("len").alias("count"),
    )
    for category, panel in overall_panels.items()
]
parts.append(
    df.filter(pl.col("variant_class").is_not_null())
    .group_by(["method", "prob_present_bin", "variant_class"])
    .len()
    .select(
        "method",
        pl.col("variant_class").alias("panel"),
        pl.col("prob_present_bin").cast(pl.String).alias("bin"),
        pl.col("len").alias("count"),
    )
)
counts = pl.concat(parts).collect()

# Vollstaendiges Gitter, damit fehlende Kombinationen als 0 gezeichnet werden und
# die Linien keine Luecken bekommen.
full_grid = (
    pl.DataFrame({"method": list(name_to_method.values())})
    .join(pl.DataFrame({"panel": panels}), how="cross")
    .join(pl.DataFrame({"bin": interval_labels}), how="cross")
)

plot_df = (
    full_grid.join(counts, on=["method", "panel", "bin"], how="left")
    .with_columns(pl.col("count").fill_null(0))
    # Anteile statt absoluter Counts: jede Linie summiert sich innerhalb ihres
    # Panels ueber alle Bins zu 1. Der Nenner haengt jetzt an nichts Interaktivem
    # mehr, deshalb reicht die Berechnung hier in polars.
    .with_columns(total=pl.col("count").sum().over(["method", "panel"]))
    .with_columns(
        fraction=pl.when(pl.col("total") > 0)
        .then(pl.col("count") / pl.col("total"))
        .otherwise(0.0)
    )
    .to_pandas()
)
print(f"Plot-Daten: {len(plot_df)} Zeilen, {len(panels)} Panels")

method_select = alt.selection_point(fields=["method"], bind="legend")

tooltip = [
    alt.Tooltip("method:N", title="Method"),
    alt.Tooltip("panel:N", title="Panel"),
    alt.Tooltip("bin:N", title="Bin"),
    alt.Tooltip("fraction:Q", title="Fraction", format=".2%"),
    alt.Tooltip("count:Q", title="Count", format=","),
]

base = alt.Chart(plot_df)
base_line = base.transform_filter(alt.datum.bin != "no coverage")

points = base_line.mark_point(size=15, filled=True).encode(
    x=alt.X(
        "bin:N",
        title=None,
        scale=alt.Scale(domain=interval_labels),
        axis=alt.Axis(labelAngle=-45),
    ),
    y=alt.Y(
        "fraction:Q",
        title="Fraction of sites",
        axis=alt.Axis(format="%"),
    ),
    color=alt.Color(
        "method:N",
        title="Method",
        scale=alt.Scale(range=colorblind_safe_palette),
        legend=alt.Legend(labelLimit=0),
    ),
    opacity=alt.condition(method_select, alt.value(1), alt.value(0)),
)



# points_no_cov = (
#     base.transform_filter(alt.datum.bin == "no coverage")
#     .mark_point(size=15, filled=True, shape="circle")
#     .encode(
#         x=alt.X("bin:N", scale=alt.Scale(domain=interval_labels)),
#         y=alt.Y("fraction:Q"),
#         color=alt.Color("method:N", scale=alt.Scale(range=colorblind_safe_palette)),
#         opacity=alt.condition(method_select, alt.value(1), alt.value(0.1)),
#         tooltip=tooltip,
#     )
# )

# Da jedes Panel auf Anteile normiert ist, ist eine gemeinsame y-Achse sinnvoll --
# sonst waeren die Panels optisch nicht vergleichbar.
chart = (
    (points)
    .properties(width=300, height=200)
    .facet(facet=alt.Facet("panel:N", title=None, sort=panels), columns=3)
    .resolve_scale(y="shared")
    .add_params(method_select)
    .properties(
        title=alt.TitleParams(
            text="Distribution of the varlociraptor event probabilities",
            subtitle=(
                "Erste Reihe: alle Varianten. "
                "Darunter prob_present je Varianten-Klasse."
            ),
        )
    )
)

print("Charts created, saving...")

chart.save(snakemake.output[0], embed_options={"actions": False})
