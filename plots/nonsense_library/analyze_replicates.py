from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt


# --------------------------------------------------
# Find all enrichment files
# --------------------------------------------------

files = sorted(Path(".").glob("*_enrichment.csv"))

if len(files) < 2:
    raise ValueError(
        "Need at least 2 enrichment files."
    )

print("\nFound enrichment files:")

for f in files:
    print(f.name)


# --------------------------------------------------
# Load data
# --------------------------------------------------

data = {}

for f in files:

    sample = f.stem.replace(
        "_enrichment",
        ""
    )

    df = pd.read_csv(f)

    df["SGCA_pos"] = df["AA"] + 237

    data[sample] = df


# --------------------------------------------------
# Individual replicate plots
# --------------------------------------------------

print("\nGenerating individual plots...")

for sample, df in data.items():

    plt.figure(figsize=(12,4))

    plt.plot(
        df["SGCA_pos"],
        df["log2FC"],
        linewidth=2
    )

    plt.axhline(
        0,
        linestyle="--"
    )

    plt.xlabel("SGCA residue")

    plt.ylabel("log2(High/Low)")

    plt.title(
        f"{sample} nonsense enrichment"
    )

    plt.xlim(238,387)

    plt.tight_layout()

    outfile = (
        f"{sample}_SGCA_p238_p387.png"
    )

    plt.savefig(
        outfile,
        dpi=300
    )

    plt.close()

    print(outfile)


# --------------------------------------------------
# Overlay plot
# --------------------------------------------------

print("\nGenerating overlay plot...")

plt.figure(figsize=(12,4))

for sample, df in data.items():

    plt.plot(
        df["SGCA_pos"],
        df["log2FC"],
        linewidth=2,
        label=sample
    )

plt.axhline(
    0,
    linestyle="--"
)

plt.xlabel("SGCA residue")

plt.ylabel("log2(High/Low)")

plt.xlim(238,387)

plt.legend()

plt.tight_layout()

plt.savefig(
    "all_replicates_overlay.png",
    dpi=300
)

plt.close()

print("all_replicates_overlay.png")


# --------------------------------------------------
# Correlation matrix
# --------------------------------------------------

print("\nCalculating correlations...")

merged = None

for sample, df in data.items():

    tmp = df[
        ["AA", "log2FC"]
    ].rename(
        columns={
            "log2FC": sample
        }
    )

    if merged is None:

        merged = tmp

    else:

        merged = merged.merge(
            tmp,
            on="AA"
        )

corr = merged.drop(
    columns=["AA"]
).corr()

print("\nCorrelation matrix:")

print(corr)

corr.to_csv(
    "replicate_correlation_matrix.csv"
)

print(
    "\nSaved: replicate_correlation_matrix.csv"
)

# --------------------------------------------------
# Combined nonsense scores table
# --------------------------------------------------

out_df = merged.copy()

out_df.insert(
    0,
    "SGCA_pos",
    out_df["AA"] + 237
)

out_df.insert(
    1,
    "Library_AA",
    out_df["AA"]
)

out_df.drop(
    columns=["AA"],
    inplace=True
)

sample_cols = list(data.keys())

out_df["Mean"] = out_df[
    sample_cols
].mean(axis=1)

out_df["SD"] = out_df[
    sample_cols
].std(axis=1)

out_df.to_csv(
    "SGCA_p238_p387_nonsense_scores.csv",
    index=False
)

print(
    "\nSaved: SGCA_p238_p387_nonsense_scores.csv"
)

# --------------------------------------------------
# Pairwise scatter plots
# --------------------------------------------------

samples = list(data.keys())

for i in range(len(samples)):

    for j in range(i+1, len(samples)):

        s1 = samples[i]
        s2 = samples[j]

        r = corr.loc[s1, s2]

        plt.figure(figsize=(5,5))

        plt.scatter(
            merged[s1],
            merged[s2],
            s=20
        )

        plt.xlabel(s1)

        plt.ylabel(s2)

        plt.title(
            f"r = {r:.3f}"
        )

        plt.tight_layout()

        outfile = (
            f"{s1}_vs_{s2}_correlation.png"
        )

        plt.savefig(
            outfile,
            dpi=300
        )

        plt.close()

        print(outfile)


print("\nDone.")
