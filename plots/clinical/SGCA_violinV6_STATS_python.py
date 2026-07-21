
##############################################################################
# SGCA_V6_STATS_REPRODUCIBLE.py
#
# Automatic statistics + plotting pipeline
#
# Requirements:
#
# pip install scipy statsmodels scikit-posthocs openpyxl
#
##############################################################################

from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import (
    kruskal,
    mannwhitneyu
)

import scikit_posthocs as sp

from statsmodels.stats.multitest import (
    multipletests
)

##############################################################################
# INPUT
##############################################################################

xlsx = "Clinical_data.xlsx"

df = pd.read_excel(xlsx)

out = Path("SGCA_V6_STATS_REPRODUCIBLE")

out.mkdir(exist_ok=True)

##############################################################################
# VARIABLES
##############################################################################

score = "Combined SMuRF Score"

gender = "Gender"

onset = "Onset_age_years"

sevcol = [
    c for c in df.columns
    if str(c).startswith("Disease severity(")
][0]

strength_col = [
    c for c in df.columns
    if "muscle strength" in str(c).lower()
][0]

##############################################################################
# DURATIONS
##############################################################################

df["SeverityDuration"] = (
    pd.to_numeric(
        df["Disease severity_evaluation age"],
        errors="coerce"
    )
    -
    pd.to_numeric(
        df[onset],
        errors="coerce"
    )
)

df["StrengthDuration"] = (
    pd.to_numeric(
        df["Muscle strength_evaluation age"],
        errors="coerce"
    )
    -
    pd.to_numeric(
        df[onset],
        errors="coerce"
    )
)

df["MRIDuration"] = (
    pd.to_numeric(
        df["MRI_age"],
        errors="coerce"
    )
    -
    pd.to_numeric(
        df[onset],
        errors="coerce"
    )
)

df["CKDuration"] = (
    pd.to_numeric(
        df["CK level_evaluation age"],
        errors="coerce"
    )
    -
    pd.to_numeric(
        df[onset],
        errors="coerce"
    )
)

##############################################################################
# RESULTS STORAGE
##############################################################################

stats_results = []

##############################################################################
# STATISTICS
##############################################################################

def p_to_stars(p):

    if pd.isna(p):
        return "NA"

    if p < 1e-4:
        return "****"

    if p < 1e-3:
        return "***"

    if p < 1e-2:
        return "**"

    if p < 0.05:
        return "*"

    return "ns"


def save_stats_result(
    figure,
    test,
    statistic,
    p
):

    stats_results.append(
        {
            "Figure": figure,
            "Test": test,
            "Statistic": statistic,
            "P": p
        }
    )


def run_kw_dunn(groups):

    data = []

    for g in groups:

        vals = pd.to_numeric(
            df.loc[g, score],
            errors="coerce"
        ).dropna()

        data.append(vals)

    kw_stat, kw_p = kruskal(*data)

    all_values = []
    all_groups = []

    for i, vals in enumerate(data):

        all_values.extend(
            vals.tolist()
        )

        all_groups.extend(
            [i] * len(vals)
        )

    tmp = pd.DataFrame(
        {
            "score": all_values,
            "group": all_groups
        }
    )

    dunn = sp.posthoc_dunn(
        tmp,
        val_col="score",
        group_col="group",
        p_adjust="fdr_bh"
    )

    return (
        kw_stat,
        kw_p,
        dunn
    )


def build_siglist(dunn):

    siglist = []

    y = 0.05

    n = dunn.shape[0]

    for i in range(n):

        for j in range(i + 1, n):

            p = dunn.iloc[i, j]

            if p < 0.05:

                siglist.append(
                    (
                        i + 1,
                        j + 1,
                        y,
                        p_to_stars(p)
                    )
                )

                y += 0.18

    return siglist


def save_dunn_matrix(
    dunn,
    filename
):

    dunn.to_csv(
        out / filename
    )


def save_group_counts(
    groups,
    labels,
    filename
):

    rows = []

    for label, g in zip(
        labels,
        groups
    ):

        rows.append(
            {
                "Group": label,
                "N": int(np.sum(g))
            }
        )

    pd.DataFrame(rows).to_csv(
        out / filename,
        index=False
    )


##############################################################################
# PLOTTING
##############################################################################

def style_violin(
    vp,
    colors
):

    for body, color in zip(
        vp["bodies"],
        colors
    ):

        body.set_facecolor(
            color
        )

        body.set_edgecolor(
            "black"
        )

        body.set_alpha(
            0.22
        )

    vp["cmedians"].set_color(
        "#1f77b4"
    )

    vp["cmedians"].set_linestyle(
        "--"
    )

    vp["cmedians"].set_linewidth(
        1.5
    )


def ann(
    ax,
    extra=None
):

    txt = (
        "○ Male\n"
        "△ Female"
    )

    if extra:

        txt += (
            "\n\n"
            + extra
        )

    ax.text(
        0.97,
        0.97,
        txt,
        transform=ax.transAxes,
        ha="right",
        va="top",
        multialignment="left",
        fontfamily="DejaVu Sans",
        bbox=dict(
            facecolor="white",
            edgecolor="gray",
            alpha=0.9
        )
    )


def sig(
    ax,
    x1,
    x2,
    y,
    stars
):

    ax.plot(
        [x1, x1, x2, x2],
        [y, y + 0.04, y + 0.04, y],
        c="black",
        lw=0.8
    )

    ax.text(
        (x1 + x2) / 2,
        y + 0.045,
        stars,
        ha="center",
        fontsize=10
    )


def main_plot(
    groups,
    labels,
    durcol,
    cblabel,
    colors,
    title,
    fname,
    ptext=None,
    siglist=None
):

    fig, ax = plt.subplots(
        figsize=(9, 5.8)
    )

    vals = []

    for g in groups:

        vals.append(
            pd.to_numeric(
                df.loc[g, score],
                errors="coerce"
            )
            .dropna()
            .values
        )

    vp = ax.violinplot(
        vals,
        positions=np.arange(
            1,
            len(vals) + 1
        ),
        widths=0.75,
        showmedians=True,
        showextrema=False
    )

    style_violin(
        vp,
        colors
    )

    dur = pd.to_numeric(
        df[durcol],
        errors="coerce"
    ).dropna()

    if durcol == "CKDuration":
        vmin = float(dur.min())
    else:
        vmin = 0

    vmax = float(dur.max())

    rng = np.random.default_rng(
        42
    )

    for i, (g, color) in enumerate(
        zip(groups, colors),
        start=1
    ):

        sub = df.loc[g]

        for sx, marker in [
            ("M", "o"),
            ("F", "^")
        ]:

            s = sub[
                sub[gender]
                .astype(str)
                .str.upper()
                .str.startswith(sx)
            ]

            sc = ax.scatter(
                rng.normal(
                    i,
                    0.055,
                    len(s)
                ),
                pd.to_numeric(
                    s[score],
                    errors="coerce"
                ),
                c=pd.to_numeric(
                    s[durcol],
                    errors="coerce"
                ),
                cmap="viridis",
                vmin=vmin,
                vmax=vmax,
                s=65,
                marker=marker,
                edgecolors="black",
                linewidths=0.8
            )

        ax.text(
            i,
            -2.72,
            str(len(sub)),
            ha="center",
            fontsize=13,
            color=color
        )

    ax.set_ylim(
        -2.9,
        2.2
    )

    ax.set_ylabel(
        "Combined SMuRF score"
    )

    ax.set_xticks(
        np.arange(
            1,
            len(labels) + 1
        )
    )

    ax.set_xticklabels(
        labels
    )

    ax.set_title(
        title
    )

    if ptext:

        ax.text(
            0.02,
            0.97,
            ptext,
            transform=ax.transAxes,
            va="top"
        )

    if siglist:

        for s in siglist:

            sig(
                ax,
                *s
            )

    cb = fig.colorbar(
        sc,
        ax=ax
    )

    cb.set_label(
        cblabel
    )

    ann(ax)

    plt.tight_layout()

    fig.savefig(
        out / fname,
        dpi=600,
        bbox_inches="tight"
    )

    plt.close()


##############################################################################
# FIGURE 5A
# Disease severity
##############################################################################

sev = pd.to_numeric(
    df[sevcol],
    errors="coerce"
)

groups_5A = [
    sev == 1,
    sev == 2,
    sev == 3,
    sev == 4
]

labels_5A = [
    "Asymptomatic",
    "Runs with\ndifficulties",
    "Not able\nto run",
    "Ambulant support /\nNon-ambulant"
]

kw_stat, kw_p, dunn = run_kw_dunn(
    groups_5A
)

save_stats_result(
    "Figure5A",
    "Kruskal-Wallis",
    kw_stat,
    kw_p
)

save_dunn_matrix(
    dunn,
    "Figure5A_Dunn_BH.csv"
)

save_group_counts(
    groups_5A,
    labels_5A,
    "Figure5A_GroupCounts.csv"
)

main_plot(
    groups_5A,
    labels_5A,
    "SeverityDuration",
    "Disease duration at severity assessment (years)",
    [
        "#00A087",
        "#4DBBD5",
        "#3C5488",
        "#E64B35"
    ],
    "Disease severity groups",
    "Figure5A_Severity.png",
    f"Kruskal-Wallis\nP = {kw_p:.2e}",
    build_siglist(dunn)
)

##############################################################################
# FIGURE 5B
# Muscle strength
##############################################################################

strength = pd.to_numeric(
    df[strength_col],
    errors="coerce"
)

if strength.max() <= 1.5:

    strength = strength * 100

groups_5B = [
    strength >= 100,
    strength < 100
]

labels_5B = [
    "Normal strength",
    "Abnormal strength"
]

normal_strength = (
    pd.to_numeric(
        df.loc[
            groups_5B[0],
            score
        ],
        errors="coerce"
    )
    .dropna()
)

abnormal_strength = (
    pd.to_numeric(
        df.loc[
            groups_5B[1],
            score
        ],
        errors="coerce"
    )
    .dropna()
)

u_stat, u_p = mannwhitneyu(
    normal_strength,
    abnormal_strength,
    alternative="two-sided"
)

save_stats_result(
    "Figure5B",
    "Mann-Whitney",
    u_stat,
    u_p
)

save_group_counts(
    groups_5B,
    labels_5B,
    "Figure5B_GroupCounts.csv"
)

main_plot(
    groups_5B,
    labels_5B,
    "StrengthDuration",
    "Disease duration at strength assessment (years)",
    [
        "#00A087",
        "#E64B35"
    ],
    "Muscle strength groups",
    "Figure5B_Strength.png",
    f"Mann-Whitney\nP = {u_p:.2e}",
    [
        (
            1,
            2,
            0.15,
            p_to_stars(u_p)
        )
    ]
)


##############################################################################
# FIGURE 5C
# MRI fatty infiltration
##############################################################################

mri = pd.to_numeric(
    df["MRI_fatty infiltration (%)"],
    errors="coerce"
)

q1 = mri.quantile(0.333)
q2 = mri.quantile(0.667)

print(q1, q2)

groups_5C = [
    mri < q1,
    (mri >= q1) & (mri < q2),
    mri >= q2
]

labels_5C = [
    "Low infiltration",
    "Intermediate\ninfiltration",
    "High infiltration"
]

kw_stat, kw_p, dunn = run_kw_dunn(
    groups_5C
)

save_stats_result(
    "Figure5C",
    "Kruskal-Wallis",
    kw_stat,
    kw_p
)

save_dunn_matrix(
    dunn,
    "Figure5C_Dunn_BH.csv"
)

save_group_counts(
    groups_5C,
    labels_5C,
    "Figure5C_GroupCounts.csv"
)

main_plot(
    groups_5C,
    labels_5C,
    "MRIDuration",
    "Disease duration at MRI (years)",
    [
        "#00A087",
        "#3C5488",
        "#E64B35"
    ],
    "MRI fatty infiltration groups",
    "Figure5C_MRI.png",
    f"Kruskal-Wallis\nP = {kw_p:.2e}",
    build_siglist(dunn)
)

##############################################################################
# FIGURE 5D
# CK
##############################################################################
# Convert CK values to numeric; invalid or missing entries are treated as NaN.

logck = np.log10(
    pd.to_numeric(
        df["CK level"],
        errors="coerce"
    )
)

# Stratify log10-transformed CK levels into tertiles
q1 = logck.quantile(1/3)
q2 = logck.quantile(2/3)

groups_5D = [
    logck < q1,
    (logck >= q1) & (logck < q2),
    logck >= q2
]

labels_5D = [
    "Low CK",
    "Intermediate CK",
    "High CK"
]

kw_stat, kw_p, dunn = run_kw_dunn(
    groups_5D
)

save_stats_result(
    "Figure5D",
    "Kruskal-Wallis",
    kw_stat,
    kw_p
)

save_dunn_matrix(
    dunn,
    "Figure5D_Dunn_BH.csv"
)

save_group_counts(
    groups_5D,
    labels_5D,
    "Figure5D_GroupCounts.csv"
)

main_plot(
    groups_5D,
    labels_5D,
    "CKDuration",
    "Disease duration at CK testing (years)",
    [
        "#00A087",
        "#3C5488",
        "#E64B35"
    ],
    "CK groups",
    "Figure5D_CK.png",
    f"Kruskal-Wallis\nP = {kw_p:.2e}",
    build_siglist(dunn)
)


##############################################################################
# SUPPLEMENT
# Sex stratified severity groups
##############################################################################

fig, ax = plt.subplots(
    figsize=(9, 5.8)
)

sev4 = sev.copy()

sev4 = sev4.replace(
    {
        5: 4
    }
)

labels = [
    "Asymptomatic",
    "Runs with\ndifficulties",
    "Not able\nto run",
    "Ambulant support /\nNon-ambulant"
]

colors = [
    "#00A087",
    "#4DBBD5",
    "#3C5488",
    "#E64B35"
]

rng = np.random.default_rng(
    42
)

vmax = float(
    df["SeverityDuration"]
    .dropna()
    .max()
)

sex_pvals = []

for pos, (grp, col) in enumerate(
    zip(
        [1, 2, 3, 4],
        colors
    ),
    start=1
):

    mm = (
        (sev4 == grp)
        &
        (
            df[gender]
            .astype(str)
            .str.upper()
            .str.startswith("M")
        )
    )

    fm = (
        (sev4 == grp)
        &
        (
            df[gender]
            .astype(str)
            .str.upper()
            .str.startswith("F")
        )
    )

    male = (
        pd.to_numeric(
            df.loc[
                mm,
                score
            ],
            errors="coerce"
        )
        .dropna()
    )

    female = (
        pd.to_numeric(
            df.loc[
                fm,
                score
            ],
            errors="coerce"
        )
        .dropna()
    )

    ##########################################################################
    # sex statistics
    ##########################################################################

    if (
        len(male) > 0
        and
        len(female) > 0
    ):

        try:

            _, p = mannwhitneyu(
                male,
                female,
                alternative="two-sided"
            )

        except Exception:

            p = np.nan

    else:

        p = np.nan

    sex_pvals.append(
        p
    )

    ##########################################################################
    # male violin
    ##########################################################################

    if len(male) > 1:

        style_violin(
            ax.violinplot(
                [male],
                positions=[pos - 0.12],
                widths=0.22,
                showmedians=True,
                showextrema=False
            ),
            [col]
        )

    ##########################################################################
    # female violin
    ##########################################################################

    if len(female) > 1:

        style_violin(
            ax.violinplot(
                [female],
                positions=[pos + 0.12],
                widths=0.22,
                showmedians=True,
                showextrema=False
            ),
            [col]
        )

    ##########################################################################
    # male scatter
    ##########################################################################

    sc = ax.scatter(
        rng.normal(
            pos - 0.12,
            0.03,
            len(male)
        ),
        male,
        c=df.loc[
            mm,
            "SeverityDuration"
        ],
        cmap="viridis",
        vmin=0,
        vmax=vmax,
        s=65,
        marker="o",
        edgecolors="black"
    )

    ##########################################################################
    # female scatter
    ##########################################################################

    sc = ax.scatter(
        rng.normal(
            pos + 0.12,
            0.03,
            len(female)
        ),
        female,
        c=df.loc[
            fm,
            "SeverityDuration"
        ],
        cmap="viridis",
        vmin=0,
        vmax=vmax,
        s=65,
        marker="^",
        edgecolors="black"
    )

    ax.text(
        pos,
        -2.72,
        str(
            len(male)
            +
            len(female)
        ),
        ha="center",
        fontsize=13,
        color=col
    )

##############################################################################
# BH correction
##############################################################################

adj_p = np.full(
    len(sex_pvals),
    np.nan
)

valid = np.isfinite(
    sex_pvals
)

if np.sum(valid) > 0:

    adj_p[valid] = multipletests(
        np.array(
            sex_pvals
        )[valid],
        method="fdr_bh"
    )[1]

##############################################################################
# Annotation text
##############################################################################

sex_text = []

for i, p in enumerate(
    adj_p,
    start=1
):

    if np.isnan(p):

        sex_text.append(
            f"Group {i}: NA"
        )

    else:

        sex_text.append(
            f"Group {i}: BH-P={p:.3f}"
        )

##############################################################################
# Figure formatting
##############################################################################

ax.set_title(
    "Disease severity groups (sex stratified)"
)

ax.set_ylabel(
    "Combined SMuRF score"
)

ax.set_xticks(
    [1, 2, 3, 4]
)

ax.set_xticklabels(
    labels
)

ax.set_ylim(
    -2.9,
    2.2
)

cb = fig.colorbar(
    sc,
    ax=ax
)

cb.set_label(
    "Disease duration at severity assessment (years)"
)

ann(
    ax,
    "\n".join(
        sex_text
    )
)

plt.tight_layout()

fig.savefig(
    out /
    "Supplement_Severity_by_Sex.png",
    dpi=600,
    bbox_inches="tight"
)

plt.close()

##############################################################################
# SAVE SUPPLEMENT STATS
##############################################################################

pd.DataFrame(
    {
        "SeverityGroup": [1, 2, 3, 4],
        "Raw_P": sex_pvals,
        "BH_Adjusted_P": adj_p
    }
).to_csv(
    out /
    "Supplement_Sex_Comparisons.csv",
    index=False
)

##############################################################################
# SAVE MAIN STATISTICS TABLE
##############################################################################

stats_df = pd.DataFrame(
    stats_results
)

stats_df.to_csv(
    out /
    "Figure5_statistics.csv",
    index=False
)

##############################################################################
# LOG FILE
##############################################################################

with open(
    out /
    "analysis_log.txt",
    "w"
) as f:

    f.write(
        "SGCA V6 reproducible analysis\n"
    )

    f.write(
        "\n"
    )

    f.write(
        f"N subjects = {len(df)}\n"
    )

    f.write(
        "\nGenerated files:\n"
    )

    for x in sorted(
        out.iterdir()
    ):

        f.write(
            f"{x.name}\n"
        )

##############################################################################
# ZIP OUTPUT
##############################################################################

zip_path = (
    "SGCA_V6_STATS_REPRODUCIBLE.zip"
)

with zipfile.ZipFile(
    zip_path,
    "w"
) as z:

    for f in sorted(
        out.iterdir()
    ):

        z.write(
            f,
            arcname=f.name
        )

print(
    "\nDone:"
)

print(
    zip_path
)
