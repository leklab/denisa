import sys
import statistics
from pathlib import Path

import matplotlib.pyplot as plt


# --------------------------------------------------
# input
# --------------------------------------------------

sample = sys.argv[1]
gates = ["high", "low"]
reference_fa = "SGCA1to1161.fa"


# --------------------------------------------------
# load WT CDS
# --------------------------------------------------

def load_reference(reference_fa):

    with open(reference_fa) as f:

        lines = [
            line.strip()
            for line in f
            if not line.startswith(">")
        ]

    wt_cds = "".join(lines).upper()

    print(f"WT CDS length = {len(wt_cds)} bp")

    if len(wt_cds) != 1161:

        print(
            "WARNING: expected CDS length = 1161 bp"
        )

    wt_region = wt_cds[711:1161]

    print(
        f"WT nonsense region length = {len(wt_region)} bp"
    )

    return wt_region

wt_region = load_reference(reference_fa)

summary_out = open(
    f"{sample}_identity_QC_summary.txt",
    "w"
)

def find_taa_positions(read_region):

    taa_positions = []

    for aa in range(150):

        codon = read_region[aa*3:aa*3+3]

        if codon == "TAA":

            taa_positions.append(aa)

    return taa_positions


# --------------------------------------------------
# run one QC mode
# --------------------------------------------------

def run_qc(fastq_file, mode, wt_region):

    identities = []

    total_reads = 0

    with open(fastq_file) as f:

        while True:

            header = f.readline()

            if not header:
                break

            seq = f.readline().strip()

            f.readline()
            f.readline()

            if len(seq) < 477:
                continue

            if "_high" in fastq_file:
                offset = 27
            else:
                offset = 28

            if len(seq) < offset + 450:
                continue
            read_region = seq[offset:offset+450]

            if len(read_region) != 450:
                continue

            total_reads += 1


            taa_positions = find_taa_positions(read_region)

            if mode == "zero":

                if len(taa_positions) != 0:
                    continue

            elif mode == "single":

                if len(taa_positions) != 1:
                    continue

            # mode == "all" no need to screen

            if mode == "single":

                taa_pos = taa_positions[0]

                start = taa_pos * 3
                end = start + 3

                matches = 0
                compared = 0

                for i in range(len(wt_region)):

                    if start <= i < end:
                        continue

                    compared += 1

                    if read_region[i] == wt_region[i]:
                        matches += 1

                identity = (
                    matches /
                    compared
                ) * 100

            else:

                matches = sum(
                    a == b
                    for a, b in zip(
                        read_region,
                        wt_region
                    )
                )

                identity = (
                    matches /
                    len(wt_region)
                ) * 100

            identities.append(identity)

    return identities, total_reads


# --------------------------------------------------
# print QC summary
# --------------------------------------------------
def print_summary(
    identities,
    total_reads,
    gate,
    mode,
    out
):

    def p(*args):
        print(*args)
        print(*args, file=out)

    p()
    p("=" * 60)

    if mode == "all":
        label = "ALL READS"
    elif mode == "zero":
        label = "ZERO TAA"
    else:
        label = "SINGLE TAA"

    p(f"{gate.upper()}   {label}")
    p("=" * 60)


    identities.sort()

    n = len(identities)

    mean_id = statistics.mean(identities)

    median_id = statistics.median(identities)

    p1 = identities[int(0.01 * n)]
    p5 = identities[int(0.05 * n)]

    below99 = sum(
        x < 99
        for x in identities
    )

    below98 = sum(
        x < 98
        for x in identities
    )

    below95 = sum(
        x < 95
        for x in identities
    )

    p()
    p("Identity QC Summary")
    p("-------------------------")

    p(
        f"Reads analyzed: {n:,}"
    )

    p(
        f"Total merged reads: {total_reads:,}"
    )

    p(
        f"Reads not in this category: {total_reads-n:,}"
    )

    p(
        f"Fraction of merged reads: {n/total_reads:.2%}"
    )

    p()

    p(
        f"Mean identity:   {mean_id:.3f}%"
    )

    p(
        f"Median identity: {median_id:.3f}%"
    )

    p(
        f"P1 identity:     {p1:.3f}%"
    )

    p(
        f"P5 identity:     {p5:.3f}%"
    )

    p(
        f"Min identity:    {min(identities):.3f}%"
    )

    p()

    p(
        f"<99% identity: "
        f"{below99:,} "
        f"({below99/n*100:.2f}%)"
    )

    p(
        f"<98% identity: "
        f"{below98:,} "
        f"({below98/n*100:.2f}%)"
    )

    p(
        f"<95% identity: "
        f"{below95:,} "
        f"({below95/n*100:.2f}%)"
    )

    return

# --------------------------------------------------
# plot histogram
# --------------------------------------------------

def plot_histogram(
    identities,
    fastq_file,
    mode
):

    stem = Path(fastq_file).stem.replace(
        ".extendedFrags",
        ""
    )

    if mode == "all":
        label = "ALL READS"
    elif mode == "zero":
        label = "ZERO TAA"
    else:
        label = "SINGLE TAA"

    weights = [
        1 / len(identities)
    ] * len(identities)

    # --------------------------
    # full histogram
    # --------------------------

    plt.figure(figsize=(6,4))

    plt.hist(
        identities,
        bins=100,
        range=(0,100),
        weights=weights
    )

    plt.xlabel("Identity to WT (%)")

    plt.ylabel("Fraction of reads")

    plt.title(
        f"{stem}\n{label}"
    )

    outfile = (
        f"{stem}_{mode}_identity_histogram.png"
    )

    plt.tight_layout()

    plt.savefig(
        outfile,
        dpi=300
    )

    plt.close()

    print(f"Saved histogram: {outfile}")

    # --------------------------
    # zoom histogram
    # --------------------------

    plt.figure(figsize=(6,4))

    plt.hist(
        identities,
        bins=100,
        range=(90,100),
        weights=weights
    )

    plt.xlim(90,100)

    plt.xticks(range(90,101,2))

    plt.xlabel("Identity to WT (%)")

    plt.ylabel("Fraction of reads")

    plt.title(
        f"{stem}\n{label}"
    )

    outfile = (
        f"{stem}_{mode}_identity_histogram_90to100.png"
    )

    plt.tight_layout()

    plt.savefig(
        outfile,
        dpi=300
    )

    plt.close()

    print(f"Saved histogram: {outfile}")



for gate in gates:

    fastq_file = f"{sample}_{gate}.extendedFrags.fastq"

    for mode in ["all", "zero", "single"]:

        identities, total_reads = run_qc(
            fastq_file,
            mode,
            wt_region
        )


        print_summary(
            identities,
            total_reads,
            gate,
            mode,
            summary_out
        )

        plot_histogram(
            identities,
            fastq_file,
            mode
        )

summary_out.close()
