import sys
import csv
import math
import subprocess
import os

sample = sys.argv[1]

r1_high = f"R1.{sample}.high.fastq.gz"
r2_high = f"R2.{sample}.high.fastq.gz"

r1_low = f"R1.{sample}.low.fastq.gz"
r2_low = f"R2.{sample}.low.fastq.gz"

high_prefix = f"{sample}_high"
low_prefix = f"{sample}_low"

high_fastq = f"{sample}_high.extendedFrags.fastq"
low_fastq  = f"{sample}_low.extendedFrags.fastq"

high_tsv = f"{sample}_high_merged.tsv"
low_tsv  = f"{sample}_low_merged.tsv"

enrichment_csv = f"{sample}_enrichment.csv"

def run_flash(r1, r2, prefix):

    output_fastq = f"{prefix}.extendedFrags.fastq"

    if os.path.exists(output_fastq):

        print(f"FLASH output already exists: {output_fastq}")

        return

    cmd = [
        "flash",
        "-M", "150",
        r1,
        r2,
        "-o",
        prefix
    ]

    print("Running:")
    print(" ".join(cmd))

    subprocess.run(
        cmd,
        check=True
    )

print(f"\nProcessing sample {sample}")

run_flash(

    r1_high,

    r2_high,

    high_prefix

)

run_flash(

    r1_low,

    r2_low,

    low_prefix

)

def count_taa_positions(fastq_file, offset):

    counts = [0] * 150

    zero = 0
    one = 0
    multi = 0

    with open(fastq_file) as f:

        while True:

            header = f.readline()

            if not header:
                break

            seq = f.readline().strip().upper()

            f.readline()
            f.readline()

            sgca = seq[offset:offset+450]

            if len(sgca) != 450:
                continue

            hits = []

            for aa in range(150):

                codon = sgca[aa*3:aa*3+3]

                if codon == "TAA":
                    hits.append(aa + 1)

            if len(hits) == 0:

                zero += 1

            elif len(hits) == 1:

                one += 1

                counts[hits[0] - 1] += 1

            else:

                multi += 1

    return counts, zero, one, multi



high_counts, high_zero, high_one, high_multi = count_taa_positions(
    high_fastq,
    27
)

low_counts, low_zero, low_one, low_multi = count_taa_positions(
    low_fastq,
    28
)


with open(high_tsv, "w") as out:

    out.write("AA\tCount\n")

    for aa, count in enumerate(high_counts, start=1):

        out.write(f"{aa}\t{count}\n")


with open(low_tsv, "w") as out:

    out.write("AA\tCount\n")

    for aa, count in enumerate(low_counts, start=1):

        out.write(f"{aa}\t{count}\n")


total_high = sum(high_counts)
total_low = sum(low_counts)


with open(enrichment_csv, "w", newline="") as out:

    writer = csv.writer(out)

    writer.writerow([
        "AA",
        "Count_high",
        "Count_low",
        "high_frac",
        "low_frac",
        "log2FC"
    ])

    for aa in range(150):

        high_frac = (
            high_counts[aa] + 1
        ) / (
            total_high + 150
        )

        low_frac = (
            low_counts[aa] + 1
        ) / (
            total_low + 150
        )

        log2fc = math.log2(
            high_frac / low_frac
        )

        writer.writerow([
            aa + 1,
            high_counts[aa],
            low_counts[aa],
            high_frac,
            low_frac,
            log2fc
        ])


print("\nQC summary")

print(
    f"HIGH: zero={high_zero} "
    f"one={high_one} "
    f"multi={high_multi}"
)

print(
    f"LOW : zero={low_zero} "
    f"one={low_one} "
    f"multi={low_multi}"
)

print()

print(f"Single-TAA reads (HIGH): {total_high}")
print(f"Single-TAA reads (LOW):  {total_low}")

print("\nOutput files")

print(f"\nGenerated:")
print(high_tsv)
print(low_tsv)
print(enrichment_csv)

print(f"\nTotal merged reads examined (HIGH): {high_zero + high_one + high_multi}")
print(f"Total merged reads examined (LOW):  {low_zero + low_one + low_multi}")
