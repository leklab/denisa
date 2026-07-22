import csv
import argparse

# 01_Variant_Prep_SGCA.py
#
# Processes SGCA variant count files from the Gargamel pipeline
# Usage:
#   python 01_Variant_Prep_SGCA.py -o sgca_variantCounts_site.txt \
#       normalized_SGCA-1_func normalized_SGCA-2_func normalized_SGCA-3_func
#
# Expected SGCA input columns (0-based indices):
#   0 gene
#   1 site
#   2 codon
#   3 WT_nt
#   4 Variant_nt
#   ...
#   10 high_reads
#   11 low_reads

def read_and_process_file(filename, full_length, seq_dict):
    with open(filename, 'r') as file:
        lines = file.readlines()

        # Skip header
        for line in lines[1:]:
            line = line.rstrip("\n").split("\t")

            site = int(line[1])          # SGCA: site column
            var_nt = line[4]             # SGCA: Variant_nt column
            high = int(line[10])         # SGCA: high_reads column
            low  = int(line[11])         # SGCA: low_reads column

            # Build mutated nucleotide sequence
            mut_seq = full_length[:site-1] + var_nt + full_length[site:]

            if mut_seq in seq_dict:
                seq_dict[mut_seq].extend([high, low])
            else:
                seq_dict[mut_seq] = [site, high, low]


parser = argparse.ArgumentParser(description='Process SGCA variant count files from Gargamel')
parser.add_argument('input_files', metavar='N', type=str, nargs='+',
                    help='input variant count files (must provide exactly 3, in replicate order)')
parser.add_argument('-o', '--output', type=str, default='output.txt', help='output file name')
args = parser.parse_args()

if len(args.input_files) != 3:
    raise SystemExit("ERROR: This SGCA script expects exactly 3 input files (replicates 1, 2, 3).")

# Keep FKRP behavior: start with "A"
full_length = "A"
old_site = "1"
seq_dict = {}

# Construct the full WT CDS sequence from the first input file
with open(args.input_files[0], 'r') as file:
    lines = file.readlines()
    sgca_rows = [line.rstrip("\n").split("\t") for line in lines]

# Append WT_nt once per new site
for row in sgca_rows[1:]:
    site = row[1]          # SGCA: site column (string)
    if site != old_site:
        old_site = site
        full_length += row[3]   # SGCA: WT_nt column

# Process the three SGCA variant count files
for input_file in args.input_files:
    read_and_process_file(input_file, full_length, seq_dict)

# Prepare output (hardcoded to 3 replicates)
header = [
    'nt_seq', 'site',
    'sgca1high', 'sgca1low',
    'sgca2high', 'sgca2low',
    'sgca3high', 'sgca3low'
]
out = [header]

# Write rows
# Note: if any variant is missing in one replicate file, its row will be shorter.
# This matches the original FKRP script behavior.
for nt_seq, values in seq_dict.items():
    out.append([nt_seq] + values)

with open(args.output, 'w', newline='') as file:
    writer = csv.writer(file, delimiter='\t')
    writer.writerows(out)
