#!/usr/bin/env python3

# Classify donors as Ty, mitochondrial or nuclear and summarize counts per read.

import argparse
import datetime
import os
from collections import defaultdict


print(" ")
parser = argparse.ArgumentParser(
    formatter_class=argparse.RawTextHelpFormatter,
    description='''\
-----------------------------------------------------------------    
    
    ===================
        Description
    ===================
    > This script reclassifies multi-donor insertion records.
    > For each donor line, assigns a sublabel:
    >   "ty" = ClosestFeature starts with "long_terminal_repeat" or "LTR_retrotransposon"
    >   "mt" = DonorChrom is "chrmt"
    >   "ng" = otherwise
    > Constructs a combined label per readID (sublabels sorted alphabetically, joined by ";")

    ===================
          Outputs
    ===================
    [Per-read classification]
    --- PREFIX_perRead.tsv (CaseID, ReadID, Label)
    [Label combination counts]
    --- PREFIX_summary.csv (Type, SampleID)

-----------------------------------------------------------------''',
    epilog=' ')

required = parser.add_argument_group('required arguments')

required.add_argument('-i', type=str, required=True, metavar='TSV', dest='input_tsv',
    help='input TSV file with 25-column multi-donor insertion records')
required.add_argument('-s', type=str, required=True, metavar='STR', dest='sample_id',
    help='sample ID to use as column header in the summary CSV')
required.add_argument('-x', type=str, required=True, metavar='STR', dest='output_suffix',
    help='suffix for output files [e.g. PREFIX_perRead_SUFFIX.tsv, PREFIX_summary_SUFFIX.csv]')

args = parser.parse_args()


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ >>>>>>> {timestamp} {os.path.basename(__file__)} started")


def classify_donor_line(closest_feature, donor_chrom):
    """
    Classify a single donor line based on feature and chromosome.
    
    Args:
        closest_feature (str): Value from column 15_ClosestFeature
        donor_chrom (str): Value from column 11_DonorChrom
    
    Returns:
        str: "ty", "mt", or "ng"
    """
    if closest_feature.startswith("long_terminal_repeat") or closest_feature.startswith("LTR_retrotransposon"):
        return "ty"
    if donor_chrom.lower() == "chrmt":
        return "mt"
    return "ng"


intended_single_donor = '1d' in args.output_suffix

# Detect the donor-table format.
data_line_count = 0
detected_single_donor = None

with open(args.input_tsv, 'r') as f:
    header = f.readline()
    for line in f:
        fields = line.strip().split('\t')
        if len(fields) < 15:
            continue
        data_line_count += 1
        case_id = fields[0]
        if detected_single_donor is None and case_id[-1].isdigit():
            detected_single_donor = (case_id[-1] == '1')

if data_line_count == 0:
    if intended_single_donor:
        timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        print(f"------------------------------------------------ !!!!!!! {timestamp} {os.path.basename(__file__)} No records in the single-donor input")
        exit(1)
    else:
        timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        print(f"------------------------------------------------ ~~~~~~~ {timestamp} {os.path.basename(__file__)} No records in the multi-donor input")
        is_single_donor_input = False
else:
    is_single_donor_input = detected_single_donor


# Include zero counts for absent donor combinations.
from itertools import combinations_with_replacement

def generate_combinations(donor_num):
    """Generate all sorted label combinations for n donor slots."""
    return [";".join(combo) for combo in combinations_with_replacement(["mt", "ng", "ty"], donor_num)]

ALL_COMBINATIONS_1D = generate_combinations(1)
ALL_COMBINATIONS_MD = generate_combinations(2) + generate_combinations(3) + generate_combinations(4)


# Group donor segments by read ID.
records = defaultdict(lambda: {"summary": None, "donors": []})

with open(args.input_tsv, 'r') as f:
    header = f.readline().strip().split('\t')
    
    for line in f:
        fields = line.strip().split('\t')
        
        case_id = fields[0]
        read_id = fields[1]
        donor_chrom = fields[10]  # 11_DonorChrom
        
        if is_single_donor_input:
            records[read_id]["summary"] = fields
            records[read_id]["donors"].append(fields)
        else:
            is_summary_line = ';' in donor_chrom
            is_donor_line = not case_id[-1].isdigit()
            
            if is_donor_line:
                records[read_id]["donors"].append(fields)
            if is_summary_line:
                records[read_id]["summary"] = fields


label_counts = defaultdict(int)

with (
    open(f"{args.sample_id}_perReadID_Classification_3Groups_{args.output_suffix}.txt", "w") as f_perread,
    open(f"{args.sample_id}_perReadID_Classification_3Groups_Summary_{args.output_suffix}.csv", "w") as f_summary,
):
    
    
    for read_id, data in records.items():
        if data["summary"] is None or len(data["donors"]) == 0:
            continue
        
        summary_case_id = data["summary"][0]
        
        # Classify each donor in the read.
        sublabels = []
        for donor in data["donors"]:
            donor_chrom = donor[10]      # 11_DonorChrom (0-indexed: 10)
            closest_feature = donor[14]  # 15_ClosestFeature (0-indexed: 14)
            
            sublabel = classify_donor_line(closest_feature, donor_chrom)
            sublabels.append(sublabel)
        
        sublabels.sort()
        label = ";".join(sublabels)
        
        f_perread.write(f"{summary_case_id}\t{read_id}\t{label}\n")
        
        label_counts[label] += 1
    
    # Write counts for each donor combination.
    f_summary.write(f"Type,{args.sample_id}\n")
    
    if '1d' in args.output_suffix:
        all_combinations = ALL_COMBINATIONS_1D
    else:
        all_combinations = ALL_COMBINATIONS_MD
    
    for label in all_combinations:
        f_summary.write(f"{label},{label_counts[label]}\n")


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ <<<<<<< {timestamp} {os.path.basename(__file__)} finished successfully")