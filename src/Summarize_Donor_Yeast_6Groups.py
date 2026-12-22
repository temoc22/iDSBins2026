#!/usr/bin/env python3

# Classify single-donor insertions by chromosome, feature and distance to the DSB.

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
    > This script reclassifies single-donor insertion records.
    > Classification criteria (checked in order):
    >   "mt" = DonorChrom is "chrmt"
    >   "mp" = DonorChrom is "chrmp"
    >   "rDNA" = DonorChrom is "chrXII" and donor interval within 451418-469316
    >   "DSB_locus" = donor interval within 1000bp of homology or amplicon regions
    >   "ng" = otherwise

    ===================
          Outputs
    ===================
    [Per-read classification]
    --- PREFIX_perRead_SUFFIX.tsv (CaseID, ReadID, Label)
    [Label counts]
    --- PREFIX_summary_SUFFIX.csv (Type, SampleID)

-----------------------------------------------------------------''',
    epilog=' ')

required = parser.add_argument_group('required arguments')
optional = parser.add_argument_group('optional arguments')

required.add_argument('-i', type=str, required=True, metavar='TSV', dest='input_tsv',
    help='input TSV file with single-donor insertion records')
required.add_argument('-s', type=str, required=True, metavar='STR', dest='sample_id',
    help='sample ID to use as column header in the summary CSV')
required.add_argument('-x', type=str, required=True, metavar='STR', dest='output_suffix',
    help='suffix for output files (1d or mdas1d)')
required.add_argument('-c', type=str, required=True, metavar='STR', dest='amp_chr',
    help='chromosome where the amplicon is located (e.g. chrIII)')
required.add_argument('-u', type=int, required=True, metavar='INT', dest='amp_upbound',
    help='upstream boundary of the amplicon region')
required.add_argument('-d', type=int, required=True, metavar='INT', dest='amp_downbound',
    help='downstream boundary of the amplicon region')

optional.add_argument('-y', type=str, required=False, default="", metavar='STR', dest='homology_string',
    help='semicolon-separated homology coordinates (e.g. "chrIII:13691-13745;chrIII:200851-200925")')

args = parser.parse_args()


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ >>>>>>> {timestamp} {os.path.basename(__file__)} started")


# Parse the homology and amplicon intervals.

def parse_intervals(homology_string, amp_chr, amp_upbound, amp_downbound):
    """
    Parse homology string and amplicon coordinates into a list of (chrom, start, end) tuples.
    
    Args:
        homology_string: semicolon-separated coordinates (e.g. "chrIII:13691-13745;chrIII:200851-200925")
        amp_chr: amplicon chromosome
        amp_upbound: amplicon start
        amp_downbound: amplicon end
    
    Returns:
        list of (chrom, start, end) tuples
    """
    intervals = []
    
    if homology_string:
        for coord in homology_string.split(';'):
            coord = coord.strip()
            if not coord:
                continue
            chrom, positions = coord.split(':')
            start, end = positions.split('-')
            intervals.append((chrom, int(start), int(end)))
    
    intervals.append((amp_chr, amp_upbound, amp_downbound))
    
    return intervals


def is_within_distance(donor_chrom, donor_start, donor_end, intervals, max_distance=1000):
    """
    Check if donor interval is within max_distance of any reference interval.
    
    Args:
        donor_chrom: chromosome of donor
        donor_start: start position of donor
        donor_end: end position of donor
        intervals: list of (chrom, start, end) tuples
        max_distance: maximum allowed distance in bp
    
    Returns:
        bool: True if within distance of any interval
    """
    for ref_chrom, ref_start, ref_end in intervals:
        if donor_chrom != ref_chrom:
            continue
        
        if donor_end < ref_start:
            distance = ref_start - donor_end
        elif donor_start > ref_end:
            distance = donor_start - ref_end
        else:
            distance = 0  # overlapping
        
        if distance <= max_distance:
            return True
    
    return False


def classify_donor_line(closest_feature, donor_chrom, donor_start, donor_end, dsb_intervals):
    """
    Classify a single donor line based on chromosome and position.
    
    Args:
        donor_chrom: Value from column 11_DonorChrom
        donor_start: Value from column 12_DonorStart
        donor_end: Value from column 13_DonorEnd
        dsb_intervals: list of (chrom, start, end) tuples for DSB locus check
    
    Returns:
        str: "mt", "mp", "rDNA", "DSB_locus", or "ng"
    """
    donor_chrom_lower = donor_chrom.lower()
    
    # Assign the donor group in order of priority.
    if donor_chrom_lower == "chrmt":
        return "mt"
    
    if donor_chrom_lower == "chrmp":
        return "mp"
    
    if closest_feature.startswith("long_terminal_repeat") or closest_feature.startswith("LTR_retrotransposon"):
        return "ty"

    if donor_chrom_lower == "chrxii":
        if donor_start >= 451418 and donor_end <= 469316:
            return "rDNA"
    
    if is_within_distance(donor_chrom, donor_start, donor_end, dsb_intervals, max_distance=1000):
        return "DSB_locus"
    
    return "ng"


dsb_intervals = parse_intervals(args.homology_string, args.amp_chr, args.amp_upbound, args.amp_downbound)

ALL_COMBINATIONS = ["mt", "mp", "rDNA", "ty", "DSB_locus", "ng"]

data_line_count = 0

with open(args.input_tsv, 'r') as f:
    header = f.readline()
    for line in f:
        fields = line.strip().split('\t')
        if len(fields) < 13:
            continue
        data_line_count += 1

if args.output_suffix == '1d' and data_line_count == 0:
    timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    print(f"------------------------------------------------ !!!!!!! {timestamp} {os.path.basename(__file__)} No records in the single-donor input")
    exit(1)

# Classify each insertion.
label_counts = defaultdict(int)

with (
    open(args.input_tsv, 'r') as f_in,
    open(f"{args.sample_id}_perReadID_Classification_6Groups_{args.output_suffix}.txt", "w") as f_perread,
    open(f"{args.sample_id}_perReadID_Classification_6Groups_Summary_{args.output_suffix}.csv", "w") as f_summary,
):
    
    
    header = f_in.readline()
    
    for line in f_in:
        fields = line.strip().split('\t')
        
        case_id = fields[0]
        read_id = fields[1]
        donor_chrom = fields[10]   # 11_DonorChrom (0-indexed: 10)
        donor_start = int(fields[11])  # 12_DonorStart (0-indexed: 11)
        donor_end = int(fields[12])    # 13_DonorEnd (0-indexed: 12)
        closest_feature = fields[14]   # 15_ClosestFeature (0-indexed: 14)
        
        label = classify_donor_line(closest_feature, donor_chrom, donor_start, donor_end, dsb_intervals)
        
        f_perread.write(f"{case_id}\t{read_id}\t{label}\n")
        label_counts[label] += 1
    
    # Write counts for all groups, including zero counts.
    f_summary.write(f"Type,{args.sample_id}\n")
    for label in ALL_COMBINATIONS:
        f_summary.write(f"{label},{label_counts[label]}\n")


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ <<<<<<< {timestamp} {os.path.basename(__file__)} finished successfully")