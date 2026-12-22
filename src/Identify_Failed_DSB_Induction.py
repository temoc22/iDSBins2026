# Identify reads where the induced DSB site remains intact.

import argparse
import datetime
import os
import re


print(" ")
parser = argparse.ArgumentParser(
    formatter_class=argparse.RawTextHelpFormatter,
    description='''\
-----------------------------------------------------------------    
    
    ===================
        Description
    ===================
    > This script processes a SAM file to identify reads where 
      DSB induction failed.
    > Reads are classified into:
      [FailedDSB] - Read aligned cleanly, no evidence of DSB/repair
      [Indels_Likely] - Read shows evidence of successful DSB with indels
      [SeqErr_PrimerOnly] - Read is too short, just primer sequences
      [SeqErr_Artifacts] - Read is an artifact

-----------------------------------------------------------------''',
    epilog=' ')

required = parser.add_argument_group('required arguments')
optional = parser.add_argument_group('optional arguments')

required.add_argument('-i', type=str, required=True, metavar='SAM', dest='input_sam',
                    help='Input SAM file')
required.add_argument('-o', type=str, required=True, metavar='PREFIX', dest='out_prefix',
                    help='Output prefix')
required.add_argument('-c', type=str, required=True, metavar='CHR', dest='amp_chr',
                    help='Amplicon chromosome')
required.add_argument('-u', type=int, required=True, metavar='INT', dest='amp_upBound',
                    help='Upstream boundary for the amplicon')
required.add_argument('-d', type=int, required=True, metavar='INT', dest='amp_downBound',
                    help='Downstream boundary for the amplicon')
required.add_argument('-a', type=int, required=True, metavar='INT', dest='size_amp_noIndices',
                    help='Size of the no-insertion baseline amplicon (excluding indices)')
required.add_argument('-l', type=int, required=True, metavar='INT', dest='primerF_length',
                    help='Length of the forward primer')
required.add_argument('-r', type=int, required=True, metavar='INT', dest='primerR_length',
                    help='Length of the reverse primer')

optional.add_argument('-p', type=int, required=False, default=2, metavar='INT', dest='max_primer_indel',
                    help='Maximum indel size permitted on a single primer [Default: 2]')
optional.add_argument('-q', type=int, required=False, default=25, metavar='INT', dest='min_donor_length',
                    help='Minimum length for a fragment to be classified as an insertion [Default: 25]')
optional.add_argument('-x', type=str, required=False, default='', metavar='COORDS', dest='homology_coord_string',
                    help='Homology coordinates (semicolon-delimited chr:start-end strings)')

args = parser.parse_args()


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ >>>>>>> {timestamp} {os.path.basename(__file__)} started")


def clean_and_merge_md(md_string, primerF_length, primerR_length, max_primer_indel=2):
    """
    Clean up an MD tag string, split into segments, and merge from both ends
    until the merged digit segments reach or exceed primer lengths.
    """
    md_string = re.sub(r'^MD:Z:', '', md_string)
    
    while re.search(r'([A-Z])0([A-Z])', md_string):
        md_string = re.sub(r'([A-Z])0([A-Z])', r'\1\2', md_string)
    md_string = md_string.replace('^', '')
    
    # Parse the MD tag and merge primer-region differences at its ends.
    raw_segments = re.findall(r'\d+|[A-Z]+', md_string)
    segments = []
    for seg in raw_segments:
        if seg.isdigit():
            segments.append((int(seg), 'd'))
        else:
            segments.append((len(seg), 'L'))
    
    if len(segments) <= 2:
        return [seg[0] for seg in segments]
    
    front_merged_bp = 0
    while len(segments) > 2 and segments[0][0] + segments[1][0] <= primerF_length:
        if segments[1][1] == 'L':
            if front_merged_bp + segments[1][0] > max_primer_indel:
                break
            front_merged_bp += segments[1][0]
        merged_val = segments[0][0] + segments[1][0]
        segments = [(merged_val, 'd')] + segments[2:]
    
    back_merged_bp = 0
    while len(segments) > 2 and segments[-1][0] + segments[-2][0] <= primerR_length:
        if segments[-2][1] == 'L':
            if back_merged_bp + segments[-2][0] > max_primer_indel:
                break
            back_merged_bp += segments[-2][0]
        merged_val = segments[-2][0] + segments[-1][0]
        segments = segments[:-2] + [(merged_val, 'd')]
    
    return [seg[0] for seg in segments]


if __name__ == "__main__":

    max_noINS_length = args.size_amp_noIndices + args.min_donor_length
    max_primer_only_length = args.primerF_length + args.primerR_length + (args.max_primer_indel * 2)
    min_noINS_noINDEL_length = args.size_amp_noIndices - (args.max_primer_indel * 2)
    
    # Collect allowed intervals around the break and homologous loci.
    allowed_intervals = [[args.amp_upBound, args.amp_downBound]]
    if args.homology_coord_string:
        for coord in args.homology_coord_string.split(';'):
            coord = coord.strip()
            if not coord:
                continue
            match = re.match(r'^([^:]+):(\d+)-(\d+)$', coord)
            if match:
                chr_name, start, end = match.group(1), int(match.group(2)), int(match.group(3))
                if chr_name == args.amp_chr:
                    allowed_intervals.append([start, end])
    
    seen_readID = set()
    
    with open(args.input_sam, 'r') as sam_input, \
         open(f"{args.out_prefix}_SeqErr_PrimerOnly.sam", 'w') as sam_err1, \
         open(f"{args.out_prefix}_SeqErr_Artifacts.sam", 'w') as sam_err2, \
         open(f"{args.out_prefix}_LikelyIndels.sam", 'w') as sam_indel, \
         open(f"{args.out_prefix}_Verdict1.txt", 'w') as verdict_out:
        
        verdict_out.write("ReadID\tVerdict\tSource\tCIGAR\tMD_tag\n")
        
        for line in sam_input:

            line = line.rstrip('\n\r')
            if line.startswith('@'): # SAM header lines
                continue
            sam_fields = line.split('\t')
            readID, flag, chr_name, pstart, mapq, cigar, chr_mate, pstart_mate, observed_qlength, align_seq = sam_fields[0:10]

            # Process each read ID once.
            if readID in seen_readID:
                continue
            seen_readID.add(readID)

            pstart = int(pstart) if pstart != '*' else 0
            align_length = len(align_seq) if chr_name != '*' else 0  # including soft-clipped bases, excluding hard-clipped bases
            multi_SAM = [(pstart, cigar)]
            read_length = 0
            for match in re.finditer(r'(\d+)([MIDNSHP=X])', cigar):  # infer read length from the CIGAR string
                bp, letter = int(match.group(1)), match.group(2)
                if letter in 'MIS=XH':
                    read_length += bp


            # Flag short or unmapped reads.
            if read_length <= max_primer_only_length:
                sam_err1.write(line + '\n')
                verdict_out.write(f"{readID}\tSeqErr_PrimerOnly\tAO\t{cigar}\t{md_string}\n")
                continue

            if chr_name == '*':
                sam_indel.write(line + '\n')
                verdict_out.write(f"{readID}\tIndels_Likely\tAO\t{cigar}\tNA\n")
                continue


            # Extract the supplementary alignment and mismatch tags.
            sa_string = ''
            md_string = ''
            for field in sam_fields[11:]:
                if field.startswith('SA:Z:'):
                    sa_string = field[5:]
                elif field.startswith('MD:Z:'):
                    md_string = field[5:]
            edited_MD = clean_and_merge_md(md_string, args.primerF_length, args.primerR_length, args.max_primer_indel)
            
            if sa_string:
                for entry in sa_string.split(';'):  # [Example] SA:Z:ChrIII,13559,-,32S30M18S,0,0;
                    entry = entry.strip()
                    if not entry:
                        continue
                    fields = entry.split(',')
                    sa_pstart = int(fields[1])
                    sa_cigar = fields[3]
                    multi_SAM.append((sa_pstart, sa_cigar))

            # Evaluate supplementary alignments against the allowed intervals.
            if sa_string:

                all_checks_pass = True
                for entry_pstart, entry_cigar in multi_SAM:

                    in_allowed = False
                    for boundL, boundR in allowed_intervals:
                        if boundL <= entry_pstart <= boundR:
                            in_allowed = True
                            break
                    if not in_allowed:
                        all_checks_pass = False
                        break
                    
                    if not (re.match(r'^\d+M\d+S$', entry_cigar) or re.match(r'^\d+S\d+M$', entry_cigar)):
                        all_checks_pass = False
                        break
                
                cigar_all = [entry[1] for entry in multi_SAM]
                cigarStr = ';'.join(cigar_all)
                
                if all_checks_pass:
                    sam_indel.write(line + '\n')
                    verdict_out.write(f"{readID}\tIndels_Likely\tAO_SA\t{cigarStr}\tNA\n")

                else:
                    sam_err2.write(line + '\n')
                    verdict_out.write(f"{readID}\tSeqErr_Artifacts\tAO_SA\t{cigarStr}\tNA\n")

                continue


            # Flag alignments outside the length or locus bounds.
            in_allowed = False
            for boundL, boundR in allowed_intervals:
                if boundL <= pstart <= boundR:
                    in_allowed = True
                    break
            if align_length > max_noINS_length or not in_allowed:
                sam_err2.write(line + '\n')
                verdict_out.write(f"{readID}\tSeqErr_Artifacts\tAO\t{cigar}\t{md_string}\n")
                continue


            leading_S_match = re.search(r'^(\d+)S', cigar)
            trailing_S_match = re.search(r'(\d+)S$', cigar)
            leading_S = int(leading_S_match.group(1)) if leading_S_match else 0     # re.search.group(1) returns the digits
            trailing_S = int(trailing_S_match.group(1)) if trailing_S_match else 0
            # Treat short terminal soft clips within the primers as matches.
            edited_cigar = cigar
            if leading_S < args.primerF_length:
                edited_cigar = re.sub(r'^(\d+)S(\d+)M', lambda m: str(int(m.group(1)) + int(m.group(2))) + 'M', edited_cigar)
            if trailing_S < args.primerR_length:
                edited_cigar = re.sub(r'(\d+)M(\d+)S$', lambda m: str(int(m.group(1)) + int(m.group(2))) + 'M', edited_cigar)
            

            # Classify the remaining reads using the CIGAR and MD fields.

            cigar_FailedDSB = False
            if read_length > min_noINS_noINDEL_length:

                if re.match(r'^\d+M$', edited_cigar):
                    cigar_FailedDSB = True
                else:
                    MxM = re.match(r'^(\d+)M(\d+)[ID](\d+)M$', edited_cigar)
                    if MxM:
                        x, n, y = int(MxM.group(1)), int(MxM.group(2)), int(MxM.group(3))
                        if n <= args.max_primer_indel and (x < args.primerF_length or y < args.primerR_length):
                            cigar_FailedDSB = True
            
            if cigar_FailedDSB:

                true_FailedDSB = False
                
                if len(edited_MD) == 1:
                    true_FailedDSB = True

                elif len(edited_MD) == 2:
                    true_FailedDSB = (abs(sum(edited_MD)-read_length) < args.max_primer_indel)

                elif len(edited_MD) == 3 and edited_MD[0] <= args.primerF_length and edited_MD[-1] <= args.primerR_length:
                    true_FailedDSB = (abs(sum(edited_MD)-read_length) < args.max_primer_indel)
                
                if true_FailedDSB:
                    verdict_out.write(f"{readID}\tFailedDSB\tAO\t{cigar}\t{md_string}\n")
                else:
                    sam_indel.write(line + '\n')
                    verdict_out.write(f"{readID}\tIndels_Likely\tAO\t{cigar}\t{md_string}\n")
            
            else:
                sam_indel.write(line + '\n')
                verdict_out.write(f"{readID}\tIndels_Likely\tAO\t{cigar}\t{md_string}\n")
    

    timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    print(f"------------------------------------------------ <<<<<<< {timestamp} {os.path.basename(__file__)} finished successfully for {args.out_prefix}")
