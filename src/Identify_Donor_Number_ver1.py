import argparse
import datetime
import os


print (" ")
parser = argparse.ArgumentParser(
    formatter_class=argparse.RawTextHelpFormatter,
    description='''\
-----------------------------------------------------------------    
    
    ===================
        Description
    ===================
    > Identify the number of donors in assembled reads from their BLAST alignments.

    !!! NOTE - Required BLAST outfmt: (gapx2)
    -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
    [0]qid [1]pid [2]identity [3]align_length [4]mismatch [5]gap_number [6]gap_bp [7]qstart [8]qend [9]qlen [10]pstart [11]pend [12]plen [13]bitscore [14]evalue

    ===================
          Outputs
    ===================
    [Donor#ID stat files xN] 
    --- PREFIX_STAT_xd.txt (one per each donor# group)
    [One FASTA file] 
    --- PREFIX_donor-unidentifiable.fasta
    [One Pseudo-CLS file xN] 
    --- PREFIX_donor-unidentifiable_CLS.txt
    [BLAST subsets xN]
    --- PREFIX_proof_all_BLAST.tsv
    --- PREFIX_proof_xd_BLAST.tsv (one per each donor# group)
    --- PREFIX_questionable_BLAST.tsv 
    [Final report on consolidated known segments]
    --- PREFIX_known-segments.txt

-----------------------------------------------------------------''',
    epilog=' ')


required = parser.add_argument_group('required arguments')
optional = parser.add_argument_group('optional arguments')

required.add_argument('-f', type=str, required=True, metavar='FASTA', dest='input_fasta',
    help='a FASTA file containing InsDetected reads for which donor origins will be determined')
required.add_argument('-b', type=str, required=True, metavar='BLAST', dest='input_blast',
    help='a BLAST file to identify the donor origin of insertion sequences')
required.add_argument('-s', type=str, required=True, metavar='CLS', dest='input_cls',
    help='a CLS file containing the cov/qual/iden info on the input sequences')
required.add_argument('-o', type=str, required=True, metavar='PREFIX', dest='output_prefix',
    help='a prefix to name the outputs [e.g. PREFIX_STAT_2d.txt, PREFIX_donor-unidentifiable.fasta]')
required.add_argument('-c', type=str, required=True, metavar='AMP_CHR', dest='amp_chr',
    help='the chromosome where the amplicon is located on the reference genome')
required.add_argument('-u', type=int, required=True, metavar='REF_START', dest='amp_upbound',
    help='the upstream boundary for the no-insertion baseline amplicon on the reference genome')
required.add_argument('-d', type=int, required=True, metavar='REF_END', dest='amp_downbound',
    help='the downstream boundary for the no-insertion baseline amplicon on the reference genome')
required.add_argument('-a', type=int, required=True, metavar='SIZE_AMP', dest='size_amp',
    help='the size of the no-insertion baseline amplicon, including home indices')
required.add_argument('-m', type=int, required=True, metavar='INT', dest='theoretical_upF',
    help='the expected length of the region upstream of the DSB on the forward read')
required.add_argument('-n', type=int, required=True, metavar='INT', dest='theoretical_upR',
    help='the expected length of the region upstream of the DSB on the reverse read')
required.add_argument('-l', type=int, required=True, metavar='INT', dest='max_primer_length',
    help='the length of the forward/reverse primer, whichever is longer')


optional.add_argument('-g', type=int, required=False, default=25, metavar='MIN_DLEN', dest='min_donor_length',
    help='minimum gap length (in bp) to consider the presence of a distinct, unidentified donor [Default: 25]')
optional.add_argument('-p', type=int, required=False, default=20, metavar='MAX_OVERLAP', dest='max_overlap',
    help='maximum allowed overlap (in bp) between a candidate segment and a known segment [Default: 20]')
optional.add_argument('-e', type=int, required=False, default=15, metavar='MAX_EXTEN', dest='max_extension',
    help='maximum allowed extension (in bp) beyond the boundaries of a known segment\n'
                         ' for the candidate to still be considered equivalent to the known segment [Default: 15]')
optional.add_argument('-x', type=str, required=False, default="", metavar='STR', dest='homology_coord_string',
    help='semicolon-separated coordinates to skip, e.g. "chrIII:13682-13745;chrIII:200842-200905"')

optional.add_argument('--gaps_allowed', action='store_true', dest='gaps_allowed',
    help='if set, unresolved gaps in the inserted sequence will be ignored,\n'
    ' and the sequence will be classified based on the number of identified donor segments')


args = parser.parse_args()


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ >>>>>>> {timestamp} {os.path.basename(__file__)} started")


import re
from collections import defaultdict
from typing import Dict, List, Tuple, Optional, Any

def check_if_known_seg(candidate_seg: Tuple[int, int], known_segs: List[Tuple[int, int]], max_extension: int) -> bool:
    """
    Check whether a candidate segment is already covered by a single identified segment.

    Args:
        candidate_seg (tuple[int, int]): A tuple representing the start and end positions of the current segment.
        known_segs (list[tuple[int, int]]): A list of tuples, each representing the start and end of an already identified segment.
        max_extension (int): Maximum allowed extension (in bp) beyond the boundaries of a known segment for the candidate to still be considered equivalent to the known segment.

    Returns:
        A boolean value: Returns True if the candidate segment is within or nearly overlaps a known segment, otherwise returns False.
    """

    start_candidate, end_candidate = candidate_seg

    for start_known_i, end_known_i in known_segs:

        if start_known_i <= start_candidate and end_candidate <= end_known_i:
            return True

        elif abs(start_known_i - start_candidate) <= max_extension and abs(end_candidate - end_known_i) <= max_extension:
            return True

        elif abs(start_known_i - start_candidate) <= max_extension and end_candidate <= end_known_i:
            return True
        elif abs(end_candidate - end_known_i) <= max_extension and start_known_i <= start_candidate:
            return True

    return False 

def check_if_first_or_last(candidate_seg: Tuple[int, int], known_segs: List[Tuple[int, int]], max_overlap: int, min_donor_length: int) -> Tuple[List[Tuple[int, int]], str]:
    """
    Determine whether the candidate segment lies outside the range of known segments (either before the first or after the last),
    and decide whether it should be merged with the nearest known segment or added as a new, separate segment.

    Args:
        candidate_seg (tuple[int, int]): Start and end positions of the candidate segment.
        known_segs (list[tuple[int, int]]): Sorted list of existing segments.
        max_overlap (int): Max. allowed overlap between a candidate segment and a known segment.
        min_donor_length (int): Minimum gap size (in bp) required between a candidate segment and a known segment to suspect an unresolved donor.

    Returns:
        Tuple: (updated_known_segs, changed_flag)
    """

    start_candidate, end_candidate = candidate_seg
    length_candidate = end_candidate - start_candidate + 1
    start_first_seg, end_first_seg = known_segs[0]
    start_last_seg, end_last_seg = known_segs[-1]


    if end_candidate < start_first_seg:
        if abs(end_candidate - start_first_seg) > min_donor_length:
            return [candidate_seg] + known_segs, "first"
        else:
            return [(start_candidate, end_first_seg)] + known_segs[1:], "first"

    elif end_last_seg < start_candidate:
        if abs(end_last_seg - start_candidate) > min_donor_length:
            return known_segs + [candidate_seg], "last"
        else:
            return known_segs[:-1] + [(start_last_seg, end_candidate)], "last"

    elif start_candidate < start_first_seg:

        if abs(end_candidate - start_first_seg) < max(max_overlap, length_candidate // 3) and length_candidate >= min_donor_length:
            return [(start_candidate, end_first_seg)] + known_segs[1:], "first"

        elif length_candidate >= min_donor_length:
            return known_segs, "excessive_overlap_with_next"
        else:
            return known_segs, "too_short"

    elif end_last_seg < end_candidate:

        if abs(end_last_seg - start_candidate) < max(max_overlap, length_candidate // 3) and length_candidate >= min_donor_length:
            return known_segs[:-1] + [(start_last_seg, end_candidate)], "last"

        elif length_candidate >= min_donor_length:
            return known_segs, "excessive_overlap_with_prev"
        else:
            return known_segs, "too_short"

    else:
        return known_segs, "likely_inner"

def check_if_narrows_gap(candidate_seg: Tuple[int, int], known_segs: List[Tuple[int, int]], max_overlap: int, min_donor_length: int) -> Tuple[List[Tuple[int, int]], str]:


    start_candidate, end_candidate = candidate_seg
    length_candidate = end_candidate - start_candidate + 1

    def _final_outputs(seg_source: List[int], status_flag:str):
        updated = list(zip(seg_source[::2], seg_source[1::2]))  # Group every two elements into (start, end)
        return updated, status_flag

    # Sort the candidate and known segment boundaries together.

    flattened_original = [] # a list of integers
    for start, end in known_segs:
        flattened_original.append(start)
        flattened_original.append(end)

    flattened_plus_xy_meta = [] # a list of tuples, where each tuple represents a coordinate
    for start, end in known_segs:
        flattened_plus_xy_meta.append(('start', start))
        flattened_plus_xy_meta.append(('end', end))

    flattened_plus_xy_meta.extend([('x', start_candidate), ('y', end_candidate)])

    flattened_plus_xy_meta = sorted(flattened_plus_xy_meta, key=lambda x: x[1])

    index_x = next(i for i, (tag, val) in enumerate(flattened_plus_xy_meta) if tag == 'x')
    index_y = next(i for i, (tag, val) in enumerate(flattened_plus_xy_meta) if tag == 'y')
    dist_indices = index_y - index_x
    

    if index_y == len(flattened_plus_xy_meta) - 1:
        return _final_outputs(flattened_original, "escaped_last")
    if (index_x == 0) or (flattened_plus_xy_meta[index_x - 1][1] == 0 and flattened_plus_xy_meta[index_x + 1][0] == 'end'):
        return _final_outputs(flattened_original, "escaped_first")


    # Measure the distances to the nearest known boundaries.

    dist_x_before = flattened_plus_xy_meta[index_x][1] - flattened_plus_xy_meta[index_x - 1][1]
    dist_x_after = flattened_plus_xy_meta[index_x + 1][1] - flattened_plus_xy_meta[index_x][1]

    if flattened_plus_xy_meta[index_y][1] == flattened_plus_xy_meta[index_y - 1][1]:
        dist_y_before = flattened_plus_xy_meta[index_y - 1][1] - flattened_plus_xy_meta[index_y - 2][1]
        dist_y_after = 0
        index_y -= 1
        dist_indices -= 1
    else:
        dist_y_before = flattened_plus_xy_meta[index_y][1] - flattened_plus_xy_meta[index_y - 1][1]
        dist_y_after = flattened_plus_xy_meta[index_y + 1][1] - flattened_plus_xy_meta[index_y][1]


    flattened_plus_xy = [coord for _, coord in flattened_plus_xy_meta]

    # Check candidates inside a gap between known segments.
    if dist_indices == 1:

        if dist_x_before > min_donor_length and dist_y_after > min_donor_length:
            return _final_outputs(flattened_plus_xy, "gap_narrowed")

        elif dist_x_before > min_donor_length:
            del flattened_plus_xy[index_y: index_y + 2]
            return _final_outputs(flattened_plus_xy, "gap_narrowed")

        elif dist_y_after > min_donor_length:
            del flattened_plus_xy[index_x - 1: index_x + 1]
            return _final_outputs(flattened_plus_xy, "gap_narrowed")

        else:
            del flattened_plus_xy[index_x - 1: index_y + 2]
            return _final_outputs(flattened_plus_xy, "gap_narrowed")

    # Check overlap with a single known segment.
    elif dist_indices == 2:

        if flattened_plus_xy_meta[index_x + 1][0] == 'end':

            if dist_x_after > max(max_overlap, length_candidate // 3):
                return _final_outputs(flattened_original, "excessive_overlap_with_prev")

            elif dist_y_after > min_donor_length:
                del flattened_plus_xy[index_x: index_x + 2]
                return _final_outputs(flattened_plus_xy, "gap_narrowed")

            else:
                del flattened_plus_xy[index_x: index_x + 4]
                return _final_outputs(flattened_plus_xy, "gap_narrowed")

        elif flattened_plus_xy_meta[index_x + 1][0] == 'start':

            if dist_y_before > max(max_overlap, length_candidate // 3):
                return _final_outputs(flattened_original, "excessive_overlap_with_next")

            elif dist_x_before > min_donor_length:
                del flattened_plus_xy[index_x + 1: index_x + 3]
                return _final_outputs(flattened_plus_xy, "gap_narrowed")

            else:
                del flattened_plus_xy[index_x - 1: index_x + 3]
                return _final_outputs(flattened_plus_xy, "gap_narrowed")

    # Check candidates spanning multiple segments.
    elif dist_indices == 3:

        if dist_x_before == 0 or dist_y_after == 0:
            return _final_outputs(flattened_original, "engulf_bridge")

        elif flattened_plus_xy_meta[index_x + 1][0] == 'start':
            return _final_outputs(flattened_original, "engulf")

        elif flattened_plus_xy_meta[index_x + 1][0] == 'end':

            if dist_x_after < max(max_overlap, length_candidate // 3) and dist_y_before < max(max_overlap, length_candidate // 3):
                del flattened_plus_xy[index_x: index_x + 4]
                return _final_outputs(flattened_plus_xy, "gap_narrowed")

            else:
                return _final_outputs(flattened_original, "bridge_with_excessive_overlap")

    elif dist_indices > 3:
        return _final_outputs(flattened_original, "excessive_overlap_multiple")

def reparse_with_continuum_BLAST(theoretical_upF: int, theoretical_upR: int, size_amp: int, mode: str, dict_continuum: Optional[Dict[str, Any]], dict_normal: Optional[Dict[str, Any]] = None) -> Optional[Dict[str, Any]]:

    if dict_continuum["before_current_align"] < 10:

        if mode == "theoretical_up_size":
            qstart_new = theoretical_upF + 1
        elif mode == "inferred_up_size_1alignment":
            inferred_upR = dict_continuum["read_length"] - dict_continuum["qend"]
            inferred_upF = size_amp - inferred_upR
            qstart_new = inferred_upF + 1
        elif mode == "inferred_up_size_2alignments":
            inferred_upR = min((dict_continuum["read_length"]-dict_continuum["qend"]), (dict_normal["read_length"]-dict_normal["qstart"]))
            inferred_upF = size_amp - inferred_upR
            qstart_new = inferred_upF + 1

        align_length_new = dict_continuum["qend"] - qstart_new + 1
        pstart_new = dict_continuum["pend"] - align_length_new + 1 # consider there would be gap on the reference, use pend + align_length_new is more accurate
        qend_new, pend_new = dict_continuum["qend"], dict_continuum["pend"]

        if align_length_new < 0:
            return None

    else:

        if mode == "theoretical_up_size":
            qend_new = dict_continuum["read_length"] - theoretical_upR
        elif mode == "inferred_up_size_1alignment":
            inferred_upR = size_amp - dict_continuum["qstart"]
            qend_new = dict_continuum["read_length"] - inferred_upR
        elif mode == "inferred_up_size_2alignments":
            inferred_upR = size_amp - min(dict_continuum["qstart"], dict_normal["qend"])
            qend_new = dict_continuum["read_length"] - inferred_upR

        align_length_new = qend_new - dict_continuum["qstart"] + 1
        pend_new = dict_continuum["pstart"] + align_length_new - 1
        qstart_new, pstart_new = dict_continuum["qstart"], dict_continuum["pstart"]

        if align_length_new < 0:
            return None

    dict_output = dict_continuum.copy()

    raw_coords = f"{dict_continuum['qstart']}_{dict_continuum['qend']}_{dict_continuum['pstart']}_{dict_continuum['pend']}"

    dict_output.update({
        "qstart": qstart_new, "qend": qend_new, "pstart": pstart_new, "pend": pend_new, "align_length": align_length_new,
        "record_edited": f"{dict_continuum['qid']}\t{dict_continuum['pid']}\t{dict_continuum['identity']}\t{align_length_new}\t0\t0\t0\t{qstart_new}\t{qend_new}\t{dict_continuum['read_length']}\t{pstart_new}\t{pend_new}\t{dict_continuum['plength']}\t{dict_continuum['bitscore']}\trawCoords_{raw_coords}"
        })

    return dict_output

def blast_rec_prep(list_of_blasts: List[str]) -> Tuple[str, str]:
    """
    Takes a list of BLAST records and produces two outputs:
    (1) A single tab-delimited string of selected fields sorted by qstart
    (2) A newline-delimited string of the original lines, sorted by qstart

    """

    list_of_parsed_blasts = [blast_x1.strip().split() for blast_x1 in list_of_blasts if blast_x1.strip()]

    sorted_list_of_parsed_blasts = sorted(list_of_parsed_blasts, key=lambda fields: int(fields[7]))  # [7]qstart (gapx2)

    selected_fields = []
    for parsed_blast in sorted_list_of_parsed_blasts:
        selected_fields.extend([parsed_blast[1], parsed_blast[7], parsed_blast[8], parsed_blast[10], parsed_blast[11], parsed_blast[3], parsed_blast[2]])

    sorted_BLAST_partial_horizontal = "\t".join(selected_fields)

    sorted_BLAST_complete_vertical = "\n".join(["\t".join(parsed_blast) for parsed_blast in sorted_list_of_parsed_blasts])

    return sorted_BLAST_partial_horizontal, sorted_BLAST_complete_vertical

def parse_homology_string(homology_coord_string: str) -> Dict[str, List[Tuple[int, int]]]: # [key = reference sequence identifier (pid)]

    dict_homolog = defaultdict(list)
    if not homology_coord_string:
        return dict_homolog  # empty => skip nothing

    for coord in re.split(r'[;]+', homology_coord_string):
        coord = coord.strip()
        if not coord:
            continue
        coord_parsed = re.match(r'^([^:]+):(\d+)-(\d+)$', coord)
        if not coord_parsed:
            print(f"[InsDetect-AO] Unrecognized skipping format '{coord}' (expected chr:start-end)")
            continue
        chromosome, start, end = coord_parsed.group(1), int(coord_parsed.group(2)), int(coord_parsed.group(3))
        dict_homolog[chromosome].append((start, end))
    return dict_homolog

def skip_homologies(blast_chr: str, blast_start: int, blast_end: int, dict_homolog: Dict[str, List[Tuple[int, int]]]) -> bool:

    if blast_chr not in dict_homolog:
        return False
    for homology_start, homology_end in dict_homolog[blast_chr]:
        if blast_start >= homology_start and blast_end <= homology_end:
            return True
    return False


# Load the reads with detected insertions.

set_fasta_id = set()
dictn_fasta = defaultdict(  # key = read identifier of the rep/uniq seq from the FA header line
    lambda: {
        "seq": "",      # actual sequence
        "len": 0,       # sequence length
    }
)

with open(args.input_fasta, 'r') as input_fa:
    current_id = None
    for line in input_fa:
        line = line.strip()

        if line.startswith(">"):
            current_id = line[1:].split()[0] # remove the leading > and only use the first subfield
            set_fasta_id.add(current_id) # save the readID to the index set
        
        else:
            dictn_fasta[current_id]["seq"] += line # compatible with multi-line sequences
            dictn_fasta[current_id]["len"] = len(dictn_fasta[current_id]["seq"])


# Load coverage, quality and identity from the previous clustering round.

dictn_cls = defaultdict(  # key = read identifier of the rep/uniq seq (CLS column [3])
    lambda: {
        "cov": 0,       # CLS column [2]: total READ# associated with [a cluster] or [a unique seq]
        "qual": 0.0,    # CLS column [4]: avg read quality score of R1’s & R2’s downstream regions (i.e. downstream of the DSB) 
        "iden": 0.0     # CLS column [5]: identical matches btwn query & ref (%), from InsDetect BLAST (i.e. full-length read, against genome)
    }
)

with open(args.input_cls, 'r') as input_cls:

    for line in input_cls:

        fields = line.strip().split()
        current_id = fields[3] 

        if not fields:
            continue
        if current_id == "RepRead":
            continue
        else:
            dictn_cls[current_id]["cov"] = int(fields[2])
            dictn_cls[current_id]["qual"] = float(fields[4])
            dictn_cls[current_id]["iden"] = float(fields[5]) if fields[5] != "NA" else "NA"


# Identify donor segments from BLAST alignments.


max_theoretical_up = args.theoretical_upF if (args.theoretical_upF > args.theoretical_upR) else args.theoretical_upR
dict_homolog = parse_homology_string(args.homology_coord_string) # can be empty

qidset_all_gaps_closed, qidset_excluded, qidset_examine_later, qidset_ins_too_short = set(), set(), set(), set()

dict_donor_num = defaultdict(int) 
dictn_misc = defaultdict(

    lambda: {

    "known_seg": [],        # list of (qstart, qend) tuples, each representing a validated donor segment on the query sequence
    "blast_proof": [],      # list of BLAST alignment lines supporting the corresponding known donor segments (not sorted yet)

    "dict_blast_tbd": {},
    "dict_blast_half_amp": {},
    "dict_blast_proof": {}
    }
)


with (
    open(args.input_blast, 'r') as input_blast,
    open(f"{args.output_prefix}_questionable_BLAST.tsv", 'w') as f_blast_sus
):

    for current_blast in input_blast:


        current_blast_line = current_blast.strip()
        if not current_blast_line:
            continue

        current_blast_fields = current_blast_line.split()
        qid, pid, identity, align_length, mismatch, gap_number, gap_bp, qstart, qend, read_length, pstart, pend, plength, bitscore, evalue = current_blast_fields

        align_length, mismatch, gap_number, gap_bp, qstart, qend, read_length, pstart, pend, plength = map(
            int, (align_length, mismatch, gap_number, gap_bp, qstart, qend, read_length, pstart, pend, plength))
        identity, bitscore = map(float, (identity, bitscore))
        
        pstart, pend = (pend, pstart) if pstart > pend else (pstart, pend)

        if skip_homologies(pid, pstart, pend, dict_homolog):
            continue

        before_current_align = qstart
        after_current_align = read_length - qend
        align_length_adjusted =  align_length - gap_bp
        not_in_align_length_raw = read_length - align_length_adjusted
        not_in_align_length_adjusted = (not_in_align_length_raw-before_current_align) if (before_current_align<10) else (not_in_align_length_raw-after_current_align)
        coord_key = "_".join([pid, str(qstart), str(qend), str(pstart), str(pend)]) # used for dict_blast_tbd/dict_blast_half_amp/dict_blast_proof

        if qid not in set_fasta_id:
            continue
        if (qid in qidset_all_gaps_closed) or (qid in qidset_excluded):
            continue
        if qid in qidset_examine_later:
            dictn_misc[qid]["dict_blast_tbd"][coord_key] = {"record": current_blast_line, "qid": qid, "pid": pid, "identity": identity, "align_length": align_length, "mismatch": mismatch, "gap_number": gap_number, "gap_bp": gap_bp, "qstart": qstart, "qend": qend, "read_length": read_length, "pstart": pstart, "pend": pend, "plength": plength, "bitscore": bitscore, "evalue": evalue, "before_current_align": before_current_align, "after_current_align": after_current_align, "align_length_adjusted": align_length_adjusted, "not_in_align_length_raw": not_in_align_length_raw, "not_in_align_length_adjusted": not_in_align_length_adjusted}
            continue


        # Check whether the read has room for another donor.
        if len(dictn_misc[qid]["known_seg"]) == 1:
        
            dist_before_leftmost = dictn_misc[qid]["known_seg"][0][0]
            dist_after_rightmost = read_length - dictn_misc[qid]["known_seg"][0][1]

            proximity_to_read_ends = 0
            proximity_to_read_ends +=1 if dist_before_leftmost < args.max_primer_length else 0
            proximity_to_read_ends +=1 if dist_after_rightmost < args.max_primer_length else 0

            if (
            (dist_before_leftmost + dist_after_rightmost < args.size_amp) or 
            ((proximity_to_read_ends != 1) and (dist_before_leftmost + dist_after_rightmost - args.size_amp <= args.min_donor_length)) or
            ((proximity_to_read_ends == 1) and (max(dist_before_leftmost, dist_after_rightmost) - max_theoretical_up <= args.min_donor_length))
            ):
                qidset_all_gaps_closed.add(qid)
                continue


        # Screen alignments near the read ends.

        if before_current_align < 10 and after_current_align < 10:
            qidset_ins_too_short.add(qid)
            continue

        if (before_current_align < 10 and after_current_align >= 10) or (before_current_align >= 10 and after_current_align < 10):

            if pid != args.amp_chr and len(dictn_misc[qid]["known_seg"]) == 0:
                qidset_excluded.add(qid)
                current_blast_shortver = current_blast_fields[:9] + current_blast_fields[12:]
                current_blast_shortver = "\t".join(current_blast_shortver)
                f_blast_sus.write(f"{current_blast_shortver}\tnonDSBchr_continuum\n")
                continue

            elif pid == args.amp_chr:

                if align_length_adjusted <= max_theoretical_up + args.min_donor_length:
                    dictn_misc[qid]["dict_blast_half_amp"][coord_key] = {"record": current_blast_line, "qid": qid, "pid": pid, "identity": identity, "align_length": align_length, "mismatch": mismatch, "gap_number": gap_number, "gap_bp": gap_bp, "qstart": qstart, "qend": qend, "read_length": read_length, "pstart": pstart, "pend": pend, "plength": plength, "bitscore": bitscore, "evalue": evalue, "before_current_align": before_current_align, "after_current_align": after_current_align, "align_length_adjusted": align_length_adjusted, "not_in_align_length_raw": not_in_align_length_raw, "not_in_align_length_adjusted": not_in_align_length_adjusted}
                    continue

                else:
                    if len(dictn_misc[qid]["known_seg"]) == 0:
                        qidset_examine_later.add(qid)
                        dictn_misc[qid]["dict_blast_tbd"][coord_key] = {"record": current_blast_line, "qid": qid, "pid": pid, "identity": identity, "align_length": align_length, "mismatch": mismatch, "gap_number": gap_number, "gap_bp": gap_bp, "qstart": qstart, "qend": qend, "read_length": read_length, "pstart": pstart, "pend": pend, "plength": plength, "bitscore": bitscore, "evalue": evalue, "before_current_align": before_current_align, "after_current_align": after_current_align, "align_length_adjusted": align_length_adjusted, "not_in_align_length_raw": not_in_align_length_raw, "not_in_align_length_adjusted": not_in_align_length_adjusted}
                        continue

                    else:   
                        index_last_seg = len(dictn_misc[qid]["known_seg"]) - 1
                        dist_before_leftmost = dictn_misc[qid]["known_seg"][0][0]
                        dist_after_rightmost = read_length - dictn_misc[qid]["known_seg"][index_last_seg][1]
                        unclaimed_length_on_read_end = dist_before_leftmost if before_current_align < 10 else dist_after_rightmost

                        if align_length_adjusted <= unclaimed_length_on_read_end:
                            qidset_examine_later.add(qid)
                            dictn_misc[qid]["dict_blast_tbd"][coord_key] = {"record": current_blast_line, "qid": qid, "pid": pid, "identity": identity, "align_length": align_length, "mismatch": mismatch, "gap_number": gap_number, "gap_bp": gap_bp, "qstart": qstart, "qend": qend, "read_length": read_length, "pstart": pstart, "pend": pend, "plength": plength, "bitscore": bitscore, "evalue": evalue, "before_current_align": before_current_align, "after_current_align": after_current_align, "align_length_adjusted": align_length_adjusted, "not_in_align_length_raw": not_in_align_length_raw, "not_in_align_length_adjusted": not_in_align_length_adjusted}
                            continue
                        else:
                            continue


        # Compare each candidate with the donor segments already assigned.

        if len(dictn_misc[qid]["known_seg"]) == 0:

            dict_donor_num[qid] += 1
            dictn_misc[qid]["known_seg"].append((qstart, qend))
            dictn_misc[qid]["blast_proof"].append(current_blast_line)
            dictn_misc[qid]["dict_blast_proof"][coord_key] = {"record": current_blast_line, "qid": qid, "pid": pid, "identity": identity, "align_length": align_length, "mismatch": mismatch, "gap_number": gap_number, "gap_bp": gap_bp, "qstart": qstart, "qend": qend, "read_length": read_length, "pstart": pstart, "pend": pend, "plength": plength, "bitscore": bitscore, "evalue": evalue, "before_current_align": before_current_align, "after_current_align": after_current_align, "align_length_adjusted": align_length_adjusted, "not_in_align_length_raw": not_in_align_length_raw, "not_in_align_length_adjusted": not_in_align_length_adjusted}

        else:

            candidate_seg = (qstart, qend)

            a_known_seg = check_if_known_seg(candidate_seg, dictn_misc[qid]["known_seg"], args.max_extension)

            if a_known_seg:
                continue 

            else:
                first_or_last = "unaccounted_scenario"
                dictn_misc[qid]["known_seg"], first_or_last = check_if_first_or_last(candidate_seg, dictn_misc[qid]["known_seg"], args.max_overlap, args.min_donor_length)

                if first_or_last == "first" or first_or_last == "last":
                    dict_donor_num[qid] += 1
                    dictn_misc[qid]["blast_proof"].append(current_blast_line)
                    dictn_misc[qid]["dict_blast_proof"][coord_key] = {"record": current_blast_line, "qid": qid, "pid": pid, "identity": identity, "align_length": align_length, "mismatch": mismatch, "gap_number": gap_number, "gap_bp": gap_bp, "qstart": qstart, "qend": qend, "read_length": read_length, "pstart": pstart, "pend": pend, "plength": plength, "bitscore": bitscore, "evalue": evalue, "before_current_align": before_current_align, "after_current_align": after_current_align, "align_length_adjusted": align_length_adjusted, "not_in_align_length_raw": not_in_align_length_raw, "not_in_align_length_adjusted": not_in_align_length_adjusted}
                    continue

                elif first_or_last != "likely_inner":
                    current_blast_shortver = current_blast_fields[:9] + current_blast_fields[12:]
                    current_blast_shortver = "\t".join(current_blast_shortver)
                    f_blast_sus.write(f"{current_blast_shortver}\t{first_or_last}\n")
                    continue

                else:

                    current_blast_usage = "unaccounted_scenario"
                    dictn_misc[qid]["known_seg"], current_blast_usage = check_if_narrows_gap(candidate_seg, dictn_misc[qid]["known_seg"], args.max_overlap, args.min_donor_length)

                    if current_blast_usage == "gap_narrowed":
                        dict_donor_num[qid] += 1
                        dictn_misc[qid]["blast_proof"].append(current_blast_line)
                        dictn_misc[qid]["dict_blast_proof"][coord_key] = {"record": current_blast_line, "qid": qid, "pid": pid, "identity": identity, "align_length": align_length, "mismatch": mismatch, "gap_number": gap_number, "gap_bp": gap_bp, "qstart": qstart, "qend": qend, "read_length": read_length, "pstart": pstart, "pend": pend, "plength": plength, "bitscore": bitscore, "evalue": evalue, "before_current_align": before_current_align, "after_current_align": after_current_align, "align_length_adjusted": align_length_adjusted, "not_in_align_length_raw": not_in_align_length_raw, "not_in_align_length_adjusted": not_in_align_length_adjusted}
                        continue

                    else:
                        current_blast_shortver = current_blast_fields[:9] + current_blast_fields[12:]
                        current_blast_shortver = "\t".join(current_blast_shortver)
                        f_blast_sus.write(f"{current_blast_shortver}\t{current_blast_usage}\n")


# Reassess reads where a donor alignment extends into an amplicon flank.

with open(f"{args.output_prefix}_questionable_BLAST.tsv", 'a') as f_blast_sus:

    for qid in qidset_examine_later:

        if len(dictn_misc[qid]["dict_blast_half_amp"]) > 0:
            dictn_misc[qid]["dict_blast_tbd"].update(dictn_misc[qid]["dict_blast_half_amp"])
        if len(dictn_misc[qid]["dict_blast_proof"]) > 0:
            dictn_misc[qid]["dict_blast_tbd"].update(dictn_misc[qid]["dict_blast_proof"])


        INScandidateID = 0 # for BLAST records suggesting an insertion segment (i.e. not upF or upR)
        current_qid_curated_rawBLAST = defaultdict(dict)
        for current_coord_key, subdict in dictn_misc[qid]["dict_blast_tbd"].items():


            if subdict["before_current_align"] < 10:
                if "upF" not in current_qid_curated_rawBLAST:
                    current_qid_curated_rawBLAST["upF"] = subdict
                else:
                    current_qid_curated_rawBLAST["upF"] = subdict if subdict["bitscore"] > current_qid_curated_rawBLAST["upF"]["bitscore"] else current_qid_curated_rawBLAST["upF"]

            elif subdict["after_current_align"] < 10:
                if "upR" not in current_qid_curated_rawBLAST:
                    current_qid_curated_rawBLAST["upR"] = subdict
                else:
                    current_qid_curated_rawBLAST["upR"] = subdict if subdict["bitscore"] > current_qid_curated_rawBLAST["upR"]["bitscore"] else current_qid_curated_rawBLAST["upR"]

            else:
                INScandidateID += 1
                current_qid_curated_rawBLAST[f"other{INScandidateID}"] = subdict


        # Count alignments spanning a flank and the insertion.

        halfAMP_continuum, halfAMP_normal, INScandidate = defaultdict(dict), defaultdict(dict), defaultdict(dict)
        continuumID, INScandidateID = 0, 0
        halfAMP_counter = 0
        halfAMP_counter +=1 if "upF" in current_qid_curated_rawBLAST else 0
        halfAMP_counter +=1 if "upR" in current_qid_curated_rawBLAST else 0

        for align_type, subdict in current_qid_curated_rawBLAST.items():

            if align_type in {"upF", "upR"}:

                if halfAMP_counter == 1:


                    if subdict["not_in_align_length_adjusted"] < max_theoretical_up + args.min_donor_length:

                        reparsed = reparse_with_continuum_BLAST(args.theoretical_upF, args.theoretical_upR, args.size_amp, "inferred_up_size_1alignment", subdict)
                        if reparsed: # reparse_with_continuum_BLAST() may return None
                            INScandidate["reparsedA"] = reparsed

                    else:
                        reparsed = reparse_with_continuum_BLAST(args.theoretical_upF, args.theoretical_upR, args.size_amp, "theoretical_up_size", subdict)
                        if reparsed: # reparse_with_continuum_BLAST() may return None
                            INScandidate["reparsedA"] = reparsed

                else:

                    if (subdict["align_length"] > max_theoretical_up and (subdict["mismatch"] + subdict["gap_bp"] >1 ) or
                        subdict["align_length"] > (max_theoretical_up + args.min_donor_length)):
                        continuumID += 1
                        halfAMP_continuum[f"record{continuumID}"] = subdict

                    else:
                        halfAMP_normal["record1"] = subdict

            else:
                INScandidateID +=1
                INScandidate[f"raw{INScandidateID}"] = {**subdict, "record_edited": subdict["record"]}


        # Recalculate donor coordinates at the amplicon boundaries.


        if len(halfAMP_continuum) == 2:
            reparsedID = 0
            for recordN, subdict in halfAMP_continuum.items():

                reparsed = reparse_with_continuum_BLAST(args.theoretical_upF, args.theoretical_upR, args.size_amp, "theoretical_up_size", subdict)
                if reparsed: # reparse_with_continuum_BLAST() may return None
                    reparsedID +=1
                    INScandidate[f"reparsedB{reparsedID}"] = reparsed

        elif len(halfAMP_continuum) == 1:

            reparsed = reparse_with_continuum_BLAST(args.theoretical_upF, args.theoretical_upR, args.size_amp, "inferred_up_size_2alignments", halfAMP_continuum["record1"], halfAMP_normal["record1"])
            if reparsed: # reparse_with_continuum_BLAST() may return None
                INScandidate["reparsedB1"] = reparsed

        # Rank the revised alignments and repeat donor identification.

        if not INScandidate:
            continue


        tmpList = []
        for type, subdict in INScandidate.items():
            tmpList.append((subdict, subdict["bitscore"]))

        tmpList.sort(key=lambda x: x[1], reverse=True)
        current_qid_curated_editedBLAST = [subdict for (subdict, bitscore) in tmpList]

        dict_donor_num[qid] = 0
        dictn_misc[qid]["known_seg"], dictn_misc[qid]["blast_proof"] = [], []

        for subdict in current_qid_curated_editedBLAST:

            qstart, qend = subdict["qstart"], subdict["qend"]
            current_blast_line = subdict["record_edited"]
            current_blast_fields = current_blast_line.split()

            if len(dictn_misc[qid]["known_seg"]) == 0:

                dict_donor_num[qid] += 1
                dictn_misc[qid]["known_seg"].append((qstart, qend))
                dictn_misc[qid]["blast_proof"].append(current_blast_line)

            else:

                candidate_seg = (qstart, qend)

                a_known_seg = check_if_known_seg(candidate_seg, dictn_misc[qid]["known_seg"], args.max_extension)

                if a_known_seg:
                    continue

                else:
                    first_or_last = "unaccounted_scenario"
                    dictn_misc[qid]["known_seg"], first_or_last = check_if_first_or_last(candidate_seg, dictn_misc[qid]["known_seg"], args.max_overlap, args.min_donor_length)

                    if first_or_last == "first" or first_or_last == "last":
                        dict_donor_num[qid] += 1
                        dictn_misc[qid]["blast_proof"].append(current_blast_line)
                        continue

                    elif first_or_last != "likely_inner":
                        current_blast_shortver = current_blast_fields[:9] + current_blast_fields[12:]
                        current_blast_shortver = "\t".join(current_blast_shortver)
                        f_blast_sus.write(f"{current_blast_shortver}\t{first_or_last}\n")
                        continue

                    else:

                        current_blast_usage = "unaccounted_scenario"
                        dictn_misc[qid]["known_seg"], current_blast_usage = check_if_narrows_gap(candidate_seg, dictn_misc[qid]["known_seg"], args.max_overlap, args.min_donor_length)

                        if current_blast_usage == "gap_narrowed":
                            dict_donor_num[qid] += 1
                            dictn_misc[qid]["blast_proof"].append(current_blast_line)
                            continue

                        else:
                            current_blast_shortver = current_blast_fields[:9] + current_blast_fields[12:]
                            current_blast_shortver = "\t".join(current_blast_shortver)
                            f_blast_sus.write(f"{current_blast_shortver}\t{current_blast_usage}\n")


# Check for unresolved gaps and sufficient primer space.

qidset_all_gaps_closed = set()
qidset_proximity_to_read_end = set()

for qid in dictn_misc:

    if len(dictn_misc[qid]["known_seg"]) > 0:

        index_last_seg = len(dictn_misc[qid]["known_seg"]) - 1
        dist_before_leftmost = dictn_misc[qid]["known_seg"][0][0]
        dist_after_rightmost = dictn_fasta[qid]["len"] - dictn_misc[qid]["known_seg"][index_last_seg][1]

        proximity_to_read_ends = 0
        proximity_to_read_ends +=1 if dist_before_leftmost < args.max_primer_length else 0
        proximity_to_read_ends +=1 if dist_after_rightmost < args.max_primer_length else 0
        if proximity_to_read_ends > 0:
            qidset_proximity_to_read_end.add(qid)

    if len(dictn_misc[qid]["known_seg"]) == 1:

        if (
        (dist_before_leftmost + dist_after_rightmost < args.size_amp) or 
        ((proximity_to_read_ends != 1) and (dist_before_leftmost + dist_after_rightmost - args.size_amp <= args.min_donor_length)) or
        ((proximity_to_read_ends == 1) and (max(dist_before_leftmost, dist_after_rightmost) - max_theoretical_up <= args.min_donor_length))
        ):
            qidset_all_gaps_closed.add(qid)


# Write donor assignments, supporting alignments and unresolved reads.


with (

    open(f"{args.output_prefix}_known-segments.txt", "w") as f_seg,

    open(f"{args.output_prefix}_STAT_1d.txt", "w") as f_stat1,
    open(f"{args.output_prefix}_STAT_2d.txt", "w") as f_stat2,
    open(f"{args.output_prefix}_STAT_3d.txt", "w") as f_stat3,
    open(f"{args.output_prefix}_STAT_4d.txt", "w") as f_stat4,
    open(f"{args.output_prefix}_STAT_5d-plus.txt", "w") as f_stat5plus,

    open(f"{args.output_prefix}_proof_BLAST.tsv", "w") as f_blastall,

    open(f"{args.output_prefix}_donor-unidentifiable.fasta", "w") as f_fa_noblast,
    open(f"{args.output_prefix}_donor-unidentifiable_CLS.txt", "w") as f_cls_noblast,

    open(f"{args.output_prefix}_Error_Tracker.txt", "w") as f_exclusion,

):
    

    numericID_1, numericID_2 = 0, 0

    for qid in dictn_fasta:

        read_seq, read_length = dictn_fasta[qid]["seq"], dictn_fasta[qid]["len"]
        cov, qual, iden = dictn_cls[qid]["cov"], dictn_cls[qid]["qual"], dictn_cls[qid]["iden"]

        if qid in qidset_excluded:
            numericID_2 += 1
            f_exclusion.write(f"FailedDonorID\tNonDSBchrContinuum{numericID_2}\tNA\t{qid}\tNA\tNA\n")
            continue 

        if len(dictn_misc[qid]["known_seg"]) == 0:

            numericID_1 += 1
            f_fa_noblast.write(f">{qid}\t{cov}\t{qual}\n{read_seq}\n")
            f_cls_noblast.write(f"NoAlignments\tDonorIDfailed{numericID_1}\t{cov}\t{qid}\t{qual}\t{iden}\n")
            
            if qid in qidset_ins_too_short:
                f_seg.write(f"no_blast_records_shortINS\t{qid}\n") 
            else:
                f_seg.write(f"no_blast_records\t{qid}\n") 

            continue


        # Write the known segments for each read.

        all_gaps_closed = qid in qidset_all_gaps_closed
        proximity_to_read_end = qid in qidset_proximity_to_read_end
        known_segs = dictn_misc[qid]["known_seg"]

        if all_gaps_closed and proximity_to_read_end:
            f_seg.write(f"all_gaps_closed\t{qid}\t{known_segs}\tCheck_Primer_Regions\n")
        elif all_gaps_closed:
            f_seg.write(f"all_gaps_closed\t{qid}\t{known_segs}\n")
        elif proximity_to_read_end:
            f_seg.write(f"likely_gaps\t{qid}\t{known_segs}\tCheck_Primer_Regions\n")
        else:
            f_seg.write(f"likely_gaps\t{qid}\t{known_segs}\n")


        if args.gaps_allowed or all_gaps_closed:

            sorted_BLAST_partial_horizontal, sorted_BLAST_complete_vertical = blast_rec_prep(dictn_misc[qid]["blast_proof"])
            f_blastall.write(f"{sorted_BLAST_complete_vertical}\n")

            if dict_donor_num[qid] == 1:
                f_stat1.write(f"{cov}\t{sorted_BLAST_complete_vertical}\n")
            elif dict_donor_num[qid] == 2:
                f_stat2.write(f"{cov}\t{read_length}\t{qid}\t{sorted_BLAST_partial_horizontal}\n")
            elif dict_donor_num[qid] == 3:
                f_stat3.write(f"{cov}\t{read_length}\t{qid}\t{sorted_BLAST_partial_horizontal}\n")
            elif dict_donor_num[qid] == 4:
                f_stat4.write(f"{cov}\t{read_length}\t{qid}\t{sorted_BLAST_partial_horizontal}\n")
            elif dict_donor_num[qid] > 4:
                f_stat5plus.write(f"{cov}\t{read_length}\t{qid}\t{sorted_BLAST_partial_horizontal}\n")

        else:
            numericID_1 += 1
            f_fa_noblast.write(f">{qid}\t{cov}\t{qual}\n{read_seq}\n")
            f_cls_noblast.write(f"UnresolvedGaps\tDonorIDfailed{numericID_1}\t{cov}\t{qid}\t{qual}\t{iden}\n")


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ <<<<<<< {timestamp} {os.path.basename(__file__)} finished successfully")