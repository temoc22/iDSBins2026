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
    > This script filters out reads based on a provided list of read IDs (e.g. those with detected insertions).
    > It can also optionally trim bases from both ends of each read (e.g. to remove 3bp home indices).

-----------------------------------------------------------------''',
    epilog=' ')


in_fmt = parser.add_argument_group('input file(s)')
required = parser.add_argument_group('required arguments')
optional = parser.add_argument_group('optional arguments')


in_fmt.add_argument('-f', type=str, metavar='FASTX1', dest='input_R1_path',
                    help='a forward FASTX file (mutually exclusive with -q; must be used together with -r)')
in_fmt.add_argument('-r', type=str, metavar='FASTX2', dest='input_R2_path',
                    help='a reverse FASTX file (mutually exclusive with -q; must be used together with -f')
in_fmt.add_argument('-q', type=str, metavar='FASTX', dest='input_single_path',
                    help='a single FASTX file (mutually exclusive with -f and -r)')

required.add_argument('-i', type=str, required=True, metavar='ID_LIST', dest='input_stat_path',
                    help='a file containing read identifiers (leading @ or > removed) to be excluded from the input FASTX file(s)')
required.add_argument('--id_col', type=int, required=True, metavar='INT', dest='id_column',
                    help='zero-based column index in -i where read identifiers are located')
required.add_argument('--fmt_i', type=str, required=True, metavar='FX', dest='fmt_in', choices=['fa', 'fq'],
                    help='input format ("fa" or "fq")')
required.add_argument('--fmt_o', type=str, required=True, metavar='FX', dest='fmt_out', choices=['fa', 'fq'],
                    help='output format ("fa" or "fq")')
required.add_argument('--o1', type=str, required=True, metavar='PREFIX1', dest='out_prefix_notfound',
                    help='a prefix to name the output file(s) containing reads not found in -i [e.g. PREFIX1.fastq or PREFIX1_Forward.fastq]')

optional.add_argument('--o2', type=str, required=False, metavar='PREFIX2', dest='out_prefix_found',
                    help='a prefix to name the output file(s) containing reads found in -i (if unspecified, excluded reads will not be written out)')
optional.add_argument('--header', type=str, required=False, default=None, metavar='STR', dest='header_pattern',
                    help='a string used to identify and skip header lines in -i [e.g. "ID"]')
optional.add_argument('--trim1', type=int, required=False, default=0, metavar='NUM', dest='trim_start',
                    help='number of bases to trim from the start of a read [Default: 0bp]')
optional.add_argument('--trim2', type=int, required=False, default=0, metavar='NUM', dest='trim_end',
                    help='number of bases to trim from the end of a read [Default: 0bp]')

args = parser.parse_args()

# Check the single-end and paired-end input options.
if args.input_single_path:
    if args.input_R1_path or args.input_R2_path:
        parser.error("Use either -q, OR both -f and -r ")
elif args.input_R1_path and args.input_R2_path:
    pass  
else:
    parser.error("Must provide either -q, OR both -f and -r")


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ >>>>>>> {timestamp} {os.path.basename(__file__)} started")


from utils_idsb import import_tsv_to_list, output_list_of_strings

def trim_fastx_to_dict(input_path, trim_start=0, trim_end=0, fmt="fq"):
    """
    Reads a FASTQ or FASTA file and trims a specified number of base pairs from the start and/or end of each sequence.

    Args:
        input_path (str): Path to the FASTQ or FASTA file.
        trim_start (int): Number of bp to trim from the start of a read.
        trim_end (int): Number of bp to trim from the end of a read.
        fmt (str): File format, either 'fq' for FASTQ or 'fa' for FASTA.

    Returns:
        dict_trimmed (dict): 
            key (str): Read ID with leading @ or > removed.
            value (list[str]): 
                - FASTQ: [header, trimmed_seq, plus, trimmed_qual]
                - FASTA: [header, trimmed_seq]
    """
    dict_trimmed = {}
    fmt = fmt.lower()

    try:
        with open(input_path, 'r') as file:

            if fmt == "fq":

                while True:
                    header = file.readline().strip()

                    if not header:
                        break # manual reading with while - use break to stop at EOF

                    seq = file.readline().strip()
                    plus = file.readline().strip()
                    qual = file.readline().strip()

                    if len(seq) <= (trim_start + trim_end):
                        continue

                    read_id = header.split()[0].lstrip('@')
                    trimmed_seq = seq[trim_start:len(seq) - trim_end]
                    trimmed_qual = qual[trim_start:len(seq) - trim_end]
                    dict_trimmed[read_id] = [header, trimmed_seq, plus, trimmed_qual]

            elif fmt == "fa":

                header, seq_lines = None, []

                for line in file: # for loop automatically stops at EOF
                    line = line.strip()

                    if not line:
                        continue ; # use continue to skip empty lines

                    if line.startswith('>'):

                        if header and seq_lines: # Evaluates to TRUE for all headers except the very first one

                            full_seq = ''.join(seq_lines) # Necessary if a FA sequence spans multiple lines

                            # Trim the sequence and store the FASTA record.
                            if len(full_seq) > (trim_start + trim_end): 
                                read_id = header.split()[0].lstrip('>')
                                trimmed_seq = full_seq[trim_start:len(full_seq) - trim_end]
                                dict_trimmed[read_id] = [header, trimmed_seq]

                        header = line # Store the new header 
                        seq_lines = [] # Remove the previous sequence

                    else:
                        seq_lines.append(line) # Store/Apeend a (sub)sequence to the seq_lines list

                if header and seq_lines:
                    full_seq = ''.join(seq_lines)
                    if len(full_seq) > (trim_start + trim_end):
                        read_id = header.split()[0].lstrip('>')
                        trimmed_seq = full_seq[trim_start:len(full_seq) - trim_end]
                        dict_trimmed[read_id] = [header, trimmed_seq]
            else:
                raise ValueError("Invalid format. Use 'fq' for FASTQ or 'fa' for FASTA.")

    except FileNotFoundError:
        print(f"Error: The file {input_path} was not found.")
        raise
    except IOError as e:
        print(f"Error reading {input_path}: {e}")
        raise
    except ValueError as ve:
        print(ve)
        raise

    return dict_trimmed

if __name__ == "__main__":

    # Read the identifiers used to split the records.
    id_list_of_tuples = import_tsv_to_list(args.input_stat_path, columns=[args.id_column], skip_pattern=args.header_pattern) # also skip the header line
    id_set = {tup[0] for tup in id_list_of_tuples} # unpack the read identifiers to a set

    valid_formats = {'fa', 'fq'}
    if args.fmt_in not in valid_formats:
        raise ValueError(f"Invalid input format: {args.fmt_in}. Must be one of {valid_formats}.")
    if args.fmt_out not in valid_formats:
        raise ValueError(f"Invalid output format: {args.fmt_out}. Must be one of {valid_formats}.")

    # Split and optionally trim single-end records.
    if args.input_single_path:

        dict_trimmed = trim_fastx_to_dict(args.input_single_path, args.trim_start, args.trim_end, args.fmt_in)

        if args.fmt_in != args.fmt_out:
            dict_trimmed_final = {}
            for read_id, original_entry in dict_trimmed.items():
                dict_trimmed_final[read_id] = [original_entry[0].replace('@', '>'), original_entry[1]] 
        else:
            dict_trimmed_final = dict_trimmed

        reads_not_found, reads_found = [], []
        for read_id, lines_4_or_2 in dict_trimmed_final.items():
            if read_id in id_set:
                reads_found.extend(lines_4_or_2)
            else:
                reads_not_found.extend(lines_4_or_2)

        if args.fmt_out == "fq":
            output_list_of_strings(f"{args.out_prefix_notfound}.fastq", reads_not_found)
            if args.out_prefix_found:
                output_list_of_strings(f"{args.out_prefix_found}.fastq", reads_found)
        else:
            output_list_of_strings(f"{args.out_prefix_notfound}.fasta", reads_not_found)
            if args.out_prefix_found:
                output_list_of_strings(f"{args.out_prefix_found}.fasta", reads_found)

    # Split and optionally trim paired-end records.
    else:

        dict_trimmed1 = trim_fastx_to_dict(args.input_R1_path, args.trim_start, args.trim_end, args.fmt_in)
        dict_trimmed2 = trim_fastx_to_dict(args.input_R2_path, args.trim_start, args.trim_end, args.fmt_in)

        if args.fmt_in != args.fmt_out:
            dict_trimmed1_final, dict_trimmed2_final = {}, {}
            for read_id, original_entry in dict_trimmed1.items():
                dict_trimmed1_final[read_id] = [original_entry[0].replace('@', '>'), original_entry[1]]
            for read_id, original_entry in dict_trimmed2.items():
                dict_trimmed2_final[read_id] = [original_entry[0].replace('@', '>'), original_entry[1]]
        else:
            dict_trimmed1_final = dict_trimmed1
            dict_trimmed2_final = dict_trimmed2

        r1_not_found, r2_not_found, r1_found, r2_found = [], [], [], []
        for read_id in dict_trimmed1_final:
            if read_id in dict_trimmed2_final:
                if read_id in id_set:
                    r1_found.extend(dict_trimmed1_final[read_id])
                    r2_found.extend(dict_trimmed2_final[read_id])
                else:
                    r1_not_found.extend(dict_trimmed1_final[read_id])
                    r2_not_found.extend(dict_trimmed2_final[read_id])

        if args.fmt_out == "fq":
            output_list_of_strings(f"{args.out_prefix_notfound}_Forward.fastq", r1_not_found)
            output_list_of_strings(f"{args.out_prefix_notfound}_Reverse.fastq", r2_not_found)
            if args.out_prefix_found:
                output_list_of_strings(f"{args.out_prefix_found}_Forward.fastq", r1_found)
                output_list_of_strings(f"{args.out_prefix_found}_Reverse.fastq", r2_found)
        else:
            output_list_of_strings(f"{args.out_prefix_notfound}_Forward.fasta", r1_not_found)
            output_list_of_strings(f"{args.out_prefix_notfound}_Reverse.fasta", r2_not_found)
            if args.out_prefix_found:
                output_list_of_strings(f"{args.out_prefix_found}_Forward.fasta", r1_found)
                output_list_of_strings(f"{args.out_prefix_found}_Reverse.fasta", r2_found)

    print(" ")
    print(f"{len(id_set)}\treadIDs flagged for exclusion")

    if args.input_single_path:
        total_retained = len(reads_not_found) // 4 if args.fmt_out == "fq" else len(reads_not_found) // 2
        total_removed = len(reads_found) // 4 if args.fmt_out == "fq" else len(reads_found) // 2
    else:
        total_retained = len(r1_not_found) // 4 if args.fmt_out == "fq" else len(r1_not_found) // 2
        total_removed = len(r1_found) // 4 if args.fmt_out == "fq" else len(r1_found) // 2

    if args.out_prefix_found:
        print(f"{total_removed}\treads matching flagged readIDs written to\t {args.out_prefix_found}.*")
    else:
        print(f"{total_removed}\treads matching flagged readIDs")

    print(f"{total_retained}\treads retained written to {args.out_prefix_notfound}.*")
    print(" ")

    timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    print(f"------------------------------------------------ <<<<<<< {timestamp} {os.path.basename(__file__)} finished successfully")