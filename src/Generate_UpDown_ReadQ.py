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
    > This script generates the ReadQ statistics file for read pairs.
    > Each read is divided into:
      [Upstream segment] 
      --- The first half of the read (length = half of the target amplicon region, w/o insertions)
      --- Expected to cover the regions flanking the induced DSB
      [Downstream segment] 
      --- The remaining sequence
      --- Expected to span the DSB site and thus may include inserted sequence.
    > For each segment, the script calculates an average Phred+33 quality score.
    > Read pairs where either read is shorter than the upstream segment are skipped.
    > Only the ReadQ statistics file is written.

-----------------------------------------------------------------''',
    epilog=' ')


required = parser.add_argument_group('required arguments')

required.add_argument('-f', type=str, required=True, metavar='FASTQ1', dest='input_R1_path',
                    help='FASTQ file for forward reads')
required.add_argument('-r', type=str, required=True, metavar='FASTQ2', dest='input_R2_path',
                    help='FASTQ file for reverse reads')
required.add_argument('-s', type=int, required=True, metavar='AMP_SIZE', dest='amp_size',
                    help='size of the no-insertion baseline amplicon [e.g. 79bp DSB flanking area + 6bp home indices]')
required.add_argument('-o', type=str, required=True, metavar='PREFIX', dest='out_prefix',
                    help='a prefix to name the outputs') 

args = parser.parse_args()


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ >>>>>>> {timestamp} {os.path.basename(__file__)} started")


def read_ONE_fastq_record(input_file, input_path):
    """
    Read one FASTQ record from an opened file.

    Args:
        input_file: An opened FASTQ file handle.
        input_path (str): The path to the FASTQ file, only used for error messages.

    Returns:
        tuple[str] or None:
            - None if the end of file is reached.
            - A tuple containing the four FASTQ lines for one read.
    """
    header = input_file.readline().strip()
    if not header:
        return None

    seq = input_file.readline().strip()
    plus = input_file.readline().strip()
    qual = input_file.readline().strip()

    if not (seq and plus and qual):
        raise ValueError(f"Incomplete FASTQ record found in {input_path}")

    return header, seq, plus, qual


def import_paired_fastq(input_R1_path, input_R2_path):
    """
    Import paired FASTQ records by reading the two files in parallel.

    Args:
        input_R1_path/input_R2_path (str): Paths to the paired FASTQ files.

    Yields:
        tuple[str]:
            The cleaned read id, followed by the quality strings of R1 and R2.
    """
    with open(input_R1_path, 'r', encoding='utf-8') as file1, open(input_R2_path, 'r', encoding='utf-8') as file2:

        while True:
            R1_fastq4L = read_ONE_fastq_record(file1, input_R1_path)
            R2_fastq4L = read_ONE_fastq_record(file2, input_R2_path)

            if R1_fastq4L is None and R2_fastq4L is None:
                break
            if R1_fastq4L is None or R2_fastq4L is None:
                raise ValueError("The paired FASTQ files do not contain the same number of reads.")

            read_id1 = R1_fastq4L[0].split()[0].lstrip('@')
            read_id2 = R2_fastq4L[0].split()[0].lstrip('@')

            if read_id1 != read_id2:
                raise ValueError(
                    "The paired FASTQ files are not synchronized by read id:\n"
                    f"R1 = {read_id1}\n"
                    f"R2 = {read_id2}"
                )

            yield read_id1, R1_fastq4L[3], R2_fastq4L[3]


def calc_updown_qual(quality_string, up_size):
    """
    Calculate the average Phred33 quality scores for upstream and downstream regions of a read.

    Args:
        quality_string (str): The quality string from the third line of a FASTQ record.
        up_size (int): The length of the upstream region of the read.

    Returns:
        The average quality scores for the upstream & downstream segments of the input string.
    """
    if len(quality_string) <= up_size:
        return 0, 0

    avgqual_up = round(sum(ord(c) - 33 for c in quality_string[:up_size]) / up_size, 6)
    avgqual_down = round(sum(ord(c) - 33 for c in quality_string[up_size:]) / (len(quality_string) - up_size), 6)

    return avgqual_up, avgqual_down


def calc_ONE_read_pair_5qual(read_id, qual1, qual2, up_size):
    """ 
    Calculate the five ReadQ statistics for one read pair.

    Args:
        read_id (str): A cleaned read id from the paired FASTQ files.
        qual1/qual2 (str): The quality strings from R1 and R2.
        up_size (int): The length of the upstream region of the read, which is used to divide the read for quality calculation.

    Returns:
        tuple_ID_5qual (tuple) or None:
            The cleaned read id (str), followed by 5 read quality scores (float) for the read pair.
            Returns None if either read in the pair is too short.
    """
    if len(qual1) < up_size or len(qual2) < up_size:
        return (read_id, 0, 0, 0, 0, 0)

    R1_avgqual_up, R1_avgqual_down = calc_updown_qual(qual1, up_size)
    R2_avgqual_up, R2_avgqual_down = calc_updown_qual(qual2, up_size)
    R1R2_avgqual_down = (R1_avgqual_down + R2_avgqual_down) / 2 if (R1_avgqual_down + R2_avgqual_down) > 0 else 0
    R1R2_avgqual_down = round(R1R2_avgqual_down, 6)

    return (read_id, R1_avgqual_up, R1_avgqual_down, R2_avgqual_up, R2_avgqual_down, R1R2_avgqual_down)


def generate_ReadQ_file(input_R1_path, input_R2_path, output_path, amp_size):
    """ 
    Generate the ReadQ statistics file from paired FASTQ files.

    Args:
        input_R1_path/input_R2_path (str): Paths to the paired FASTQ files.
        output_path (str): Path to the output ReadQ file.
        amp_size (int): The size of the amplicon locus (w/o insertions), required to define the upstream and downstream regions of a read.

    Returns:
        None: This function writes the ReadQ statistics file and does not return any value.
    """
    stat_header = "ID\tR1_UPSTREAM\tR1_DOWNSTREAM\tR2_UPSTREAM\tR2_DOWNSTREAM\tAVG_R1DOWN_R2DOWN"

    try:
        with open(output_path, 'w') as output_file:
            output_file.write(stat_header + '\n')

            for read_id, qual1, qual2 in import_paired_fastq(input_R1_path, input_R2_path):
                tuple_ID_5qual = calc_ONE_read_pair_5qual(read_id, qual1, qual2, amp_size // 2)

                if tuple_ID_5qual:
                    output_file.write('\t'.join(map(str, tuple_ID_5qual)) + '\n')
    except IOError as e:
        print(f"Error writing to {output_path}: {e}")
        raise


if __name__ == "__main__":

    # Calculate upstream and downstream quality scores for each pair.
    generate_ReadQ_file(
        args.input_R1_path, args.input_R2_path, f"{args.out_prefix}_ReadQ.txt", args.amp_size)

    timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    print(f"------------------------------------------------ <<<<<<< {timestamp} {os.path.basename(__file__)} finished successfully")
