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
    > This script removes read pairs with incorrect home indices.  
    > It rescues read pairs if both reads have an average Phred+33 quality score above the specified threshold.

-----------------------------------------------------------------''',
    epilog=' ')


parser.add_argument('-f', type=str, required=True, metavar='FASTQ_R1', dest='input_R1_path',
                    help='R1 FASTQ file')
parser.add_argument('-r', type=str, required=True, metavar='FASTQ_R2', dest='input_R2_path',
                    help='R2 FASTQ file')
parser.add_argument('-g', type=str, required=True, metavar='INDEX_R1', dest='forward_index',
                    help='forward home index (3bp)')
parser.add_argument('-s', type=str, required=True, metavar='INDEX_R2', dest='reverse_index',
                    help='reverse home index (3bp)')
parser.add_argument('-o', type=str, required=True, metavar='PREFIX', dest='out_prefix',
                    help='a prefix to name the outputs \n[e.g. PREFIX.correct.rescued.R1.fastq]') 

parser.add_argument('-q', type=int, required=False, default=25, metavar='QUAL_CUT', dest='quality_threshold',
                    help='min. average phred33 quality score for a read pair with incorrect home indices [Default: 25]')

args = parser.parse_args()


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ >>>>>>> {timestamp} {os.path.basename(__file__)} started")


from utils_idsb import import_fastq_to_dict, write_fastq_from_list_of_strings

def avg_phred33(quality_string):
    """
    Calculate the average Phred+33 quality score for a given quality string.

    Args:
        quality_string (str)): The quality string from the third line of a FASTQ record.

    Returns:
        The average Phred+33 quality score for the given quality string. 
    """
    return sum(ord(char) - 33 for char in quality_string) / len(quality_string) # ord() returns the unicode of a character


def filter_reads(fastq1_dict, fastq2_dict, forward_index, reverse_index, quality_threshold):
    """
    Filter reads based on their home indices and quality scores, categorizing them into ‘correct’, ‘rescued’, and ‘incorrect’.
        (Read pairs with incorrect home indices are classified as ‘rescued’ 
        if both reads have an average Phred+33 quality score above a specified threshold.)

    Args:
        fastq1_dict/fastq2_dict (dict): A dict, mapping cleaned read identifiers from a FASTQ file (str),
            to their corresponding FASTQ records (list[str]).
        forward_index/reverse_index (str): The forward/reverse home index.
        quality_threshold (int): Minimum average Phred+33 quality score for rescued reads.

    Returns:
        Six lists of strings, where every four consecutive strings represent a single FASTQ record:
        - correctR1, correctR2: Correctly indexed reads 
        - rescuedR1, rescuedR2: Reads with incorrect indices but high quality 
        - incorrectR1, incorrectR2: Reads with incorrect indices and low quality 
    """

    correctR1, correctR2, rescuedR1, rescuedR2, incorrectR1, incorrectR2 = [], [], [], [], [], []

    for read_id in fastq1_dict.keys():

        # Match the forward and reverse reads by ID.
        if read_id in fastq2_dict:
            seq1 = fastq1_dict[read_id][1]
            seq2 = fastq2_dict[read_id][1]

            # Check both home indices.
            if seq1.startswith(forward_index) and seq2.startswith(reverse_index):
                correctR1.extend(fastq1_dict[read_id])
                correctR2.extend(fastq2_dict[read_id])

            # Rescue index mismatches when both reads meet the quality cutoff.
            else:
                qual1_avg = avg_phred33(fastq1_dict[read_id][3])
                qual2_avg = avg_phred33(fastq2_dict[read_id][3])

                if qual1_avg > quality_threshold and qual2_avg > quality_threshold:
                    rescuedR1.extend(fastq1_dict[read_id])
                    rescuedR2.extend(fastq2_dict[read_id])

                else:
                    incorrectR1.extend(fastq1_dict[read_id])
                    incorrectR2.extend(fastq2_dict[read_id])

    return correctR1, correctR2, rescuedR1, rescuedR2, incorrectR1, incorrectR2


if __name__ == "__main__":

    FASTQ1_dict = import_fastq_to_dict(args.input_R1_path)
    FASTQ2_dict = import_fastq_to_dict(args.input_R2_path)

    correctR1, correctR2, rescuedR1, rescuedR2, incorrectR1, incorrectR2 = filter_reads(
        FASTQ1_dict, FASTQ2_dict, args.forward_index, args.reverse_index, args.quality_threshold)

    # Write correctly indexed, rescued and rejected reads.
    write_fastq_from_list_of_strings(args.out_prefix + '.correct.rescued.R1.fastq', correctR1+rescuedR1)
    write_fastq_from_list_of_strings(args.out_prefix + '.correct.rescued.R2.fastq', correctR2+rescuedR2)
    write_fastq_from_list_of_strings(args.out_prefix + '.rescued.R1.fastq', rescuedR1)
    write_fastq_from_list_of_strings(args.out_prefix + '.rescued.R2.fastq', rescuedR2)
    write_fastq_from_list_of_strings(args.out_prefix + '.incorrect.R1.fastq', incorrectR1)
    write_fastq_from_list_of_strings(args.out_prefix + '.incorrect.R2.fastq', incorrectR2)

    retained = (len(correctR1) + len(rescuedR1)) // 4
    retained_pct = (retained / len(FASTQ1_dict)) * 100 if len(FASTQ1_dict) > 0 else 0
    print(" ")
    print(f"{len(FASTQ1_dict)} read pairs in total (raw)")
    print(f"{len(rescuedR1)//4} read pairs with incorrect home indices rescued")
    print(f"{len(incorrectR1)//4} read pairs with incorrect home indices removed")
    print(f"{retained} read pairs retained ({retained_pct:.2f}%)")
    print(" ")
    timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    print(f"------------------------------------------------ <<<<<<< {timestamp} {os.path.basename(__file__)} finished successfully")