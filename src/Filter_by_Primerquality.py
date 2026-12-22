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
    > Filter reads by their primer-region alignment scores.

-----------------------------------------------------------------''',
    epilog=' ')


required = parser.add_argument_group('required arguments')
group_fastq = parser.add_argument_group('required FASTQ file(s)')
optional = parser.add_argument_group('optional arguments')

required.add_argument('-m', type=str, required=True, choices=['Assembled', 'Unassembled'], metavar='MODE', dest='mode',
                    help='[Assembled] requires 1 pear-assembled FASTQ file\n[Unassembled] requires 2 FASTQ files')
required.add_argument('-a', type=str, required=True, metavar='SEQ', dest='fprimer',
                    help='sequence of the forward primer')
required.add_argument('-b', type=str, required=True, metavar='SEQ', dest='rprimer',
                    help='sequence of the reverse primer (matching the orientation of reverse read FASTQ)')
required.add_argument('-o', type=str, required=True, metavar='PREFIX', dest='out_prefix',
                    help='a prefix to name the outputs')
group_fastq.add_argument('-i', type=str, metavar='FASTQ', dest='input_fq_assembled',
                    help='[Assembled mode] a pear-assembled FASTQ file')
group_fastq.add_argument('-f', type=str, metavar='FASTQ', dest='input_fq_unassembledF',
                    help='[Unassembled mode] a FASTQ file for the forward reads')
group_fastq.add_argument('-r', type=str, metavar='FASTQ', dest='input_fq_unassembledR',
                    help='[Unassembled mode] a FASTQ file for the reverse reads')

optional.add_argument('-c', type=int, required=False, default=3, metavar='INT', dest='trim_start',
                    help='length to trim from the start of a read before primer extraction [Default: 3]')
optional.add_argument('-d', type=int, required=False, default=3, metavar='INT', dest='trim_end',
                    help='length to trim from the end of a read before primer extraction [Default: 3]')
optional.add_argument('-p', type=int, required=False, default=-1, metavar='INT', dest='error_penalty',
                    help='penalty applied for a mismatch/gap/frameshift in the alignment [Default: -1]')
optional.add_argument('-q', type=int, required=False, default=2, metavar='INT', dest='match_reward',
                    help='score awarded for a match in the alignment [Default: 2]')
optional.add_argument('-x', type=float, required=False, default=0.85, metavar='PCT', dest='min_pct_perfectPrimerQ',
                    help='relative threshold (as fraction of best possible alignment score) for high-quality classification [Default: 0.85]')
optional.add_argument('-s', type=str, required=False, choices=['R2_raw', 'R2_revcom'], default='R2_raw', metavar='ORI', dest='unassembledR_orientation',
                    help='[R2_raw] Reverse reads with raw reverse-strand sequence (Reverse-strand 5\' to 3\')\n'
                        '[R2_revcom] Reverse reads are reverse-complemented to match forward-strand orientation (Forward-strand 5\' to 3\')')

args = parser.parse_args()


timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
print(f"------------------------------------------------ >>>>>>> {timestamp} {os.path.basename(__file__)} started")


from Bio import SeqIO, Align
from Bio.SeqIO.FastaIO import FastaWriter

def extract_primer_region(seq, trim_len, primer_len, from_end=False):
    if from_end:
        seq = seq[:-trim_len] if trim_len > 0 else seq
        return seq[-primer_len:]
    else:
        seq = seq[trim_len:] if trim_len > 0 else seq
        return seq[:primer_len]


if __name__ == "__main__":

    # Configure the primer alignments.
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = args.match_reward
    aligner.mismatch_score = args.error_penalty
    aligner.open_gap_score = args.error_penalty
    aligner.extend_gap_score = args.error_penalty
    len_primerF = len(args.fprimer)
    len_primerR = len(args.rprimer)
    cutoff_score = (len_primerF + len_primerR) * args.match_reward * args.min_pct_perfectPrimerQ


    if args.mode == "Assembled":

        if not args.input_fq_assembled:
            raise ValueError("-i missing for the [Assembled] mode")
        if args.input_fq_unassembledF or args.input_fq_unassembledR:
            raise ValueError("Assembled mode does not accept -f / -r as input")

        assembled_records = list(SeqIO.parse(args.input_fq_assembled, "fastq"))

        HQ_assembled, LQ_assembled = [], []
        for record in assembled_records:

            assembled_seq = str(record.seq)

            # Extract and score both primer regions in assembled reads.
            primerF_extracted = extract_primer_region(assembled_seq, args.trim_start, len_primerF, from_end=False)
            primerR_extracted = extract_primer_region(assembled_seq, args.trim_end, len_primerR, from_end=True)

            scoreF = aligner.score(args.fprimer, primerF_extracted)
            scoreR = aligner.score(args.rprimer, primerR_extracted)
            total_score = scoreF + scoreR

            if total_score >= cutoff_score:
                HQ_assembled.append(record)
            else:
                LQ_assembled.append(record)

        # Write passing and rejected reads in FASTQ and FASTA format.
        SeqIO.write(HQ_assembled, f"{args.out_prefix}.okPRIMER.fastq", "fastq")
        SeqIO.write(LQ_assembled, f"{args.out_prefix}.errPRIMER.fastq", "fastq")

        with open(f"{args.out_prefix}.okPRIMER.fasta", "w") as handle:
            writer = FastaWriter(handle, wrap=None)
            writer.write_file(HQ_assembled)
        with open(f"{args.out_prefix}.errPRIMER.fasta", "w") as handle:
            writer = FastaWriter(handle, wrap=None)
            writer.write_file(LQ_assembled)

    else:

        if not args.input_fq_unassembledF or not args.input_fq_unassembledR:
            raise ValueError("-f or -r missing for the [Unassembled] mode")
        if args.input_fq_assembled:
            raise ValueError("Unassembled mode does not accept -i as input")

        unassembledF_records = list(SeqIO.parse(args.input_fq_unassembledF, "fastq"))
        unassembledR_records = list(SeqIO.parse(args.input_fq_unassembledR, "fastq"))

        HQ_unassembledF, HQ_unassembledR, LQ_unassembledF, LQ_unassembledR = [], [], [], []
        for recordF, recordR in zip(unassembledF_records, unassembledR_records):

            unassembledF_seq = str(recordF.seq)
            unassembledR_seq = str(recordR.seq)

            # Extract and score primer regions in paired reads.
            primerF_extracted = extract_primer_region(unassembledF_seq, args.trim_start, len_primerF, from_end=False)

            if args.unassembledR_orientation == "R2_raw":
                primerR_extracted = extract_primer_region(unassembledR_seq, args.trim_end, len_primerR, from_end=False)
            else:
                primerR_extracted = extract_primer_region(unassembledR_seq, args.trim_end, len_primerR, from_end=True)

            scoreF = aligner.score(args.fprimer, primerF_extracted)
            scoreR = aligner.score(args.rprimer, primerR_extracted)
            total_score = scoreF + scoreR

            if total_score >= cutoff_score:
                HQ_unassembledF.append(recordF)
                HQ_unassembledR.append(recordR)
            else:
                LQ_unassembledF.append(recordF)
                LQ_unassembledR.append(recordR)

        # Write passing and rejected read pairs.
        SeqIO.write(HQ_unassembledF, f"{args.out_prefix}.forward.okPRIMER.fastq", "fastq")
        SeqIO.write(HQ_unassembledR, f"{args.out_prefix}.reverse.okPRIMER.fastq", "fastq")
        SeqIO.write(LQ_unassembledF, f"{args.out_prefix}.forward.errPRIMER.fastq", "fastq")
        SeqIO.write(LQ_unassembledR, f"{args.out_prefix}.reverse.errPRIMER.fastq", "fastq")

        with open(f"{args.out_prefix}.forward.okPRIMER.fasta", "w") as handle:
            writer = FastaWriter(handle, wrap=None)
            writer.write_file(HQ_unassembledF)
        with open(f"{args.out_prefix}.reverse.okPRIMER.fasta", "w") as handle:
            writer = FastaWriter(handle, wrap=None)
            writer.write_file(HQ_unassembledR)
        with open(f"{args.out_prefix}.forward.errPRIMER.fasta", "w") as handle:
            writer = FastaWriter(handle, wrap=None)
            writer.write_file(LQ_unassembledF)
        with open(f"{args.out_prefix}.reverse.errPRIMER.fasta", "w") as handle:
            writer = FastaWriter(handle, wrap=None)
            writer.write_file(LQ_unassembledR)


    timestamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
    print(f"------------------------------------------------ <<<<<<< {timestamp} {os.path.basename(__file__)} finished successfully for {args.out_prefix}")