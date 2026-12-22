#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;
use File::Basename;
my $script_name = basename($0);

# Original author: Xin Wang
# Principal Investigator: Kaifu Chen
# Email: xin.wang@childrens.harvard.edu

# Revised and Adapted by: Xinhui Zhang
# Principal Investigator: Weiwei Dang
# Email: xinhui.zhang@bcm.edu

print "\n";
my %opts;
GetOptions(\%opts,"a:s","b:s","g:s","f:s","r:s","s:s","o:s","v:s","e:s","h:s");

if ( !defined $opts{a}|| !defined $opts{b} || !defined $opts{g}  || !defined $opts{f} || !defined $opts{r} || !defined $opts{s} || !defined $opts{o} || defined $opts{h}) {
       	die "************************************************************************

			-g: Yeast genome sequence
			-m: forward reads
			-n: reverse reads
			-f: Estimated two donor Blast results
			-t: Sample name
			-o: Output of the estimated files
			
			-h: help

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $anno=$opts{a};		# annotated donor index, derived from blast results of [R1 + Midstring + R2*]
my $blast=$opts{b};		# blast results of [R1 + Midstring + R2*]

my $fasta=$opts{g};		# fasta file of the reference genome
my $fastq1=$opts{f};	# fastq file of R1 containing unassembled-read-origin insertions
my $fastq2=$opts{r};

my $estimate=$opts{s};
my $sampleID=$opts{o};

my $size_theoretical_upF=(defined $opts{v})?$opts{v}:44;
my $size_theoretical_upR=(defined $opts{e})?$opts{e}:41;

# Load reference sequences.

my $id3;
my %genomicSeq; 	# {cleaned read identifier} => the complete genomic sequence 

open FASTA, "$fasta" or die $!;
while (<FASTA>) {
	chomp;
	if (/^>(\S+)/) {
		$id3 = $1;
	} else {
		$genomicSeq{$id3} .= $_;
	}
}
close FASTA;

# Load the forward and reverse reads.

my $id4;
my $id5;
my %seq_R1_raw;			# {cleaned read identifier} => the actual squence of R1
my %seq_R2_revComp;		# {cleaned read identifier} => the actual squence of the R2* 

open FASTQ1, "$fastq1" or die $!;
while (<FASTQ1>) {
	chomp;
	if ($. % 4 == 1) {
		($id4) = (split)[0];
		$id4 =~ s/^@//;
	} elsif ($. % 4 == 2) {
		$seq_R1_raw{$id4} = $_;
	}
}
close FASTQ1;

open FASTQ2, "$fastq2" or die $!;
while (<FASTQ2>) {
	chomp;
	if ($. % 4 == 1) {
		($id5) = (split)[0];
		$id5 =~ s/^@//;
	} elsif ($. % 4 == 2) {
		$seq_R2_revComp{$id5} = $_;
	}
}
close FASTQ2;

# Identify alternative donor loci from alignments of the reconstructed read.

open BLAST,"$blast" or die $!;

my %hash;	# {query id} 

my %str; 	# {query id} 

while (<BLAST>) {

	chomp;

	my @array = split /\s+/, $_;
	my ($qid, $identity, $score) = @array[0,2,12];
	my $information=$_;

	if (!exists $hash{$qid}){

		$str{$qid}->{iden}=$identity;
		$str{$qid}->{score}=$score;
		$str{$qid}->{string}=$information;	# the complete BLAST line
		$hash{$qid}++;

	}else{

		if ($identity/$str{$qid}->{iden} >= 0.99 && $score/$str{$qid}->{score} >= 0.95 ){

			$str{$qid}->{string}.="\n".$information;	# Append the alternative BLAST alignment as a new line
			$hash{$qid}++;
		}

	}

}
close BLAST;

# Index the annotations by donor interval.

open BED,"$anno" or die $!;

my %index_anno;	# {'chr:start:end'}  (donor's coordinates on the reference sequence)

while (<BED>){	

	chomp;

	my ($chr_BLAST,$start_BLAST,$end_BLAST,
		$chr_closestFT,$start_closestFT,$end_closestFT,
		$symbol_closestFT,$distance_closestFT)=(split/\t/,$_)[0,1,2,6,7,8,12,13];

	my ($start_BLAST_corrected,$end_BLAST_corrected)=($end_BLAST>$start_BLAST)?($start_BLAST,$end_BLAST):($end_BLAST,$start_BLAST);

	my $key_BLAST_coord=join ":",($chr_BLAST,$start_BLAST_corrected,$end_BLAST_corrected);							# hash key (identified donor)
	my $value_closestFT=join ":",($chr_closestFT,$start_closestFT,$end_closestFT, $symbol_closestFT,$distance_closestFT);		# hash value (annotation)
	$index_anno{$key_BLAST_coord}=$value_closestFT;

}

close BED;

open COORD8,"$estimate" or die $!;

open FTABLE,">$sampleID\_Ftable_fromUnassembled.txt" or die $!;
open TRACKER,">$sampleID\_readID_Incorrect_EstFullRead.txt" or die $!;
open BED,">$sampleID\_EstBoundary.bed" or die $!;

my $n=0;			# a numeric identifier, used to consturct 'Case' ID (i.e. E1, E2, etc.)

while (<COORD8>) {	# Loop over cluster reps' 8-COOR line

	chomp;
	s/\r//g;

	my ($cov_dedupB,$id,$chr,$avgIden,$Inslength,
		$pLeftmost,$pMiddle1,$pMiddle2,$pRightmost,$qstartR1,$qstartR2,$qendR1,$qendR2,
		$read1_length,$read2_length,$avgQual,$strand,$cov_dedupC) = split;

	$n++; 
	
	# Compare the reconstructed alignment with the estimated boundaries.

	my $pcoord_PrimaryLocus=join ":",($chr,$pLeftmost,$pRightmost);

	if (!exists $index_anno{$pcoord_PrimaryLocus}){

		print TRACKER "$id\n";

	} else {

		# Annotate the primary and alternative loci.

		my ($chr_closestFT,$start_closestFT,$end_closestFT,$symbol_closestFT,$closestFT_distance)=split ":",$index_anno{$pcoord_PrimaryLocus};
		
		my $distance_type;																		# the 'DistanceDescript' column
		if ($start_closestFT == -1 && $end_closestFT == -1){
			$symbol_closestFT="UNANNOTATED";
			$distance_type="UNANNOTATED";
			$closestFT_distance="UNANNOTATED";
		}elsif($closestFT_distance != 0){
			$distance_type="PROXIMITY";
		}elsif($start_closestFT <= $pLeftmost && $pRightmost <= $end_closestFT){
			$distance_type="ENTIRE";
		}else{
			$distance_type="PARTIALLY";
		}
		
		my $distance_bin;	# [metric] distance to the closest feature (discrete)
		if ($start_closestFT == -1 && $end_closestFT == -1){
			$distance_bin = "UNANNOTATED";
		} elsif (abs($closestFT_distance) <= 5000 ) {
			$distance_bin = "DistA_5kb_lower";
		} elsif (abs($closestFT_distance) <= 50000) {
		    $distance_bin = "DistB1_5kb_50kb";
		} elsif (abs($closestFT_distance) <= 200000) {
		    $distance_bin = "DistB2_50kb_200kb";
		} elsif (abs($closestFT_distance) <= 1_000_000) {
		    $distance_bin = "DistB3_200kb_1Mb";
		} else {
		    $distance_bin = "DistC_1Mb_greater";
		}

		my @inf=split/\n/,$str{$id}->{string};
				
		my $annoStr_allALT="";
		my $numALT = 0;

		if ($#inf<1){
			$annoStr_allALT="NO";

		}else{

			foreach my $i (1..$#inf){

				my ($chr_currentALT,$iden_currentALT,$alignLength_currentALT,$pstart_currentALT,$pend_currentALT)=(split/\t/,$inf[$i])[1,2,3,9,10];

				my $strand_currentALT=($pstart_currentALT<$pend_currentALT)?"+":"-";
				my $pstart_currentALT_corrected=($pstart_currentALT<$pend_currentALT)?$pstart_currentALT:$pend_currentALT;
				my $pend_currentALT_corrected=($pstart_currentALT<$pend_currentALT)?$pend_currentALT:$pstart_currentALT;

				my $pcoord_currentAltLocus=join ":",($chr_currentALT,$pstart_currentALT_corrected,$pend_currentALT_corrected);
				my $currentALT_closestFT=$index_anno{$pcoord_currentAltLocus};
				my ($start_closestFT_currentALT, $end_closestFT_currentALT)=(split ":",$currentALT_closestFT)[1,2];
				next if $start_closestFT_currentALT == -1 && $end_closestFT_currentALT == -1;

				$numALT++;
				next if $numALT >10;

				my $annoStr_currentALT=join":",($chr_currentALT,$pstart_currentALT_corrected,$pend_currentALT_corrected,$iden_currentALT,$alignLength_currentALT,$strand_currentALT,$currentALT_closestFT);

				$annoStr_allALT.=$annoStr_currentALT.";";
				
			}

			if ($annoStr_allALT eq "") {
				$annoStr_allALT = "NO";
			}
			
		}

		# Extract junction sequences.
		my $upjunction = substr $seq_R1_raw{$id},$size_theoretical_upF-15,30;
		my $downjunction = substr $seq_R2_revComp{$id},$read2_length-$size_theoretical_upR-15,30;

		my $ndonor=1;
		if ($qstartR1 >60 || ($read2_length-$qendR2) >60){
			$ndonor="1orMore";
		}

		# Reconstruct the full read and inserted sequence.

		my $string1=$seq_R1_raw{$id};
		my $InsUplength=$read1_length-$qstartR1+1;								# length of [alignment's start pos. on R1 ~ end of R1]
		my $InsUpstring=substr $seq_R1_raw{$id},($qstartR1-1),$InsUplength;		# seq of 	[alignment's start pos. on R1 ~ end of R1]
		
		my $lengthM=($pMiddle2-$pMiddle1+1);									# length of 	MidString (defined by the p-cood of the two alignemnts)
		my $string2=substr $genomicSeq{$chr},$pMiddle1,$lengthM;				# seq of		MidString (extracted from the reference genome)
		my $InsMidString;														# seq of		MidString* (might be the revComple of the original)
		if ($strand eq "+"){
			$InsMidString=$string2;
		} else{
			$string2=~tr/atcgATCG/tagcTAGC/;
			$InsMidString=reverse $string2;
		}

		my $string3=$seq_R2_revComp{$id};
		my $InsDownstring=substr $seq_R2_revComp{$id},0,$qendR2;				# seq of 	[start of R2 ~ alignment's end pos. on R2] 

		my $seq_R1R2_plusMiddle=join "",($string1,$InsMidString,$string3);						# complete R1 + MidString(*) + complete R2*
		my $seq_INS_plusMiddle=join "",($InsUpstring,$InsMidString,$InsDownstring);				# UpString + MidString(*) + DownString

		# Write the insertion record.
		print BED "$chr\t$pLeftmost\t$pRightmost\t$id\t0\t$strand\n";
		print FTABLE 
		"ES1_Case$n\t$id\t$sampleID\t$seq_R1R2_plusMiddle\t$seq_INS_plusMiddle\t$Inslength\t$ndonor\t" .
		"$avgIden\t$cov_dedupC\t$avgQual\t$chr\t" .
		"$pLeftmost\t$pRightmost\t$strand\t" .
		"$symbol_closestFT\t$closestFT_distance\t$distance_bin\t$distance_type\t" .
		"$numALT\t$annoStr_allALT\t$upjunction\t$downjunction\n";
	}
}

close COORD8;
close FTABLE;
close TRACKER;
close BED;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}