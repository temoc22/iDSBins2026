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
GetOptions(\%opts,"g:s","f:s","r:s","s:s","o:s");

if (!defined $opts{g} || !defined $opts{f} || !defined $opts{r}  || !defined $opts{s} || !defined $opts{o} || defined $opts{h} ) {
	die "************************************************************************
	
	-------------------
	Required Arguments
	-------------------
	-g FASTA file of the reference genome
	-f FASTQ file of R1 containing unassembled-read-origin insertions
	-r FASTQ file of R2 (reverse complement of raw R2) containing unassembled-read-origin insertions
	-s The 8-coordinate STAT file for cluster rep. of 3rd-round deduped UNO insertions
	-o A prefix to name the output files

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $fasta=$opts{g};			# fasta file of the reference genome
my $fastq1=$opts{f};		# fastq file of R1 containing unassembled-read-origin insertions
my $fastq2=$opts{r};
my $estimate= $opts{s};
my $sampleID= $opts{o};

# Load the reference genome.

my $id3;
my %str; 	# {cleaned read identifier} => the actual squence of the read

open FASTA, "$fasta" or die $!;
while (<FASTA>) {
	chomp;
	if (/^>(\S+)/) {
		$id3 = $1;
	} else {
		$str{$id3} .= $_;
	}
}
close FASTA;

# Load the unassembled read pairs.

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

# Fill the unsequenced interval between the reads from the reference genome.
open COORD8, "$estimate" or die $!;
open FULLSEQ, ">$sampleID\-fromUnassembled_EstFullRead.fasta" or die $!;
open INSSEQ, ">$sampleID\-fromUnassembled_EstInsertedSeq.fasta" or die $!;

while (<COORD8>) {

	chomp;
	s/\r//g;

	my ($old_cov,$id,$chr,$avgIden,$Inslength,
		$pLeftmost,$pMiddle1,$pMiddle2,$pRightmost,$qstartR1,$qstartR2,$qendR1,$qendR2,
		$read1_length,$read2_length,$avgQual,$strand,$cov) = split;

	my $string1=$seq_R1_raw{$id};
	my $InsUplength=$read1_length-$qstartR1+1;								# length of [alignment's start pos. on R1 ~ end of R1]
	my $InsUpstring=substr $seq_R1_raw{$id},($qstartR1-1),$InsUplength;		# seq of 	[alignment's start pos. on R1 ~ end of R1]
	
	my $lengthM=($pMiddle2-$pMiddle1+1);									# length of MidString (defined by the p-cood of the two alignemnts)
	my $string2=substr $str{$chr},$pMiddle1,$lengthM;						# seq of	MidString (extracted from the reference genome)
	my $InsMidString;														# seq of	MidString* (might be the revComple of the original)
	if ($strand eq "+"){
		$InsMidString=$string2;
	}else{
		$string2=~tr/atcgATCG/tagcTAGC/;
		$InsMidString=reverse $string2;
	}

	my $string3=$seq_R2_revComp{$id};
	my $InsDownstring=substr $seq_R2_revComp{$id}, 0,$qendR2;				# seq of 	[start of R2 ~ alignment's end pos. on R2] 

	# Join the two reads and the inferred middle sequence.
	my $seq_R1R2_plusMiddle=join "",($string1,$InsMidString,$string3);						# complete R1 + MidString(*) + complete R2*
	my $seq_INS_plusMiddle=join "",($InsUpstring,$InsMidString,$InsDownstring);				# UpString + MidString(*) + DownString

	print FULLSEQ ">$id\n$seq_R1R2_plusMiddle\n";
	print INSSEQ ">$id\n$seq_INS_plusMiddle\n";
	
}

close COORD8;
close FULLSEQ;
close INSSEQ;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}