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
GetOptions(\%opts,"a:s","f:s","r:s","i:s","o:s","s:s","h:s");

if (!defined $opts{a} || !defined $opts{f} || !defined $opts{r} || !defined $opts{i} || !defined $opts{o} || !defined $opts{s} || defined $opts{h}) {
	die "************************************************************************
	
	===================
	    Description
	===================

	===================
	Required Arguments
	===================
	-a FASTQ of PEAR-assmbled read pairs
	-f FASTQ of the remaining unassembled R1 
	-r FASTQ of the remaining unassembled R2 (Note: PEAR converts unassembled R2 reads into their reverse complements)
	-i The combined ReadAlignStats files for <reads with assembled-origin (AO) and unassembled-origin (UNO) insertions>
	-o The full name of the output file

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $SampleID=$opts{s};
my $fq_assembled=$opts{a};
my $fq_unassembled1=$opts{f};
my $fq_unassembled2=$opts{r};
my $stat_uniq_readid=$opts{i};
my $stat_uniq_readseq=$opts{o};

# Load assembled reads.

my $Aid;
my %fq4L_assembled;		# {readID} => all four FASTQ lines concatenated into one string
my %seq_assembled;		# {readID} => the actual sequence line of the current identifier

open FASTQA,"$fq_assembled" or die $!;

while (<FASTQA>){
	chomp;
    if ($. % 4 == 1)  {
		$Aid=(split/\s+/,$_)[0];
		$Aid=~s/^@//;
		$fq4L_assembled{$Aid}=$_."\n";
	} elsif($. % 4 ==2) {
		$fq4L_assembled{$Aid}.=$_."\n";
		$seq_assembled{$Aid}=$_;
	} else {
		$fq4L_assembled{$Aid}.=$_."\n";
	}	
}
close FASTQA;

# Load unassembled read pairs.

open FASTQ1,"$fq_unassembled1" or die $!;

my $Fid; my %fq4L_unassembledF; my %seq_unassembledF;

while (<FASTQ1>) {
	chomp;
    if ($. % 4 == 1)  {
		$Fid=(split/\s+/,$_)[0];
		$Fid=~s/^@//;
		$fq4L_unassembledF{$Fid}=$_."\n";
	} elsif($. % 4 ==2) {
		$fq4L_unassembledF{$Fid}.=$_."\n";
		$seq_unassembledF{$Fid}=$_;
	} else {
		$fq4L_unassembledF{$Fid}.=$_."\n";
	}	
}
close FASTQ1;

open FASTQ2,"$fq_unassembled2" or die $!;

my $Rid; my %fq4L_unassembledR; my %seq_unassembledR;

while (<FASTQ2>) {
	chomp;
    if ($. % 4 == 1) {
		$Rid=(split/\s+/,$_)[0];
		$Rid=~s/^@//;
		$fq4L_unassembledR{$Rid}=$_."\n";
	} elsif($. % 4 ==2) {
		$fq4L_unassembledR{$Rid}.=$_."\n";
		$seq_unassembledR{$Rid}=$_;
	} else {
		$fq4L_unassembledR{$Rid}.=$_."\n";
	}
}

# Group reads with identical sequences.

open STATIN,"$stat_uniq_readid" or die $!;

my $seq;
my %inf;			# {readID} => complete 1Q3B1T line 
my %final;
my %num;			# {readSEQ} => a count for the sequence

while (<STATIN>) {

	chomp;

	my $id =(split/\t/,$_)[0];
	
	next if ($id eq "ID");
	$inf{$id}=$_;                     # store the current ID-1Q3B1T line
	
	if (exists $fq4L_assembled{$id}) {

		$seq=$seq_assembled{$id};					# extract the actual read sequence (used as the key for %final)
		$final{$seq}.="$id;";
		$num{$seq}++;

	} else {
	
		$seq=join '', ($seq_unassembledF{$id},$seq_unassembledR{$id});		#  concatenate [R1 & R2 sequences] (used as the key for %final)

		$final{$seq}.="$id;"; $num{$seq}++;			# same dedup step for unassembled read pairs
	}
}

# Combine alignment records for each unique sequence.

open STATOUT, ">$stat_uniq_readseq" or die $!;
print STATOUT "ID\tReadQuality\tPrimaryAlignIdentity\tPrimaryAlignLength\tReadLength\tType\tNumRepresented\tMemberReadID\n";

open CLS, ">$SampleID\_InsDetected_Sequence_Tracker.txt" or die $!; # selected columns from downstream CLS files will be appended to this tracker
print CLS "Step\tCaseID\tTotalCov\tRepRead\tMemberReads\tStepCov\n";

my $n=0;

foreach my $m (keys %final){

	$n++;
	my $first_member=(split/;/,$final{$m})[0];
	my $stat=$inf{$first_member};
	(my $clean_memStr = $final{$m}) =~ s/;$//;

	print STATOUT "$stat\t$num{$m}\n";
	print CLS "InsDetect\tCollapsed$n\t$num{$m}\t$first_member\t$clean_memStr\t$num{$m}\n";

}
close STATOUT;
close CLS;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}