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
GetOptions(\%opts,"i:s","o:s","g:s","b:s","f:s","r:s","h:s");

if (!defined $opts{g} ||!defined $opts{f} || !defined $opts{r} ||!defined $opts{i}|| !defined $opts{o} ||defined $opts{h}) {
	die "************************************************************************
	Usage: extract_fastq.pl -g Assembled Reads -f Unassembled R1 -r Unassembled R2 -i index -c Clustering Files With Coverage -o Blast_output 
	
	### Here divide all the representive reads into assembled reads, unassembled reads. We setup assembled as the first prioxity.

	
	Request Parameters:
	-g Assembled fastq
	-f Unassembled forward reads
	-r Unassembled reverese reads (Note: PEAR converts the sequence of any unassembled R2 reads into their reverse complements)
	-i Clustering File with coverage, read quality and identity. This provide the coverage, read quality, identity of each represent insertions generated before.
	-o Output substring of mutiple insertion types
	
	Optional Restriction Parameters:
	-h Help

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $fq_assembled=$opts{g};
my $fq_unassembled1=$opts{f};
my $fq_unassembled2=$opts{r};
my $cls=$opts{i};
my $SampleID=$opts{o};

# Load assembled reads.

my $Aid;
my %hash0;           # {Aid} => all four FASTQ lines concatenated into one string
my %string0;         # {Aid} => the actual sequence line of the current identifier

open AOFQ,"$fq_assembled" or die $!;

while (<AOFQ>){
	chomp;
    if ($. % 4 == 1)  {
		$Aid=(split/\s+/,$_)[0];
		$Aid=~s/^@//;
		$hash0{$Aid}=$_."\n";
	}elsif($. % 4 ==2){
		$hash0{$Aid}.=$_."\n";
		$string0{$Aid}=$_;
	}else{
		$hash0{$Aid}.=$_."\n";
	}
}
close AOFQ;

# Load unassembled read pairs.

open UNOFQ1,"$fq_unassembled1" or die $!;

my $Fid;  my %hash1;  my %string1;

while (<UNOFQ1>) {
	chomp;
    if ($. % 4 == 1)  {
		$Fid=(split/\s+/,$_)[0];
		$Fid=~s/^@//;
		$hash1{$Fid}=$_."\n";
	}elsif($. % 4 ==2){
		$hash1{$Fid}.=$_."\n";
		$string1{$Fid}=$_;
	}else{
		$hash1{$Fid}.=$_."\n";
	}
	
}
close UNOFQ1;

open UNOFQ2,"$fq_unassembled2" or die $!;

my $Rid;  my %hash2; my %string2;

while (<UNOFQ2>) {
	chomp;
    if ($. % 4 == 1)  {
		$Rid=(split/\s+/,$_)[0];
		$Rid=~s/^@//;
		$hash2{$Rid}=$_."\n";
	}elsif($. % 4 ==2){
		$hash2{$Rid}.=$_."\n";
		$string2{$Rid}=$_;
	}else{
		$hash2{$Rid}.=$_."\n";
	}
	
}
close UNOFQ2;

open INPUT,"$cls" or die $!;	# CLS file after dedupA, records not separated by read-origin yet

open ASEM,">$SampleID\_DedupA-fromAssembled.fastq";
open UASEM,">$SampleID\_DedupA-fromUnassembled_Forward.fastq";
open UBSEM,">$SampleID\_DedupA-fromUnassembled_Reverse.fastq";

open ASEMA,">$SampleID\_DedupA-fromAssembled.fasta";
open UASEMA,">$SampleID\_DedupA-fromUnassembled_Forward.fasta";
open UBSEMA,">$SampleID\_DedupA-fromUnassembled_Reverse.fasta";

open CLS,">$SampleID\_DedupA-byOrigin_CLS.txt";

print CLS "DedupRound\tCaseID\tTotalCov\tRepRead\tRepQual\tRepIden\tMemberRead\tMemberQual\tMemberIden\tMemberCov\tIteration\n";

# Separate cluster representatives by read origin.

while (<INPUT>){

	chomp;

	my $id =(split/\t/,$_)[2];    # the READ identifier of the cluster-rep or the unique sequence

	next if ($id eq "RepRead");
	
	if (exists $hash0{$id}){
		print ASEM "$hash0{$id}";
		print ASEMA ">$id\n$string0{$id}\n";
		print CLS "DedupA-AO\t$_\n";              # 'DedupA-AO' + the current CLS line
		
	}else{
		print UASEM "$hash1{$id}";
		print UBSEM "$hash2{$id}";
		print UASEMA ">$id\n$string1{$id}\n";
		print UBSEMA ">$id\n$string2{$id}\n";
		print CLS "DedupA-UNO\t$_\n";            # 'DedupA-UNO' + the current CLS line 
		
	}
}

close INPUT;
close ASEM;
close ASEMA;
close UASEM;
close UBSEM;
close UASEMA;
close UBSEMA;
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