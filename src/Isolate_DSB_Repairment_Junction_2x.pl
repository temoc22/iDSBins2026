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
GetOptions(\%opts,"f:s","r:s","i:s","o:s","s:s","a:s","x:s","y:s","h:s");

if (!defined $opts{f} || !defined $opts{r}  || !defined $opts{i} || !defined $opts{o} || !defined $opts{x} || !defined $opts{y} || defined $opts{h}) {
	die "************************************************************************

	### Isolate the 30bp junction (between MAT locus and insertion) on R1 and R2.
	### Concatenate the junctions and output a FASTA file.

	-------------------
	Required Arguments
	-------------------
	-f FASTQ of high quality R1 
	-r FASTQ of high quality R2
	-i Inserted reads with quality file
	-o The complete name for the output FASTA file
	
	-------------------
	Optional Arguments
	-------------------
	-u The length of junction between MAT locus and insertion [default 30bp, 11bp of MAT locus + 19bp of insertion)
	-t The length of the initial segment to be removed from R1 reads [default 33]
	-e The length of the initial segment to be removed from R2 reads [default 39]
	-h Help

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $ffastq=$opts{f};
my $rfastq=$opts{r};		# raw R2 seqeuences, not processed by PEAR
my $input_stat=$opts{i};
my $output_fa=$opts{o};
my $size_theoretical_upF=$opts{x};
my $size_theoretical_upR=$opts{y};

my $jct_size=(defined $opts{s})?$opts{s}:30;
my $jct_bp_on_amp=(defined $opts{a})?$opts{a}:11;

my $jct_start_F=$size_theoretical_upF-$jct_bp_on_amp;
my $jct_start_R=$size_theoretical_upR-$jct_bp_on_amp;

# Load raw R1 and R2 sequences.

open FFASTQ,"$ffastq" or die $!;
open RFASTQ,"$rfastq" or die $!;	# raw R2 seqeuences, not processed by PEAR

my $id1; my $id2;
my %Fhash; my %Rhash;	# {readID} => the actual sequence line

while (<FFASTQ>) {
	chomp;
    if ($. % 4 == 1)  {
		$id1=(split/\s+/,$_)[0];
		$id1=~s/^@//;
	}elsif($. % 4 == 2){
		$Fhash{$id1}=$_;
	}
}

while (<RFASTQ>) {
	chomp;
    if ($. % 4 == 1)  {
		$id2=(split/\s+/,$_)[0];
		$id2=~s/^@//;
	}elsif($. % 4 == 2){
		$Rhash{$id2}=$_;
	}
}

close RFASTQ;
close FFASTQ;

# Extract and concatenate the two repair junctions.

open INPUT,"$input_stat" or die $!;
open OUTPUT,">$output_fa" or die $!;

while (<INPUT>) {

	chomp;

	next if ($_=~/^$/);

	my $i =(split/\t/,$_)[0];             # 1st column should be readID

	next unless (exists $Fhash{$i});      # essentially skip the header line

	my $seq_rawR1=$Fhash{$i};
	my $seq_rawR2=$Rhash{$i};

	my $jctF= substr ($seq_rawR1, $jct_start_F, $jct_size);
	my $jctR= substr ($seq_rawR2, $jct_start_R, $jct_size);
	my $jctR_revcomp = reverse($jctR =~ tr/ATGCatgc/TACGtacg/r);

	my $str_long=join "",($jctF,$jctR_revcomp);
	print OUTPUT ">$i\n$str_long\n";

}

close OUTPUT;
close INPUT;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}

