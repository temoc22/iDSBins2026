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
GetOptions(\%opts,"f:s","r:s","o:s","filter","m:s","p:s","h:s");

if (!defined $opts{f} || !defined $opts{r} || !defined $opts{o} || ($opts{filter} && !defined $opts{m}) || defined $opts{h}) {
	die "************************************************************************
	
	-------------------
	Required Arguments
	-------------------
	-f FASTQ for R1
	-r FASTQ for R2
	-o A suffix for the output FASTQ file
	
	-------------------
	Optional Arguments
	-------------------
	-h Help
	--filter  Exclude the pair if either read is shorter than int(-m × -p).
	-m Maximum read length (required with --filter)
	-p Minimum fraction of maximum read length (default 0.98)

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $prefix=$opts{o};
my $ffastq=$opts{f};
my $rfastq=$opts{r};

my $do_filter=$opts{filter}?1:0;
my $max_possible_read_length=$opts{m}||0;
my $frac=defined $opts{p}?$opts{p}:0.98;
my $min_read_length=int($max_possible_read_length*$frac);

# Load paired read sequences.
open FFASTQ,"$ffastq" or die $!;
open RFASTQ,"$rfastq" or die $!;

my $id1; my $id2;
my %Fhash; my %Rhash;		# {cleaned identifier} the actual sequence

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

# Filter by read length when requested and write concatenated reads.

open FA, ">$prefix\_ConcatenatedR1R2.fasta" or die $!;
open ERR, ">$prefix\_Error_Tracker.txt" if $do_filter;

my $n=0;

foreach my $i (keys %Fhash) {
    if ($do_filter) {
        if (length($Rhash{$i}) < $min_read_length || length($Fhash{$i}) < $min_read_length) {
        	$n++;
        	print ERR "PriorDedupB-UNO\tReadLengthErr$n\tNA\t$i\tNA\tNA\n";
        	next;
        }
    }
    my $string = join "", ($Fhash{$i}, $Rhash{$i});
    print FA ">$i\n$string\n";
}
close FA;
close ERR if $do_filter;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}