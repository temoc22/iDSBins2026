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
GetOptions(\%opts,"i:s","o:s");

if (!defined $opts{i} || !defined $opts{o} ) {
	die "************************************************************************

	Export donor coordinates from BLAST results to a BED file.

	-------------------
	Required Arguments
	-------------------
	-i Default + BLASTn-short combined results for 2nd-round deduped reads with assembled-origin insertions
	-o Full name of the output BED file

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input=$opts{i};
my $output=$opts{o};

open INPUT,"$input" or die $!;
open OUTPUT,">$output" or die $!;

while (<INPUT>) {

	chomp;
	s/\r//g;

	# Order the BLAST subject endpoints and retain the alignment strand.
	# -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
	my ($qid,$pid,$identity,$align_length,$mismatches,$gap_number,$gap_bp,$qstart,$qend,$qlength,$pstart_raw,$pend_raw,$plength,$score,$evalue)=split/\s+/,$_;

	my $pstart = ($pend_raw>$pstart_raw) ? $pstart_raw : $pend_raw;
	my $pend = ($pend_raw>$pstart_raw) ? $pend_raw : $pstart_raw;
	my $strand = ($pend_raw>$pstart_raw) ? "+" : "-";

	print OUTPUT "$pid\t$pstart\t$pend\t$qid\t0\t$strand\n";
	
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