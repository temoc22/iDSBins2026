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
GetOptions(\%opts,"i:s","o:s","h:s");
if (!defined $opts{i} || !defined $opts{o} || defined $opts{h}) {
	die "************************************************************************
	
	-------------------
	Required Arguments
	-------------------
	-g Final clustering with read and read coverage
	-i Final raw insertion events
	-o Final high quality events, we sorted the single donor insertions, then multiple donor insertions and final unclear insertions.
	
************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input_ftable=$opts{i};			# the ftable file containing all donor-identifiable insertions
my $SampleID=$opts{o};

open INPUT,"$input_ftable" or die $!;
open ONE,">$SampleID\_Ftable3_DedupFinal_QcFinal_1d.txt" or die $!;
open MU,">$SampleID\_Ftable3_DedupFinal_QcFinal_md.txt" or die $!;
open ERR,">$SampleID\_FinalQC_Error_Tracker.txt" or die $!;

my $n=0; # numeric ID for LowCovLowQual cases

while (<INPUT>){

	chomp;

	my @fields = split /\t/;
	my ($case_id,$read_id,$sample_id,$full_read,$ins_seq,$ins_length,$donor_num,
		$iden,$cov,$qual,$chr,
		$start,$end,$strand,
		$closest_ft,$ft_dist_continuous,$ft_dist_discrete,$ft_overlap,
		$alt_loci_num,$alt_loci,$jct_up,$jct_down
		) = @fields;

	# Exclude insertions with both low coverage and low quality.

	if ($cov <=2 && $qual<25){
		$n+=1;
		print ERR "FinalQC\tLowCovLowQual$n\tNA\t$read_id\tNA\tNA\n";
		next;
	}

	# Flag unassembled reads and split the records by donor group.
	push @fields, ($case_id =~ /^E/) ? "YES" : "NO";

	my $fstring = join "\t", @fields;

	if ($donor_num eq "1" && $iden ne "Unknown") {
		print ONE "$fstring\n" ;
	} else {
		print MU "$fstring\n";
	}
	
}

close INPUT;
close ONE;
close MU;
close ERR;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}