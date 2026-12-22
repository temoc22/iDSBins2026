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
GetOptions(\%opts,"i:s","e:s","m:s","b:s","s:s","g:s","o:s","h:s");

if ( !defined $opts{i} || !defined $opts{e} || !defined $opts{m} || !defined $opts{b} || !defined $opts{s} || !defined $opts{g} || !defined $opts{o} || defined $opts{h}) {
	die "************************************************************************

	Required arguments: -i FTABLE -e EXPECTED_SEQUENCES -m PREFIX_MAP -b BLACKLIST -g INCOMPLETE_READ_IDS -s SAMPLE -o SUFFIX

************************************************************************\n\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $ftable = $opts{i};
my $expected = $opts{e};
my $prefix_map = $opts{m};
my $blacklist = $opts{b};
my $incomplete = $opts{g};
my $SampleID = $opts{s};
my $suffix = $opts{o};

# Index expected reference sequence names.

my %expected;
my @expected_ordered;		# an array of seqname, in the same order as the input file

open EXP, "$expected" or die $!;

while (<EXP>) {
	chomp;
	s/\r//g;
	$expected{$_} = 1;
	push @expected_ordered, $_;
}

close EXP;

# Load the prefix map and blacklist intervals.

my @prefix_map;

open MAP, "$prefix_map" or die $!;

while (<MAP>) {
	chomp;
	s/\r//g;

	my ($chr_BLAST_prefix, $chr_recodedLong, $chr_recoded1, $chr_recoded2) = split /\t/;

	if (!exists $expected{$chr_recodedLong}) {
		die "------------------------------------------------ !!!!!!! $script_name: Unexpected group '$chr_recodedLong' in prefix mapping file\n";
	}

	push @prefix_map, { prefix => $chr_BLAST_prefix, recodedLong => $chr_recodedLong };
}

close MAP;

my %blacklist;

open BLACK, "$blacklist" or die $!;

while (<BLACK>) {

	chomp;
	s/\r//g;

	my ($chr, $start, $end, $chr_recodedLong) = split /\t/;

	if (!exists $expected{$chr_recodedLong}) {
		die "------------------------------------------------ !!!!!!! $script_name: Unexpected group '$chr_recodedLong' in blacklist file\n";
	}

	push @{ $blacklist{$chr} }, [$start, $end, $chr_recodedLong];
}

close BLACK;

# Load read IDs with incomplete donor identification.

open GAP, "$incomplete" or die $!;

my %donorNumID_incomplete;

while (<GAP>) {
    chomp;
    $donorNumID_incomplete{$_} = 1;
}

close GAP;

my %ins_type;		# {ID1/ES1/ID2/etc.} => 1
my %count;

open OUTPUT, ">$SampleID\_perCaseID_Classification_$suffix.txt" or die $!;
open IFTABLE, "$ftable" or die $!;

while (<IFTABLE>) {

	chomp;
	my @ftable_current=(split/\t/,$_);
	my ($case_id,$read_id,$sample_id,$full_read,$ins_seq,$ins_length,$donor_num,
		$iden,$cov,$qual,$chr_BLAST,
		$start_ftable,$end_ftable,$strand,
		$closest_ft,$ft_dist_continuous,$ft_dist_discrete,$ft_overlap,
		$alt_loci_num,$alt_loci,$jct_up,$jct_down,
		$uno_YN,$offset_pstart,$offset_pend
		) =@ftable_current;

	next if $chr_BLAST =~ /;/;

	my ($case_prefix) = split /_/, $case_id, 2;
	if ($case_prefix ne "ID0") {
		$ins_type{$case_prefix} = 1;}

	my $chr_recoded;
	if ($case_prefix eq "ID0") {
		$chr_recoded = "Unknown";

	# Check whether the donor interval matches a blacklisted region.
	} elsif (exists $blacklist{$chr_BLAST}) {

		for my $interval (@{ $blacklist{$chr_BLAST} }) { # multiple blacklisted intervals may exist on the same chromosome

			my ($start, $end, $chr_recodedLong) = @$interval;

			if ($start_ftable >= $start && $start_ftable <= $end) {
				$chr_recoded = $chr_recodedLong;
				last;
			}
		}
	}

	# Recode the primary donor chromosome.
	if (!defined $chr_recoded) {

		for my $mapping (@prefix_map) {
			my $prefix = $mapping->{prefix};
			if ($chr_BLAST =~ /^$prefix/) {
				$chr_recoded = $mapping->{recodedLong};
				last;
			}
		}

		if (!defined $chr_recoded) {		# typically for sequences with conventional names, like chr1, chr2, chrM, etc.
			$chr_recoded = $chr_BLAST;
			if (!exists $expected{$chr_recoded}) {
				die "------------------------------------------------ !!!!!!! $script_name: Unexpected sequence '$chr_recoded'\n";
			}
		}
	}

	# Count records by donor-identification status and write case classifications.

	if ($case_prefix eq "ID0") {
		print OUTPUT "wGAP\t$case_id\t$read_id\t$sample_id\t$cov\t$chr_recoded\t$chr_BLAST\n";

	} else {

		if (exists $donorNumID_incomplete{$read_id}){ #
			$count{$chr_recoded}{ALL}++;
			print OUTPUT "wGAP\t$case_id\t$read_id\t$sample_id\t$cov\t$chr_recoded\t$chr_BLAST\n";

		} else {

			$count{$chr_recoded}{ALL}++;
			$count{$chr_recoded}{ALL_woGAP}++;

			$count{$chr_recoded}{$case_prefix}++;

			print OUTPUT "woGAP\t$case_id\t$read_id\t$sample_id\t$cov\t$chr_recoded\t$chr_BLAST\n";
		}	
	}
}

close IFTABLE;
close OUTPUT;

# Write counts for every expected chromosome and insertion type.

open BYCHR, ">$SampleID\_byChr_$suffix.csv" or die $!;

my @prefix_order = sort keys %ins_type;
print BYCHR "$SampleID,ALL,ALL_woGAP";
for my $p (@prefix_order) {
    print BYCHR ",$p";
}
print BYCHR "\n";

for my $expected_chr (@expected_ordered) {

    my $val_global = $count{$expected_chr}{ALL} // 0;
    my $val_global_woGAP = $count{$expected_chr}{ALL_woGAP} // 0;
    print BYCHR "$expected_chr,$val_global,$val_global_woGAP";

    for my $p (@prefix_order) {
        my $val = $count{$expected_chr}{$p} // 0;
        print BYCHR ",$val";
    }

    print BYCHR "\n";
}

close BYCHR;

END {
	my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
	my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
	if ($? == 0) {
		print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
	} else {
		print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
	}
}