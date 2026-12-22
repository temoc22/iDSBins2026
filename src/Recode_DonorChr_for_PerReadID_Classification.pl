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
GetOptions(\%opts,"i:s","m:s","s:s","l:s","h:s");

if ( !defined $opts{i} || !defined $opts{m} || !defined $opts{s} || !defined $opts{l} || defined $opts{h}) {
    die "************************************************************************

    Required arguments: -i CASE_CLASSIFICATION -m PREFIX_MAP -s SAMPLE -l SOURCE_ORGANISM

************************************************************************\n\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input = $opts{i};
my $prefix_map = $opts{m};
my $SampleID = $opts{s};
my $source_organism = $opts{l};

# Load chromosome group labels from the prefix map.

my %map_ver1; my %map_ver2;     # {chr_recodedLong} => label

open MAP, $prefix_map or die $!;
while (<MAP>) {
    chomp;
    s/\r//g;

    my ($chr_BLAST_prefix, $chr_recodedLong, $label_species, $label_verdict) = split /\t/;
    
    $map_ver1{$chr_recodedLong} = $label_species;
    $map_ver2{$chr_recodedLong} = $label_verdict;
}
close MAP;

# Group insertion records by read ID.

my %grouped;   # {readID} => an array of donor records (each record is again an array)

open INPUT, $input or die $!;

while (<INPUT>) {
    chomp;
    s/\r//g;
    my @FIELDS = split /\t/;
    my $readID = $FIELDS[2];
    push @{ $grouped{$readID} }, \@FIELDS;  # group donor record by readID
}

close INPUT;

open OUTPUT, ">$SampleID\_perReadID_Classification.txt" or die $!;

for my $readID (sort keys %grouped) {

    my @donor_array = @{ $grouped{$readID} };

    my $caseID; my $cov; my $wGAPwoGAP;

    my $is_ID0 = 0; # will reset for each $readID
    my ($gap0, $case_id0, $read_id0, $sample_id0, $cov0);

    my @current_chr_BLAST;
    my @current_chr_recoded1;
    my @current_chr_recoded2;

    # Recode donor chromosomes and write the per-read classification.
    for my $donor (@donor_array) {

        my ($gap, $case_id, $read_id, $sample_id, $coverage, $chr_recodedLong, $chr_BLAST) = @$donor;

        ($gap0, $case_id0, $read_id0, $sample_id0, $cov0) = ($gap, $case_id, $read_id, $sample_id, $coverage)
            unless defined $case_id0;

        $is_ID0 = 1 if $case_id =~ /^ID0/;
        next if $is_ID0;

        my ($case_prefix, undef) = split /\./, $case_id, 2;
        $caseID = $case_prefix unless defined $caseID;
        $cov = $coverage unless defined $cov;
        $wGAPwoGAP = $gap unless defined $wGAPwoGAP;

        my $chr_v1 = exists $map_ver1{$chr_recodedLong} ? $map_ver1{$chr_recodedLong} : $source_organism;
        my $chr_v2 = exists $map_ver2{$chr_recodedLong} ? $map_ver2{$chr_recodedLong} : $source_organism;
        push @current_chr_recoded1, $chr_v1;
        push @current_chr_recoded2, $chr_v2;
        push @current_chr_BLAST, $chr_BLAST;

    }

    # Handle unresolved donors separately.
    if ($is_ID0) {
        print OUTPUT join("\t", $gap0, $case_id0, $read_id0, $SampleID, $cov0, ("Unknown") x 6), "\n";
        next;
    }

    my $s1 = join(";", @current_chr_recoded1);

    my $s2 = join(";", sort @current_chr_recoded1);

    my %u1;
    $u1{$_} = 1 for @current_chr_recoded1;
    my $s3 = join(";", sort keys %u1);

    my $s4 = join(";", @current_chr_recoded2);

    my %u2;
    $u2{$_} = 1 for @current_chr_recoded2;
    my $s5 = join(";", sort keys %u2);

    my $s6 = join(";", @current_chr_BLAST);

    print OUTPUT join("\t", $wGAPwoGAP, $caseID, $readID, $SampleID, $cov, $s1, $s2, $s3, $s4, $s5, $s6), "\n";
}

close OUTPUT;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}