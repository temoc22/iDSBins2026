#!/usr/bin/perl
use strict;
use warnings;
use File::Basename;
use Getopt::Long qw(GetOptions);
my $script_name = basename($0);

my ($mapping_file, $output_file, @blast_tsvs);

GetOptions(
  'm=s' => \$mapping_file,    # Path to the prefix mapping file
  'o=s' => \$output_file,     # Path to the output blacklist file
) or die "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! $script_name failed to parse command line arguments\n";

@blast_tsvs = @ARGV;

for my $mandatory (
  ['-m', $mapping_file],
  ['-o', $output_file]) {

  if (!defined $mandatory->[1]){
    die "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! $script_name MISSING REQUIRED $mandatory->[0]\n";
  }
}
if (scalar(@blast_tsvs) == 0) {
  die "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! $script_name MISSING REQUIRED BLAST TSV file(s)\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

# Load the reference prefix map.

my @prefix_map;

open(my $MAP, "<", $mapping_file) or die $!;

while (my $line = <$MAP>) {
  chomp($line);
  $line =~ s/\r//g;
  next if $line =~ /^\s*$/;
  
  my ($chr_BLAST_prefix, $chr_recodedLong, $label_species, $label_verdict) = split(/\t/, $line);
    
  push @prefix_map, [$chr_BLAST_prefix, $chr_recodedLong];
}

close $MAP;

# Collect unique intervals from the BLAST hits.

my %intervals;  # {pid}{normalized_start}{normalized_end} => type_long

for my $blast_tsv (@blast_tsvs) {
  
  next if !-f $blast_tsv;
  next if -z $blast_tsv;
  
  open(my $BLAST, "<", $blast_tsv) or die $!;
  
  while (my $line = <$BLAST>) {
    chomp($line);
    $line =~ s/\r//g;
    next if $line =~ /^\s*$/;
    
    my ($qid,$pid,$identity,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$qlength,$pstart_raw,$pend_raw,$plength,$bitscore,$evalue)=split(/\t/, $line);

    my $pstart=($pstart_raw<$pend_raw)?$pstart_raw:$pend_raw;   
    my $pend=($pstart_raw<$pend_raw)?$pend_raw:$pstart_raw;

    my $homology_source = undef;
    
    for my $mapping (@prefix_map) {
      my ($prefix, $chr_recodedLong) = @$mapping;
      if ($qid =~ /^$prefix/) {
        $homology_source = $chr_recodedLong;
        last;
      }
    }
    
    next if !defined $homology_source;
    
    if (!exists $intervals{$pid}{$pstart}{$pend}) {
      $intervals{$pid}{$pstart}{$pend} = $homology_source;
    }
  }
  
  close $BLAST;
}

# Write the padded blacklist intervals in chromosome order.

open(my $OUTPUT, ">", $output_file) or die $!;

for my $chr (sort keys %intervals) {
  for my $start (sort { $a <=> $b } keys %{ $intervals{$chr} }) {
    for my $end (sort { $a <=> $b } keys %{ $intervals{$chr}{$start} }) {

      my $homology_source = $intervals{$chr}{$start}{$end};

      my ($start_relaxed, $end_relaxed) = ($start-10, $end+10);

      print $OUTPUT join("\t", $chr, $start_relaxed, $end_relaxed, $homology_source), "\n";
    }
  }
}

close $OUTPUT;

END {
  my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
  my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
  if ($? == 0) {
    print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
  } else {
    print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
  }
}