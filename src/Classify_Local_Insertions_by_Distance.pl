#!/usr/bin/perl
use strict;
use warnings;
use File::Basename;
use Getopt::Long qw(GetOptions);
my $script_name = basename($0);

my ($ftable, $amp_chr, $amp_upBound, $amp_downBound, $cutpoints_csv, $SampleID, $suffix);

GetOptions(
  'i=s' => \$ftable,
  'c=s' => \$amp_chr,
  'u=i' => \$amp_upBound,
  'd=i' => \$amp_downBound,
  'k=s' => \$cutpoints_csv,
  'o=s' => \$SampleID,
  'n=s' => \$suffix,
) or die "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! $script_name failed to parse command line arguments\n";

for my $mandatory (
  ['-i', $ftable], 
  ['-c', $amp_chr], 
  ['-u', $amp_upBound], 
  ['-d', $amp_downBound], 
  ['-k', $cutpoints_csv],
  ['-o', $SampleID],
  ['-n', $suffix]) {

  if (!defined $mandatory->[1]){
    die "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! $script_name MISSING REQUIRED $mandatory->[0]\n";
  }
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

# Classify local insertions by distance from the break.

open(my $FTABLE, "<", $ftable) or die $!;
open(my $OUTPUT, ">", "$SampleID\_Distance_Distribution_Local_Insertion_$suffix.txt") or die $!;

my @cutpoints = parse_cutpoints($cutpoints_csv);  # an array of strictly increasing integers
my %group_counts;   # {composite groupID (Dist + Before/After/Overlap)} => a counter

while (my $line = <$FTABLE>) {

  chomp($line);

  my @ftable_current=(split/\t/,$line);
  my (
    $case_id, $read_id, $sample_id, $full_read, $ins_seq, $ins_length, $donor_num,
    $iden, $cov, $qual, $chr_BLAST,
    $start_ftable, $end_ftable, $strand,
    $closest_ft, $ft_dist_continuous, $ft_dist_discrete, $ft_overlap,
    $alt_loci_num, $alt_loci, $jct_up, $jct_down,
    $uno_YN, $offset_pstart, $offset_pend
  ) = @ftable_current;

  next if $chr_BLAST ne $amp_chr; # only process local insertions

  # Calculate distance and direction relative to the amplicon.
  my ($type, $dist_bp) = interval_relationship_and_distance(  # type = Before/After/Overlap_within/Overlap_left/Overlap_right
    $start_ftable, $end_ftable,
    $amp_upBound, $amp_downBound
  );

  my $dist_label = distance_label($dist_bp, \@cutpoints); # dist_label = DistA_Overlapping/DistB1_2kb_lower/.../DistC_xkb_greater, etc.

  print $OUTPUT join("\t",
    $case_id, $read_id, $sample_id, $cov,
    $chr_BLAST, $start_ftable, $end_ftable,
    $dist_label, $type, $dist_bp,
    $full_read, $ins_seq
  ), "\n";

  my $group_key = "$dist_label\t$type";
  $group_counts{$group_key}++;

}

close $FTABLE;
close $OUTPUT;

# Summarize counts by distance and direction.

open(my $SUMMARY, ">", "$SampleID\_Distance_Distribution_Local_Insertion_Summary_$suffix.txt") or die $!;

my @all_dist_labels;
push @all_dist_labels, "DistA_Overlapping";
push @all_dist_labels, "DistB1_" . bp_label($cutpoints[0]) . "_lower";
for (my $i=1; $i<@cutpoints; $i++) {
  my $idx = $i + 1;
  push @all_dist_labels, "DistB$idx\_" . bp_label($cutpoints[$i-1]) . "_" . bp_label($cutpoints[$i]);
}
push @all_dist_labels, "DistC_" . bp_label($cutpoints[-1]) . "_greater";

# Order the distance groups from upstream to downstream.

my @sorted_groups;

for my $label (reverse grep { $_ =~ /^Dist[BC]/ } @all_dist_labels) {
  push @sorted_groups, [$label, "Before"];
}

push @sorted_groups, ["DistA_Overlapping", "Overlap_left"];
push @sorted_groups, ["DistA_Overlapping", "Overlap_within"];
push @sorted_groups, ["DistA_Overlapping", "Overlap_right"];

for my $label (grep { $_ =~ /^Dist[BC]/ } @all_dist_labels) {
  push @sorted_groups, [$label, "After"];
}

print $SUMMARY "$SampleID\n"; # header = SampleID
for my $group (@sorted_groups) {
  my ($label, $type) = @$group;
  my $key = "$label\t$type";
  my $count = $group_counts{$key} // 0;
  print $SUMMARY join(",", $label, $type, $count), "\n";
}

close $SUMMARY;

sub parse_cutpoints {

  my ($csv) = @_;
  $csv =~ s/\s+//g;
  my @c = grep { length($_) } split(/,/, $csv);

  if (@c == 0){
    die "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! $script_name received incorrect distance cutpoints\n";
  }

  for my $x (@c) {
    if ($x !~ /^\d+$/) {
      die "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! $script_name received incorrect distance cutpoints: Need integer cutpoints\n";
    }
  }

  for (my $i=1; $i<@c; $i++) {
    if ($c[$i] <= $c[$i-1]){
      die "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! $script_name needs strictly increasing distance cutpoints\n";
    }
  }
  return @c;
}

sub interval_relationship_and_distance { # Return discrete and continuous distances

  my ($s1, $e1, $s2, $e2) = @_;

  if ($e1 < $s2) {
    return ("Before", $s2 - $e1);
  }
  if ($s1 > $e2) {
    return ("After", $s1 - $e2);
  }
  if ($s1 >= $s2 && $e1 <= $e2) {
    return ("Overlap_within", 0);
  }
  if ($s1 < $s2 && $e1 <= $e2) {
    return ("Overlap_left", 0);
  }
  if ($s1 >= $s2 && $e1 > $e2) {
    return ("Overlap_right", 0);
  }
  return ("Overlap_spans", 0);

}

sub distance_label {

  my ($dist, $cuts_ref) = @_;
  my @cutpoints = @$cuts_ref; # strictly increasing

  return "DistA_Overlapping" if $dist == 0;

  if ($dist <= $cutpoints[0]) {
    return "DistB1_" . bp_label($cutpoints[0]) . "_lower";
  }

  for (my $i=1; $i<@cutpoints; $i++) {
    if ($dist <= $cutpoints[$i]) {
      my $idx = $i + 1;
      return "DistB$idx\_" . bp_label($cutpoints[$i-1]) . "_" . bp_label($cutpoints[$i]);
    }
  }

  return "DistC_" . bp_label($cutpoints[-1]) . "_greater";
}

sub bp_label {
  my ($bp) = @_;
  if ($bp % 1_000_000_000 == 0) { return ($bp / 1_000_000_000) . "Gb"; }
  if ($bp % 1_000_000 == 0) { return ($bp / 1_000_000) . "Mb"; }
  if ($bp % 1_000 == 0)     { return ($bp / 1_000) . "kb"; }
  return $bp . "bp";
}

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}