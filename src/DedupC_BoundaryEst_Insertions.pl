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
GetOptions(\%opts,"i:s","o:s","a:s","b:s","h:s");
if (!defined $opts{i} || !defined $opts{o} || defined $opts{h}) {
	die "************************************************************************

	
	-------------------
	Required Arguments
	-------------------
	-i A file with detail coordinate info for donor candidates detected from unassembled reads
	-o A prefix for the output files (2)
	
	-------------------
	Optional Arguments
	-------------------
	-a The maximum allowed difference in starting OR ending positions between two donor candidates, on their respective reads [default 6bp]
	-b The maximum allowed difference in starting OR ending positions between two donor candidates, on the reference genome [default 6bp]
	-s The maximum allowed unknown inner-insertion sequences at the end of R1 or the beginning of R2 [default 5bp]
	--h Help

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input=$opts{i};		# the 8-coordinate STAT file for UNO-INS that passed boundary estimation
my $prefix=$opts{o};

my $max_shift_query_coord=(defined $opts{a})?$opts{a}:6;
my $max_shift_ref_coord=(defined $opts{b})?$opts{b}:12;

# Cluster insertions by estimated donor boundaries.

open INSTAT,"$input" or die $!;	# the 8-coordinate STAT file for UNO-INS that passed boundary estimation

my %index_qual; my %index_cov; my %index_avgIden; my %index_8coordLine; # {readID} => corresponding value from the pre-dedup 8-coord stat file

my %meta_cid;  # {numeric identifier for each unique cluster}

my $n=1;

while (<INSTAT>){

	# Read the candidate coordinates and coverage.

	chomp;
	s/\r//g;

	my ($cov,$qid,$pid,$avgIden,$length,$pstart,$pmiddle1,$pmiddle2,$pend,$qstartF,$qstartR,$qendF,$qendR,$qlengthF,$qlengthR,$quality,$orientation)=split/\s+/,$_;

	next if ($qid eq "qID");

	$index_qual{$qid}=$quality;
	$index_cov{$qid}=$cov;
	$index_avgIden{$qid}=$avgIden;
	$index_8coordLine{$qid}=$_;

	my $q=$n-1;

	my $m=0;

	# Compare the forward and reverse alignment coordinates with existing clusters.

	foreach my $i (1..$q){	

		if (
			($pid eq $meta_cid{$i}->{pid}) &&
			(abs($qstartF-$meta_cid{$i}->{qstartF}) <=$max_shift_query_coord) && (abs($qendR-$meta_cid{$i}->{qendR}) <=$max_shift_query_coord) &&
			(abs($pstart-$meta_cid{$i}->{pstart}) <=$max_shift_ref_coord) && (abs($pend-$meta_cid{$i}->{pend}) <=$max_shift_ref_coord)
			){

			$m++;

			$meta_cid{$i}->{qid_string}.=";".$qid;

		}
	
	}
	
	# Start a cluster for an unmatched insertion.

	if ($m==0){

		$meta_cid{$n}->{qid_string}=$qid;
		$meta_cid{$n}->{pid}=$pid;
		$meta_cid{$n}->{qstartF}=$qstartF;	# start position of the inferred insertion (on the forward read)
		$meta_cid{$n}->{qendR}=$qendR;		# end position of the inferred insertion (on the reverse read)
		$meta_cid{$n}->{pstart}=$pstart;	# left-most position among the four (alignment of R1|R2) on the REF seq
		$meta_cid{$n}->{pend}=$pend;		# right-most position among the four (alignment of R1|R2) on the REF seq

		$n++;
		
	}
}

close INSTAT;

open STAT,">$prefix\_STAT_8coordinates.txt" or die $!;
open CLT,">$prefix\_CLS.txt" or die $!;

foreach my $cid (keys %meta_cid){

	my (%member_qual, %member_cov, %member_iden);	# {member's readID} => qual/cov/iden for that member
	my @array=split/;/,$meta_cid{$cid}->{qid_string};

	foreach my $member_qid (@array){
		$member_qual{$member_qid}=$index_qual{$member_qid};
		$member_cov{$member_qid}=$index_cov{$member_qid};
		$member_iden{$member_qid}=$index_avgIden{$member_qid};
	}

	# Rank members and select a representative.
	my @keyF = sort {$member_cov{$b} <=> $member_cov{$a} || $member_iden{$b} <=> $member_iden{$a} || $member_qual{$b} <=> $member_qual{$a} } keys %member_cov;
	my $RepRead=$keyF[0];

	my (@memArr_readID, @memArr_qual, @memArr_cov, @memArr_avgIden);
	my ($memStr_readID, $memStr_qual, $memStr_cov, $memStr_avgIden);
	my $counter_clsMember;		# total number of **members** associated with the cluster
	my $FinalCov; 				# total number of **reads** associated with the cluster

	foreach my $member_qid (@keyF){
		$counter_clsMember++;
		$FinalCov += $index_cov{$member_qid};
		push @memArr_readID, $member_qid;
		push @memArr_cov, $index_cov{$member_qid};
		push @memArr_qual, $index_qual{$member_qid};
		push @memArr_avgIden, $index_avgIden{$member_qid};
	}
	$memStr_readID = join(";", @memArr_readID);
	$memStr_qual   = join(";", @memArr_qual);
	$memStr_cov    = join(";", @memArr_cov);
	$memStr_avgIden   = join(";", @memArr_avgIden);

	# Write the cluster records.
	print STAT "$index_8coordLine{$RepRead}\t$FinalCov\n";
	print CLT
		"DedupC-UNO\tEST-$cid\t" .
		"$FinalCov\t$RepRead\t$index_qual{$RepRead}\t$index_avgIden{$RepRead}\t" .
		"$memStr_readID\t$memStr_qual\t$memStr_avgIden\t$memStr_cov\t" .
		"$counter_clsMember\n";

}

close STAT;
close CLT;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}