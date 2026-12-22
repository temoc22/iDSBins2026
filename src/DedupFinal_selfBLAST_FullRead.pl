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
GetOptions(\%opts,"b:s","i:s","f:s","a:s","u:s","d:s","o:s","c:s","g:s","r:s","h:s");

if (!defined $opts{b} || !defined $opts{i} || !defined $opts{f}|| !defined $opts{a} || !defined $opts{u} || !defined $opts{o} || defined $opts{h}) {
	die "************************************************************************
	
	-------------------
	Required Arguments
	-------------------
	-b Final round self-BLAST results for all sequences with detected insertions
	-i The evaluation of each inserted reads(reads count, quality, identity)  [5 Ftable concatenations]
	-f Inserted fasta (The final fasta with insertion events)
	-o The final results strings of files, including the final forward/reverse deduplicated reads, final clustering file with statistical resutls and their representive read
	
	Optional Parameters for long insertion because of the low quality within sequence length
	-r Cut off whole long insertions because of the read length(default 300)
	-t Identity of two reads (default 80)
	-g Shift size (default 6)
	-c Coverage (Matched size/Full length, default 95\%)
	-h Help

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $blast=$opts{b};				# self-BLAST, last round
my $ftable_combined=$opts{i};	# donor-unidentifiable records not included yet
my $fasta_combined=$opts{f};

my $size_amp=$opts{a};
my $size_theoretical_upF=$opts{u};
my $size_theoretical_upR=$opts{d};
my $SampleID=$opts{o};

my $max_frameshift=(defined $opts{g})?$opts{g}:6;
my $min_pct_Covered=(defined $opts{c})?$opts{c}:0.95;
my $max_read_length=(defined $opts{r})?$opts{r}:300;

my $base_iden=0.8;
my $step_iden=0.05;
my $min_iden_upperLimit=0.9;

# Cluster reads by full-length self-alignment.

my $n=0;
my %clusterID;		# {readID} => a numeric cluster identifier
my %clusterMember;
my %read_length;

open BLAST,"$blast" or die $!;

BLAST: while (<BLAST>){

	chomp;

	my ($id1,$id2,$identity,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$qlength,$start,$pend,$plength,$bitscore,$evlaue)=split/\s+/,$_;

	next if ($id1 eq $id2);

	my $pctCovered_query=($align_length-$gap_bp)/$qlength;		# relative length - alignment vs. query seq
	my $pctCovered_ref=($align_length-$gap_bp)/$plength;		# relative length - alignment vs. ref seq

	my $steps = int( ($qlength-$max_read_length)/100 );
	$steps = 0 if $steps < 0; # prevent negative step
	my $min_iden_adjusted = $base_iden + $steps * $step_iden;
	$min_iden_adjusted = $min_iden_upperLimit if $min_iden_adjusted > $min_iden_upperLimit;

	# Filter alignments by length, coverage and adjusted identity.
	next unless (	
		abs($qlength-$plength) <= $max_frameshift &&	# difference in read lengths
		$pctCovered_query >= $min_pct_Covered && $pctCovered_ref >= $min_pct_Covered &&  # alignment length relative to the query/ref
		(( $qlength * $identity * 0.01 - $size_amp) / ($qlength - $size_amp) >= $min_iden_adjusted)  # adjusted alignment identity
		);

	if (!exists $clusterID{$id1} && !exists $clusterID{$id2}){

		$n++;

		$clusterID{$id1}=$n;
		$clusterID{$id2}=$n;

		$read_length{$id1}=$qlength;
		$read_length{$id2}=$plength;

		my $string=join "\t",($id1,$id2);		# create & store the cluster member string for the first time
		$clusterMember{$n}=$string;

	} elsif (exists $clusterID{$id1} && !exists $clusterID{$id2} ){

		my $cid_id1=$clusterID{$id1};
		my @members = split /\t/, $clusterMember{$cid_id1};
		foreach my $m (@members) {
		    if (abs($read_length{$m} - $qlength) > $max_frameshift) {
		        next BLAST;  # move onto next selfBLAST record (id1 & id2 not clustered)
		    }
		}
		$clusterID{$id2}=$cid_id1;
		$clusterMember{$cid_id1}.="\t$id2";
		$read_length{$id2}=$plength;

	} elsif (exists $clusterID{$id2} && !exists $clusterID{$id1} ){

		my $cid_id2=$clusterID{$id2};
		my @members = split /\t/, $clusterMember{$cid_id2};
		foreach my $m (@members) {
		    if (abs($read_length{$m} - $qlength) > $max_frameshift) {
		        next BLAST;
		    }
		}
		$clusterID{$id1}=$cid_id2;
		$clusterMember{$cid_id2}.="\t$id1";
		$read_length{$id1}=$qlength;

	# Merge clusters linked by a qualifying alignment.
	} elsif (exists $clusterID{$id2} && exists $clusterID{$id1} && $clusterID{$id2} != $clusterID{$id1}){

		my ($max,$min)=($clusterID{$id2} > $clusterID{$id1})?($clusterID{$id2},$clusterID{$id1}):($clusterID{$id1},$clusterID{$id2});

		my @arrayR=split/\t/,$clusterMember{$max};

		foreach my $q (@arrayR){

			$clusterID{$q}=$min;
			$clusterMember{$min}.="\t$q";
		}
		
		delete $clusterMember{$max};
	}	
}

# Load sequences, coverage, quality and identity from the FASTA.

open IFASTA,"$fasta_combined" or die $!;

my $FA_readID;
my %sequence;	# {readID} => actual sequence
my %index_FA;

my %inf;		# {readID}

while (<IFASTA>) {
	chomp;

	if (/^>(\S+)\s+(\S+)\s+(\S+)\s+(\S+)/){		# extra info in header lines

		$FA_readID=$1;
		$index_FA{$FA_readID}++;

		$inf{$FA_readID}->{cov}=$2;
		$inf{$FA_readID}->{qual}=$3;
		$inf{$FA_readID}->{iden}=$4;
	
	}else{
		$sequence{$FA_readID}.=$_;
	}

}
close IFASTA;

# Group donor-table rows by read ID.

open ALLFTABLE,"$ftable_combined" or die $!;

while (<ALLFTABLE>){
	
	chomp;

	my $id =(split/\t/,$_)[1];      # read identifier of the cluster rep

	$inf{$id}->{inf}.=$_."\n";
}

close ALLFTABLE;

open CLS,">$SampleID\_DedupFinal-Cluster_CLS.txt" or die $!;

my %is_rep;
my %is_member;
my %clusterCov;

foreach my $i (sort keys %clusterMember){
	
	my (%member_qual, %member_cov, %member_iden);
	my @array=split /\t/,$clusterMember{$i};

	foreach my $member_qid (@array){
		$member_qual{$member_qid}=$inf{$member_qid}->{qual};
		$member_cov{$member_qid}=$inf{$member_qid}->{cov};
		$member_iden{$member_qid}=$inf{$member_qid}->{iden};
	}
	
	# Rank cluster members by coverage and quality.

	my @keyF = sort { $member_cov{$b} <=> $member_cov{$a} || $member_qual{$b} <=> $member_qual{$a} } keys %member_cov;
	if (@keyF >= 2 && $member_iden{$keyF[0]} eq "0" && $member_iden{$keyF[1]} ne "0") {
		@keyF[0, 1] = @keyF[1, 0];
	}
	my $RepRead=$keyF[0];
	$is_rep{$RepRead}++;

	my (@memArr_readID, @memArr_qual, @memArr_cov, @memArr_iden);
	my ($memStr_readID, $memStr_qual, $memStr_cov, $memStr_iden);
	my $counter_clsMember;		# total number of **members** associated with the cluster
	my $FinalCov;				# total number of **reads** associated with the cluster

	foreach my $member_qid (@keyF){
		$counter_clsMember++;
		$FinalCov += $member_cov{$member_qid};
		push @memArr_readID, $member_qid;
		push @memArr_cov, $member_cov{$member_qid};
		push @memArr_qual, $member_qual{$member_qid};
		push @memArr_iden, $member_iden{$member_qid};
		$is_member{$member_qid}++;
	}
	$memStr_readID = join(";", @memArr_readID);
	$memStr_qual   = join(";", @memArr_qual);
	$memStr_cov    = join(";", @memArr_cov);
	$memStr_iden   = join(";", @memArr_iden);

	# Write cluster membership and total coverage.
	print CLS 
		"DedupFinal\tCLS$i\t" .
		"$FinalCov\t$RepRead\t$member_qual{$RepRead}\t$member_iden{$RepRead}\t" .
		"$memStr_readID\t$memStr_qual\t$memStr_iden\t$memStr_cov\t" .
		"$counter_clsMember\n";
	$clusterCov{$RepRead}=$FinalCov;
}

# Write the retained sequences and donor tables.

open OFASTA,">$SampleID\_DedupFinal.fasta" or die $!;
open FTABLE,">$SampleID\_Ftable2_DedupFinal.txt" or die $!; 	# Ftable file

my $n_UNIQ=0;	# a numeric identifier for a unique sequence (CLS)
my $n_unID=0;

foreach my $f (keys %index_FA){

	if (exists $is_rep{$f}){

		print OFASTA ">$f\n$sequence{$f}\n";
		
		if (exists $inf{$f}->{inf}) {

	    my @Ftablelines = split /\n/, $inf{$f}->{inf};
	    foreach my $oneFtableline (@Ftablelines) {
	        my @fields = split /\t/, $oneFtableline;
	        $fields[8] = $clusterCov{$f} if exists $clusterCov{$f};
	        print FTABLE join("\t", @fields), "\n";
	    	}

		# Build a donor-table row for an unidentified representative.
		} else {

			my $unID_FullRead=$sequence{$f};
			my $unID_insLength=length($unID_FullRead) - $size_amp;
			my $unID_insSeq=substr $unID_FullRead,$size_theoretical_upF,$unID_insLength;
			my $unID_cov = exists $clusterCov{$f} ? $clusterCov{$f} : $inf{$f}->{cov};
			my $unID_qual = $inf{$f}->{qual};

			my $upjunction = substr $unID_FullRead,$size_theoretical_upF-15,30;
			my $downjunction = substr $unID_FullRead,length($unID_FullRead)-$size_theoretical_upR-15,30;

			$n_unID++;
			print FTABLE
			"ID0_Case$n_unID\t$f\t$SampleID\t$unID_FullRead\t$unID_insSeq\t$unID_insLength\t1\t".
			"Unknown\t$unID_cov\t$unID_qual\tUnknown\t".
			"Unknown\tUnknown\tUnknown\t".
			"NA\tNA\tNA\tNA\t".
			"NA\tNA\t$upjunction\t$downjunction\n";
		}
	
	# Write singleton reads and their donor records.
	} elsif(!exists $is_rep{$f} && !exists $is_member{$f} ){

		print OFASTA ">$f\n$sequence{$f}\n";

		if (exists $inf{$f}->{inf}){
			$inf{$f}->{inf}=~s/\n$//;
			print FTABLE "$inf{$f}->{inf}\n";

		} else {

			my $unID_FullRead=$sequence{$f};
			my $unID_insLength=length($unID_FullRead) - $size_amp;
			my $unID_insSeq=substr $unID_FullRead,$size_theoretical_upF,$unID_insLength;
			my $unID_cov=$inf{$f}->{cov};
			my $unID_qual = $inf{$f}->{qual};

			my $upjunction = substr $unID_FullRead,$size_theoretical_upF-15,30;
			my $downjunction = substr $unID_FullRead,length($unID_FullRead)-$size_theoretical_upR-15,30;

			$n_unID++;
			print FTABLE
			"ID0_Case$n_unID\t$f\t$SampleID\t$unID_FullRead\t$unID_insSeq\t$unID_insLength\t1\t".
			"Unknown\t$unID_cov\t$unID_qual\tUnknown\t".
			"Unknown\tUnknown\tUnknown\t".
			"NA\tNA\tNA\tNA\t".
			"NA\tNA\t$upjunction\t$downjunction\n";
		}

		$n_UNIQ++;
		print CLS
			"DedupFinal\tUNIQ$n_UNIQ\t" .
			"$inf{$f}->{cov}\t$f\t$inf{$f}->{qual}\t$inf{$f}->{iden}\t" .
			"$f\t$inf{$f}->{qual}\t$inf{$f}->{iden}\t$inf{$f}->{cov}\t" .
			"1\n";
		
	}
	
}

close CLS;
close OFASTA;
close FTABLE;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}