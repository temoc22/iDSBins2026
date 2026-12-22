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
GetOptions(\%opts,"a:s","q:s","r:s","s:s","o:s","m:s","v:s","e:s","p:s","h:s");

if (!defined $opts{a} || !defined $opts{q} || !defined $opts{r} || !defined $opts{s} || !defined $opts{o} || !defined $opts{m} || defined $opts{h}) {
	die "************************************************************************

	-------------------
	Required Arguments
	-------------------
	-a A file with cluster representative reads' actual sequences (e.g. A FASTA file)
	-b A file with quality scores for each read
	-c A file with info on the rep reads of two-donor clusters (REP-4d)
	-d A file with BLAST results against yeast genome (default + BLASTn-short; raw outputs, not deduped)
	-e A BED file with donor coordinates + annotation
	-t A string specifying sample genotype (~sample name)
	-o A prefix to name the output files

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $stat_4d=$opts{s};		# 3rd-round deduped cluster REPs of four-donor INS
my $input_readQ=$opts{q};
my $input_fasta=$opts{a};
my $input_anno=$opts{r};
my $incomplete=$opts{m};	# readIDs not labeled as "all_gaps_closed" in the final known_segement file

my $size_theoretical_upF=(defined $opts{v})?$opts{v}:44;
my $size_theoretical_upR=(defined $opts{e})?$opts{e}:41;
my $size_amp=(defined $opts{p})?$opts{p}:85;

my $sampleID=$opts{o};

# Load read sequences and downstream quality scores.

open FA,"$input_fasta" or die $!;
open QUAL,"$input_readQ" or die $!;

my $id;
my %string;		# {readID} => read sequence
my %qual;		# {readID} => avg quality score of R1's and R2's DOWNSTREAM regions

while (<FA>){
	chomp;
	if (/^>(\S+)/){
		$id=$1;
	} else{
		$string{$id}.=$_;
	}
}

while (<QUAL>){
	chomp;
	my ($id,$qu)=(split/\t/,$_)[0,5];
	$qual{$id}=$qu;
}

close FA;
close QUAL;

# Load read IDs with incomplete donor identification.

open GAP, "$incomplete" or die $!;

my %donorNumID_incomplete;

while (<GAP>) {
    chomp;
    $donorNumID_incomplete{$_} = 1;
}

close GAP;

# Index donor intervals by chromosome and coordinates.

open BED,"$input_anno" or die $!;

my %index_anno;	# {'chr:start:end'}  (donor's coordinates on the reference sequence)

while (<BED>){
				
	chomp;

	my ($chr_BLAST,$start_BLAST,$end_BLAST,
		$chr_closestFT,$start_closestFT,$end_closestFT,
		$symbol_closestFT,$distance_closestFT
		)=(split/\t/,$_)[0,1,2,6,7,8,12,13];

	my ($start_BLAST_corrected,$end_BLAST_corrected)=($end_BLAST>$start_BLAST)?($start_BLAST,$end_BLAST):($end_BLAST,$start_BLAST);
	
	my $key_BLAST_coord =join ":",($chr_BLAST,$start_BLAST_corrected,$end_BLAST_corrected);
	my $value_closestFT=join ":",($chr_closestFT,$start_closestFT,$end_closestFT,$symbol_closestFT,$distance_closestFT);
	$index_anno{$key_BLAST_coord}=$value_closestFT;

}

close BED;

open STAT,"$stat_4d" or die $!;

open FTABLE,">$sampleID\_Ftable_fromAssembled_4d.txt" or die $!;
open OUTFA1,">$sampleID\-fromAssembled_FullRead_4d.fasta" or die $!;
open OUTFA2,">$sampleID\-fromAssembled_InsertedSeq_4d.fasta" or die $!;

sub assign_distance_type {
    my ($closestFT_start, $closestFT_end, $donor_start_corrected, $donor_end_corrected, $closestFT_distance) = @_;
    return "UNANNOTATED"	if $closestFT_start == -1 && $closestFT_end == -1;
    return "PROXIMITY"		if $closestFT_distance != 0;
    return "ENTIRE"			if $donor_start_corrected >= $closestFT_start && $donor_end_corrected <= $closestFT_end;
    return "PARTIALLY";
}

sub assign_distance_bin {
    my ($closestFT_start, $closestFT_end, $closestFT_distance) = @_;
    return "UNANNOTATED"			if $closestFT_start == -1 && $closestFT_end == -1;
    my $abs = abs($closestFT_distance);
    return "DistA_5kb_lower"        if $abs <= 5_000;
    return "DistB1_5kb_50kb"        if $abs <= 50_000;
    return "DistB2_50kb_200kb"      if $abs <= 200_000;
    return "DistB3_200kb_1Mb"       if $abs <= 1_000_000;
    return "DistC_1Mb_greater";
}

my $n=0;

while(<STAT>){

	chomp;
	
	my ($cov_dedupC,$id,$cov_dedupB,$read_length,$id_copy,
		$chrA,$qstartA,$qendA,$pstartA,$pendA,$alignA_plength,$idenA,
		$chrB,$qstartB,$qendB,$pstartB,$pendB,$alignB_plength,$idenB,
		$chrC,$qstartC,$qendC,$pstartC,$pendC,$alignC_plength,$idenC,
		$chrD,$qstartD,$qendD,$pstartD,$pendD,$alignD_plength,$idenD
	) = split/\t/, $_;
	
	$n++;
	
	# Prepare the donor complex summary.

	my $ndonor=4; my $insComplex_length; my $insComplex_seq;
	if (exists $donorNumID_incomplete{$id}){ 					
		$ndonor="4orMore";
		$insComplex_length=$read_length-$size_amp;
		$insComplex_seq=substr $string{$id},$size_theoretical_upF-1,$insComplex_length;
	} else {
		$insComplex_length=$qendC-$qstartA+1;
		$insComplex_seq=substr $string{$id},$qstartA-1,$insComplex_length;
	}

	my $upjunction = substr $string{$id},$size_theoretical_upF-15,30;
	my $downjunction = substr $string{$id},$read_length-$size_theoretical_upR-15,30;

	my $chrALL=join";",($chrA,$chrB,$chrC,$chrD);												# the 'DonorChr' column on the Summary line
	my $idenALL=join ";",($idenA,$idenB,$idenC,$idenD);										# the 'Identity' column on the Summary line
	
	# Extract each donor segment and annotate its interval.
	
	my $strandA=($pstartA<$pendA)?"+":"-";
	
	my $segA_qlength=$qendA-$qstartA+1;
	my $segA_seq=substr $string{$id},($qstartA-1),$segA_qlength; 
	
	my $pstartA_corrected=($pstartA<$pendA)?$pstartA:$pendA;
	my $pendA_corrected=($pstartA<$pendA)?$pendA:$pstartA;

	my $pcoord_segA=join ":",($chrA,$pstartA_corrected,$pendA_corrected);
	my ($closestFT_chrA,$closestFT_pstartA,$closestFT_pendA,$closestFT_symbolA,$closestFT_distanceA)=split ":",$index_anno{$pcoord_segA};
	
	my $distance_typeA = assign_distance_type($closestFT_pstartA, $closestFT_pendA, $pstartA_corrected, $pendA_corrected, $closestFT_distanceA);
	
	my $distance_binA = assign_distance_bin($closestFT_pstartA, $closestFT_pendA, $closestFT_distanceA);

	my $strandB=($pstartB<$pendB)?"+":"-";
	my $segB_qlength=$qendB-$qstartB+1;
	my $segB_seq= substr $string{$id},($qstartB-1),$segB_qlength;
	my $pstartB_corrected=($pstartB<$pendB)?$pstartB:$pendB;
	my $pendB_corrected=($pstartB<$pendB)?$pendB:$pstartB;
	my $pcoord_segB=join ":",($chrB,$pstartB_corrected,$pendB_corrected);
	my ($closestFT_chrB,$closestFT_pstartB,$closestFT_pendB,$closestFT_symbolB,$closestFT_distanceB)=split ":",$index_anno{$pcoord_segB};
	my $distance_typeB = assign_distance_type($closestFT_pstartB, $closestFT_pendB, $pstartB_corrected, $pendB_corrected, $closestFT_distanceB);
	my $distance_binB = assign_distance_bin($closestFT_pstartB, $closestFT_pendB, $closestFT_distanceB);

	my $strandC=($pstartC<$pendC)?"+":"-";
	my $segC_qlength=$qendC-$qstartC+1;
	my $segC_seq= substr $string{$id},($qstartC-1),$segC_qlength;
	my $pstartC_corrected=($pstartC<$pendC)?$pstartC:$pendC;
	my $pendC_corrected=($pstartC<$pendC)?$pendC:$pstartC;
	my $pcoord_segC=join ":",($chrC,$pstartC_corrected,$pendC_corrected);
	my ($closestFT_chrC,$closestFT_pstartC,$closestFT_pendC,$closestFT_symbolC,$closestFT_distanceC)=split ":",$index_anno{$pcoord_segC};
	my $distance_typeC = assign_distance_type($closestFT_pstartC, $closestFT_pendC, $pstartC_corrected, $pendC_corrected, $closestFT_distanceC);
	my $distance_binC = assign_distance_bin($closestFT_pstartC, $closestFT_pendC, $closestFT_distanceC);
	
	my $strandD=($pstartD<$pendD)?"+":"-";
	my $segD_qlength=$qendD-$qstartD+1;
	my $segD_seq= substr $string{$id},($qstartD-1),$segD_qlength;
	my $pstartD_corrected=($pstartD<$pendD)?$pstartD:$pendD;
	my $pendD_corrected=($pstartD<$pendD)?$pendD:$pstartD;
	my $pcoord_segD=join ":",($chrD,$pstartD_corrected,$pendD_corrected);
	my ($closestFT_chrD,$closestFT_pstartD,$closestFT_pendD,$closestFT_symbolD,$closestFT_distanceD)=split ":",$index_anno{$pcoord_segD};
	my $distance_typeD = assign_distance_type($closestFT_pstartD, $closestFT_pendD, $pstartD_corrected, $pendD_corrected, $closestFT_distanceD);
	my $distance_binD = assign_distance_bin($closestFT_pstartD, $closestFT_pendD, $closestFT_distanceD);
	
	# Set missing feature annotations.
	if ($closestFT_pstartA == -1 && $closestFT_pendA == -1){
		$closestFT_symbolA="UNANNOTATED"; $closestFT_distanceA="UNANNOTATED"; $distance_typeA="UNANNOTATED";
	}
	if ($closestFT_pstartB == -1 && $closestFT_pendB == -1){
		$closestFT_symbolB="UNANNOTATED"; $closestFT_distanceB="UNANNOTATED"; $distance_typeB="UNANNOTATED";
	}
	if ($closestFT_pstartC == -1 && $closestFT_pendC == -1){
		$closestFT_symbolC="UNANNOTATED"; $closestFT_distanceC="UNANNOTATED"; $distance_typeC="UNANNOTATED";
	}
	if ($closestFT_pstartD == -1 && $closestFT_pendD == -1){
		$closestFT_symbolD="UNANNOTATED"; $closestFT_distanceD="UNANNOTATED"; $distance_typeD="UNANNOTATED";
	}

	my $quality=$qual{$id};

	# Write the summary and individual donor records.

	print OUTFA2 ">ID4_Case$n.A\t$id\n$segA_seq\n>ID4_Case$n.B\t$id\n$segB_seq\n>ID4_Case$n.C\t$id\n$segC_seq\t>ID4_Case$n.D\t$id\n$segD_seq\n";
	
	print OUTFA1 ">$id\n$string{$id}\n";
	
	print FTABLE 
	"ID4_Case$n\t$id\t$sampleID\t$string{$id}\t$insComplex_seq\t$insComplex_length\t$ndonor\t".
	"$idenALL\t$cov_dedupC\t$quality\t$chrALL\t".
	"NA\tNA\tNA\t".
	"NA\tNA\tNA\tNA\t".
	"NA\tNA\t$upjunction\t$downjunction\n";
	
	print FTABLE
	"ID4_Case$n\.A\t$id\t$sampleID\t$string{$id}\t$segA_seq\t$segA_qlength\tSEG1\t".
	"$idenA\t$cov_dedupC\t$quality\t$chrA\t".
	"$pstartA_corrected\t$pendA_corrected\t$strandA\t".
	"$closestFT_symbolA\t$closestFT_distanceA\t$distance_binA\t$distance_typeA\t".
	"NA\tNA\tNA\tNA\n";

	print FTABLE "ID4_Case$n\.B\t$id\t$sampleID\t$string{$id}\t$segB_seq\t$segB_qlength\tSEG2\t$idenB\t$cov_dedupC\t$quality\t$chrB\t$pstartB_corrected\t$pendB_corrected\t$strandB\t$closestFT_symbolB\t$closestFT_distanceB\t$distance_binB\t$distance_typeB\tNA\tNA\tNA\tNA\n";
	print FTABLE "ID4_Case$n\.C\t$id\t$sampleID\t$string{$id}\t$segC_seq\t$segC_qlength\tSEG3\t$idenC\t$cov_dedupC\t$quality\t$chrC\t$pstartC_corrected\t$pendC_corrected\t$strandC\t$closestFT_symbolC\t$closestFT_distanceC\t$distance_binC\t$distance_typeC\tNA\tNA\tNA\tNA\n";
	print FTABLE "ID4_Case$n\.D\t$id\t$sampleID\t$string{$id}\t$segD_seq\t$segD_qlength\tSEG4\t$idenD\t$cov_dedupC\t$quality\t$chrD\t$pstartD_corrected\t$pendD_corrected\t$strandD\t$closestFT_symbolD\t$closestFT_distanceD\t$distance_binD\t$distance_typeD\tNA\tNA\tNA\tNA\n";
	
}

close STAT;
close FTABLE;
close OUTFA1;
close OUTFA2;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}