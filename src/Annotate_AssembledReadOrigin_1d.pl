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
GetOptions(\%opts,"s:s","q:s","a:s","r:s","m:s","b:s","v:s","e:s","p:s","g:s","o:s","h:s");

if (!defined $opts{a} || !defined $opts{b} || !defined $opts{q} || !defined $opts{r} || !defined $opts{s} || !defined $opts{m} || !defined $opts{o} || defined $opts{h}) {
	die "************************************************************************

	-------------------
	Required Arguments
	-------------------
	-a A file with cluster representative reads' actual sequences (e.g. A FASTA file)
	-b A file with quality scores for each read
	-c A file with info on the rep reads of single-donor clusters, iincluding MAT-origin donors (Rep-STAT-1d)
	-d A file with BLAST results against yeast genome (default + BLASTn-short; raw outputs, not deduped)
	-e A BED file with donor coordinates + annotation
	-t A string specifying sample genotype (~sample name)
	-o A prefix to name the output files

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $stat_1d=$opts{s};		# 3rd-round deduped cluster REPs of single donor INS
my $input_readQ=$opts{q};
my $input_fasta=$opts{a};
my $input_anno=$opts{r};
my $incomplete=$opts{m};	# readIDs not labeled as "all_gaps_closed" in the final known_segement file
my $all_blast=$opts{b};

my $size_theoretical_upF=(defined $opts{v})?$opts{v}:44;
my $size_theoretical_upR=(defined $opts{e})?$opts{e}:41;
my $size_amp=(defined $opts{p})?$opts{p}:85;

my $max_shift_query_coord=(defined $opts{g})?$opts{g}:6;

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

# Index the primary donor coordinates for each insertion.

open STAT,"$stat_1d" or die $!;

my %index_prim_locus;

while (<STAT>){

	chomp;
	s/\r//g;
	my ($cov_dedupB,$id,$chr,$iden,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$read_length,$pstart,$pend,$plength,$bitscore,$pvalue,$cov_dedupC)=split/\t/,$_;

	my $pstart_corrected=($pstart<$pend)?$pstart:$pend;
	my $pend_corrected=($pstart<$pend)?$pend:$pstart;

	$index_prim_locus{$id}="$chr;$qstart;$qend;$pstart_corrected;$pend_corrected";
}

seek(STAT, 0, 0);

# Find alternative loci from the donor-identification alignments.

open BLAST,"$all_blast" or die $!;	# Donor#ID reBLAST, proof (can be edited) + default + short

my %counter_alt_loci;	# {readID} => an integer
my %locus; 	# {readID} 

while (<BLAST>) {

	chomp;
	s/\r//g;
	my ($qid,$pid,$identity,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$read_length,$pstart,$pend,$plength,$bitscore,$evlaue)=split/\s+/,$_;
	my ($pstart_corrected,$pend_corrected)=($pstart<$pend)?($pstart,$pend):($pend,$pstart);
	
	if (exists $index_prim_locus{$qid}) {

		my ($prim_pid,$prim_qstart,$prim_qend,$prim_pstart,$prim_pend) = split /;/, $index_prim_locus{$qid};

		if ($pid eq $prim_pid && $pstart_corrected==$prim_pstart && $pend_corrected==$prim_pend){
			$locus{$qid}->{identity}=$identity;
			$locus{$qid}->{bitscore}=$bitscore;
			$locus{$qid}->{BLAST}=$_;
			next;
		}

		if (
			(abs($qstart-$prim_qstart) + abs($qend-$prim_qend) <= $max_shift_query_coord * 2) && 
			$identity/$locus{$qid}->{identity} >= 0.99 && 
			$bitscore/$locus{$qid}->{bitscore} >= 0.95
		){
			$locus{$qid}->{BLAST}.="\n".$_;
			$counter_alt_loci{$qid}++;
		}
	}
}
close BLAST;

# Index the closest annotated feature for each donor interval.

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

open FTABLE,">$sampleID\_Ftable_fromAssembled_1d.txt" or die $!;
open OUTFA,">$sampleID\-fromAssembled_FullRead_1d.fasta" or die $!;

my $n=0;

while(<STAT>){	# [rep_cov (dedupB) + Complete_BLAST_line + cluster_cov (dedupC)]
	
	chomp;
	$_ =~ s/\r//g;

	my ($cov_dedupB,$id,$chr,$iden,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$read_length,$pstart,$pend,$plength,$bitscore,$pvalue,$cov_dedupC)=split/\t/,$_;

	$n++;

	# Build the insertion sequence and flag unresolved donor segments.
	my $ndonor=1; my $ins_length; my $ins_seq;
	if (exists $donorNumID_incomplete{$id}){ 
		$ndonor="1orMore"; 
		$ins_length=$read_length-$size_amp;
		$ins_seq=substr $string{$id},$size_theoretical_upF-1,$ins_length;
	} else {
		$ins_length=$qend-$qstart+1;
		$ins_seq=substr $string{$id},$qstart-1,$ins_length;
	}

	# Extract the two junction sequences.
	my $upjunction = substr $string{$id},$size_theoretical_upF-15,30;
	my $downjunction = substr $string{$id},$read_length-$size_theoretical_upR-15,30;

	my $quality=$qual{$id};	

	my $strand=($pstart<$pend)?"+":"-";

	# Classify overlap with the closest feature at the primary locus.

	my $pstart_corrected=($pstart<$pend)?$pstart:$pend;
	my $pend_corrected=($pstart<$pend)?$pend:$pstart;

	my $pcoord_PrimaryLocus=join ":",($chr,$pstart_corrected,$pend_corrected);
	my ($chr_closestFT,$start_closestFT,$end_closestFT,$symbol_closestFT,$closestFT_distance) = split ":", $index_anno{$pcoord_PrimaryLocus};
	
	my $distance_type;
	if ($start_closestFT == -1 && $end_closestFT == -1){
		$symbol_closestFT="UNANNOTATED";
		$distance_type="UNANNOTATED";
		$closestFT_distance="UNANNOTATED";
	}elsif($closestFT_distance != 0){
		$distance_type="PROXIMITY";
	}elsif($pstart_corrected>=$start_closestFT && $pend_corrected<=$end_closestFT){
		$distance_type="ENTIRE";
	}else{
		$distance_type="PARTIALLY";
	}

	my $distance_bin;	# [metric] distance to the closest feature (discrete)
	if ($start_closestFT == -1 && $end_closestFT == -1){
		$distance_bin = "UNANNOTATED";
	} elsif (abs($closestFT_distance) <= 5000 ) {
		$distance_bin = "DistA_5kb_lower";
	} elsif (abs($closestFT_distance) <= 50000) {
	    $distance_bin = "DistB1_5kb_50kb";
	} elsif (abs($closestFT_distance) <= 200000) {
	    $distance_bin = "DistB2_50kb_200kb";
	} elsif (abs($closestFT_distance) <= 1_000_000) {
	    $distance_bin = "DistB3_200kb_1Mb";
	} else {
	    $distance_bin = "DistC_1Mb_greater";
	}

	# Annotate alternative loci.
	
	my $annoStr_allALT="";

	my $numALT = 0;

	my @array=split/\n/,$locus{$id}->{BLAST}; # each element in the array is a complete BLAST line

	if ($#array>1){	

		foreach my $i (1..$#array){

			my ($chr_currentALT,$iden_currentALT,$alignLength_currentALT,$pstart_currentALT,$pend_currentALT)=(split/\t/,$array[$i])[1,2,3,10,11];
		
			my $strand_currentALT=($pstart_currentALT<$pend_currentALT)?"+":"-";
			my $pstart_currentALT_corrected=($pstart_currentALT<$pend_currentALT)?$pstart_currentALT:$pend_currentALT;
			my $pend_currentALT_corrected=($pstart_currentALT<$pend_currentALT)?$pend_currentALT:$pstart_currentALT;
			
			my $pcoord_currentAltLocus=join ":",($chr_currentALT,$pstart_currentALT_corrected,$pend_currentALT_corrected);
			my $currentALT_closestFT=$index_anno{$pcoord_currentAltLocus};
			my ($start_closestFT_currentALT, $end_closestFT_currentALT)=(split ":",$currentALT_closestFT)[1,2];
			next if $start_closestFT_currentALT == -1 && $end_closestFT_currentALT == -1;

			$numALT++;
			next if $numALT >10;

			my $annoStr_currentALT=join":",($chr_currentALT,$pstart_currentALT_corrected,$pend_currentALT_corrected,$iden_currentALT,$alignLength_currentALT,$strand_currentALT,$currentALT_closestFT);
		
			$annoStr_allALT.=$annoStr_currentALT.";";
		}

		if ($annoStr_allALT eq "") {
			$annoStr_allALT = "NO";
		}

	} else {

		$annoStr_allALT="NO";

	}

	print FTABLE 
	"ID1_Case$n\t$id\t$sampleID\t$string{$id}\t$ins_seq\t$ins_length\t$ndonor\t".
	"$iden\t$cov_dedupC\t$quality\t$chr\t".
	"$pstart_corrected\t$pend_corrected\t$strand\t".
	"$symbol_closestFT\t$closestFT_distance\t$distance_bin\t$distance_type\t".
	"$numALT\t$annoStr_allALT\t$upjunction\t$downjunction\n";

	print OUTFA ">$id\n$string{$id}\n";

}

close STAT;
close FTABLE;
close OUTFA;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}