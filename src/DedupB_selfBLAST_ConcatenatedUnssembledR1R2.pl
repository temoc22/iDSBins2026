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
GetOptions(\%opts,"b:s","i:s","f:s","r:s","a:s","o:s","c:s","t:s","n:s","h:s");

if (!defined $opts{b} || !defined $opts{i} || !defined $opts{f} || !defined $opts{r} || !defined $opts{a} || !defined $opts{o} || defined $opts{h}) {
	die "************************************************************************
	
	-------------------
	Required Arguments
	-------------------
	-b Blast Results (Self Blast results))
	-i The evaluation of each inserted reads(quality, identity)
	-f UnAssembled forward reads (After first round of deduplication base)
	-r UnAssembled reverse reads
	-o The final results strings of files, including the final forward/reverse deduplicated reads, final clustering file with statistical resutls and their representive read
	
	-------------------
	Optional Arguments
	-------------------
	-t Identity of two reads [default 95]
	-g Gap size (default 6)
	-m mismatches (default 6)
	-c Coverage (Matched size/Full length, default 95\%)
	-h Help

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input_blast=$opts{b};
my $input_cls=$opts{i};
my $input_fq1=$opts{f}; 
my $input_fq2=$opts{r};
my $size_amp=$opts{a};
my $prefix=$opts{o};

my $min_pctCovered=(defined $opts{c})?$opts{c}:0.95;
my $min_identity=(defined $opts{t})?$opts{t}:95;
my $max_frameshift=(defined $opts{n})?$opts{n}:6;

# Cluster reads by full-length self-alignment.

my $n=0;
my %name;
my %memStr_memberID;

open BLAST,"$input_blast" or die $!;

while (<BLAST>){

	chomp;

	my ($id1,$id2,$dedupB_identity,$align_length,$mismatch,$gap_number,$gap_bp,$qlength,$rlength)=(split/\t/,$_)[0,1,2,3,4,5,6,9,12];

	next if ($id1 eq $id2);

	my $pctCovered_query=($align_length-$gap_bp)/$qlength;
	my $pctCovered_ref=($align_length-$gap_bp)/$rlength;

	# Filter alignments by length, coverage and identity.

	next unless (	

		abs($qlength-$rlength)<=$max_frameshift && 

		$pctCovered_query>=$min_pctCovered && $pctCovered_ref>=$min_pctCovered &&

		$dedupB_identity>=$min_identity

		);

	# Join reads linked by qualifying alignments.

	if (!exists $name{$id1} && !exists $name{$id2}) {

		$n++;

		$name{$id1}=$n;
		$name{$id2}=$n;

		my $string=join "\t",($id1,$id2);

		$memStr_memberID{$n}=$string;			# store the cluster member string with key = the numeric cluster identifier

	} elsif (exists $name{$id1} && !exists $name{$id2} ) {

		my $num=$name{$id1};
		$name{$id2}=$num;
		$memStr_memberID{$num}.="\t$id2";

	} elsif (exists $name{$id2} && !exists $name{$id1} ){

		my $num=$name{$id2};
		$name{$id1}=$num;
		$memStr_memberID{$num}.="\t$id1";

	} elsif (exists $name{$id2} && exists $name{$id1} && $name{$id2} != $name{$id1}) {

		my ($max,$min)=($name{$id2} > $name{$id1})?($name{$id2},$name{$id1}):($name{$id1},$name{$id2});  

		my @arrayR=split/\t/,$memStr_memberID{$max};

		foreach my $q (@arrayR){

			$name{$q}=$min;
			$memStr_memberID{$min}.="\t$q";
		}
		
		delete $memStr_memberID{$max};
	}	
}

# Load cluster statistics from the first deduplication round.

my %INCLS_index;

open INCLS,"$input_cls" or die $!;

while (<INCLS>){ 

	chomp;

	my ($incls_totalcov,$incls_id,$incls_qual,$incls_iden)=(split/\t/,$_)[2,3,4,5];

	next if ($incls_id eq "RepRead");

	$INCLS_index{$incls_id}->{cov}=$incls_totalcov;				# total number of reads associated with a sequence >after 1st round dedup<
	$INCLS_index{$incls_id}->{qual}=$incls_qual;
	$INCLS_index{$incls_id}->{iden}=$incls_iden;

}

close INCLS;

open OUTCLS,">$prefix\_CLS.txt" or die $!;
print OUTCLS "DedupRound\tCaseID\tTotalCov\tRepRead\tRepQual\tRepIden\tMemberRead\tMemberQual\tMemberIden\tMemberCov\tIteration\n";

my %clsRep;
my %clustered;

foreach my $i (sort keys %memStr_memberID){
	
	my @array=split /\t/,$memStr_memberID{$i};
	my $clsN=@array;
	
	# Rank cluster members and select a representative.

	my %qual=(); my %cov=(); my %iden=();				# {member readID in cluster $i} => corresponding metric value	

	foreach my $p (@array){
		
		$qual{$p}=$INCLS_index{$p}->{qual};
		$cov{$p}=$INCLS_index{$p}->{cov};		# total number of reads associated with a sequence >after 1st round dedup<

		$iden{$p}=($INCLS_index{$p}->{iden} eq "NA")?0:$INCLS_index{$p}->{iden}; 					# InsDetect round BLAST identity

	}

	my @cls_i_members = sort {$cov{$b} <=> $cov{$a} || $iden{$b} <=> $iden{$a} || $qual{$b} <=> $qual{$a} } keys %cov;

	$clsRep{$cls_i_members[0]}=$clsN; 
	
	my %scoreQ=();
	my ($prev,$prevC, $rankQ);

	for my $k (@cls_i_members) {

	    $rankQ++ unless defined($prev) && $prev==$qual{$k} && $prevC == $cov{$k};

		$scoreQ{$k}=$rankQ;

	  	$prev = $qual{$k};
		
		$prevC =$cov{$k};
	}
	
	# Write cluster membership and coverage.

	my $FinalCov=0;	# total number of reads associated with the CLUSTER
	my $memStr_readID; my $memStr_qual; my $memStr_cov; my $memStr_iden;
	
	my $counter_clsMember=0; 
	
	foreach my $m(@cls_i_members){

		$counter_clsMember++;

		$memStr_readID.="$m;";
		$memStr_cov.="$INCLS_index{$m}->{cov};";
		$memStr_iden.="$INCLS_index{$m}->{iden};";
		$memStr_qual.="$INCLS_index{$m}->{qual};";
		$FinalCov +=$INCLS_index{$m}->{cov};

		$clustered{$m}++;
	}

	my $RepRead = $cls_i_members[0];
	my $RepRead_qual = $INCLS_index{$cls_i_members[0]}->{qual};
	my $RepRead_iden = $INCLS_index{$cls_i_members[0]}->{iden};
	print OUTCLS
		"DedupB-UNO\tCLS$i\t" .
		"$FinalCov\t$RepRead\t$RepRead_qual\t$RepRead_iden\t" .
		"$memStr_readID\t$memStr_qual\t$memStr_iden\t$memStr_cov\t" .
		"$counter_clsMember\n";
	
}
	
# Read the sequences retained by the first deduplication round.

open INFQ1,"$input_fq1" or die $!;

my $FQ1_id;
my %FQ1_seq;				# {cleaned identifier} actual sequence
my %FQ1_4L;

while (<INFQ1>) {
	chomp;
    if ($. % 4 == 1)  {
		$FQ1_id=(split/\s+/,$_)[0];
		$FQ1_id=~s/^@//;
		$FQ1_4L{$FQ1_id}.=$_;
	}elsif($. % 4 == 2){
		$FQ1_seq{$FQ1_id}=$_;
		$FQ1_4L{$FQ1_id}.="\n".$_;
	}elsif($. % 4 == 3){
		$FQ1_4L{$FQ1_id}.="\n".$_;
	}elsif($. % 4 == 0){
		$FQ1_4L{$FQ1_id}.="\n".$_."\n"; 
	}
}
close INFQ1;

open INFQ2,"$input_fq2" or die $!;
my $FQ2_id;  my %FQ2_seq; my %FQ2_4L;
while (<INFQ2>) {
	chomp;
    if ($. % 4 == 1)  {
		$FQ2_id=(split/\s+/,$_)[0];
		$FQ2_id=~s/^@//;
		$FQ2_4L{$FQ2_id}.=$_;
	}elsif($. % 4 == 2){
		$FQ2_seq{$FQ2_id}="\n".$_;
		$FQ2_4L{$FQ2_id}.="\n".$_;
	}elsif($. % 4 == 3){
		$FQ2_4L{$FQ2_id}.="\n".$_;
	}elsif($. % 4 == 0){
		$FQ2_4L{$FQ2_id}.="\n".$_."\n";
	}
}
close INFQ2;

# Write representative and singleton reads.

open OUTFA1,">$prefix\_Forward.fasta" or die $!;
open OUTFQ1,">$prefix\_Forward.fastq" or die $!;
open OUTFA2,">$prefix\_Reverse.fasta" or die $!;
open OUTFQ2,">$prefix\_Reverse.fastq" or die $!;

my $uncls=0;

foreach my $f (keys %FQ1_seq){

	if (exists $clsRep{$f}){

		print OUTFA1 ">$f\n$FQ1_seq{$f}\n";
		print OUTFA2 ">$f\n$FQ2_seq{$f}\n";
		print OUTFQ1 "$FQ1_4L{$f}";
		print OUTFQ2 "$FQ2_4L{$f}";
		
	}elsif(!exists $clsRep{$f} && !exists $clustered{$f} ){

		$uncls++;
		
		print OUTFA1 ">$f\n$FQ1_seq{$f}\n";
		print OUTFA2 ">$f\n$FQ2_seq{$f}\n";
		print OUTFQ1 "$FQ1_4L{$f}";
		print OUTFQ2 "$FQ2_4L{$f}";

		print OUTCLS
			"DedupB-UNO\tUNIQ$uncls\t" .
			"$INCLS_index{$f}->{cov}\t$f\t$INCLS_index{$f}->{qual}\t$INCLS_index{$f}->{iden}\t" .
			"$f\t$INCLS_index{$f}->{qual}\t$INCLS_index{$f}->{iden}\t$INCLS_index{$f}->{cov}\t" .
			"1\n";

	}
	
}

close OUTCLS;
close OUTFA1;
close OUTFA2;
close OUTFQ1;
close OUTFQ2;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}