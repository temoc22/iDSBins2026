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
GetOptions(\%opts,"i:s","b:s","o:s","c:s","e:s","h:s");

if (!defined $opts{i} || !defined $opts{b} || !defined $opts{o} || defined $opts{h}) {
	die "\n************************************************************************
	Usage: $0.pl -i Read with evaluation -b SelfBlast -o Output prefix
	
	Request Parameters:
	-b Blast Results (Self Blast results))
	-i The evaluation of each inserted reads(quality, identity)
	-o The final results strings of files, including the final clustering file with statistical resutls and their representive read
	
	Optional Parameters:
	-c Coverage (Matched size/Full length, default 95\%)
	-e Max total mismatch + gap bp allowed in self-BLAST alignment (default 6)
	-h Help

************************************************************************\n\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input_stat=$opts{i};
my $blast=$opts{b};				# self BLAST results for the concatenation of 30bp-Junction x2
my $prefix=$opts{o};

my $min_pctCovered=(defined $opts{c})?$opts{c}:0.95;
my $max_totalerror=(defined $opts{e})?$opts{e}:6;

# Cluster reads by junction self-alignment.

my $n=0;
my %name;
my %memStr_memberID;

open BLAST,"$blast" or die $!;

while (<BLAST>){

	chomp;

	my ($id1,$id2,$dedupB_identity,$align_length,$mismatch,$gap_number,$gap_bp,$qlength)=(split/\t/,$_)[0,1,2,3,4,5,6,9];
	
	next if ($id1 eq $id2);     

	my $pctCovered_query=($align_length-$gap_bp)/$qlength;

	# Filter alignments by coverage and total error.

	next unless ($pctCovered_query>=$min_pctCovered && ($mismatch+$gap_bp)<=$max_totalerror);

	# Join reads linked by qualifying alignments.

	if (!exists $name{$id1} && !exists $name{$id2}) {

		$n++;
		         
		$name{$id1}=$n;
		$name{$id2}=$n;
					
		my $string=join "\t",($id1,$id2);	# create the member string for the first time
		$memStr_memberID{$n}=$string;		# store the member string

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

# Load the read statistics used to choose representatives.

my %index;

open INSTAT,"$input_stat" or die $!;

while (<INSTAT>){

	chomp;

	my ($id,$input_qual,$input_iden,$input_origin,$input_cov)=(split/\t/,$_)[0,1,2,5,6];

	next if ($id eq "ID");

	$index{$id}->{origin}=$input_origin;	# AssembledOrigin_xxx, or UnAssembledOrigin_xxx
	$index{$id}->{qual}=$input_qual;
	$index{$id}->{iden}=$input_iden;
	$index{$id}->{cov}=$input_cov;

}

close INSTAT;

open OUTCLS,">$prefix\_CLS.txt" or die $!;
print OUTCLS "CaseID\tTotalCov\tRepRead\tRepQual\tRepIden\tMemberRead\tMemberQual\tMemberIden\tMemberCov\tIteration\n";

my %clsRep;
my %clustered;

foreach my $i (sort keys %memStr_memberID){
  
	my @array=split /\t/,$memStr_memberID{$i};
	my $clsN=@array;

	# Rank cluster members and select a representative.
	
	my %qual; my %origin; my %iden; my %cov;			# {member readID in cluster $i} => corresponding metric value

	foreach my $p (@array){

		$qual{$p}=$index{$p}->{qual};
		$cov{$p}=$index{$p}->{cov};

		$origin{$p}=($index{$p}->{origin} =~ /^AssembledOrigin/)?1:0;					# AssembledOrigin_xxx, or UnAssembledOrigin_xxx
		$iden{$p}=($index{$p}->{iden} eq "NA")?0:$index{$p}->{iden}; 		 			# InsDetect round BLAST identity

	}

	my @cls_i_members = sort { $cov{$b} <=> $cov{$a} || $origin{$b} <=> $origin{$a} || $iden{$b} <=> $iden{$a} || $qual{$b} <=> $qual{$a}  } keys %iden;

	$clsRep{$cls_i_members[0]}=$clsN;

	my %scoreQ=();
	my ($prev,$rankQ);

	for my $k (@cls_i_members) {

	    $rankQ++ unless defined($prev) && $prev==$qual{$k};  

		$scoreQ{$k}=$rankQ;

	    $prev = $qual{$k};
	}		

	# Write cluster membership and representative reads.

	my $FinalCov;	# total number of reads associated with the CLUSTER
	my $memStr_readID; my $memStr_qual; my $memStr_cov; my $memStr_iden;

	my $counter_clsMember=0;
	
	foreach my $m (@cls_i_members){

		$counter_clsMember++;

		$memStr_readID.="$m;";
		$memStr_cov.="$index{$m}->{cov};";
		$memStr_iden.="$index{$m}->{iden};";
		$memStr_qual.="$index{$m}->{qual};";
		$FinalCov +=$index{$m}->{cov};

		$clustered{$m}++;

	}	

	my $RepRead = $cls_i_members[0];
	my $RepRead_qual = $index{$cls_i_members[0]}->{qual};
	my $RepRead_iden = $index{$cls_i_members[0]}->{iden};
	print OUTCLS
		"CLS$i\t" .
		"$FinalCov\t$RepRead\t$RepRead_qual\t$RepRead_iden\t" .
		"$memStr_readID\t$memStr_qual\t$memStr_iden\t$memStr_cov\t" .
		"$counter_clsMember\n";

}

# Write singleton reads.

my $uncls=0;

foreach my $f (keys %index){

	next if exists $clsRep{$f}; # scenario [1]
	next if exists $clustered{$f}; # scenario [2]

	$uncls++;
	print OUTCLS
		"UNIQ$uncls\t" .
		"$index{$f}->{cov}\t$f\t$index{$f}->{qual}\t$index{$f}->{iden}\t" .
		"$f\t$index{$f}->{qual}\t$index{$f}->{iden}\t$index{$f}->{cov}\t" .
		"1\n";
}

close OUTCLS;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}
