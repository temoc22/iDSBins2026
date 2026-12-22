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
GetOptions(\%opts,"i:s","q:s","r:s","o:s","x:s","a:s","b:s","h:s");

if (!defined $opts{i} || !defined $opts{o} || !defined $opts{q} || !defined $opts{r} || defined $opts{h}) {
	die "************************************************************************

	-------------------
	Required Arguments
	-------------------
	-i A file with coverage info + BLAST results of each donor (horizontally concatenated) for each candidate
	-q A file with quality scores for each read
	-o A prefix for the output files (2)

	-------------------
	Optional Arguments
	-------------------
	-a The maximum allowed distance in starting OR ending positions between two candidates of donor segments, on their respective reads [default 6]
	-b The maximum allowed distance in starting OR ending positions between two candidates of donor segments, on the reference genome [default 6]
	-h Help
	
************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input_stat=$opts{i};
my $input_qual=$opts{q};
my $input_blast=$opts{r};
my $prefix=$opts{o};

my $max_alt_loci=(defined $opts{x})?$opts{x}:3;
my $max_shift_query_coord=(defined $opts{a})?$opts{a}:6;
my $max_shift_ref_coord=(defined $opts{b})?$opts{b}:6;

# Index the primary donor coordinates for each segment.

open INSTAT, "$input_stat" or die $!;

my %index_prim_locus;

while (<INSTAT>){

	chomp;
	s/\r//g;

	my ($cov,$read_length,$qid,$pid1,$qstart1,$qend1,$pstart1,$pend1,$align_length1,$iden1,$pid2,$qstart2,$qend2,$pstart2,$pend2,$align_length2,$iden2,$pid3,$qstart3,$qend3,$pstart3,$pend3,$align_length3,$iden3,$pid4,$qstart4,$qend4,$pstart4,$pend4,$align_length4,$iden4)=split/\s+/,$_;

	$index_prim_locus{$qid}->{d1}="$pid1;$qstart1;$qend1;$pstart1;$pend1";
	$index_prim_locus{$qid}->{d2}="$pid2;$qstart2;$qend2;$pstart2;$pend2";
	$index_prim_locus{$qid}->{d3}="$pid3;$qstart3;$qend3;$pstart3;$pend3";
	$index_prim_locus{$qid}->{d4}="$pid4;$qstart4;$qend4;$pstart4;$pend4";

}

seek(INSTAT, 0, 0);

# Find alternative loci for each segment in the BLAST results.
open BLAST, "$input_blast" or die $!;

my %index_alt_loci_d1; my %index_alt_loci_d2; my %index_alt_loci_d3; my %index_alt_loci_d4;
my %counter_alt_loci_d1; my %counter_alt_loci_d2; my %counter_alt_loci_d3; my %counter_alt_loci_d4;

while (<BLAST>){

	chomp;
	s/\r//g;

	my ($qid,$pid,$identity,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$qlength,$pstart_raw,$pend_raw,$plength,$bitscore,$evalue)=split/\s+/,$_;

	if (exists $index_prim_locus{$qid}) {

		my ($prim_pid1,$prim_qstart1,$prim_qend1,$prim_pstart1,$prim_pend1) = split /;/, $index_prim_locus{$qid}->{d1};
		my ($prim_pid2,$prim_qstart2,$prim_qend2,$prim_pstart2,$prim_pend2) = split /;/, $index_prim_locus{$qid}->{d2};
		my ($prim_pid3,$prim_qstart3,$prim_qend3,$prim_pstart3,$prim_pend3) = split /;/, $index_prim_locus{$qid}->{d3};
		my ($prim_pid4,$prim_qstart4,$prim_qend4,$prim_pstart4,$prim_pend4) = split /;/, $index_prim_locus{$qid}->{d4};

		if ($pid eq $prim_pid1 && $pstart_raw==$prim_pstart1 && $pend_raw==$prim_pend1){
			$index_alt_loci_d1{$qid}->{0} = "$prim_pid1;$prim_qstart1;$prim_qend1;$prim_pstart1;$prim_pend1";
		} elsif ($pid eq $prim_pid2 && $pstart_raw==$prim_pstart2 && $pend_raw==$prim_pend2) {
			$index_alt_loci_d2{$qid}->{0} = "$prim_pid2;$prim_qstart2;$prim_qend2;$prim_pstart2;$prim_pend2";
		} elsif ($pid eq $prim_pid3 && $pstart_raw==$prim_pstart3 && $pend_raw==$prim_pend3) {
			$index_alt_loci_d3{$qid}->{0} = "$prim_pid3;$prim_qstart3;$prim_qend3;$prim_pstart3;$prim_pend3";
		} elsif ($pid eq $prim_pid4 && $pstart_raw==$prim_pstart4 && $pend_raw==$prim_pend4) {
			$index_alt_loci_d4{$qid}->{0} = "$prim_pid4;$prim_qstart4;$prim_qend4;$prim_pstart4;$prim_pend4";

		} elsif ( abs($qstart-$prim_qstart1) + abs($qend-$prim_qend1) <= $max_shift_query_coord * 2 ) {

			$counter_alt_loci_d1{$qid} //= 0;
			$counter_alt_loci_d1{$qid}++;

	        next if ($counter_alt_loci_d1{$qid} > $max_alt_loci);

			$index_alt_loci_d1{$qid}->{$counter_alt_loci_d1{$qid}} = "$pid;$qstart;$qend;$pstart_raw;$pend_raw";

		} elsif (abs($qstart-$prim_qstart2) + abs($qend-$prim_qend2) <= $max_shift_query_coord * 2) {
			$counter_alt_loci_d2{$qid} //= 0;
			$counter_alt_loci_d2{$qid}++;
	        next if ($counter_alt_loci_d2{$qid} > $max_alt_loci);
			$index_alt_loci_d2{$qid}->{$counter_alt_loci_d2{$qid}} = "$pid;$qstart;$qend;$pstart_raw;$pend_raw";
		} elsif (abs($qstart-$prim_qstart3) + abs($qend-$prim_qend3) <= $max_shift_query_coord * 2) {
			$counter_alt_loci_d3{$qid} //= 0;
			$counter_alt_loci_d3{$qid}++;
	        next if ($counter_alt_loci_d3{$qid} > $max_alt_loci);
			$index_alt_loci_d3{$qid}->{$counter_alt_loci_d3{$qid}} = "$pid;$qstart;$qend;$pstart_raw;$pend_raw";
		} elsif (abs($qstart-$prim_qstart4) + abs($qend-$prim_qend4) <= $max_shift_query_coord * 2) {
			$counter_alt_loci_d4{$qid} //= 0;
			$counter_alt_loci_d4{$qid}++;
	        next if ($counter_alt_loci_d4{$qid} > $max_alt_loci);
			$index_alt_loci_d4{$qid}->{$counter_alt_loci_d4{$qid}} = "$pid;$qstart;$qend;$pstart_raw;$pend_raw";
		}
	}
}

close BLAST;

open DEBUG,">$prefix\_4d_DEBUG.txt" or die $!;

my %index_cov;
my %index_avgIden;
my %index_stat;
my %index_qual;

open QUAL,"$input_qual" or die $!;
while (<QUAL>){
	chomp;
	my ($id,$qual)=(split/\t/,$_)[0,5];
	$index_qual{$id}=$qual;
}
close QUAL;

my %meta_cid;  # {numeric identifier for a unique 3-donor cluster}

my $n=1;

while (<INSTAT>){

	chomp;
	s/\r//g;

	my ($cov,$read_length,$qid,$pid1,$qstart1,$qend1,$pstart1,$pend1,$align_length1,$iden1,$pid2,$qstart2,$qend2,$pstart2,$pend2,$align_length2,$iden2,$pid3,$qstart3,$qend3,$pstart3,$pend3,$align_length3,$iden3,$pid4,$qstart4,$qend4,$pstart4,$pend4,$align_length4,$iden4)=split/\s+/,$_;
	
	$index_cov{$qid}=$cov;
	$index_avgIden{$qid}=($iden1+$iden2+$iden3+$iden4)/4;
	$index_stat{$qid}=$_;

	my $q=$n-1;

	my $m=0;

	# Compare query and reference coordinates at primary and alternative loci.

	LOOP1_CLS:
	foreach my $i (1..$q){

		my $d1_matched=0; my $d2_matched=0; my $d3_matched=0; my $d4_matched=0;

		my @memberQID_cls_i = split/;/,$meta_cid{$i}->{qid_string};

		my ($cls_prim_pid1,$cls_prim_qstart1,$cls_prim_qend1,$cls_prim_pstart1,$cls_prim_pend1) = split/;/, $index_alt_loci_d1{$memberQID_cls_i[0]}->{0};
		my ($cls_prim_pid2,$cls_prim_qstart2,$cls_prim_qend2,$cls_prim_pstart2,$cls_prim_pend2) = split/;/, $index_alt_loci_d2{$memberQID_cls_i[0]}->{0};
		my ($cls_prim_pid3,$cls_prim_qstart3,$cls_prim_qend3,$cls_prim_pstart3,$cls_prim_pend3) = split/;/, $index_alt_loci_d3{$memberQID_cls_i[0]}->{0};
		my ($cls_prim_pid4,$cls_prim_qstart4,$cls_prim_qend4,$cls_prim_pstart4,$cls_prim_pend4) = split/;/, $index_alt_loci_d4{$memberQID_cls_i[0]}->{0};

		if (
			(abs($qstart1 - $cls_prim_qstart1) <= $max_shift_query_coord) && (abs($qend1 - $cls_prim_qend1) <= $max_shift_query_coord) &&
			(abs($qstart2 - $cls_prim_qstart2) <= $max_shift_query_coord) && (abs($qend2 - $cls_prim_qend2) <= $max_shift_query_coord) &&
			(abs($qstart3 - $cls_prim_qstart3) <= $max_shift_query_coord) && (abs($qend3 - $cls_prim_qend3) <= $max_shift_query_coord) &&
			(abs($qstart4 - $cls_prim_qstart4) <= $max_shift_query_coord) && (abs($qend4 - $cls_prim_qend4) <= $max_shift_query_coord)
		){

			LOOP2_CLSi_MEMBER:
			foreach my $y (@memberQID_cls_i){

				LOOP3a_MEMBERy_D1_LOCI:
				foreach my $locus (keys %{$index_alt_loci_d1{$y}}) {

					my ($cls_pid1,$cls_qstart1,$cls_qend1,$cls_pstart1,$cls_pend1) = split/;/, $index_alt_loci_d1{$y}->{$locus};

					if ( ($pid1 eq $cls_pid1) && (abs($pstart1-$cls_pstart1)<=$max_shift_ref_coord) && (abs($pend1-$cls_pend1)<=$max_shift_ref_coord) ){

						$d1_matched++;

						if ($d1_matched ==1) { print DEBUG "D1\t$qid\t$memberQID_cls_i[0]\t$y\t$locus\t$pid1\_$cls_pid1\t$pstart1\_$cls_pstart1\t$pend1\_$cls_pend1\n";}

						last LOOP3a_MEMBERy_D1_LOCI;
					}
				}

				LOOP3b_MEMBERy_D2_LOCI:
				foreach my $locus (keys %{$index_alt_loci_d2{$y}}) {
					my ($cls_pid2,$cls_qstart2,$cls_qend2,$cls_pstart2,$cls_pend2) = split/;/, $index_alt_loci_d2{$y}->{$locus};
					if ( ($pid2 eq $cls_pid2) && (abs($pstart2-$cls_pstart2)<=$max_shift_ref_coord) && (abs($pend2-$cls_pend2)<=$max_shift_ref_coord) ){
						$d2_matched++;
						if ($d2_matched ==1) { print DEBUG "D2\t$qid\t$memberQID_cls_i[0]\t$y\t$locus\t$pid2\_$cls_pid2\t$pstart2\_$cls_pstart2\t$pend2\_$cls_pend2\n";}
						last LOOP3b_MEMBERy_D2_LOCI;
					}
				}

				LOOP3c_MEMBERy_D3_LOCI:
				foreach my $locus (keys %{$index_alt_loci_d3{$y}}) {
					my ($cls_pid3,$cls_qstart3,$cls_qend3,$cls_pstart3,$cls_pend3) = split/;/, $index_alt_loci_d3{$y}->{$locus};
					if ( ($pid3 eq $cls_pid3) && (abs($pstart3-$cls_pstart3)<=$max_shift_ref_coord) && (abs($pend3-$cls_pend3)<=$max_shift_ref_coord) ){
						$d3_matched++;
						if ($d3_matched ==1) { print DEBUG "D3\t$qid\t$memberQID_cls_i[0]\t$y\t$locus\t$pid3\_$cls_pid3\t$pstart3\_$cls_pstart3\t$pend3\_$cls_pend3\n";}
						last LOOP3c_MEMBERy_D3_LOCI;
					}
				}	

				LOOP3d_MEMBERy_D4_LOCI:
				foreach my $locus (keys %{$index_alt_loci_d4{$y}}) {
					my ($cls_pid4,$cls_qstart4,$cls_qend4,$cls_pstart4,$cls_pend4) = split/;/, $index_alt_loci_d4{$y}->{$locus};
					if ( ($pid4 eq $cls_pid4) && (abs($pstart4-$cls_pstart4)<=$max_shift_ref_coord) && (abs($pend4-$cls_pend4)<=$max_shift_ref_coord) ){
						$d4_matched++;
						if ($d4_matched ==1) { print DEBUG "D4\t$qid\t$memberQID_cls_i[0]\t$y\t$locus\t$pid4\_$cls_pid4\t$pstart4\_$cls_pstart4\t$pend4\_$cls_pend4\n";}
						last LOOP3d_MEMBERy_D4_LOCI;
					}
				}	

				if ($d1_matched >0 && $d2_matched >0 && $d3_matched >0 && $d4_matched >0){

					$meta_cid{$i}->{qid_string}.=";".$qid;
					
					$m++;

					print DEBUG "CLS\t$qid\t$meta_cid{$i}->{qid_string}\n";

					last LOOP2_CLSi_MEMBER;

				}
			}
		}
	}

	if ($m >1){ 
		print DEBUG "BUG\t$qid\tIn_$m\_Clusters\n";
	}

	if ($m==0){

		$meta_cid{$n}->{qid_string}=$qid;

		$n++;

	}
}

close INSTAT;

open STAT,">$prefix\_STAT_4d.txt" or die $!;
open CLT,">$prefix\_4d_CLS.txt" or die $!;

my %rep_multi_cls;

foreach my $cid (keys %meta_cid){

	my (%member_qual, %member_cov, %member_iden);	# {member's readID} => qual/cov/iden for that member
	my @array=split/;/,$meta_cid{$cid}->{qid_string};

	foreach my $member_qid (@array){
		$member_qual{$member_qid}=$index_qual{$member_qid};
		$member_cov{$member_qid}=$index_cov{$member_qid};
		$member_iden{$member_qid}=$index_avgIden{$member_qid};
	}

	# Rank the members and select the representative read.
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

	if (exists $rep_multi_cls{$RepRead}){
		print DEBUG "BUG\t$RepRead\tRep_Multi_Clusters\n";
		next
	}
	$rep_multi_cls{$RepRead}++;

	# Write the representative and cluster membership records.
	print STAT "$FinalCov\t$RepRead\t$index_stat{$RepRead}\n";
	print CLT
		"DedupC-AO\tD4-$cid\t" .
		"$FinalCov\t$RepRead\t$index_qual{$RepRead}\t$index_avgIden{$RepRead}\t" .
		"$memStr_readID\t$memStr_qual\t$memStr_avgIden\t$memStr_cov\t" .
		"$counter_clsMember\n";
}

close STAT;
close CLT;
close DEBUG;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}