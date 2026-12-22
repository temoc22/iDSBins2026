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
GetOptions(\%opts,"i:s","q:s","r:s","g:s","o:s","x:s","a:s","b:s","h:s");

if (!defined $opts{i} || !defined $opts{o} || !defined $opts{q} || !defined $opts{r} || !defined $opts{g} || defined $opts{h}) {
	die "************************************************************************
	
	-------------------
	Required Arguments
	-------------------
	-i A file with coverage info + BLAST results of the single-donor for each candidate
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
my $input_withGAP=$opts{g};
my $prefix=$opts{o};

my $max_alt_loci=(defined $opts{x})?$opts{x}:3;
my $max_shift_query_coord=(defined $opts{a})?$opts{a}:6;
my $max_shift_ref_coord=(defined $opts{b})?$opts{b}:6;

# Index the primary donor coordinates for each segment.

open INSTAT, "$input_stat" or die $!;	# INSTAT = [cov + complete BLAST line] (one line per qid; not deduped yet)

my %index_prim_locus;

while (<INSTAT>){

	chomp;
	s/\r//g;
	my ($cov,$qid,$pid,$identity,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$qlength,$pstart_raw,$pend_raw,$plength,$bitscore,$pvalue)=split/\s+/,$_;

	my $pstart=($pstart_raw<$pend_raw)?$pstart_raw:$pend_raw;   
	my $pend=($pstart_raw<$pend_raw)?$pend_raw:$pstart_raw;

	$index_prim_locus{$qid}="$pid;$qstart;$qend;$pstart;$pend";
}

seek(INSTAT, 0, 0);

# Find alternative loci for each segment in the BLAST results.
open BLAST, "$input_blast" or die $!;

my %index_alt_loci;
my %counter_alt_loci;

while (<BLAST>){

	chomp;
	s/\r//g;

	my ($qid,$pid,$identity,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$qlength,$pstart_raw,$pend_raw,$plength,$bitscore,$evalue)=split/\s+/,$_;

	my $pstart=($pstart_raw<$pend_raw)?$pstart_raw:$pend_raw;   
	my $pend=($pstart_raw<$pend_raw)?$pend_raw:$pstart_raw;

	if (exists $index_prim_locus{$qid}) {

		my ($prim_pid,$prim_qstart,$prim_qend,$prim_pstart,$prim_pend) = split /;/, $index_prim_locus{$qid};

		if ($pid eq $prim_pid && $pstart==$prim_pstart && $pend==$prim_pend){
			$index_alt_loci{$qid}->{0} = "$prim_pid;$prim_qstart;$prim_qend;$prim_pstart;$prim_pend";

		} elsif ( abs($qstart-$prim_qstart) + abs($qend-$prim_qend) <= $max_shift_query_coord * 2 ) {

			$counter_alt_loci{$qid} //= 0;
			$counter_alt_loci{$qid}++;

	        next if ($counter_alt_loci{$qid} > $max_alt_loci);

			$index_alt_loci{$qid}->{$counter_alt_loci{$qid}} = "$pid;$qstart;$qend;$pstart;$pend";

		}
	}
}

close BLAST;

open DEBUG,">$prefix\_1d_DEBUG.txt" or die $!;

my %index_cov;
my %index_iden;
my %index_stat;		# {candidate's readID} => complete [cov + BLAST] line
my %index_qual;
my %index_withGAP;

# Load downstream read quality scores.
open QUAL,"$input_qual" or die $!;
while (<QUAL>){
	chomp;
	my ($id,$qual)=(split/\t/,$_)[0,5];
	$index_qual{$id}=$qual;
}
close QUAL;

open SEG, "$input_withGAP" or die $!;
while (<SEG>){
	chomp;
	my ($id)=(split/\t/,$_)[0];
	$index_withGAP{$id}=1;
}
close SEG;

my %meta_cid;  # {numeric identifier for a unique single-donor cluster}

my %meta_qid; # {readID}

my %in_multi_cls;

my $n=1;

while (<INSTAT>){

	chomp;     
	s/\r//g;   

	my ($cov,$qid,$pid,$identity,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$qlength,$pstart_raw,$pend_raw,$plength,$bitscore,$pvalue)=split/\s+/,$_;

	$index_cov{$qid}=$cov;
	$index_iden{$qid}=$identity;
	$index_stat{$qid}=$_;
    
	my $pstart=($pstart_raw<$pend_raw)?$pstart_raw:$pend_raw;   
	my $pend=($pstart_raw<$pend_raw)?$pend_raw:$pstart_raw;

	my $q=$n-1;

	my $m=0;

	# Compare query and reference coordinates at primary and alternative loci.

	LOOP1_CLS:
	foreach my $i (1..$q){

		my @memberQID_cls_i = @{$meta_cid{$i}->{qid_array}};

		my $matched_coord = 0; my $matched_qcoord = 0; my $matched_chr = 0;
		my ($cls_prim_pid,$cls_prim_qstart,$cls_prim_qend,$cls_prim_pstart,$cls_prim_pend) = split/;/, $index_alt_loci{$memberQID_cls_i[0]}->{0};
		($matched_coord++, $matched_qcoord++) if (abs($qstart-$cls_prim_qstart) <=$max_shift_query_coord);
		($matched_coord++, $matched_qcoord++) if (abs($qend-$cls_prim_qend) <=$max_shift_query_coord);
		$matched_coord++ if (abs($pstart-$cls_prim_pstart) <=$max_shift_ref_coord);
		$matched_coord++ if (abs($pend-$cls_prim_pend) <=$max_shift_ref_coord);
		$matched_chr++ if ($pid eq $cls_prim_pid);

		if ($matched_coord == 4 && $matched_chr == 1){

			print DEBUG "D1_PRI\t$qid\t$memberQID_cls_i[0]\t$memberQID_cls_i[0]\t0\t$pid\_$cls_prim_pid\t$qstart\_$cls_prim_qstart\t$qend\_$cls_prim_qend\t$pstart\_$cls_prim_pstart\t$pend\_$cls_prim_pend\n";
			print DEBUG "CLS\t$qid\t$meta_cid{$i}->{qid_string}\n";

			push @{$meta_cid{$i}->{qid_array}}, $qid;
			$meta_cid{$i}->{qid_string}.=";".$qid;
			$meta_cid{$i}->{$qid} = abs($qstart-$cls_prim_qstart) + abs($qend-$cls_prim_qend) + abs($pstart-$cls_prim_pstart) + abs($pend-$cls_prim_pend);

			push @{$meta_qid{$qid}->{cid_array}}, $i;
			$meta_qid{$qid}->{associated_member1}.=$memberQID_cls_i[0].";";

			$m++;

		} elsif ($matched_qcoord == 2) {

			# Compare the candidate with alternative donor loci.
			LOOP2_CLSi_MEMBER:
			foreach my $y (@memberQID_cls_i){

				LOOP3_MEMBERy_LOCI:
				foreach my $locus (keys %{$index_alt_loci{$y}}) {

					my ($cls_pid,$cls_qstart,$cls_qend,$cls_pstart,$cls_pend) = split/;/, $index_alt_loci{$y}->{$locus};

					if ( ($pid eq $cls_pid) && (abs($pstart-$cls_pstart)<=$max_shift_ref_coord) && (abs($pend-$cls_pend)<=$max_shift_ref_coord) ){

						print DEBUG "D1_ALT\t$qid\t$memberQID_cls_i[0]\t$y\t$locus\t$pid\__$cls_pid\t$qstart\__$cls_qstart\t$qend\__$cls_qend\t$pstart\__$cls_pstart\t$pend\__$cls_pend\n";
						print DEBUG "CLS\t$qid\t$meta_cid{$i}->{qid_string}\n";

						push @{$meta_cid{$i}->{qid_array}}, $qid;
						$meta_cid{$i}->{qid_string}.=";".$qid;
						$meta_cid{$i}->{$qid} = abs($qstart-$cls_qstart) + abs($qend-$cls_qend) + abs($pstart-$cls_pstart) + abs($pend-$cls_pend);

						push @{$meta_qid{$qid}->{cid_array}}, $i;
						$meta_qid{$qid}->{associated_member1}.=$memberQID_cls_i[0].";";

						$m++;

						last LOOP2_CLSi_MEMBER;
					}
				}
			}
		}

	}

	if ($m >1){
		print DEBUG "BUG\t$qid\tIn_$m\_Clusters\t$meta_qid{$qid}->{associated_member1}\n";
		$in_multi_cls{$qid}++;
	}
	
	if ($m==0){

		push @{$meta_cid{$n}->{qid_array}}, $qid;
		$meta_cid{$n}->{member1}=$qid;
		$meta_cid{$n}->{qid_string}=$qid;

		push @{$meta_qid{$qid}->{cid_array}}, $n;
		$meta_qid{$qid}->{associated_member1}.=$qid.";";

		print DEBUG "UNIQ\t$qid\n";
		$n++;

	}
}

close INSTAT;

# Keep the closest cluster for a read assigned to several clusters.

foreach my $qid (keys %in_multi_cls){

	my @associated_cls = @{$meta_qid{$qid}->{cid_array}};

	my $prev_cid = $associated_cls[0];
	my $prev_total_dist = $meta_cid{$associated_cls[0]}->{$qid};

	foreach my $current_cid (@associated_cls[1..$#associated_cls]) {

		my $current_total_dist = $meta_cid{$current_cid}->{$qid};

		if ( $current_total_dist < $prev_total_dist ){

			print DEBUG "deCLS_MULTI\t$qid\t$meta_cid{$prev_cid}->{member1}\t[$meta_cid{$prev_cid}->{member1}\_$prev_total_dist\t$meta_cid{$current_cid}->{member1}\_$current_total_dist]\n";
			@{$meta_cid{$prev_cid}->{qid_array}} = grep { $_ ne $qid } @{$meta_cid{$prev_cid}->{qid_array}};
			
			$prev_total_dist = $current_total_dist; $prev_cid = $current_cid;

		} else {

			print DEBUG "deCLS_MULTI\t$qid\t$meta_cid{$current_cid}->{member1}\t[$meta_cid{$current_cid}->{member1}\_$current_total_dist\t$meta_cid{$prev_cid}->{member1}\_$prev_total_dist]\n";
			@{$meta_cid{$current_cid}->{qid_array}} = grep { $_ ne $qid } @{$meta_cid{$current_cid}->{qid_array}};
			
		}
	}
}

open STAT,">$prefix\_STAT_1d.txt" or die $!;
open CLT,">$prefix\_1d_CLS.txt" or die $!;

my %rep_multi_cls;

foreach my $cid (keys %meta_cid){

	my (%member_qual, %member_cov, %member_iden);	# {member's readID} => qual/cov/iden for that member
	my $current_member = @{$meta_cid{$cid}->{qid_array}};

	# Separate members with unidentified segments from multi-read clusters.
	foreach my $member_qid (@{$meta_cid{$cid}->{qid_array}}) {

		if (exists $index_withGAP{$member_qid} && @{$meta_cid{$cid}->{qid_array}} > 1) {

			print DEBUG "deCLS_GAP\t$member_qid\t$meta_cid{$cid}->{member1}\n";
			print STAT "$index_stat{$member_qid}\t$index_cov{$member_qid}\n";

			my $cid_label;
			if ($current_member > 1) {
			    $cid_label = "D1-$n\_cousin_D1-$cid";
			    $current_member -= 1;
			    $n++;
			} else {
			    $cid_label = "D1-$cid"; # use the original cid for the last remaining member
			}
			print CLT
			    "DedupC-AO\t$cid_label\t" .
			    "$index_cov{$member_qid}\t$member_qid\t$index_qual{$member_qid}\t$index_iden{$member_qid}\t" .
			    "$member_qid\t$index_qual{$member_qid}\t$index_iden{$member_qid}\t$index_cov{$member_qid}\t" .
			    "1\n";

			next;

		}

		$member_qual{$member_qid}=$index_qual{$member_qid};
		$member_cov{$member_qid}=$index_cov{$member_qid};
		$member_iden{$member_qid}=$index_iden{$member_qid};
	}

	if (%member_cov) { # ensure at least one member remains in the current cluster to avoid errors

		# Rank the members and select the representative read.
		my @keyF = sort {$member_cov{$b} <=> $member_cov{$a} || $member_iden{$b} <=> $member_iden{$a} || $member_qual{$b} <=> $member_qual{$a} } keys %member_cov;
		my $RepRead=$keyF[0];

		my (@memArr_readID, @memArr_qual, @memArr_cov, @memArr_iden);
		my ($memStr_readID, $memStr_qual, $memStr_cov, $memStr_iden);
		my $counter_clsMember;		# total number of **members** associated with the cluster
		my $FinalCov; 				# total number of **reads** associated with the cluster
		
		foreach my $member_qid (@keyF) {
			$counter_clsMember++;
			$FinalCov += $index_cov{$member_qid};
			push @memArr_readID, $member_qid;
			push @memArr_qual, $index_qual{$member_qid};
			push @memArr_iden, $index_iden{$member_qid};
			push @memArr_cov, $index_cov{$member_qid};
		}
		$memStr_readID = join(";", @memArr_readID);
		$memStr_qual   = join(";", @memArr_qual);
		$memStr_iden   = join(";", @memArr_iden);
		$memStr_cov    = join(";", @memArr_cov);

		if (exists $rep_multi_cls{$RepRead}){
			print DEBUG "BUG\t$RepRead\tRep_Multi_Clusters\n";
			next;
		}
		$rep_multi_cls{$RepRead}++;

		# Write the representative and cluster membership records.
		print STAT "$index_stat{$RepRead}\t$FinalCov\n";
		print CLT 
			"DedupC-AO\tD1-$cid\t" .
			"$FinalCov\t$RepRead\t$index_qual{$RepRead}\t$index_iden{$RepRead}\t" .
			"$memStr_readID\t$memStr_qual\t$memStr_iden\t$memStr_cov\t" .
			"$counter_clsMember\n";

	}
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