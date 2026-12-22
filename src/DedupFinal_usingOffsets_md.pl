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
GetOptions(\%opts,"i:s","o:s","h:s");

if (!defined $opts{o}  ||!defined $opts{i}||defined $opts{h}) {
	die "************************************************************************


	-------------------
	Required Arguments
	-------------------
	-i Final results table for multi-donor insertions, not deduped yet
	-o A string to name the output file (1)

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input=$opts{i};
my $SampleID=$opts{o};

open IFTABLE,"$input" or die $!;

my %donorNum_label;		# {readID} => 1, 1orMore, 2, 2orMore, etc.
my %final_Ftable_asmd;

my %final_Ftable_as1d;
my %clustered_as1d; 	# {caseID} => an integer (dummy)

my %cluster;
my %cluster_info;
my %delete;

my $read_id_prev; my $case_id_prev; my $ins_length_prev=0; my $cov_prev=0;
my $cov_updated; my $cov_cluster_rep; my $caseID_cluster_rep;

my $cid=0;
my $tmp_cid=0;

while (<IFTABLE>){

	chomp;

	my @ftable_current=(split/\t/,$_);
	my ($case_id,$read_id,$sample_id,$full_read,$ins_seq,$ins_length,$donor_num,
		$iden,$cov,$qual,$chr,
		$start,$end,$strand,
		$closest_ft,$ft_dist_continuous,$ft_dist_discrete,$ft_overlap,
		$alt_loci_num,$alt_loci,$jct_up,$jct_down,
		$uno_YN,$offset_pstart,$offset_pend
		) =@ftable_current;

	# Group donor-table rows by read ID.
	$final_Ftable_asmd{$read_id}.=$_."\n";

	if ($donor_num !~ /SEG/) {
		$donorNum_label{$read_id}=$donor_num;

		# Retain records with unresolved segments separately.
		if($case_id =~/^ID0/ || $case_id =~/^ID1/ || $case_id =~/^ES1/) {
			$final_Ftable_as1d{$case_id}=[@ftable_current];
		}

		next;
	}

	# Deduplicate individual segments by donor offsets and insertion length.
	if (abs($ins_length-$ins_length_prev)<=5 && abs($offset_pstart<=10) && abs($offset_pend<=10) ){

		$clustered_as1d{$case_id}++;

		if (!exists $clustered_as1d{$case_id_prev}){

			$clustered_as1d{$case_id_prev}++;

			$cid++;
			$cluster{$case_id}=$cid;
			$cluster{$case_id_prev}=$cid;

			my $composite_id_prev = $read_id_prev."_".$case_id_prev; # compositeID = readID + caseID
			my $composite_id = $read_id."_".$case_id;
			$cluster_info{$cid}{members} = [ $composite_id_prev, $composite_id ];
			$cluster_info{$cid}{steps} = 2;
			$cluster_info{$cid}{cov_sum} = $cov + $cov_prev;

			$cov_updated = $cluster_info{$cid}{cov_sum};

			$cluster_info{$cid}{cov_rep} = $cov_prev;
			$cluster_info{$cid}{caseID_rep} = $case_id_prev;

			$cov_cluster_rep = $cov_prev;

		} else {

			$tmp_cid=$cluster{$case_id_prev};
			$cluster{$case_id}=$tmp_cid;

			my $composite_id = $read_id."_".$case_id;
			push @{ $cluster_info{$tmp_cid}{members} }, $composite_id;
			$cluster_info{$tmp_cid}{steps}++;
			$cluster_info{$tmp_cid}{cov_sum} += $cov;

			$cov_updated = $cluster_info{$tmp_cid}{cov_sum};

			$cov_cluster_rep=$cluster_info{$tmp_cid}{cov_rep};

		}

		$tmp_cid = $cluster{$case_id};

		# Select the higher-coverage representative.
		if ($cov>=$cov_cluster_rep) {

			$delete{$cluster_info{$tmp_cid}{caseID_rep}}++;

			$cluster_info{$tmp_cid}{cov_rep} = $cov;
			$cluster_info{$tmp_cid}{caseID_rep} = $case_id;

			splice(@ftable_current,8,1,$cov_updated);
			$final_Ftable_as1d{$case_id}=[@ftable_current];

			$ins_length_prev=$ins_length;

		} else {

			$caseID_cluster_rep=$cluster_info{$tmp_cid}{caseID_rep};
			splice(@{ $final_Ftable_as1d{$caseID_cluster_rep} }, 8,1,$cov_updated);

		}

		$read_id_prev=$read_id;
		$case_id_prev=$case_id;

	} else {

		$final_Ftable_as1d{$case_id}=[@ftable_current];

		$case_id_prev=$case_id;
		$read_id_prev=$read_id;
		$cov_prev=$cov;
		$ins_length_prev=$ins_length;

	}

}

close IFTABLE;

# Write the multi-donor table in donor order.

open OFTABLE1,">$SampleID\_Ftable5_Final_md.txt" or die $!;

foreach my $t (sort {$donorNum_label{$a} cmp $donorNum_label{$b}} keys %donorNum_label){ # sort readIDs (key) by associated donor number (value)

	my @ftable_lines=split/\n/,$final_Ftable_asmd{$t};

	if($#ftable_lines==1){
		print OFTABLE1 "$final_Ftable_asmd{$t}";

	}else{
		my @ftable_lines_sorted= sort (@ftable_lines);
		my $string=join "\n",@ftable_lines_sorted;
		print OFTABLE1 "$string\n";

	}

}

# Write individual segments and cluster memberships.

open CLS, ">$SampleID\_DedupFinal-Point_mdas1d_CLS_lite.txt" or die $!;
open OFTABLE2,">$SampleID\_Ftable5_Final_md_as1d.txt" or die $!;

my $CLS_case_id; my $numID_CLS=0; my $numID_UNIQ=0; # variables to construct a caseID for the record in the CLS file
my $memStr_compositeID; my $cov_step;

foreach my $i (keys %final_Ftable_as1d){ # includes cluster reps, first member of a cluster, and unique records

	next if exists $delete{$i};

	my ($Ftable_case_id,$read_id,$sample_id,$full_read,$ins_seq,$ins_length,$donor_num,
		$iden,$cov_final,$qual,$chr,
		$start,$end,$strand,
		$closest_ft,$ft_dist_continuous,$ft_dist_discrete,$ft_overlap,
		$alt_loci_num,$alt_loci,$jct_up,$jct_down,
		$uno_YN,$offset_pstart,$offset_pend)= @{ $final_Ftable_as1d{$i} };

	if (exists $clustered_as1d{$i}) {		# a cluster rep.
		$cid=$cluster{$i};
		$numID_CLS++;
		$CLS_case_id="CLS$numID_CLS";
		$memStr_compositeID = join(";", @{ $cluster_info{$cid}{members}});
		$cov_step = $cluster_info{$cid}{steps};

	} else { 								# a unique seq.
		$numID_UNIQ++;
		$CLS_case_id="UNIQ$numID_UNIQ";
		$memStr_compositeID = $read_id."_".$Ftable_case_id;
		$cov_step=1;
	}

	print CLS "DedupFinal-Point-mdas1d\t$CLS_case_id\t$cov_final\t$read_id\_$Ftable_case_id\t$qual\t$iden\t$memStr_compositeID\t$cov_step\n";
	print OFTABLE2 join("\t", @{$final_Ftable_as1d{$i}}), "\n";

}

close CLS;
close OFTABLE1;
close OFTABLE2;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}