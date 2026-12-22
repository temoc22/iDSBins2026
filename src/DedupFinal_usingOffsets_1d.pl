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

if (!defined $opts{i}|| !defined $opts{o} ||defined $opts{h}) {
	die "************************************************************************

	-------------------
	Required Arguments
	-------------------
	-i Final results table for single-donor insertions, before point dedup
	-o Full name of the point-deduped final results table for single-donor insertions

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input=$opts{i};
my $SampleID=$opts{o};

open IFTABLE,"$input" or die $!;

my %clustered;			# {readID} => an integer (dummy)
my %cluster;			# {readID} => a numeric clusterID (cid)
my %cluster_info;

my %final_Ftable;
my %delete;

my $read_id_prev; my $ins_length_prev=0; my $cov_prev=0;
my $cov_updated; my $cov_cluster_rep; my $readID_cluster_rep;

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

	# Cluster consecutive insertions by donor offsets and insertion length.
	if( abs($ins_length-$ins_length_prev)<=5 && abs($offset_pstart)<=10 && abs($offset_pend)<=10 ){

		$clustered{$read_id}++;

		if (!exists $clustered{$read_id_prev}){

			$clustered{$read_id_prev}++;

			$cid++;
			$cluster{$read_id}=$cid;
			$cluster{$read_id_prev}=$cid;

			$cluster_info{$cid}{members} = [ $read_id_prev, $read_id ];
			$cluster_info{$cid}{steps} = 2;
			$cluster_info{$cid}{cov_sum} = $cov + $cov_prev;

			$cov_updated = $cluster_info{$cid}{cov_sum};

			$cluster_info{$cid}{cov_rep} = $cov_prev;
			$cluster_info{$cid}{readID_rep} = $read_id_prev;

			$cov_cluster_rep = $cov_prev;

		} else {

			$tmp_cid=$cluster{$read_id_prev};
			$cluster{$read_id}=$tmp_cid;

			push @{ $cluster_info{$tmp_cid}{members} }, $read_id;
			$cluster_info{$tmp_cid}{steps}++;
			$cluster_info{$tmp_cid}{cov_sum} += $cov;

			$cov_updated = $cluster_info{$tmp_cid}{cov_sum};

			$cov_cluster_rep=$cluster_info{$tmp_cid}{cov_rep};

		}

		$tmp_cid = $cluster{$read_id};

		# Retain the higher-coverage representative and update the cluster total.
		if ($cov>=$cov_cluster_rep) {

			$delete{$cluster_info{$tmp_cid}{readID_rep}}++;

			$cluster_info{$tmp_cid}{cov_rep} = $cov;
			$cluster_info{$tmp_cid}{readID_rep} = $read_id;

			splice(@ftable_current,8,1,$cov_updated);
			$final_Ftable{$read_id}=[@ftable_current];

			$ins_length_prev=$ins_length;

		} else {

			$readID_cluster_rep=$cluster_info{$tmp_cid}{readID_rep};
			splice(@{ $final_Ftable{$readID_cluster_rep} }, 8,1,$cov_updated);

		}

		$read_id_prev=$read_id;

	# Start a new record for a nonduplicate insertion.
	}else{

		$final_Ftable{$read_id}=[@ftable_current];

		$read_id_prev=$read_id;
		$cov_prev=$cov;
		$ins_length_prev=$ins_length;

	}

}

close IFTABLE;

# Write the final insertion and cluster tables.

open OFTABLE,">$SampleID\_Ftable5_Final_1d.txt" or die $!;
open CLS, ">$SampleID\_DedupFinal-Point_1d_CLS_lite.txt" or die $!;

my $CLS_case_id; my $numID_CLS=0; my $numID_UNIQ=0; # variables to construct a caseID for the record in the CLS file
my $memStr_readID; my $cov_step;

foreach my $i (keys %final_Ftable){ # includes cluster reps, first member of a cluster, and unique records

	next if exists $delete{$i};

	my ($Ftable_case_id,$read_id,$sample_id,$full_read,$ins_seq,$ins_length,$donor_num,
		$iden,$cov_final,$qual,$chr,
		$start,$end,$strand,
		$closest_ft,$ft_dist_continuous,$ft_dist_discrete,$ft_overlap,
		$alt_loci_num,$alt_loci,$jct_up,$jct_down,
		$uno_YN,$offset_pstart,$offset_pend
		)= @{ $final_Ftable{$i} };

	if (exists $clustered{$i}) { 			# a cluster rep.
		$cid=$cluster{$i};
		$numID_CLS++;
		$CLS_case_id="CLS$numID_CLS";
		$memStr_readID = join(";", @{ $cluster_info{$cid}{members}});
		$cov_step = $cluster_info{$cid}{steps};

	} else { 								# a unique seq.
		$numID_UNIQ++;
		$CLS_case_id="UNIQ$numID_UNIQ";
		$memStr_readID = $read_id;
		$cov_step=1;
	}

	print CLS "DedupFinal-Point-1d\t$CLS_case_id\t$cov_final\t$read_id\t$qual\t$iden\t$memStr_readID\t$cov_step\n";
	print OFTABLE join("\t", @{$final_Ftable{$i}}), "\n" ;

}

close CLS;
close OFTABLE;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}