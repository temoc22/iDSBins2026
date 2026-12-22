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
GetOptions(\%opts,"i:s","o:s","f:s","r:s","a:s","b:s","g:s","x:s","h:s");

if (!defined $opts{i} || !defined $opts{o} || !defined $opts{f} || !defined $opts{r} || !defined $opts{a} || !defined $opts{b} ||defined $opts{h}) {
	die "************************************************************************

	-------------------
	Required Arguments
	-------------------
	-i BLAST results of probable insertions detected in unassembled reads
	-c Info on clusters formed during 30+30-junction-based dedup (AU-CLS-1st)
	-o A prefix to name the outputs

	-------------------
	Optional Arguments
	-------------------
	-g Allowed gap between the mapped locations of R1 and R2 to consider them part of the same insertion event.
	-h help

************************************************************************\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $input_cls=$opts{i};
my $input_blastF=$opts{f};
my $input_blastR=$opts{r};
my $primerF_length=$opts{a};
my $primerR_length=$opts{b};
my $prefix=$opts{o};

my $max_alt_loci=(defined $opts{x})?$opts{x}:10; # allowed for each chromosome
my $max_gap_length=(defined $opts{g})?$opts{g}:3000; 

# Collect candidate donor loci for forward reads.

open BLASTF, "$input_blastF" or die $!;

my %indexF_alt_loci;	# {readID} => {$pid} => an array of hashes (hash keys = qstart/qend/etc.)

while (<BLASTF>){

	chomp;
	s/\r//g;

	my ($qid,$pid,$identity,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$qlength,$pstart_raw,$pend_raw,$plength,$bitscore,$evalue)=split/\s+/,$_;

	my $pstart=($pstart_raw<$pend_raw)?$pstart_raw:$pend_raw;
	my $pend=($pstart_raw<$pend_raw)?$pend_raw:$pstart_raw;
	my $orientation = ($pstart_raw < $pend_raw) ? "+" : "-";  

	if ( $qstart > $primerF_length && $qlength - $qend < 5 ) {

	    $indexF_alt_loci{$qid}{$pid} //= [];
	    next if @{$indexF_alt_loci{$qid}{$pid}} >= $max_alt_loci;

	    push @{$indexF_alt_loci{$qid}{$pid}}, {
	     	qlength		=> $qlength,
	        qstart      => $qstart,
	        qend        => $qend,
	        pstart      => $pstart,
	        pend        => $pend,
	        orientation => $orientation,
	        identity	=> $identity,
	        blast 		=> $_,
    	};
	}
}

close BLASTF;

# Collect candidate donor loci for reverse reads.
open BLASTR, "$input_blastR" or die $!;
my %indexR_alt_loci;
while (<BLASTR>){
	chomp;
	s/\r//g;
	my ($qid,$pid,$identity,$align_length,$mismatch,$gap_number,$gap_bp,$qstart,$qend,$qlength,$pstart_raw,$pend_raw,$plength,$bitscore,$evalue)=split/\s+/,$_;
	my $pstart=($pstart_raw<$pend_raw)?$pstart_raw:$pend_raw;
	my $pend=($pstart_raw<$pend_raw)?$pend_raw:$pstart_raw;
	my $orientation = ($pstart_raw < $pend_raw) ? "+" : "-";  
	if ( $qstart < 5 && $qlength - $qend > $primerR_length ) { # The BLAST alignment must cover the BEGINNING of the reverse read
	    $indexR_alt_loci{$qid}{$pid} //= [];
	    next if @{$indexR_alt_loci{$qid}{$pid}} >= $max_alt_loci;
	     push @{$indexR_alt_loci{$qid}{$pid}}, {
	     	qlength		=> $qlength,
	        qstart      => $qstart,
	        qend        => $qend,
	        pstart      => $pstart,
	        pend        => $pend,
	        orientation => $orientation,
	        identity	=> $identity,
	        blast 		=> $_,
    	};
	}
}
close BLASTR;

# Sort candidate loci by chromosome position.

foreach my $qid (keys %indexF_alt_loci) {
    foreach my $pid (keys %{ $indexF_alt_loci{$qid} }) {
        my @sorted = sort { $a->{pstart} <=> $b->{pstart} } 
                     @{ $indexF_alt_loci{$qid}{$pid} };
        $indexF_alt_loci{$qid}{$pid} = \@sorted;
    }
}
foreach my $qid (keys %indexR_alt_loci) {
    foreach my $pid (keys %{ $indexR_alt_loci{$qid} }) {
        my @sorted = sort { $a->{pstart} <=> $b->{pstart} } 
                     @{ $indexR_alt_loci{$qid}{$pid} };
        $indexR_alt_loci{$qid}{$pid} = \@sorted;
    }
}

# Estimate insertion boundaries from paired alignments.

open CLS,"$input_cls" or die $!;

open PASS, ">$prefix\_Passed_8coordinates_STAT.txt" or die $!;
open FAIL, ">$prefix\_Error_Tracker.txt" or die $!;

print PASS "ReadCounts\tqID\tpID\tAvgIden\tEstInsLength\tpCoord1\tpCoord2\tpCoord3\tpCoord4\tqStart1\tqStart2\tqEnd1\tqEnd2\tqLength1\tqLength2\tAvgQual\tStrand\n";

my %estimated; # {readID} => {avgIden/output_str} => corresponding value
my $n=0; # numeric ID for failed boundary estimation cases

CLS_LOOP:
while (<CLS>) {
    chomp;
    my ($cov_postDedupB,$readID,$quality) = (split /\t/)[2,3,4];

    next if $readID eq "RepRead";

    if (!exists $indexF_alt_loci{$readID} || !exists $indexR_alt_loci{$readID}) {

		$n+=1;
		print FAIL "FailedBoundaryEst\tUnmappedBoundaries$n\tNA\t$readID\tNA\tNA\n";
    	
    } else {

        foreach my $chromosome (keys %{ $indexF_alt_loci{$readID} }) {

            next unless exists $indexR_alt_loci{$readID}{$chromosome};

            F_LOCUS_ON_SAME_CHR:
            foreach my $hash_altLocusF (@{ $indexF_alt_loci{$readID}{$chromosome} }) {
            	my $read_lengthF = $hash_altLocusF->{qlength};
				my $qstartF = $hash_altLocusF->{qstart}; my $qendF = $hash_altLocusF->{qend};
				my $pstartF = $hash_altLocusF->{pstart}; my $pendF = $hash_altLocusF->{pend};
				my $orientationF = $hash_altLocusF->{orientation}; my $idenF = $hash_altLocusF->{identity}; my $blastF = $hash_altLocusF->{blast};

                foreach my $hash_altLocusR (@{ $indexR_alt_loci{$readID}{$chromosome} }) {
                	my $read_lengthR = $hash_altLocusR->{qlength};
					my $qstartR = $hash_altLocusR->{qstart}; my $qendR = $hash_altLocusR->{qend};
					my $pstartR = $hash_altLocusR->{pstart}; my $pendR = $hash_altLocusR->{pend};
					my $orientationR = $hash_altLocusR->{orientation}; my $idenR = $hash_altLocusR->{identity}; my $blastR = $hash_altLocusR->{blast};

					next if $orientationF ne $orientationR;

					# Check strand, coordinate order and maximum gap length.

					if (
						(($orientationF eq "+") && (abs($pendF-$pstartR)<$max_gap_length) && ($pstartF<$pstartR) && ($pendF<$pendR)) ||
						(($orientationF eq "-") && (abs($pendR-$pstartF)<$max_gap_length) && ($pstartR<$pstartF) && ($pendR<$pendF))
						){

							my $avgIden = ($idenF+$idenR)/2;
							if (exists $estimated{$readID} && $estimated{$readID}{avgIden} >$avgIden) {
								next F_LOCUS_ON_SAME_CHR;

							} else {

		                        my @array= sort { $a <=> $b }($pstartF,$pendF,$pstartR,$pendR);
		                        my $sorted_pCoordx4=join "\t", @array;
		                        my $estimated_InsLength = $array[3]-$array[0];
		                        my $output_str = "$cov_postDedupB\t$readID\t$chromosome\t$avgIden\t$estimated_InsLength\t$sorted_pCoordx4\t$qstartF\t$qstartR\t$qendF\t$qendR\t$read_lengthF\t$read_lengthR\t$quality\t$orientationF\n";

		                        $estimated{$readID}{avgIden} = $avgIden;
		                        $estimated{$readID}{output_str} = $output_str;
	                    }
					}
                }
            }
	    }
	    
	    if (!exists $estimated{$readID}){
	    	$n+=1;
	    	print FAIL "FailedBoundaryEst\tMismatchedBoundaries$n\tNA\t$readID\tNA\tNA\n";
	    }
	}
}

# Write the retained boundary estimates.
foreach my $readID (keys %estimated) {
	print PASS $estimated{$readID}{output_str};
}

close CLS;
close PASS;
close FAIL;

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}