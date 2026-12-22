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
GetOptions(\%opts,"b:s","q:s","f:s","o:s","c:s","u:s","d:s","v:s","i:s","a:s","p:s","l:s","r:s","x:s","h:s");

if (!defined $opts{b} || !defined $opts{q} || !defined $opts{f} || !defined $opts{o} || defined $opts{h}) {
	die "\n************************************************************************

	===================
	    Description
	===================
	> This script detects insertions in assembled read pairs based on BLAST local alignment results.
	> Exact genomic coordinates for the no-insertion baseline amplicon:
		[Yeast MAT]			chrIII:294345-294428 (SGD R64-2-1)
		[Human HPRT1]		chrX:134498371-134498450 (GENCODE v47)

	===================
	Required Arguments
	===================
	-b A file with BLAST results for assembled read pairs (all high qual assembled reads, full length, against genome)
	-q A file with segment-specific read quality scores for every read
	-f A FASTA file of PEAR aseembled read pairs
	-o A string to create a output folder and prefix output files

	===================
	Optional Arguments
	===================
	-c The chromosome where the amplicon is located on the reference genome [Default: chrX]
	-u The upstream boundary for the no-insertion baseline amplicon on the reference genome [Default: 134498350]
	-d The downstream boundary for the no-insertion baseline amplicon on the reference genome [Default: 134498475]
	-v A string specifying the vector sequence name from the FASTA file used to create the BLAST database [Default: NA]
	-i The minimum length required for a fragment to be classified as an insertion [Default: 10bp]
	-a The size of the no-insertion baseline amplicon [Default: 85bp]
	-p A cutoff for alignment coverage used to classify no-insertion reads [Default: 0.8]
		Alignments in the DSB flanking region must be longer than p * read length.
	-l The length of the forward primer [Default: 30bp]
	-r The length of the reverse primer [Default: 30bp]
	-h Help

************************************************************************\n\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $BLAST=$opts{b};
my $QUAL_STAT=$opts{q};
my $FA=$opts{f};
my $output_prefix=$opts{o};

my $contaminant_prefixes_string=(defined $opts{v})?$opts{v}:"NA";
my $min_pct_ampCovered=(defined $opts{p})?$opts{p}:0.8;
my $length_primerF=(defined $opts{l})?$opts{l}:30;
my $length_primerR=(defined $opts{r})?$opts{r}:30;

my $amp_chr=(defined $opts{c})?$opts{c}:"chrX";
my $amp_upBound=(defined $opts{u})?$opts{u}:134498350;
my $amp_downBound=(defined $opts{d})?$opts{d}:134498475;
my $size_amp=(defined $opts{a})?$opts{a}:85;
my $size_minINS=(defined $opts{i})?$opts{i}:10;

my $homology_coord_string = (defined $opts{x}) ? $opts{x} : "";

my $size_maxNoINS=$size_amp+$size_minINS;

# Parse contaminant sequence prefixes.

my @contaminant_prefixes = ();
if ($contaminant_prefixes_string ne "NA" && $contaminant_prefixes_string ne "") {
    @contaminant_prefixes = split(/;/, $contaminant_prefixes_string);
    @contaminant_prefixes = map { s/^\s+|\s+$//gr } @contaminant_prefixes;
    @contaminant_prefixes = grep { length($_) > 0 } @contaminant_prefixes; # remove empty entires if any
}

sub _is_contaminant {
    my ($pid) = @_;
    
    return 0 if scalar(@contaminant_prefixes) == 0;
    
    for my $prefix (@contaminant_prefixes) {
        return 1 if (index($pid, $prefix) == 0);
    }
    return 0;
}

# Load the genomic intervals homologous to the break site.

my %homology_coords;                            # {pid} => an array with elements like [start_a, end_a]

if ($homology_coord_string ne "") {

    for my $coord (split(/[;]+/, $homology_coord_string)) {
        $coord =~ s/^\s+|\s+$//g;
        next unless length $coord;

        my ($chr,$start,$end);
        if    ($coord =~ /^([^:]+):(\d+)-(\d+)$/)      { ($chr,$start,$end) = ($1,$2,$3); }
        else {
            warn "[InsDetect-AO] Unrecognized skipping format '$coord' (expected chr:start-end)\n";
            next;
        }
        push @{ $homology_coords{$chr} }, [$start,$end];
    }

}

sub _skip_homologies {

    my ($blast_chr,$blast_start,$blast_end) = @_;

    return 0 unless exists $homology_coords{$blast_chr};

    for my $interval (@{ $homology_coords{$blast_chr} }) {
        my ($homology_start,$homology_end) = @$interval;
        return 1 if ($blast_start >= $homology_start && $blast_end <= $homology_end);
    }
    return 0;
}

# Load the assembled reads.

open FA,"$FA" or die $!; # FA = FASTA file of the PEAR assembled reads

my $id;
my %hash;
my %sequence; 	# {id} => read sequence
my %len;		# {id} => read length

while (<FA>) {
	chomp;

	if (/^>(\S+)/) {          # FASTA header lines
		$id=$1;                    # only extract the identifer (ignore extra info in the header after 1st space)
		$hash{$id}++;              # count # of occurrences of this identifier (not utilized subsequently)

	} else {                  # FASTA sequence lines (sequence spanning multiple lines - OK)
		$sequence{$id}.=$_;
		$len{$id}=length $sequence{$id};        
	}
}

close FA;

# Load downstream read quality scores.

open QU, "$QUAL_STAT" or die $!;

my %qual;

while (<QU>){
	chomp;
	my ($id,$readqual)=(split/\t/,$_)[0,5];
	$qual{$id}=$readqual;
}

close QU;

open BLA, "$BLAST" or die $!; 

my %ins_no_conf;				# {qid} => BLAST rec indicating confident non-insertion 
my %ins_yes_vector;				# {qid} => BLAST rec indicating primary donor originated from a contaminant
my %ins_yes_distant;
my %ins_yes_local_nonadj;
my %ins_yes_local_adj;
my %ins_yes_prob;				# {qid} => BLAST rec indicating probable insertion 

my $align_length_last = 0;		
my $qid_last = "";

while (<BLA>) {
	
	chomp;
	
	# Filter alignments before classifying each read.

	my ($qid,$pid,$identity,$align_length,$mismatch,$gapopen,$qstart,$qend,$qlength,$pstart_ori,$pend_ori,$plength,$score,$evlaue)=split/\s+/,$_;
	my $full_BLAST=$_;

	if ($qid ne $qid_last) {
        $align_length_last = 0;
    }
    $qid_last = $qid;

	my ($pstart,$pend)=($pend_ori>$pstart_ori)?($pstart_ori,$pend_ori):($pend_ori,$pstart_ori);

	next if _skip_homologies($pid, $pstart, $pend);

	next if $qlength<=$size_amp;

	next if (exists $ins_no_conf{$qid});  
	next if (exists $ins_yes_vector{$qid});
	next if (exists $ins_yes_distant{$qid});
	next if (exists $ins_yes_local_nonadj{$qid});
	next if (exists $ins_yes_local_adj{$qid});

	# Classify insertions by donor location.
	
	# Class A1: confident insertion, contaminant derived.
	if (_is_contaminant($pid)) {
		$ins_yes_vector{$qid}=$full_BLAST;	
		
	# Class A2: confident insertion, distant.
	} elsif ($pid ne $amp_chr) {
		$ins_yes_distant{$qid}=$full_BLAST;	

	# Class B1: confident no insertion.
 	} elsif ($pstart>=$amp_upBound && $pstart <=$amp_downBound && $pend>=$amp_upBound && $pend<=$amp_downBound && $align_length>=($min_pct_ampCovered*$size_amp) && $qlength<=$size_maxNoINS ) {
 		$ins_no_conf{$qid}=$full_BLAST;	

	# Class B2: confident insertion, local.
	} elsif ($pstart>=$amp_downBound || $pend<=$amp_upBound) { 
		delete $ins_yes_prob{$qid};
		$ins_yes_local_nonadj{$qid}=$full_BLAST;
	
	# Class B3: confident insertion, local.
	} elsif ( ( ($pstart<=$amp_upBound) && ($qstart>=$length_primerF) && ( ($qlength-$qend+1)>=$length_primerR) ) || ( ($pend>=$amp_downBound) && ($qstart>=$length_primerF) && ( ($qlength-$qend+1) >= $length_primerR) ) ) {
			delete $ins_yes_prob{$qid};
		$ins_yes_local_adj{$qid}=$full_BLAST;

	# Class B4: probable insertion.
	} elsif ($qlength > $size_maxNoINS) {
		
		if ($align_length > $align_length_last) {
			delete $ins_yes_prob{$qid};
			$ins_yes_prob{$qid}=$full_BLAST;
			$align_length_last=$align_length;
		}

	} else {

	}
		
}

close BLA;

unless (-e $output_prefix) {
 	system ("mkdir $output_prefix");
 } else {
	 print "$output_prefix already exists. Continuing...\n";
 }

# Write the insertion calls and alignment records.

open BLASTNO,">$output_prefix/${output_prefix}_proof_InsUnDetected_BLAST.tsv" or die $!;
open BLASTYES,">$output_prefix/${output_prefix}_proof_InsDetected_BLAST.tsv" or die $!;

open STATNO,">$output_prefix/${output_prefix}_ReadAlignStats_InsUnDetected.txt" or die $!;
print STATNO "ID\tReadQuality\tPrimaryAlignIdentity\tPrimaryAlignLength\tReadLength\tType\n";
open STATYES,">$output_prefix/${output_prefix}_ReadAlignStats_InsDetected.txt" or die $!;
print STATYES"ID\tReadQuality\tPrimaryAlignIdentity\tPrimaryAlignLength\tReadLength\tType\n";

open FAYES,">$output_prefix/${output_prefix}_InsDetected.fasta" or die $!;
open FAUNMAP, ">$output_prefix/${output_prefix}_UnmappedLong.fasta" or die $!;

open TRACKER,">$output_prefix/${output_prefix}_Tracker_LikelyINDEL.txt" or die $!;
print TRACKER "ID\tReadLength\n";

my $OUTU_counter = 0;
my $CI_counter = 0;

foreach my $m (keys %hash){		 

	if (exists $ins_yes_vector{$m}){

		my ($identity,$align_length,$qlength)=(split/\t/,$ins_yes_vector{$m})[2,3,8];
		print BLASTYES "$ins_yes_vector{$m}\n";
		print STATYES "$m\t$qual{$m}\t$identity\t$align_length\t$qlength\tAssembledOrigin_VECTOR\n";
		print FAYES ">$m\n$sequence{$m}\n";

		$CI_counter++;

	} elsif (exists $ins_yes_distant{$m}) {

		my ($identity,$align_length,$qlength)=(split/\t/,$ins_yes_distant{$m})[2,3,8];
		print BLASTYES "$ins_yes_distant{$m}\n";
		print STATYES "$m\t$qual{$m}\t$identity\t$align_length\t$qlength\tAssembledOrigin_DISTANT\n";
		print FAYES ">$m\n$sequence{$m}\n";

		$CI_counter++;

	} elsif (exists $ins_yes_local_nonadj{$m}) {

		my ($identity,$align_length,$qlength)=(split/\t/,$ins_yes_local_nonadj{$m})[2,3,8];
		print BLASTYES "$ins_yes_local_nonadj{$m}\n";
		print STATYES "$m\t$qual{$m}\t$identity\t$align_length\t$qlength\tAssembledOrigin_LOCAL-nonadjacent\n";
		print FAYES ">$m\n$sequence{$m}\n";

		$CI_counter++;

	} elsif (exists $ins_yes_local_adj{$m}) {

		my ($identity,$align_length,$qlength)=(split/\t/,$ins_yes_local_adj{$m})[2,3,8];
		print BLASTYES "$ins_yes_local_adj{$m}\n";
		print STATYES "$m\t$qual{$m}\t$identity\t$align_length\t$qlength\tAssembledOrigin_LOCAL-adjacent\n";
		print FAYES ">$m\n$sequence{$m}\n";

		$CI_counter++;
 
	} elsif (exists $ins_yes_prob{$m}) {

		my ($identity,$align_length,$qlength)=(split/\t/,$ins_yes_prob{$m})[2,3,8];
		print BLASTYES "$ins_yes_prob{$m}\n";
		print STATYES "$m\t$qual{$m}\tNA\tNA\t$qlength\tAssembledOrigin_DSBmappedLONG\n"; # The 'NA's affects cluster rep. selection in dedup round 1 & 2
		print FAYES ">$m\n$sequence{$m}\n";

		$CI_counter++;

	} elsif (exists $ins_no_conf{$m}) {

		my ($identity,$align_length,$qlength)=(split/\t/,$ins_no_conf{$m})[2,3,8];
		print BLASTNO "$ins_no_conf{$m}\n";
		print STATNO "$m\t$qual{$m}\t$identity\t$align_length\t$qlength\tAssembledOrigin_Confident\n";

		$OUTU_counter++;
                              
	} elsif($len{$m} >$size_maxNoINS) {        
		
		print BLASTYES "$m\tuninformative_BLAST_records\n";      
		print STATYES "$m\t$qual{$m}\tNA\tNA\t$len{$m}\tAssembledOrigin_LONG\n"; # The 'NA's affects cluster rep. selection in dedup round 1 & 2
		print FAYES ">$m\n$sequence{$m}\n";
		print FAUNMAP ">$m\n$sequence{$m}\n";

		$CI_counter++;

	} else {

		print TRACKER "$m\t$len{$m}\n";
		print STATNO "$m\t$qual{$m}\tNA\tNA\t$len{$m}\tAssembledOrigin_LikelyINDEL\n";

		$OUTU_counter++;

	}
	
}

close BLASTNO; close BLASTYES;
close STATNO; close STATYES;
close FAYES; close FAUNMAP;
close TRACKER;

print "\n";
print scalar(keys %hash), "\tread pairs in total (assembled)\n";
print scalar(keys %hash) - $OUTU_counter, "\tread pairs with insertions\n";
print scalar(keys %ins_no_conf), "\tread pairs without insertions (confident)\n";
print $OUTU_counter -  scalar(keys %ins_no_conf), "\tread pairs too short to have insertions\n";
print "-------- Preliminary Insertion Categorization --------\n";
print scalar(keys %ins_yes_vector), "\tread pairs with insertions from contaminants\n";
print scalar(keys %ins_yes_distant), "\tread pairs with distant insertions\n";
print scalar(keys %ins_yes_local_nonadj), "\tread pairs with local insertions (DSB-non-adjacent)\n";
print scalar(keys %ins_yes_local_adj), "\tread pairs with local insertions (DSB-adjacent)\n";
print scalar(keys %ins_yes_prob), "\tread pairs with probable insertions (notably long; currently with BLAST alignments to DSB locus only)\n";
print $CI_counter - scalar(keys %ins_yes_vector) - scalar(keys %ins_yes_distant) - scalar(keys %ins_yes_local_nonadj) - scalar(keys %ins_yes_local_adj) - scalar(keys %ins_yes_prob), "\tread pairs with probable insertions (notably long; currently with no BLAST alignments at all)\n";
print "\n";

END {
    my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
    my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
    if ($? == 0) {
        print "------------------------------------------------ <<<<<<< $timestamp $script_name finished successfully\n";
    } else {
        print "------------------------------------------------ !!!!!!! $timestamp $script_name exited with error code $?\n";
    }
}
