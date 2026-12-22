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
GetOptions(\%opts,"f:s","g:s","r:s","s:s","q:s","v:s","o:s","t:s","c:s","u:s","d:s","a:s","i:s","p:s","e:s","x:s","h:s");

if (!defined $opts{f} || !defined $opts{g} ||!defined $opts{r} ||!defined $opts{s} ||!defined $opts{q} ||!defined $opts{o} ||!defined $opts{t} || defined $opts{h}) {
	die "\n************************************************************************

	===================
	    Description
	===================
	> This script detects insertions in unassembled read pairs based on BLAST local alignment results.
	> Exact genomic coordinates for the no-insertion baseline amplicon:
		[Yeast MAT]			chrIII:294345-294428 (SGD R64-2-1)
		[Human HPRT1]		chrX:134498371-134498450 (GENCODE v47)

	===================
	Required Arguments
	===================
	-f A FASTQ file for the unassembled forward reads
	-g A file with BLAST results for the unassembled forward reads (all high qual unassembled R1, full length, against genome)
	-r A FASTQ file for the unassembled reverse reads
	-s A file with BLAST results for the unassembled reverse reads (all high qual unassembled R2, full length, against genome)
	-q A file with segment-specific read quality scores for every read
	-o A string to create a output folder and prefix output files
	-t A string to prefix the classification results in the output files

	===================
	Optional Arguments
	===================
	-c The chromosome where the amplicon is located on the reference genome [Default: chrX]
	-u The upstream boundary for the amplicon on the reference genome [Default: 134498350]
	-d The downstream boundary for the amplicon on the reference genome [Default: 134498475]
	-i The minimum length required for a fragment to be classified as an insertion [Default: 10bp]
	-a The size of the no-insertion baseline amplicon [Default: 86bp]
	-p A cutoff for alignment coverage used to classify no-insertion reads [Default: 0.8]
		i.e., Alignments must cover more than p × read length to be considered qualified.
	-e A cutoff for alignment identity used to classify no-insertion reads [Default: 90]
	-v A string specifying the vector sequence name from the FASTA file used to create the BLAST database [Default: NA]
	-h Help

************************************************************************\n\n";
}

my ($sec, $min, $hour, $mday, $mon, $year) = localtime();
my $timestamp = sprintf("%04d-%02d-%02d %02d:%02d:%02d", $year + 1900, $mon + 1, $mday, $hour, $min, $sec);
print "------------------------------------------------ >>>>>>> $timestamp $script_name started\n";

my $FREAD=$opts{f};
my $FBLAST=$opts{g};
my $RREAD=$opts{r};
my $RBLAST=$opts{s};
my $QUAL_STAT=$opts{q};
my $output_prefix=$opts{o};
my $type_prefix=$opts{t};

my $contaminant_prefixes_string=(defined $opts{v})?$opts{v}:"NA";
my $min_pct_ampCovered=(defined $opts{p})?$opts{p}:0.8;
my $min_iden_withAmp=(defined $opts{e})?$opts{e}:90;

my $amp_chr=(defined $opts{c})?$opts{c}:"chrX";
my $amp_upBound=(defined $opts{u})?$opts{u}:134498350;
my $amp_downBound=(defined $opts{d})?$opts{d}:134498475;
my $size_amp=(defined $opts{a})?$opts{a}:85;
my $size_minINS=(defined $opts{i})?$opts{i}:10;

my $homology_coord_string = (defined $opts{x}) ? $opts{x} : "";

my $size_maxNoINS=$size_minINS+$size_amp;

# Parse contaminant sequence prefixes.

my @contaminant_prefixes = ();
if ($contaminant_prefixes_string ne "NA" && $contaminant_prefixes_string ne "") {
    @contaminant_prefixes = split(/;/, $contaminant_prefixes_string);
    @contaminant_prefixes = map { s/^\s+|\s+$//gr } @contaminant_prefixes;
    @contaminant_prefixes = grep { length($_) > 0 } @contaminant_prefixes;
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

# Load unassembled forward and reverse reads.

open FASTQ1,"$FREAD" or die $!; 

my $id1;
my %hash1;     # {id1} => all four FASTQ lines concatenated into one string
my %len1;      # {id1} => length of the current read

while (<FASTQ1>) {
	chomp;
    if ($. % 4 == 1)  {
		$id1=(split/\s+/,$_)[0];
		$id1=~s/^@//;
		$hash1{$id1}=$_."\n";
	}elsif ($.%4 ==2) {
		$hash1{$id1}.=$_."\n";
		$len1{$id1}=length $_;
	}else {
		$hash1{$id1}.=$_."\n";
	}
}

close FASTQ1;

open FASTQ2,"$RREAD" or die $!;
my $id2;  my %hash2; my %len2;
while (<FASTQ2>) {
	chomp;
    if ($. % 4 == 1)  {
		$id2=(split/\s+/,$_)[0];
		$id2=~s/^@//;
		$hash2{$id2}=$_."\n";
	}elsif($.%4 ==2){
		$hash2{$id2}.=$_."\n";
		$len2{$id2}=length $_;
	}else{
		$hash2{$id2}.=$_."\n";
	}
}
close FASTQ2;

# Load downstream read quality scores.

my %Rqual;

open QUAL,"$QUAL_STAT" or die $!;

while (<QUAL>){
	chomp;
	my ($id,$qu)=(split/\t/,$_)[0,5];
	$Rqual{$id}=$qu;
}

close QUAL;

# Classify forward-read alignments.

open I,"$FBLAST" or die $!;

my %BLAST_R1_ins_vector;
my %BLAST_R1_ins_no; 
my %BLAST_R1_ins_yes; 
my %BLAST_R1_partialDSB_LONGread; 
my %BLAST_R1_partialDSB_SHORTread;

while (<I>) {
	chomp;

	my ($qid,$pid,$identity,$align_length,$mismatch,$gapopen,$qstart,$qend,$qlength,$pstart_ori,$pend_ori,$plength,$score,$evlaue)=split/\s+/,$_;
	
	my $full_BLAST=$_;

	my ($pstart,$pend)=($pend_ori>$pstart_ori)?($pstart_ori,$pend_ori):($pend_ori,$pstart_ori);

	next if _skip_homologies($pid, $pstart, $pend);

	next if (exists $BLAST_R1_ins_vector{$qid});  
	next if (exists $BLAST_R1_ins_no{$qid});  
	next if (exists $BLAST_R1_ins_yes{$qid});
	next if (exists $BLAST_R1_partialDSB_LONGread{$qid});
	
	# Class A1: confident insertion, contaminant.
	if (_is_contaminant($pid)) {
		$BLAST_R1_ins_vector{$qid}=$full_BLAST;	
		
	# Class A2: confident insertion, distant.
	} elsif ($pid ne $amp_chr) {
		$BLAST_R1_ins_yes{$qid}=$full_BLAST;
	
	# Class B1: confident no insertion.
	} elsif ($pstart>=$amp_upBound && $pstart<=$amp_downBound && $pend>=$amp_upBound && $pend<=$amp_downBound && $align_length>=($min_pct_ampCovered*$size_amp) && $qstart<=10 && ($qlength<=$size_maxNoINS || $identity>=$min_iden_withAmp) ) {
		$BLAST_R1_ins_no{$qid}=$full_BLAST;
		
	# Class B2: confident insertion, local.
	} elsif ($pstart>=$amp_downBound || $pend<=$amp_upBound) {
		$BLAST_R1_ins_yes{$qid}=$full_BLAST;
	
	# Class B3: probable insertion.
	} elsif ($qlength >$size_maxNoINS ) {
		$BLAST_R1_partialDSB_LONGread{$qid}=$full_BLAST;

	} else{
		$BLAST_R1_partialDSB_SHORTread{$qid}=$full_BLAST;
		
	}

}
close I;

# Classify reverse-read alignments.

open G,"$RBLAST" or die "cannot open file $RBLAST";  

my %BLAST_R2_ins_vector;
my %BLAST_R2_ins_no; 
my %BLAST_R2_ins_yes;
my %BLAST_R2_partialDSB_LONGread;
my %BLAST_R2_partialDSB_SHORTread;

while (<G>) {   # Loop over BLAST results for reverse reads

	chomp;

	my ($qid,$pid,$identity,$align_length,$mismatch,$gapopen,$qstart,$qend,$qlength,$pstart_ori,$pend_ori,$plength,$score,$evlaue)=split/\s+/,$_;
	
	my $full_BLAST=$_;

	my ($pstart,$pend)=($pend_ori>$pstart_ori)?($pstart_ori,$pend_ori):($pend_ori,$pstart_ori);

	next if _skip_homologies($pid, $pstart, $pend);

	next if (exists $BLAST_R2_ins_vector{$qid});  
	next if (exists $BLAST_R2_ins_no{$qid});  
	next if (exists $BLAST_R2_ins_yes{$qid});
	next if (exists $BLAST_R2_partialDSB_LONGread{$qid});

	if (_is_contaminant($pid)) {
		$BLAST_R2_ins_vector{$qid}=$full_BLAST;	
	} elsif ($pid ne $amp_chr) {
		$BLAST_R2_ins_yes{$qid}=$full_BLAST;
	} elsif ($pstart>=$amp_upBound && $pstart <=$amp_downBound && $pend>=$amp_upBound && $pend<=$amp_downBound && $align_length>=($min_pct_ampCovered*$size_amp) && ($qlength-$qend<=10) && ($qlength<=$size_maxNoINS || $identity>=$min_iden_withAmp) ){
		$BLAST_R2_ins_no{$qid}=$full_BLAST;
	} elsif ($pstart>=$amp_downBound || $pstart<=$amp_upBound){
		$BLAST_R2_ins_yes{$qid}=$full_BLAST;
	} elsif ($qlength >$size_maxNoINS) {
		$BLAST_R2_partialDSB_LONGread{$qid}=$full_BLAST;
	} else {
		$BLAST_R2_partialDSB_SHORTread{$qid}=$full_BLAST;
		
	}

}
close G;

unless (-e $output_prefix){
 	system ("mkdir $output_prefix");
 }else{
	 print "$output_prefix already exists. Continuing...\n";
}

open BLASTYES,">$output_prefix/${output_prefix}_proof_InsDetected_BLAST.tsv" or die $!;
open BLASTNO,">$output_prefix/${output_prefix}_proof_InsUnDetected_BLAST.tsv" or die $!;
open BLASTAB,">$output_prefix/${output_prefix}_questionable_BLAST.tsv" or die $!; 

open STATNO,">$output_prefix/${output_prefix}_ReadAlignStats_InsUnDetected.txt" or die $!;
print STATNO "ID\tReadQuality\tPrimaryAlignIdentity\tPrimaryAlignLength\tReadLength\tType\n";
open STATYES,">$output_prefix/${output_prefix}_ReadAlignStats_InsDetected.txt" or die $!;
print STATYES "ID\tReadQuality\tPrimaryAlignIdentity\tPrimaryAlignLength\tReadLength\tType\n";

open FQ1,">$output_prefix/${output_prefix}_InsDetected_R1.fastq" or die $!;
open FQ2,">$output_prefix/${output_prefix}_InsDetected_R2.fastq" or die $!;

# Map forward and reverse calls to paired-read classifications.

my %classmap_bothConfident = (

	"R1vector_R2vector"	=> ["YES", "bothVEC", \%BLAST_R1_ins_vector, \%BLAST_R2_ins_vector],
	"R1vector_R2yes"	=> ["YES", "r1VEC_r2YES", \%BLAST_R1_ins_vector, \%BLAST_R2_ins_yes],
	"R1yes_R2vector"	=> ["YES", "r2VEC_r1YES", \%BLAST_R1_ins_yes, \%BLAST_R2_ins_vector],
	"R1yes_R2yes"		=> ["YES", "bothYES", \%BLAST_R1_ins_yes, \%BLAST_R2_ins_yes],
	"R1no_R2no"			=> ["NO", "bothNO", \%BLAST_R1_ins_no, \%BLAST_R2_ins_no],

);

my %classmap_oneConfident = (

	"R1vector_R2partDSB-LONGread"	=> ["YES", "r1VEC_r2LONGread-partDSB", \%BLAST_R1_ins_vector],
	"R1vector_R2partDSB-SHORTread"	=> ["YES", "r1VEC_r2SHORTread-partDSB", \%BLAST_R1_ins_vector],
	"R1vector_R2unmapped-LONGread"	=> ["YES", "r1VEC_r2LONGread-unmapped", \%BLAST_R1_ins_vector],
	"R1vector_R2unmapped-SHORTread"	=> ["YES", "r1VEC_r2SHORTread-unmapped", \%BLAST_R1_ins_vector],
	"R1partDSB-LONGread_R2vector"	=> ["YES", "r2VEC_r1LONGread-partDSB", \%BLAST_R2_ins_vector],
	"R1partDSB-SHORTread_R2vector"	=> ["YES", "r2VEC_r1SHORTread-partDSB", \%BLAST_R2_ins_vector],
	"R1unmapped-LONGread_R2vector"	=> ["YES", "r2VEC_r1LONGread-unmapped", \%BLAST_R2_ins_vector],
	"R1unmapped-SHORTread_R2vector"	=> ["YES", "r2VEC_r1SHORTread-unmapped", \%BLAST_R2_ins_vector],
	"R1yes_R2partDSB-LONGread"		=> ["YES", "r1YES_r2LONGread-partDSB", \%BLAST_R1_ins_yes],
	"R1yes_R2partDSB-SHORTread"		=> ["YES", "r1YES_r2SHORTread-partDSB", \%BLAST_R1_ins_yes],
	"R1yes_R2unmapped-LONGread"		=> ["YES", "r1YES_r2LONGread-unmapped", \%BLAST_R1_ins_yes],
	"R1yes_R2unmapped-SHORTread"	=> ["YES", "r1YES_r2SHORTread-unmapped", \%BLAST_R1_ins_yes],
	"R1partDSB-LONGread_R2yes"		=> ["YES", "r2YES_r1LONGread-partDSB", \%BLAST_R2_ins_yes],
	"R1partDSB-SHORTread_R2yes"		=> ["YES", "r2YES_r1SHORTread-partDSB", \%BLAST_R2_ins_yes],
	"R1unmapped-LONGread_R2yes"		=> ["YES", "r2YES_r1LONGread-unmapped", \%BLAST_R2_ins_yes],
	"R1unmapped-SHORTread_R2yes"	=> ["YES", "r2YES_r1SHORTread-unmapped", \%BLAST_R2_ins_yes],

	"R1no_R2partDSB-LONGread"		=> ["NO", "r1NO_r2LONGread-partDSB", \%BLAST_R1_ins_no],
	"R1no_R2partDSB-SHORTread"		=> ["NO", "r1NO_r2SHORTread-partDSB", \%BLAST_R1_ins_no],
	"R1no_R2unmapped-LONGread"		=> ["NO", "r1NO_r2LONGread-unmapped", \%BLAST_R1_ins_no],
	"R1no_R2unmapped-SHORTread"		=> ["NO", "r1NO_r2SHORTread-unmapped", \%BLAST_R1_ins_no],
	"R1partDSB-LONGread_R2no"		=> ["NO", "r2NO_r1LONGread-partDSB", \%BLAST_R2_ins_no],
	"R1partDSB-SHORTread_R2no"		=> ["NO", "r2NO_r1SHORTread-partDSB", \%BLAST_R2_ins_no],
	"R1unmapped-LONGread_R2no"		=> ["NO", "r2NO_r1LONGread-unmapped", \%BLAST_R2_ins_no],
	"R1unmapped-SHORTread_R2no"		=> ["NO", "r2NO_r1SHORTread-unmapped", \%BLAST_R2_ins_no],

);

my %classmap_NA = (

	"R1partDSB-LONGread_R2partDSB-LONGread"		=> ["YES", "bothLONGread-BOTHpartDSB"],
	"R1partDSB-LONGread_R2unmapped-LONGread"	=> ["YES", "bothLONGread-R1partDSB-R2unmapped"],
	"R1unmapped-LONGread_R2partDSB-LONGread"	=> ["YES", "bothLONGread-R2partDSB-R1unmapped"],
	"R1unmapped-LONGread_R2unmapped-LONGread"	=> ["YES", "bothLONGread-BOTHunmapped"],

	"R1partDSB-LONGread_R2unmapped-SHORTread"	=> ["NO", "r1LONGread-partDSB_r2SHORTread-unmapped"],
	"R1unmapped-SHORTread_R2partDSB-LONGread"	=> ["NO", "r2LONGread-partDSB_r1SHORTread-unmapped"],
	"R1partDSB-SHORTread_R2unmapped-LONGread"	=> ["NO", "r1SHORTread-partDSB_r2LONGread-unmapped"],
	"R1unmapped-LONGread_R2partDSB-SHORTread"	=> ["NO", "r2SHORTread-partDSB_r1LONGread-unmapped"],
	"R1partDSB-SHORTread_R2unmapped-SHORTread"	=> ["NO", "r1SHORTread-partDSB_r2SHORTread-unmapped"],
	"R1unmapped-SHORTread_R2partDSB-SHORTread"	=> ["NO", "r2SHORTread-partDSB_r1SHORTread-unmapped"],
	"R1partDSB-LONGread_R2partDSB-SHORTread"	=> ["NO", "BOTHpartDSB-r1LONG-r2SHORT"],
	"R1partDSB-SHORTread_R2partDSB-LONGread"	=> ["NO", "BOTHpartDSB-r2LONG-r1SHORT"],
	"R1unmapped-LONGread_R2unmapped-SHORTread"	=> ["NO", "BOTHunmapped-r1LONG-r2SHORT"],
	"R1unmapped-SHORTread_R2unmapped-LONGread"	=> ["NO", "BOTHunmapped-r2LONG-r1SHORT"],
	"R1partDSB-SHORTread_R2partDSB-SHORTread"	=> ["NO", "bothSHORTread-BOTHpartDSB"],
	"R1unmapped-SHORTread_R2unmapped-SHORTread"	=> ["NO", "bothSHORTread-BOTHunmapped"],

);

my %classmap_abnormal = ( 

	"R1vector_R2no"		=> ["YES", "r1VEC_r2NO", \%BLAST_R1_ins_vector, \%BLAST_R2_ins_no],
	"R1no_R2vector"		=> ["YES", "r2VEC_r1NO", \%BLAST_R2_ins_vector, \%BLAST_R1_ins_no],
	"R1no_R2yes"		=> ["NO", "r1NO_r2YES", \%BLAST_R1_ins_no, \%BLAST_R2_ins_yes],
	"R1yes_R2no"		=> ["NO", "r2NO_r1YES", \%BLAST_R2_ins_no, \%BLAST_R1_ins_yes],

);

my %filehandles = (STATYES => *STATYES, STATNO => *STATNO, BLASTYES => *BLASTYES, BLASTNO => *BLASTNO);

my $YES_counter = 0;
my $Abnormal_counter = 0;

# Classify each read pair and write its alignment records.

foreach my $i (keys %hash1) { # Loop over read identifiers of all high quality unassembled pairs

    my $r1_class = exists $BLAST_R1_ins_vector{$i}				? "R1vector" :
                   exists $BLAST_R1_ins_no{$i}					? "R1no" :
                   exists $BLAST_R1_ins_yes{$i}					? "R1yes" :
                   exists $BLAST_R1_partialDSB_LONGread{$i}		? "R1partDSB-LONGread" :
                   exists $BLAST_R1_partialDSB_SHORTread{$i}	? "R1partDSB-SHORTread" :
                   $len1{$i} > $size_maxNoINS					? "R1unmapped-LONGread" :
                   "R1unmapped-SHORTread";

    my $r2_class = exists $BLAST_R2_ins_vector{$i}				? "R2vector" :
                   exists $BLAST_R2_ins_no{$i}					? "R2no" :
                   exists $BLAST_R2_ins_yes{$i}					? "R2yes" :
                   exists $BLAST_R2_partialDSB_LONGread{$i}		? "R2partDSB-LONGread" :
                   exists $BLAST_R2_partialDSB_SHORTread{$i}	? "R2partDSB-SHORTread" :
                   $len2{$i} > $size_maxNoINS					? "R2unmapped-LONGread" :
                   "R2unmapped-SHORTread";
    my @sorted_classes = sort ($r1_class, $r2_class);
    my $class_key = join("_", @sorted_classes);

    my $filehandle_stat= "";
    my $filehandle_blast= "";

    if (exists $classmap_bothConfident{$class_key}) {

    	my ($class_result,$type,$BLAST_hash_name1,$BLAST_hash_name2) = @{$classmap_bothConfident{$class_key}};
    	my ($align_identity1,$align_length1,$read_length1)=(split/\t/,$BLAST_hash_name1->{$i})[2,3,8];
    	my ($align_identity2,$align_length2,$read_length2)=(split/\t/,$BLAST_hash_name2->{$i})[2,3,8];
    	$type = $type_prefix.$type;

    	$filehandle_stat = ($class_result eq "YES") ? $filehandles{STATYES} : $filehandles{STATNO};
    	if ($align_length1>$align_length2) {
    		print $filehandle_stat "$i\t$Rqual{$i}\t$align_identity1\t$align_length1\t$read_length1\t$type\n";
    	} else {
    		print $filehandle_stat "$i\t$Rqual{$i}\t$align_identity2\t$align_length2\t$read_length2\t$type\n";}
    	$filehandle_blast = ($class_result eq "YES") ? $filehandles{BLASTYES} : $filehandles{BLASTNO};
    	print $filehandle_blast "${$BLAST_hash_name1}{$i}\n${$BLAST_hash_name2}{$i}\n";
		if ($class_result eq "YES") {print FQ1 "$hash1{$i}"; print FQ2 "$hash2{$i}"; $YES_counter++;}

    } elsif (exists $classmap_oneConfident{$class_key} ) {

    	my ($class_result,$type,$BLAST_hash_name) = @{$classmap_oneConfident{$class_key}};
    	my ($confident_align_identity,$confident_align_length,$confident_read_length)=(split/\t/,$BLAST_hash_name->{$i})[2,3,8];
    	$type = $type_prefix.$type;

    	$filehandle_stat = ($class_result eq "YES") ? $filehandles{STATYES} : $filehandles{STATNO};
    	print $filehandle_stat "$i\t$Rqual{$i}\t$confident_align_identity\t$confident_align_length\t$confident_read_length\t$type\n";
    	$filehandle_blast = ($class_result eq "YES") ? $filehandles{BLASTYES} : $filehandles{BLASTNO};
    	print $filehandle_blast "$i\t$type\n${$BLAST_hash_name}{$i}\n";  # Placeholder BLAST line precedes the actual BLAST line in the pair
		if ($class_result eq "YES") {print FQ1 "$hash1{$i}"; print FQ2 "$hash2{$i}"; $YES_counter++;}

    } elsif (exists $classmap_NA{$class_key}) {

    	my ($class_result,$type) = @{$classmap_NA{$class_key}};
    	$type = $type_prefix.$type;
    	my $avg_qlength = ($len1{$i}+$len2{$i})/2;

    	$filehandle_stat = ($class_result eq "YES") ? $filehandles{STATYES} : $filehandles{STATNO};
    	print $filehandle_stat "$i\t$Rqual{$i}\tNA\tNA\t$avg_qlength\t$type\n";
		if ($class_result eq "YES") {print FQ1 "$hash1{$i}"; print FQ2 "$hash2{$i}"; $YES_counter++;}

    } elsif (exists $classmap_abnormal{$class_key}) { 

    	my ($class_result, $type, $BLAST_hash_verdict, $BLAST_hash_abnormal) = @{$classmap_abnormal{$class_key}};
    	my ($verdict_align_identity,$verdict_align_length,$verdict_read_length)=(split/\t/,$BLAST_hash_verdict->{$i})[2,3,8];
    	$type = $type_prefix.$type;

    	$filehandle_stat = ($class_result eq "YES") ? $filehandles{STATYES} : $filehandles{STATNO};
    	print $filehandle_stat "$i\t$Rqual{$i}\t$verdict_align_identity\t$verdict_align_length\t$verdict_read_length\t$type\n";
    	print BLASTAB "${$BLAST_hash_verdict}{$i}\n${$BLAST_hash_abnormal}{$i}\n";
		if ($class_result eq "YES") {print FQ1 "$hash1{$i}"; print FQ2 "$hash2{$i}"; $YES_counter++;}

		$Abnormal_counter++;
    }
}

close FQ1; close FQ2;
close STATYES; close STATNO;
close BLASTYES; close BLASTNO; close BLASTAB;

print "\n";
print scalar(keys %hash1), "\tread pairs in total (unassembled)\n";
print $YES_counter, "\tread pairs with insertions\n";
print $Abnormal_counter, "\tread pairs with unexpected BLAST results\n";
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