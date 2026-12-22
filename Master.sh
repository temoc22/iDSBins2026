#!/bin/bash

# Original author: Xin Wang
# Principal Investigator: Kaifu Chen
# Email: xin.wang@childrens.harvard.edu

# Revised and Adapted by: Xinhui Zhang
# Principal Investigator: Weiwei Dang
# Email: xinhui.zhang@bcm.edu

### Pipeline Initiation

### I. Prepare help messages
ORIGINAL_COMMAND="$0 $@"
helpFunction(){
    cat <<'HELP'
Usage: bash Master.sh --sample ID --workpath DIR --softpath DIR \
          --fq1 R1.fastq --fq2 R2.fastq --index1 SEQ --index2 SEQ \
          --primer1 SEQ --primer2 SEQ --ref-meta TSV \
          --sizeamp BP --sizeup1 BP --sizeup2 BP [options]

Use --blast to run the BLAST stages. For yeast references and amplicon
settings, see run_yeast_example.sh.
HELP
    exit 1
}

### II. Set default values for script variables

jump_to=""       # empty means "run everything from start"
stop_at=""       # empty means "run everything to end"
test_only=""
# Allowed: (1) --test only, (2) --jump only, (3) --stop only, (4) --jump + --stop

validation_lite=false   # default = perform all validation checks in VIII 

n_threads=48
# Threads for PEAR and BLAST.

primerQ_reward=2
primerQ_penalty=-1
# [2.1.2] used to score the primer region alignment (penalty - gap/mismatch/frameshift)
min_pct_PerfectPrimerQ=0.85
# [2.1.2] used as a relative cutoff, to remove reads with lowQ in primer regions

max_read_length=300
min_pct_MaxReadLength=0.98
# [3B.1.2] To create a relative length threshold for unassembled reads before concatenating R1 & R2 for dedupB

min_qual_DSBup=25
# [1.1] Min. average phred33 quality score for a read pair with incorrect INDEX
# [1.3] upstream region quality threshold 

min_qual_DSBdown=15
# [1.3] downstream region quality threshold

max_hsps_default_blast=20
max_hsps_blast_short=5
# [2] InsDetect
# [3] DonorNumID

min_pct_ampCovered=0.8
# [2.2] InsDetect - Criterion for NO-insertion

min_iden_withAmp=90
# [2.2.2] InsDetect UNO - Criterion for NO-insertion

homology_string=""
# [2.2] InsDetect, [2.4.3] Detect Failed DSB ---> perl scripts, in-script fallback
# [3C <A>.1] Donor#ID ---> python scripts, 'x_arg' fallback

amp_chr="chrIII"
amp_upBound=294340
amp_downBound=294433
# Yeast MAT amplicon bounds

run_IndelDetect=false
run_BLAST=false
run_YeastClass=false

max_primer_indel=2
# [2.4.3] maximum insertion/deletion size permitted on a SINGLE primer

size_junction_on_amp=11
size_junction_on_ins=19
# [3A.2.1] Isolate the 30bp+30bp DSB-repairment junctions from R1 & R2 (raw) before DedupA
# size_junction = size_junction_on_ins + size_junction_on_amp
# 30bp jct starting position = (size_theoretical_upF or size_theoretical_upR) -jct_bp_on_amp

selfblast_min_pctCovered=0.95
# [DedupA, DedupB AO, DedupB UNO, DedupFinal]
selfblast_max_totalerror=6
# conceptually, mismatch + gap_bp
# [DedupA]
selfblast_max_frameshift=6
# ~ allowed diff in read length
# [DedupB AO, DedupB UNO, DedupFinal]
# Not in DedupA -> all seq = 60bp

selfblast_max_mismatch=6
# DedupB checks mismatches and gaps when using raw identity for assembled reads.

selfblast_min_identity=95
# [DedupB AO] vs Adj-IDEN, or vs Raw-IDEN plus restriction on mismatch & gapnumber
# [DedupB UNO] vs Raw-IDEN (together with pctCovered and frameshift)

# DedupFinal increases minimum identity from 80% to 90% in 5-point steps.

selfblast_max_gapnumber=0

min_donor_length=25
# [2.2] InsDetect
# [3C Donor#ID] treated as the minimum gap length (in bp) to consider the presence of a distinct, unidentified donor
max_overlap=25
# [3C Donor#ID] maximum allowed overlap (in bp) between a candidate segment and a known segment
max_extension=15
# [3C Donor#ID] maximum allowed extension (in bp) beyond the boundaries of a known segment for the candidate to still be considered equivalent to the known segment

max_donor_length_unsequenced=3000
# [3C BoundaryEst] maximum allowed unsequenced length for an insertion inferred from an unassembled read pair

max_alt_loci_AO=3 # per segment
max_alt_loci_UNO=10 # per chromosome
max_shift_query_coord=6
max_shift_ref_coord=6
# [3C core]

dist_cutpoints="1000,10000,100000,1000000"
# [Downstream-Local] distance cutpoints for classifying local insertions

# Yeast reference files
pipeline_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
REF_GENOME="" # Prepared from --ref-meta
REF_DSB_CHROMOSOME="${pipeline_dir}/Database/iDSBindel_chr3.fasta"
REF_ANNOTATION="${pipeline_dir}/Database/saccharomyces_cerevisiae_R64-2-1_20150113_version6.bed"

### III. Parse command-line options
OPTIONS=$(getopt \
    -o a:b:c:d:e:f:g:j:k:l:m:n:o:p:q:r:s:t:u:v:w:x:y:z:h \
    --long alt1:,alt2:,ampdown:,ampchr:,ampup:,distcut:,donor-extension:,donor-overlap:,fq1:,fq2:,homologies:,hsps1:,hsps2:,index1:,index2:,jump:,noins-amp-iden:,noins-amp-pct:,primer1:,primer2:,primerq-penalty:,primerq-pct:,primerq-reward:,readq-down:,readq-up:,ref-annotation:,ref-dsbchr:,ref-meta:,sample:,selfblast-err:,selfblast-gapnum:,selfblast-iden:,selfblast-mis:,selfblast-pct:,selfblast-shift:,shift1:,shift2:,sizeamp:,sizegap-uno:,sizeindel-primer:,sizeins:,sizejct-down:,sizejct-up:,sizeread:,sizeread-pct:,sizeup1:,sizeup2:,softpath:,stop:,test:,thread:,workpath:,blast,indel,yclass,validation-lite,help \
    -n 'Master.sh' -- "$@") 

### IV. Check if 'getopt' succeeded
if [ $? -ne 0 ]; then
    echo -e "\n***** Error: Failed to parse command-line options *****\n"
    echo -e "Command run:\n   ${ORIGINAL_COMMAND}\n"
    exit 1
fi

### V. Replace the positional arguments with the parsed values from getopt
eval set -- "$OPTIONS" 

### VI. Update script variables with parsed arguments
while true; do
    case "$1" in
        # Mandatory arguments
        -o|--sample) SampleID="$2"; shift 2 ;;
        -a|--fq1) readF_seq="$2"; shift 2 ;;
        -b|--fq2) readR_seq="$2"; shift 2 ;;
        -c|--index1) indexF_seq="$2"; shift 2 ;;
        -d|--index2) indexR_seq="$2"; shift 2 ;; # reverse read 5 -> 3
        -e|--primer1) primerF_seq="$2"; shift 2 ;;
        -f|--primer2) primerR_seq="$2"; shift 2 ;; # reverse read 5 -> 3 (will be converted to rev. comple. later)
        -g|--ref-meta) ref_meta="$2"; shift 2 ;;
        -u|--sizeup1) size_theoretical_upF="$2"; shift 2 ;; # including home index
        -v|--sizeup2) size_theoretical_upR="$2"; shift 2 ;; # including home index
        -r|--sizeamp) size_amp="$2"; shift 2 ;; # including home index
        -w|--workpath) workpath="$2"; shift 2 ;;
        -s|--softpath) softpath="$2"; shift 2 ;;
        # Optional arguments
        -j|--jump) jump_to="$2"; shift 2 ;;
        -k|--stop) stop_at="$2"; shift 2 ;;
        -x|--test) test_only="$2"; shift 2 ;;
        -t|--thread) n_threads="$2"; shift 2 ;;
        -i|--sizeins) min_donor_length="$2"; shift 2 ;;
        -l|--sizeread) max_read_length="$2"; shift 2 ;;
        -m|--readq-up) min_qual_DSBup="$2"; shift 2 ;;
        -n|--readq-down) min_qual_DSBdown="$2"; shift 2 ;;
        -p|--sizejct-up) size_junction_on_amp="$2"; shift 2 ;;
        -q|--sizejct-down) size_junction_on_ins="$2"; shift 2 ;;
        -y|--ref-annotation) ref_annotation="$2"; shift 2 ;;
        -z|--ref-dsbchr) ref_dsb_chromosome="$2"; shift 2 ;;
        --primerq-reward) primerQ_reward="$2"; shift 2 ;;
        --primerq-penalty) primerQ_penalty="$2"; shift 2 ;;
        --primerq-pct) min_pct_PerfectPrimerQ="$2"; shift 2 ;;
        --sizeindel-primer) max_primer_indel="$2"; shift 2 ;;
        --sizeread-pct) min_pct_MaxReadLength="$2"; shift 2 ;;
        --sizegap-uno) max_donor_length_unsequenced="$2"; shift 2 ;;
        --ampchr) amp_chr="$2"; shift 2 ;; # should match the naming convention in ref_genome (i.e. Chr3/chr3/chrIII/etc.); no impact on indel analysis
        --ampup) amp_upBound="$2"; shift 2 ;;
        --ampdown) amp_downBound="$2"; shift 2 ;;
        --homologies) homology_string="$2"; shift 2 ;; # expect "chrA:start1-end1;chrB:start2-end2"; add leeway to start/end; chr names should match the naming convention in ref_genome (i.e. Chr3/chr3/chrIII/etc.); ok if not provided - fallback measures in place
        --hsps1) max_hsps_default_blast="$2"; shift 2 ;;
        --hsps2) max_hsps_blast_short="$2"; shift 2 ;;
        --noins-amp-pct) min_pct_ampCovered="$2"; shift 2 ;;
        --noins-amp-iden) min_iden_withAmp="$2"; shift 2 ;;
        --selfblast-pct) selfblast_min_pctCovered="$2"; shift 2 ;;
        --selfblast-err) selfblast_max_totalerror="$2"; shift 2 ;;
        --selfblast-shift) selfblast_max_frameshift="$2"; shift 2 ;;
        --selfblast-mis) selfblast_max_mismatch="$2"; shift 2 ;;
        --selfblast-iden) selfblast_min_identity="$2"; shift 2 ;;
        --selfblast-gapnum) selfblast_max_gapnumber="$2"; shift 2 ;;
        --donor-overlap) max_overlap="$2"; shift 2 ;;
        --donor-extension) max_extension="$2"; shift 2 ;;
        --alt1) max_alt_loci_AO="$2"; shift 2 ;;
        --alt2) max_alt_loci_UNO="$2"; shift 2 ;;
        --shift1) max_shift_query_coord="$2"; shift 2 ;;
        --shift2) max_shift_ref_coord="$2"; shift 2 ;;
        --distcut) dist_cutpoints="$2"; shift 2 ;;
        --indel) run_IndelDetect=true; shift ;;
        --blast) run_BLAST=true; shift ;;
        --yclass) run_YeastClass=true; shift ;;
        --validation-lite) validation_lite=true; shift ;;
        -h|--help) helpFunction ;;
        --) shift; break ;;  # End of options
        *) 
            echo
            echo "***** Internal Script Error: Option '$1' was accepted by getopt but not handled in case statement *****"
            echo
            exit 1
            ;;
    esac
done

### VII. Only print remaining arguments if they exist
if [ "$#" -gt 0 ]; then
    echo
    echo "***** Warning: Unused argument(s): $@ *****"
    echo "These arguments were not recognized and will be ignored"
    echo
    echo -e "Command run:\n   ${ORIGINAL_COMMAND}"
    echo
fi

### VIII. Verify required arguments

### VIII.1 Check if mandatory arguments are provided

REQUIRED_ARGS=(
    "SampleID:Sample ID"
    "readF_seq:Filename of forward reads"
    "readR_seq:Filename of reverse reads"
    "indexF_seq:Sequence of forward home index"
    "indexR_seq:Sequence of reverse home index"
    "primerF_seq:Sequence of forward primer"
    "primerR_seq:Sequence of reverse primer"
    "size_amp:Size of no-insertion baseline amplicon (including home indices)"
    "size_theoretical_upF:Expected BP upstream of the DSB on the forward strand"
    "size_theoretical_upR:Expected BP upstream of the DSB on the reverse strand"
    "workpath:Path to the working directory"
    "softpath:Path to the software directory"
    "ref_meta:Path to reference genome metadata TSV file"
)

for arg_def in "${REQUIRED_ARGS[@]}"; do
    var_name="${arg_def%%:*}"
    var_desc="${arg_def##*:}"
    
    if [ -z "${!var_name}" ]; then
        echo -e "\n***** Error: Missing required argument: <${var_desc}> *****\n"
        echo -e "Command run:\n   ${ORIGINAL_COMMAND}\n"
        exit 1
    fi
done

### VIII.2 Check directories and input files exist

if [ ! -d "${workpath}" ]; then
    echo -e "\n***** Error: Working directory does not exist: ${workpath} *****\n"
    exit 1
fi

if [ ! -d "${softpath}" ]; then
    echo -e "\n***** Error: Software directory does not exist: ${softpath} *****\n"
    exit 1
fi

if [ ! -f "${workpath}/${readF_seq}" ]; then
    echo -e "\n***** Error: Forward Reads file does not exist: ${workpath}/${readF_seq} *****\n"
    exit 1
fi

if [ ! -f "${workpath}/${readR_seq}" ]; then
    echo -e "\n***** Error: Reverse Reads file does not exist: ${workpath}/${readR_seq} *****\n"
    exit 1
fi

srcDir="${pipeline_dir}/src"

### [Optional] VIII.3-VIII.4
if [ "${validation_lite}" = true ]; then
    echo
    echo "***** Warning: Validation of software dependencies & reference files is disabled *****"
    echo
else

### VIII.3 Check software dependencies

# Installed in ${softpath}
REQUIRED_SOFTWARE=(
    "bbmap"
    "pear-0.9.11-linux-x86_64"
    "ncbi-blast-2.16.0+"
    "bedtools2"
)

for software in "${REQUIRED_SOFTWARE[@]}"; do    
    if [ ! -d "${softpath}/${software}" ]; then
        echo -e "\n***** Error: Required software <${software}> not found at: ${softpath} *****\n"
        exit 1
    fi
done

# Python packages
python -c "from Bio import SeqIO, Align" 2>/dev/null
if [ $? -ne 0 ]; then
    echo -e "\n***** Error: Required Python package <biopython> not installed in current environment *****\n"
    exit 1
fi

# Conditional dependencies
if [ "${run_IndelDetect}" = true ]; then
    if ! command -v bwa &> /dev/null; then
        echo -e "\n***** Error: Required tool <bwa> not found in current environment *****\n"
        exit 1
    fi
fi

### VIII.4 Check reference files (default or provided)

### VIII.4.1 DSB chromosome sequence
if [ -z "${ref_dsb_chromosome}" ]; then
    if [ "${run_IndelDetect}" = true ] && [ ! -f "${REF_DSB_CHROMOSOME}" ]; then
        echo -e "\n***** Error: Default DSB chromosome sequence does not exist: ${REF_DSB_CHROMOSOME} *****\n"
        exit 1
    fi
# Otherwise, check if provided file exists
else
    if [ ! -f "${ref_dsb_chromosome}" ]; then
        echo -e "\n***** Error: Provided DSB chromosome sequence does not exist: ${ref_dsb_chromosome} *****\n"
        exit 1
    fi
fi

### VIII.4.2 Genome annotation
if [ -z "${ref_annotation}" ]; then
    if [ ! -f "${REF_ANNOTATION}" ]; then
        echo -e "\n***** Error: Default genome annotation does not exist: ${REF_ANNOTATION} *****\n"
        exit 1
    fi
else
    if [ ! -f "${ref_annotation}" ]; then
        echo -e "\n***** Error: Provided genome annotation does not exist: ${ref_annotation} *****\n"
        exit 1
    fi
fi

fi

### VIII.5 Validate genome metadata TSV (ref_meta) and generate derived reference files
echo
echo "-------------------------------------------------------------------------------"
echo "----------------------------- iDSBins: Prechecks ------------------------------"
echo "-------------------------------------------------------------------------------"
echo

### VIII.5.1 Validate the structure and content of ref_meta

### [Required column order] file_path, nickname, blast, species, prefix, type_short, type_long
### [Required rows] one row per type of prefix

### VIII.5.1.A: Check if ref_meta exists
if [ ! -f "${ref_meta}" ]; then
    echo -e "\n***** Error: Genome metadata TSV does not exist: ${ref_meta} *****\n"
    exit 1
fi

### VIII.5.1.B: Exactly one record with type_long == "source_organism"
source_org_count=$(awk -F'\t' 'NR>1 && $7=="source_organism" {count++} END {print count+0}' "${ref_meta}")
if [ "${source_org_count}" -ne 1 ]; then
    echo -e "\n***** Error: Genome metadata TSV must have exactly one record with type_long == 'source_organism' (found: ${source_org_count}) *****\n"
    exit 1
fi

### VIII.5.1.C: Exactly one record with prefix == "use_original"
use_original_count=$(awk -F'\t' 'NR>1 && $5=="use_original" {count++} END {print count+0}' "${ref_meta}")
if [ "${use_original_count}" -ne 1 ]; then
    echo -e "\n***** Error: Genome metadata TSV must have exactly one record with prefix == 'use_original' (found: ${use_original_count}) *****\n"
    exit 1
fi

### VIII.5.1.D: All FASTA files must be in the same directory
ref_folder=$(awk -F'\t' 'NR==2 {n=split($1, arr, "/"); for(i=1;i<n;i++) printf "%s%s", arr[i], (i<n-1?"/":""); print ""}' "${ref_meta}")
inconsistent_dirs=$(awk -F'\t' -v ref="${ref_folder}" 'NR>1 {n=split($1, arr, "/"); dir=""; for(i=1;i<n;i++) dir=dir arr[i] (i<n-1?"/":""); if(dir!=ref) print $1}' "${ref_meta}")
if [ -n "${inconsistent_dirs}" ]; then
    echo -e "\n***** Error: All FASTA files in genome metadata TSV must be in the same directory *****"
    echo -e "Expected directory:\n${ref_folder}"
    echo -e "Inconsistent files:\n${inconsistent_dirs}\n"
    exit 1
fi

### VIII.5.1.E: All FASTA files referenced in the ref_meta must exist
nonexistent_FAs=""
while IFS=$'\t' read -r file_path rest; do
    if [ ! -f "${file_path}" ]; then
        nonexistent_FAs="${nonexistent_FAs}${file_path}\n"
    fi
done < <(awk -F'\t' 'NR>1 {print $1}' "${ref_meta}" | sort -u) # may have duplicate values in 1st column
if [ -n "${nonexistent_FAs}" ]; then
    echo -e "\n***** Error: The following FASTA files referenced in genome metadata TSV do not exist: *****"
    echo -e "${nonexistent_FAs}"
    exit 1
fi

### VIII.5.2 Extract key information from ref_meta

# Get source organism's FA nickname and file_path
source_org_nickname=$(awk -F'\t' 'NR>1 && $7=="source_organism" {print $2}' "${ref_meta}")
source_org_filepath=$(awk -F'\t' 'NR>1 && $7=="source_organism" {print $1}' "${ref_meta}")

# Get nicknames of the remaining FAs (sorted alphabetically)
other_nicknames=$(awk -F'\t' -v so_nickname="${source_org_nickname}" 'NR>1 && $2!=so_nickname {print $2}' "${ref_meta}" | sort -u | tr '\n' '_' | sed 's/_$//')

# Build a suffix string
if [ -n "${other_nicknames}" ]; then
    suffix_input_FASTAs="${source_org_nickname}_${other_nicknames}"
else
    suffix_input_FASTAs="${source_org_nickname}"
fi

### VIII.5.3.A Create mapping_file

mapping_file="${ref_folder}/downstream_prefix_map_${suffix_input_FASTAs}.txt"

if [ -f "${mapping_file}" ]; then
    echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") [Genome refseq mapping] already exists"
else
    echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating [Genome refseq mapping]"
    # For every record where type_long != "source_organism", output: prefix, type_long, species, type_short
    awk -F'\t' 'NR>1 && $7!="source_organism" {print $5"\t"$7"\t"$4"\t"$6}' "${ref_meta}" > "${mapping_file}"
fi

### VIII.5.3.B: Create expected_seq

expected_seq="${ref_folder}/downstream_expected_seqname_${suffix_input_FASTAs}.txt"

if [ -f "${expected_seq}" ]; then
    echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") [Expected refseq names] already exists"
else
    echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating [Expected refseq names]"

    # [Step 1] From the source organism FASTA, extract only the standard sequence names
    # Get the prefixes (e.g., "GL", "KI") that mark unconventional sequences (These are listed in ref_meta as rows sharing the source organism's file_path but with prefix != "use_original")
    awk -F'\t' -v so_path="${source_org_filepath}" 'NR>1 && $1==so_path && $5!="use_original" {print $5}' "${ref_meta}" > "${expected_seq}.prefix_to_exclude"
    # Extract sequence names from the source organism FASTA, excluding those with unconventional prefixes
    if [ -s "${expected_seq}.prefix_to_exclude" ]; then
        # Build grep pattern
        prefix_pattern=$(cat "${expected_seq}.prefix_to_exclude" | sed 's/^/^/' | tr '\n' '|' | sed 's/|$//')
        grep "^>" "${source_org_filepath}" | sed 's/^>//' | cut -d' ' -f1 | grep -Ev "${prefix_pattern}" | sort -k1,1V > "${expected_seq}"
    else
        # No prefixes to exclude, include all sequences from source organism
        grep "^>" "${source_org_filepath}" | sed 's/^>//' | cut -d' ' -f1 | sort -k1,1V > "${expected_seq}"
    fi
    rm "${expected_seq}.prefix_to_exclude"

    # [Step 2] Collect collapsed & recoded sequence names (type_long) for remaining sequences (e.g. contaminant_eColi, hSapiens_unlocalizedScaffolds_small, etc.)
    awk -F'\t' -v so_path="${source_org_filepath}" 'NR>1 && $7!="source_organism" && $1==so_path {print $7}' "${ref_meta}" | sort -u >> "${expected_seq}"
    awk -F'\t' -v so_path="${source_org_filepath}" 'NR>1 && $7!="source_organism" && $1!=so_path {print $7}' "${ref_meta}" | sort -u >> "${expected_seq}"

fi

### VIII.5.3.C Create concatenated FASTA & update REF_GENOME

# Get all unique file paths from ref_meta
unique_fasta_files=$(awk -F'\t' 'NR>1 {print $1}' "${ref_meta}" | sort -u)
all_nicknames=$(awk -F'\t' 'NR>1 {print $2}' "${ref_meta}" | sort -u | tr '\n' '_' | sed 's/_$//')
concatenated_fasta="${ref_folder}/refGenome_cat_${all_nicknames}.fa"

if [ -f "${concatenated_fasta}" ]; then
    echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") [Genome reference] already exists "
    REF_GENOME="${concatenated_fasta}"
else
    echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating [Genome reference]"
    # Concatenate all unique FASTA files
    cat ${unique_fasta_files} > "${concatenated_fasta}"
    REF_GENOME="${concatenated_fasta}"
fi

### VIII.5.4.D Create blacklist (via BLAST against source organism)

# [Step 1] Check which FASTAs need to be BLASTed against the source organism
fastas_to_blast=()
nicknames_to_blast=()
while IFS=$'\t' read -r file_path nickname blast_flag species prefix type_short type_long; do
    if [ "${blast_flag}" == "yes" ]; then
        fastas_to_blast+=("${file_path}")
        nicknames_to_blast+=("${nickname}")
    fi
done < <(tail -n +2 "${ref_meta}")

# [Step 1a] No FASTAs need BLASTing: Create an empty blacklist
if [ -z "${fastas_to_blast}" ]; then
    blacklist="${ref_folder}/downstream_${source_org_nickname}_blacklisted_NONE.txt"
    touch "${blacklist}"

# [Step 1b] One or more FASTAs need BLASTing
else
    blacklist="${ref_folder}/downstream_${source_org_nickname}_blacklisted_${other_nicknames}.txt"

    if [ -f "${blacklist}" ]; then
      echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") [Contaminant homolog intervals] already exists "
    else

       # [Step 2] Check which FASTAs are missing their BLAST result TSVs
       fastas_missing_tsv=()
       nicknames_missing_tsv=()
       for i in "${!fastas_to_blast[@]}"; do
           nickname="${nicknames_to_blast[$i]}"
           blast_result_tsv="${ref_folder}/against_${source_org_nickname}_${nickname}.tsv"
           if [ ! -f "${blast_result_tsv}" ]; then
               fastas_missing_tsv+=("${fastas_to_blast[$i]}")
               nicknames_missing_tsv+=("${nickname}")
           fi
       done

       # [Step 3] If any FASTAs are missing result TSVs, check if --blast flag is set then perform BLAST alignment
       if [ ${#fastas_missing_tsv[@]} -gt 0 ]; then

           # Error out if --blast flag is not set
           if [ "${run_BLAST}" != true ]; then
               echo -e "\n***** Error: To create a blacklist file please re-run with --blast flag *****\n"
               echo -e "The following FASTAs need to be BLASTed against the source organism genome:"
               for i in "${!nicknames_missing_tsv[@]}"; do
                   echo -e "  - ${fastas_missing_tsv[$i]}"
               done
               echo
               exit 1
           fi

           # Create BLAST database for source organism if needed
           if [ ! -f "${source_org_filepath}.nsq" ]; then
               echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating BLAST database for source organism"
               ${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -dbtype nucl -in "${source_org_filepath}" > /dev/null
           fi

           # BLAST only the FASTAs that are missing result TSVs
           for i in "${!fastas_missing_tsv[@]}"; do
               file_path="${fastas_missing_tsv[$i]}"
               nickname="${nicknames_missing_tsv[$i]}"
               blast_result_tsv="${ref_folder}/against_${source_org_nickname}_${nickname}.tsv"
               echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLASTing ${nickname} against ${source_org_nickname}"
               ${softpath}/ncbi-blast-2.16.0+/bin/blastn -query "${file_path}" -db "${source_org_filepath}" -out "${blast_result_tsv}" -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
           done
       fi

       # [Step 4] Collect all BLAST result TSVs and process them to create blacklist
       blast_tsvs=""
       for i in "${!nicknames_to_blast[@]}"; do
           nickname="${nicknames_to_blast[$i]}"
           blast_result_tsv="${ref_folder}/against_${source_org_nickname}_${nickname}.tsv"
           blast_tsvs="${blast_tsvs} ${blast_result_tsv}"
       done

       perl "${srcDir}/Process_Blacklist_BLAST_Results.pl" -m ${mapping_file} -o ${blacklist} ${blast_tsvs}

    fi

fi # end of blacklist creation [Step 1b]

### IX. Set script variables based on command line arguments

primerR_seq_revcom=$(echo "$primerR_seq" | rev | tr 'ACGTacgt' 'TGCAtgca')
# [2.1.2] Match the reverse primer to PEAR-processed reads.

primerF_length=${#primerF_seq}
primerR_length=${#primerR_seq}
# [2.2.1] Use the primer boundaries for preliminary local insertion classification.

if [ "$primerF_length" -ge "$primerR_length" ]; then
    max_primer_length=$primerF_length
else
    max_primer_length=$primerR_length
fi
# [3C Donor#ID] - to determine if all_gaps_closed during BLAST looping (to avoid false positive) 

indexF_length=${#indexF_seq}
indexR_length=${#indexR_seq}
# size of the customized home index
# [2.1.2] For primer extraction
# [2.4.1] To be removed from the reads 

size_amp_noIndices=$((size_amp-indexF_length-indexR_length))
# [2.5] to identify failed DSB induction

size_junction=$((size_junction_on_amp+size_junction_on_ins))
# [3A.2.1] to isolate 30bp+30bp junctions

### X. Flow control

### X.1 Define available sections

SECTIONS=(
    "QC"
    "InsDetect-BLAST"
    "InsDetect"
    "IndelDetect"
    "DedupA-BLAST"
    "DedupA-Core"
    "DedupB-Prep"
    "DedupB-BLAST"
    "DedupB-Core"
    "DedupC-BLAST1"
    "DedupC-DonorID1"
    "DedupC-BLAST2"
    "DedupC-DonorID2"
    "DedupC-Core-AO"
    "DedupC-BLAST3"
    "DedupC-Core-UNO"
    "Annotation-AO"
    "Annotation-UNO"
    "DedupD-Prep"
    "DedupD-BLAST"
    "DedupD-Core"
    "Final"
    "Downstream-Local"
    "Downstream-CLS"
    "Downstream-YeastClass"
)

### X.2 Define functions to determine if a section should be executed  

# Validate section name
validate_section() {
    local section="$1"
    for valid_section in "${SECTIONS[@]}"; do
        if [[ "$section" == "$valid_section" ]]; then
            return 0
        fi
    done
    return 1
}

# Validate --test / --jump / --stop parameters
# [Allowed] (1) --test only, (2) --jump only, (3) --stop only, (4) --jump + --stop
validate_flow_control() {
    local verbose=true  # Default to verbose
    
    # Parse optional flag
    if [[ "$1" == "--quiet" ]] || [[ "$1" == "-q" ]]; then
        verbose=false
    fi
    
    # Validate --test
    if [[ -n "$test_only" ]]; then
        if ! validate_section "$test_only"; then
            echo
            echo "***** Error: Invalid section name for --test: '$test_only' *****"
            echo "Valid sections are:"
            printf '  - %s\n' "${SECTIONS[@]}"
            echo
            exit 1
        fi
        if [ "$verbose" = true ]; then
            echo
            echo "~~~~~~~~ Running single section: ${test_only} ~~~~~~~~"
            echo
        fi
    fi
    
    # Validate --jump
    if [[ -n "$jump_to" ]]; then
        if ! validate_section "$jump_to"; then
            echo
            echo "***** Error: Invalid section name for --jump: '$jump_to' *****"
            echo "Valid sections are:"
            printf '  - %s\n' "${SECTIONS[@]}"
            echo
            exit 1
        fi
    fi
    
    # Validate --stop
    if [[ -n "$stop_at" ]]; then
        if ! validate_section "$stop_at"; then
            echo
            echo "***** Error: Invalid section name for --stop: '$stop_at' *****"
            echo "Valid sections are:"
            printf '  - %s\n' "${SECTIONS[@]}"
            echo
            exit 1
        fi
    fi
    
    # Check for conflicting flags
    if [[ -n "$test_only" ]] && [[ -n "$jump_to" ]]; then
        echo
        echo "***** Error: Cannot use --test and --jump together *****"
        echo "  --test: Run only a single section"
        echo "  --jump: Run from a section onwards"
        echo
        exit 1
    fi
    
    if [[ -n "$test_only" ]] && [[ -n "$stop_at" ]]; then
        echo
        echo "***** Error: Cannot use --test and --stop together *****"
        echo "  --test: Run only a single section"
        echo "  --stop: Run up to and including a section"
        echo
        exit 1
    fi
    
    # Check that --jump precedes or matches --stop.
    if [[ -n "$jump_to" ]] && [[ -n "$stop_at" ]]; then
        local jump_index=-1
        local stop_index=-1
        
        for i in "${!SECTIONS[@]}"; do
            [[ "${SECTIONS[$i]}" == "$jump_to" ]] && jump_index=$i
            [[ "${SECTIONS[$i]}" == "$stop_at" ]] && stop_index=$i
        done
        
        if [[ $jump_index -gt $stop_index ]]; then
            echo
            echo "***** Error: --jump '$jump_to' comes after --stop '$stop_at' *****"
            echo
            exit 1
        fi
    fi
    
    # Show what will run (only if verbose=true)
    if [ "$verbose" = true ]; then
        if [[ -n "$jump_to" ]] && [[ -n "$stop_at" ]]; then
            echo
            echo "~~~~~~~~ Running from: ${jump_to} to: ${stop_at} (inclusive) ~~~~~~~~"
            echo
        elif [[ -n "$jump_to" ]]; then
            echo
            echo "~~~~~~~~ Running from: ${jump_to} onwards ~~~~~~~~"
            echo
        elif [[ -n "$stop_at" ]]; then
            echo
            echo "~~~~~~~~ Running up to and including: ${stop_at} ~~~~~~~~"
            echo
        fi
    fi
}

# Determine if the current section should run
should_run_section() {
    local current_section="$1"
    
    # --test scenario       (HIGHEST PRIORITY)
    # If test_only is set, check if current section is the one to test and run/skip accordingly
    if [[ -n "$test_only" ]]; then
        [[ "$current_section" == "$test_only" ]] && return 0 || return 1
    fi
    
    # --jump and/or --stop scenarios

    # 1. Initialize indices for current, jump_to, and stop_at sections
    local current_index=-1
    local jump_index=0                 # default: start from beginning
    local stop_index=${#SECTIONS[@]}    # default: run to end (one past last index)
    
    # 2.1 Find current section index
    for i in "${!SECTIONS[@]}"; do
        if [[ "${SECTIONS[$i]}" == "$current_section" ]]; then
            current_index=$i
            break
        fi
    done
    
    # 2.2 If current section not in SECTIONS array, don't run it
    if [[ $current_index -eq -1 ]]; then
        return 1
    fi
    
    # 3. If jump_to is set, find the index of jump_to section
    if [[ -n "$jump_to" ]]; then
        for i in "${!SECTIONS[@]}"; do
            if [[ "${SECTIONS[$i]}" == "$jump_to" ]]; then
                jump_index=$i
                break
            fi
        done
    fi
    
    # 4. If stop_at is set, find the index of stop_at section
    if [[ -n "$stop_at" ]]; then
        for i in "${!SECTIONS[@]}"; do
            if [[ "${SECTIONS[$i]}" == "$stop_at" ]]; then
                stop_index=$((i + 1))  # +1 to include the stop_at section
                break
            fi
        done
    fi
    
    # 5. Run if current section is within the range [jump_index, stop_index)
    [[ $current_index -ge $jump_index && $current_index -lt $stop_index ]] && return 0 || return 1
}

### X.3 Run flow control validation quietly 
validate_flow_control --quiet

### 0. Initiate the pipeline upon successful parameter verification

echo
echo "-------------------------------------------------------------------------------"
echo "------------------------ iDSBins: Configuration Summary -----------------------"
echo "-------------------------------------------------------------------------------"
echo
echo "[Sample ID] ${SampleID}"
echo "[Forward reads] ${workpath}/${readF_seq}"
echo "[Reverse reads] ${workpath}/${readR_seq}"
echo "[Forward index] ${indexF_seq}"
echo "[Reverse index] ${indexR_seq}"
echo "[Forward primer] ${primerF_seq}"
echo "[Reverse primer] ${primerR_seq}"
echo "[Working directory] ${workpath}"
echo "[Software directory] ${softpath}"
echo "[SourceCode directory] ${srcDir}"
echo "[Reference metadata TSV] ${ref_meta}"
echo
echo
echo "~~~~~~~~ Mandatory parameters successfully received ~~~~~~~~"
echo
if [ -n "${ref_dsb_chromosome}" ]; then
   echo "[DSB chr sequence] ${ref_dsb_chromosome}"
 else
   echo "[DSB chr sequence] ${REF_DSB_CHROMOSOME}"
fi
echo "[Genome reference] ${REF_GENOME}"
echo "[Genome refseq mapping] ${mapping_file}"
echo "[Expected refseq names] ${expected_seq}"
echo "[Contaminant homolog intervals] ${blacklist}"

if [ -n "${ref_annotation}" ]; then
   REF_ANNOTATION=${ref_annotation}
   echo "[Genome annotation] ${REF_ANNOTATION}"
 else
   echo "[Genome annotation] ${REF_ANNOTATION}"
fi

validate_flow_control

echo
echo
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"
echo "//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////"
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"

### 1. iDSBquality (Quality Control)

if should_run_section "QC"; then

echo
echo "Creating a sample folder to store all results ..."
mkdir -p ${workpath}/${SampleID}
echo "Initiating a STAT file ..."
mkdir -p ${workpath}/${SampleID}/STATS
echo
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"
echo "//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////"
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"

echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBquality] Initiating for ${SampleID} ..."
echo

mkdir ${workpath}/${SampleID}/QualityControl
cd ${workpath}/${SampleID}/QualityControl

### 1.1 Filter by 3bp home index
# Filter read pairs by home index (Also rescue high quality read pairs with incorrect home index)
python "${srcDir}/Filter_by_Homeindex_ver1.py" -f ${workpath}/${readF_seq} -g ${indexF_seq} -r ${workpath}/${readR_seq} -s ${indexR_seq} -o ${SampleID}_INDEX -q ${min_qual_DSBup}

### 1.2 Filter by PhiX sequences
echo
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Removing PhiX sequences with bbduk"
# Remove read pairs with a 31-mer match to PhiX, allowing three mismatches
${softpath}/bbmap/bbduk.sh in1=${SampleID}_INDEX.correct.rescued.R1.fastq in2=${SampleID}_INDEX.correct.rescued.R2.fastq out1=${SampleID}_okINDEX.noPhix.R1.fastq out2=${SampleID}_okINDEX.noPhix.R2.fastq outm1=${SampleID}_okINDEX.withPhix.R1.fastq outm2=${SampleID}_okINDEX.withPhix.R2.fastq ref=${softpath}/bbmap/resources/phix_adapters.fa.gz k=31 hdist=3 stats=${SampleID}_PhixSTAT.txt
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") PhiX sequences removed"

### 1.3 Merge paired-end reads to reduce sequencing errors that typically occur at the ends of reads
echo
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Merging paired-end reads to reduce sequencing errors"
${softpath}/pear-0.9.11-linux-x86_64/bin/pear -j ${n_threads} -f ${SampleID}_okINDEX.noPhix.R1.fastq -r ${SampleID}_okINDEX.noPhix.R2.fastq -o ${SampleID}_PEAR  > /dev/null
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") PEAR merger completed"

### 1.4 Filter pear-processed reads by primer region score
python "${srcDir}/Filter_by_Primerquality.py" -m Assembled -i ${SampleID}_PEAR.assembled.fastq -a ${primerF_seq} -b ${primerR_seq_revcom} -c ${indexF_length} -d ${indexR_length} -x ${min_pct_PerfectPrimerQ} -p ${primerQ_penalty} -q ${primerQ_reward} -o ${SampleID}_PEAR.assembled
python "${srcDir}/Filter_by_Primerquality.py" -m Unassembled -s R2_revcom -f ${SampleID}_PEAR.unassembled.forward.fastq -r ${SampleID}_PEAR.unassembled.reverse.fastq -a ${primerF_seq} -b ${primerR_seq_revcom} -c ${indexF_length} -d ${indexR_length} -x ${min_pct_PerfectPrimerQ} -p ${primerQ_penalty} -q ${primerQ_reward} -o ${SampleID}_PEAR.unassembled

### 1.5 Split reads into UPSTREAM & DOWNSTREAM regions and calculate average quality scores for each region
python "${srcDir}/Generate_UpDown_ReadQ.py" -f ${SampleID}_okINDEX.noPhix.R1.fastq -r ${SampleID}_okINDEX.noPhix.R2.fastq -o ${SampleID} -s ${size_amp}

echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBquality] Quality control completed for ${SampleID}"
echo
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"
echo "//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////"
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"

fi

if should_run_section "InsDetect-BLAST" && [ "$run_BLAST" = true ]; then

### 2. iDSBdetection

echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBdetection] Initiating for ${SampleID} ..."
echo

mkdir ${workpath}/${SampleID}/Detection
cd ${workpath}/${SampleID}/Detection

### 2.1 Perform local alignment with BLAST against reference genome 
# Check if BLAST database has been created for the genomic sequences
REF_GENOME_NSQ="${REF_GENOME}.nsq"
if [ -f "$REF_GENOME_NSQ" ]; then
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database already exists at ${REF_GENOME}"
else
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating BLAST database"
  ${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -dbtype nucl -in ${REF_GENOME} > /dev/null # index files will be created in the same directory as ${REF_GENOME}
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database successfully created at ${REF_GENOME}"
fi
# Map the reads
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Initiating BLAST alignment for iDSBdetection"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ../QualityControl/${SampleID}_PEAR.assembled.okPRIMER.fasta -out ${SampleID}_InsDetect-fromAssembled_BLAST.tsv -db ${REF_GENOME} -num_threads ${n_threads} -max_target_seqs 1 -max_hsps ${max_hsps_default_blast} -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend qlen sstart send slen bitscore evalue'
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") BLAST alignment for assembled reads finished"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ../QualityControl/${SampleID}_PEAR.unassembled.forward.okPRIMER.fasta -out ${SampleID}_InsDetect-fromUnassembled_Forward_BLAST.tsv -db ${REF_GENOME} -num_threads ${n_threads} -max_target_seqs 1 -max_hsps ${max_hsps_default_blast} -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend qlen sstart send slen bitscore evalue'
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") BLAST alignment for unassembled R1 finished"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ../QualityControl/${SampleID}_PEAR.unassembled.reverse.okPRIMER.fasta -out ${SampleID}_InsDetect-fromUnassembled_Reverse_BLAST.tsv -db ${REF_GENOME} -num_threads ${n_threads} -max_target_seqs 1 -max_hsps ${max_hsps_default_blast} -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend qlen sstart send slen bitscore evalue'
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") BLAST alignment for unassembled R2 finished"

fi

if should_run_section "InsDetect"; then

cd ${workpath}/${SampleID}/Detection # for --jump or --test InsDetect

### 2.2 Detect insertion activities in assembled pairs and remaining unassembled reads

### 2.2.0 Some preparations

# Check if BLAST records exist
if [ ! -s ${SampleID}_InsDetect-fromAssembled_BLAST.tsv ]; then
    echo -e "\n***** Error: ${SampleID}_InsDetect-fromAssembled_BLAST.tsv is empty. Exiting...\n"
    exit 1
fi

# Retrieve the prefixes of contaminant seqname from the genome metadata TSV 
source_org_species=$(awk -F'\t' 'NR>1 && $7=="source_organism" {print $6}' "${ref_meta}")
contaminant_prefixes=$(awk -F'\t' -v so="${source_org_species}" '$4 != so {print $1}' "${mapping_file}" | paste -sd ';')
contaminant_prefixes=${contaminant_prefixes:-NA}

### 2.2.1 Assembled read pairs
perl "${srcDir}/InsDetect_AssembledOrigin_HumanAdapted.pl" -b ${SampleID}_InsDetect-fromAssembled_BLAST.tsv -q ../QualityControl/${SampleID}_ReadQ.txt -f ../QualityControl/${SampleID}_PEAR.assembled.okPRIMER.fasta -c ${amp_chr} -u ${amp_upBound} -d ${amp_downBound} -i ${min_donor_length} -a ${size_amp} -p ${min_pct_ampCovered} -l ${primerF_length} -r ${primerR_length} -o ${SampleID}_InsDetect-fromAssembled -v ${contaminant_prefixes} -x ${homology_string}

### 2.2.2 Remaining unassembled read pairs
perl "${srcDir}/InsDetect_UnassembledOrigin_HumanAdapted.pl" -f ../QualityControl/${SampleID}_PEAR.unassembled.forward.okPRIMER.fastq -g ${SampleID}_InsDetect-fromUnassembled_Forward_BLAST.tsv -r ../QualityControl/${SampleID}_PEAR.unassembled.reverse.okPRIMER.fastq -s ${SampleID}_InsDetect-fromUnassembled_Reverse_BLAST.tsv -q ../QualityControl/${SampleID}_ReadQ.txt -c ${amp_chr} -u ${amp_upBound} -d ${amp_downBound} -i ${min_donor_length} -a ${size_amp} -p ${min_pct_ampCovered} -e ${min_iden_withAmp} -o ${SampleID}_InsDetect-fromUnassembled -t UnAssembledOrigin_ -v ${contaminant_prefixes} -x ${homology_string}

### 2.3 Combine ReadAlignStats files for <reads with assembled-origin (AO) and unassembled-origin (UNO) insertions>

mkdir ${workpath}/${SampleID}/Detection/${SampleID}_InsDetect-Final
cd ${workpath}/${SampleID}/Detection/${SampleID}_InsDetect-Final

# Gather the ReadAlignStats files 
cp ../${SampleID}_InsDetect-from*/*ReadAlignStats_InsDetected.txt ./

# Concatenate the two ReadAlignStats files [Nickname: ID-1Q3B1T]
awk 'NR == 1 || FNR > 1' *ReadAlignStats_InsDetected.txt > ${SampleID}_InsDetected_ReadAlignStats-UniqReadID.txt

fi

if should_run_section "IndelDetect" && [ "$run_IndelDetect" = true ]; then

### 2.4 From reads without insertions, determine whether they represent failed DSB induction or short indels

mkdir ${workpath}/${SampleID}/Detection/${SampleID}_Indels

### 2.4.1 Exclude reads with detected insertions & Remove home indices from two ends of a read
cd ${workpath}/${SampleID}
python "${srcDir}/Subset_FASTX_with_Optional_Trimming.py" -i Detection/${SampleID}_InsDetect-Final/${SampleID}_InsDetected_ReadAlignStats-UniqReadID.txt --id_col 0 -q QualityControl/${SampleID}_PEAR.assembled.okPRIMER.fastq --trim1 ${indexF_length} --trim2 ${indexR_length} --fmt_i fq --fmt_o fq --o1 Detection/${SampleID}_Indels/${SampleID}_forIndelDetect_InsUnDetected_fromAssembled
python "${srcDir}/Subset_FASTX_with_Optional_Trimming.py" -i Detection/${SampleID}_InsDetect-Final/${SampleID}_InsDetected_ReadAlignStats-UniqReadID.txt --id_col 0 -f QualityControl/${SampleID}_PEAR.unassembled.forward.okPRIMER.fastq -r QualityControl/${SampleID}_PEAR.unassembled.reverse.okPRIMER.fastq --trim1 ${indexF_length} --trim2 ${indexR_length} --fmt_i fq --fmt_o fq --o1 Detection/${SampleID}_Indels/${SampleID}_forIndelDetect_InsUnDetected_fromUnassembled

### 2.4.2 Map the reads against the chromosome where the DSB is induced
# Index the selected DSB chromosome for BWA.
REF_DSB_CHROMOSOME="${ref_dsb_chromosome:-${REF_DSB_CHROMOSOME}}"
ref_dsb_chromosome_bwt="${REF_DSB_CHROMOSOME}.bwt"
if [ -f "$ref_dsb_chromosome_bwt" ]; then
    echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BWA index already exists at ${REF_DSB_CHROMOSOME}"
else
    echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating BWA index for chromosome with induced DSB"
    bwa index "${REF_DSB_CHROMOSOME}" > /dev/null # index files will be created in the same directory as ${REF_DSB_CHROMOSOME}
    echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BWA index successfully created at ${REF_DSB_CHROMOSOME}"
fi
# Map the reads 
cd ${workpath}/${SampleID}/Detection/${SampleID}_Indels
bwa mem -t ${n_threads} ${REF_DSB_CHROMOSOME} ${SampleID}_forIndelDetect_InsUnDetected_fromAssembled.fastq > ${SampleID}_IndelDetect_DSBchr_reAlign_fromAssembled.sam
bwa mem -t ${n_threads} ${REF_DSB_CHROMOSOME} ${SampleID}_forIndelDetect_InsUnDetected_fromUnassembled_Forward.fastq ${SampleID}_forIndelDetect_InsUnDetected_fromUnassembled_Reverse.fastq > ${SampleID}_IndelDetect_DSBchr_reAlign_fromUnassembled.sam
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BWA alignment finished"

### 2.4.3 Identify reads with unaltered DSB site
# No-insertion assembled reads -> Could be (1) short indel at DSB site, (2) failed DSB induction, or (3) sequencing errors/artifacts 
python "${srcDir}/Identify_Failed_DSB_Induction.py" -i ${SampleID}_IndelDetect_DSBchr_reAlign_fromAssembled.sam -o ${SampleID}_IndelDetect -c ${amp_chr} -u ${amp_upBound} -d ${amp_downBound} -a ${size_amp_noIndices} -l ${primerF_length} -r ${primerR_length} -p ${max_primer_indel} -q ${min_donor_length} -x ${homology_string}
# No-insertion unassembled reads -> Likely due to sequencing artifacts
perl -ane 'next if /^@/; print "$F[0]\tSeqErr_Artifacts\tUNO\tNA\tNA\n" unless $seen{$F[0]}++' ${SampleID}_IndelDetect_DSBchr_reAlign_fromUnassembled.sam >> ${SampleID}_IndelDetect_Verdict1.txt
awk '$0 !~ /^@/' ${SampleID}_IndelDetect_DSBchr_reAlign_fromUnassembled.sam >> ${SampleID}_IndelDetect_SeqErr_Artifacts.sam

echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBdetection] Insertion detection completed for ${SampleID}"
echo
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"
echo "//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////"
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"

fi

### 3. iDSBdeduplication

if should_run_section "DedupA-BLAST" && [ "$run_BLAST" = true ]; then
echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBdeduplication] Initiating for ${SampleID} ..."

### 3A. First round cluster deduplication (Junction-sequence based)
# Isolate the two 30-bp junctions from R1 and R2 (11 bp on the amplicon and 19 bp on the insertion by default).
# BLAST the 30+30 junction concatenations against themselves
# Form duplicate clusters based on analysis of the 30+30 self-BLAST records
echo
echo
echo ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") Starting Cluster Deduplication: Based on ~~self-BLAST of 30bp+30bp junctions~~"
echo 

mkdir -p ${workpath}/${SampleID}/DeDuplication/DeduplicationFirst
cd ${workpath}/${SampleID}/DeDuplication/DeduplicationFirst
cp ../../Detection/${SampleID}_InsDetect-Final/${SampleID}_InsDetected_ReadAlignStats-UniqReadID.txt ./

### 3A.1 Consolidate read and alignment information for probable insertions
# (i.e. each line represents a unique SEQUENCE, not a unique read identifier)
perl "${srcDir}/Collapse_Identical_InsDetected_ReadSEQ.pl" -a ../../QualityControl/${SampleID}_PEAR.assembled.okPRIMER.fastq -f ../../QualityControl/${SampleID}_PEAR.unassembled.forward.okPRIMER.fastq -r ../../QualityControl/${SampleID}_PEAR.unassembled.reverse.okPRIMER.fastq -s ${SampleID} -i ${SampleID}_InsDetected_ReadAlignStats-UniqReadID.txt -o ${SampleID}_InsDetected_ReadAlignStats-UniqReadSeq.txt

### 3A.2 Detect duplicates via self-BLAST (1st-round, 30+30 junctions based)

### 3A.2.1 Isolate and concatenate the 30bp DSB repairment junction x2 (Provide raw R2 sequences, not pear-processed R2 sequences)
perl "${srcDir}/Isolate_DSB_Repairment_Junction_2x.pl" -i ${SampleID}_InsDetected_ReadAlignStats-UniqReadSeq.txt -f ../../QualityControl/${SampleID}_okINDEX.noPhix.R1.fastq -r ../../QualityControl/${SampleID}_okINDEX.noPhix.R2.fastq -s ${size_junction} -a ${size_junction_on_amp} -x ${size_theoretical_upF} -y ${size_theoretical_upR} -o ${SampleID}_DedupA_Junction2x30_selfBLAST.fasta

### 3A.2.2 BLAST the 30+30 concatenations against themselves to find duplicates
echo
${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -dbtype nucl -in ${SampleID}_DedupA_Junction2x30_selfBLAST.fasta > /dev/null
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Initiating self-BLAST for 30bp+30bp junctions"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ${SampleID}_DedupA_Junction2x30_selfBLAST.fasta -db ${SampleID}_DedupA_Junction2x30_selfBLAST.fasta -out ${SampleID}_DedupA_Junction2x30_selfBLAST.tsv -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") Self-BLAST for 30bp+30bp junctions finished"

### 3A.2.3 Move makeblastdb files to a new folder
mkdir blastdb
mv *.fasta.[a-zA-Z][a-zA-Z][a-zA-Z] blastdb

fi

if should_run_section "DedupA-Core"; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationFirst # for --jump or --test DedupA-Core

### 3A.3 Actual deduplication (1st-round, 30+30 junctions based)

# Prefer assembled reads when a cluster contains both assembled and unassembled reads.

perl "${srcDir}/DedupA_selfBLAST_Junction2x30.pl" -b ${SampleID}_DedupA_Junction2x30_selfBLAST.tsv -i ${SampleID}_InsDetected_ReadAlignStats-UniqReadSeq.txt -o ${SampleID}_DedupA -c ${selfblast_min_pctCovered} -e ${selfblast_max_totalerror}

echo 
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") Cluster Deduplication based on ~~self-BLAST of 30bp+30bp junctions~~ has finished for ${SampleID}"
echo

fi

### 3B. Second round cluster deduplication (Full-length-sequence based)
# BLAST the 1st-round deduped full-length reads against themselves
# Form duplicate clusters based on analysis of the full-length self-BLAST records

if should_run_section "DedupB-Prep"; then
echo
echo ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
echo
echo "------------------------------------------------ $(date +"%Y-%m-%d %H:%M:%S") Starting Cluster Deduplication: Based on ~~self-BLAST of full-length reads~~"
echo

mkdir -p ${workpath}/${SampleID}/DeDuplication/DeduplicationSecond
cd ${workpath}/${SampleID}/DeDuplication/DeduplicationSecond

### 3B.1 Prepare for 2nd-round self-BLAST

### 3B.1.1 Separate 1st-round deduped reads by origin
cp ../DeduplicationFirst/${SampleID}_DedupA_CLS.txt ./
perl "${srcDir}/SperatedInsertionbasedAssembly.pl" -g ../../QualityControl/${SampleID}_PEAR.assembled.okPRIMER.fastq -f ../../QualityControl/${SampleID}_PEAR.unassembled.forward.okPRIMER.fastq -r ../../QualityControl/${SampleID}_PEAR.unassembled.reverse.okPRIMER.fastq -i ${SampleID}_DedupA_CLS.txt -o ${SampleID}

### 3B.1.2 Concatenate the forward & reverse reads (1st-round deduped) with UNO insertions (will filter by read length)
perl "${srcDir}/ConcatenateForwardReverseReads.pl" -f ${SampleID}_DedupA-fromUnassembled_Forward.fastq -r ${SampleID}_DedupA-fromUnassembled_Reverse.fastq --filter -m ${max_read_length} -p ${min_pct_MaxReadLength} -o ${SampleID}_DedupA-fromUnassembled

fi

if should_run_section "DedupB-BLAST" && [ "$run_BLAST" = true ]; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationSecond # for --jump or --test DedupB-BLAST

### 3B.2 Detect duplicates via self-BLAST (2nd-round, full-length reads based)

# Full-read alignments also capture reads with mismatches or frameshifts near the junction.

### 3B.2.1 Assembled-origin (AO) insertions -> BLAST full length assembled reads
echo
${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -in ${SampleID}_DedupA-fromAssembled.fasta -dbtype nucl > /dev/null
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Initiating self-BLAST for full-length assembled reads"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ${SampleID}_DedupA-fromAssembled.fasta -db ${SampleID}_DedupA-fromAssembled.fasta -out ${SampleID}_DedupB-fromAssembled-FullRead_selfBLAST.tsv -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") Self-BLAST for full-length assembled reads finished"

### 3B.2.2 Unassembled-origin (UNO) insertions -> BLAST full length R1+R2 concatenations
echo
${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -in ${SampleID}_DedupA-fromUnassembled_ConcatenatedR1R2.fasta -dbtype nucl > /dev/null
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Initiating self-BLAST for full-length R1+R2"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ${SampleID}_DedupA-fromUnassembled_ConcatenatedR1R2.fasta -db ${SampleID}_DedupA-fromUnassembled_ConcatenatedR1R2.fasta -out ${SampleID}_DedupB-fromUnassembled-ConcatenatedR1R2_selfBLAST.tsv -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") Self-BLAST for full-length R1+R2 finished"

### 3B.2.3 Move makeblastdb files to a new folder
mkdir blastdb
mv *.fasta.[a-zA-Z][a-zA-Z][a-zA-Z] blastdb

fi

if should_run_section "DedupB-Core"; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationSecond # for --jump or --test DedupB-Core

### 3B.3 Actual deduplication (2nd-round, full-length reads based)

### 3B.3.1 Assembled-origin (AO) insertions -> Based on self-BLAST of full length assembled reads
perl "${srcDir}/DedupB_selfBLAST_AssembledFullRead.pl" -b ${SampleID}_DedupB-fromAssembled-FullRead_selfBLAST.tsv -i ${SampleID}_DedupA-byOrigin_CLS.txt -f ${SampleID}_DedupA-fromAssembled.fasta -a ${size_amp} -o ${SampleID}_DedupB-fromAssembled -c ${selfblast_min_pctCovered} -t ${selfblast_min_identity} -g ${selfblast_max_gapnumber} -m ${selfblast_max_mismatch} -n ${selfblast_max_frameshift}

### 3B.3.2 Unassembled-origin (UNO) insertions -> Based on self-BLAST of full length R1+R2 concatenations
perl "${srcDir}/DedupB_selfBLAST_ConcatenatedUnssembledR1R2.pl" -b ${SampleID}_DedupB-fromUnassembled-ConcatenatedR1R2_selfBLAST.tsv -i ${SampleID}_DedupA-byOrigin_CLS.txt -f ${SampleID}_DedupA-fromUnassembled_Forward.fastq -r ${SampleID}_DedupA-fromUnassembled_Reverse.fastq -a ${size_amp} -o ${SampleID}_DedupB-fromUnassembled -c ${selfblast_min_pctCovered} -t ${selfblast_min_identity} -n ${selfblast_max_frameshift}

echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") Cluster Deduplication based on ~~self-BLAST of full-length reads~~ has finished for ${SampleID}"
echo

fi

### 3C. Third round cluster deduplication (2x2x2 Donor-coordinates based)
# BLAST the 2nd-round deduped full-length reads against the reference genome
# Classify candidates by the number of insertion donors 
# Dedup each category of donor candidates based on analysis of alignment coordinates 
# [Alignment coordinates: on query/ref sequence (2), start/end (2), candidate/identified cluster (2)]
# 1. Assembled-origin donor candidates, 1/2/3/4-donor      
# 2. Assembled-origin donor candidates, MAT-origin-donor
# 3. Unassembled-origin donor candidates

if should_run_section "DedupC-BLAST1" && [ "$run_BLAST" = true ]; then

echo
echo ">>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
echo
echo "------------------------------------------------ $(date +"%Y-%m-%d %H:%M:%S") Starting Cluster Deduplication: Based on ~~2x2x2 donor coordinates~~"
echo

mkdir -p ${workpath}/${SampleID}/DeDuplication/DeduplicationThird
cd ${workpath}/${SampleID}/DeDuplication/DeduplicationThird

### 3C <Assembled-read-origin insertions> 
#--- STEP 1. Classify insertions by donor origin (single/multi-donor)

### 3C<A> 1.1.1 Re-BLAST 2nd-round deduped reads against the genome (default BLAST)
# Check if BLAST database has been created for the genomic sequences
REF_GENOME_NSQ="${REF_GENOME}.nsq"
if [ -f "$REF_GENOME_NSQ" ]; then
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database already exists at ${REF_GENOME}"
else
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating BLAST database"
  ${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -dbtype nucl -in ${REF_GENOME} > /dev/null # index files will be created in the same directory as ${REF_GENOME}
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database successfully created at ${REF_GENOME}"
fi
# BLAST the sequences (Dropping '-max_target_seqs' used in InsDetect BLAST)
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Re-BLASTing (default BLAST) assembled-origin sequences for donor number identification"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ../DeduplicationSecond/${SampleID}_DedupB-fromAssembled.fasta -out ${SampleID}_DonorNumID_raw-default-BLAST.tsv -db ${REF_GENOME} -max_hsps ${max_hsps_default_blast} -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
# Modify the reference sequence name in the BLAST results
awk -F'\t' '{if ($2 ~ /^gb\|/) {split($2, array, "|"); $2 = array[2];} OFS="\t"; print}' ${SampleID}_DonorNumID_raw-default-BLAST.tsv > ${SampleID}_DonorNumID_default-BLAST.tsv

### 3C<A> 1.1.2 Sort the BLAST results by query sequence ID, then by bitscore
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Sorting default BLAST results by bitscore"
sort -k1,1 -k14,14nr ${SampleID}_DonorNumID_default-BLAST.tsv > ${SampleID}_DonorNumID_bitsorted_default-BLAST.tsv
rm ${SampleID}_DonorNumID_default-BLAST.tsv
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") BLAST results ready for donor number identification"

fi

if should_run_section "DedupC-DonorID1"; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationThird # for --jump or --test DedupC-DonorID1

### 3C <Assembled-read-origin insertions> 
#--- STEP 1. Classify insertions by donor origin (single/multi-donor)

### 3C<A> 1.1.3 Classify insertions by donor origin (single/multi) using default BLAST results
x_arg=${homology_string:+-x $homology_string} # only include '-x <value>' if homology_string is non-empty
python "${srcDir}/Identify_Donor_Number_ver1.py" -f ../DeduplicationSecond/${SampleID}_DedupB-fromAssembled.fasta -b ${SampleID}_DonorNumID_bitsorted_default-BLAST.tsv -s ../DeduplicationSecond/${SampleID}_DedupB-fromAssembled_CLS.txt -c ${amp_chr} -u ${amp_upBound} -d ${amp_downBound} -a ${size_amp} -m ${size_theoretical_upF} -n ${size_theoretical_upR} -g ${min_donor_length} -p ${max_overlap} -e ${max_extension} -l ${max_primer_length} -o ${SampleID}_DonorNumID_fromBLASTdefault ${x_arg}

fi

if should_run_section "DedupC-BLAST2" && [ "$run_BLAST" = true ]; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationThird # for --jump or --test DedupC-BLAST2

### 3C <Assembled-read-origin insertions>
### STEP 1. Classify insertions by donor origin (single/multi-donor)

### 3C<A> 1.2.1 Run blastn-short on insertions with no default BLAST hits or unresolved gaps
# Check if BLAST database has been created for the genomic sequences
REF_GENOME_NSQ="${REF_GENOME}.nsq"
echo
if [ -f "$REF_GENOME_NSQ" ]; then
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database already exists at ${REF_GENOME}"
else
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating BLAST database"
  ${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -dbtype nucl -in ${REF_GENOME} > /dev/null # index files will be created in the same directory as ${REF_GENOME}
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database successfully created at ${REF_GENOME}"
fi
# BLAST the sequences
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Re-BLASTing (BLASTn-short) assembled-origin sequences for donor number identification"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -task blastn-short -word_size 11 -evalue 0.001 -dust no -soft_masking false -gapopen 5 -penalty -1 -perc_identity 80 -query ${SampleID}_DonorNumID_fromBLASTdefault_donor-unidentifiable.fasta -out ${SampleID}_DonorNumID_raw-short-BLAST.tsv -db ${REF_GENOME} -max_hsps ${max_hsps_blast_short} -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
# Modify the reference sequence name in the BLAST results
awk -F'\t' '{if ($2 ~ /^gb\|/) {split($2, array, "|"); $2 = array[2];} OFS="\t"; print}' ${SampleID}_DonorNumID_raw-short-BLAST.tsv > ${SampleID}_DonorNumID_short-BLAST.tsv

### 3C<A> 1.2.2 Combine default BLAST and BLASTn-short results, then sort the results by query sequence ID and bitscore
awk 'NR==FNR {ids[$1]; next} $1 in ids {print}' <(grep "^>" ${SampleID}_DonorNumID_fromBLASTdefault_donor-unidentifiable.fasta | sed 's/^>//' | cut -f1) ${SampleID}_DonorNumID_bitsorted_default-BLAST.tsv >> ${SampleID}_DonorNumID_short-BLAST.tsv
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Sorting BLASTn-short results by bitscore"
sort -k1,1 -k14,14nr ${SampleID}_DonorNumID_short-BLAST.tsv > ${SampleID}_DonorNumID_bitsorted_short-BLAST.tsv
rm ${SampleID}_DonorNumID_short-BLAST.tsv
echo "------------------------------------------------ <<<<<<< $(date +"%Y-%m-%d %H:%M:%S") BLAST results ready for donor number identification"

fi

if should_run_section "DedupC-DonorID2"; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationThird # for --jump or --test DedupC-DonorID2

### 3C <Assembled-read-origin insertions>
#--- STEP 1. Classify insertions by donor origin (single/multi-donor)

### 3C<A> 1.2.3 Classify insertions by donor origin (single/multi) using BLASTn-short results
x_arg=${homology_string:+-x $homology_string} # only include '-x <value>' if homology_string is non-empty
python "${srcDir}/Identify_Donor_Number_ver1.py" -f ${SampleID}_DonorNumID_fromBLASTdefault_donor-unidentifiable.fasta -b ${SampleID}_DonorNumID_bitsorted_short-BLAST.tsv -s ${SampleID}_DonorNumID_fromBLASTdefault_donor-unidentifiable_CLS.txt -c ${amp_chr} -u ${amp_upBound} -d ${amp_downBound} -a ${size_amp} -m ${size_theoretical_upF} -n ${size_theoretical_upR} -g ${min_donor_length} -p ${max_overlap} -e ${max_extension} -l ${max_primer_length} -o ${SampleID}_DonorNumID_fromBLASTshort_gapsAllowed --gaps_allowed ${x_arg}

### 3C<A> 1.2.4 Further filter insertions with donor-unidentifiable insertions
### [Criteria] (1) Total number of reads associated with the sequence >1, and (2) Avg quality score for R1's & R2's downstream region >=25
perl -ne '{chomp; if (/>(\S+)\s+(\S+)\s+(\S+)/){$id =$1; $cov{$id}=$2; $qual{$id}=$3}else{$str{$id}.=$_;}}END {foreach my $i (keys %cov){if ($cov{$i}>1 && $qual{$i} >=25){print ">$i\t$cov{$i}\t$qual{$i}\n$str{$i}\n"}}}' ${SampleID}_DonorNumID_fromBLASTshort_gapsAllowed_donor-unidentifiable.fasta > ${SampleID}_forDedupFinal_DonorUnidentifiable.fasta
perl -ne 'BEGIN { $filtered = pop; open FILTERED, $filtered or die $!; while (<FILTERED>) { $seen{$1}=1 if /^>(\S+)/ } close FILTERED; $n = 0; } if (/^>(\S+)/) { $readID=$1; unless ($seen{$readID}) { $n++; print "FailedDonorID\tLowCovLowQ$n\tNA\t$readID\tNA\tNA\n"; }}' ${SampleID}_DonorNumID_fromBLASTshort_gapsAllowed_donor-unidentifiable.fasta ${SampleID}_forDedupFinal_DonorUnidentifiable.fasta > ${SampleID}_DonorNumID-LowCovLowQ_Error_Tracker.txt

fi

if should_run_section "DedupC-Core-AO"; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationThird # for --jump or --test DedupC-Core-AO

### 3C <Assembled-read-origin insertions> 
#--- STEP 2. Deduplicate candidates of donor/donor complex

### 3C<A> 2.0 Prepare reference files for deduplication scripts
### 3C<A> 2.0.1 Concatenate Donor#ID round BLAST records while preserving bitscore-sorted order
cat ${SampleID}_DonorNumID_fromBLAST*_proof_BLAST.tsv > ${SampleID}_DonorNumID_combined-BLAST.tsv
awk 'NR==FNR {ids[$1]; next} !($1 in ids) {print}' <(grep "^>" ${SampleID}_DonorNumID_fromBLASTdefault_donor-unidentifiable.fasta | sed 's/^>//' | cut -f1) ${SampleID}_DonorNumID_bitsorted_default-BLAST.tsv >> ${SampleID}_DonorNumID_combined-BLAST.tsv
cat ${SampleID}_DonorNumID_bitsorted_short-BLAST.tsv >> ${SampleID}_DonorNumID_combined-BLAST.tsv
### 3C<A> 2.0.2 Collect the readIDs corresponding to sequences with unidentified segments
grep "likely_gaps" ${SampleID}_DonorNumID_fromBLASTshort_gapsAllowed_known-segments.txt | cut -f2 > ${SampleID}_DonorNumID_withGaps_readID.txt

### 3C<A> 2.1 [Single-donor] 
### 3C<A> 2.1.1 Combine default BLAST results and BLASTn-short results for single-donor candidates, sorting by the 'chr:qstart:qend' of the primary donor locus
cat ${SampleID}_DonorNumID_fromBLASTdefault_STAT_1d.txt ${SampleID}_DonorNumID_fromBLASTshort_gapsAllowed_STAT_1d.txt | sort -k3,3V -k9,9n -k10,10n > ${SampleID}_DonorNumID_combined_qCoordSorted_STAT_1d.txt
### 3C<A> 2.1.2 Deduplicate the single-donor candidates
perl "${srcDir}/DedupC_by_2x2x2_Coordinates_1d_ver2.pl" -i ${SampleID}_DonorNumID_combined_qCoordSorted_STAT_1d.txt -a ${max_shift_query_coord} -b ${max_shift_ref_coord} -q ../../QualityControl/${SampleID}_ReadQ.txt -r ${SampleID}_DonorNumID_combined-BLAST.tsv -g ${SampleID}_DonorNumID_withGaps_readID.txt -x ${max_alt_loci_AO} -o ${SampleID}_DedupC-fromAssembled

### 3C<A> 2.2 [Two-donor] complex
### 3C<A> 2.2.1 Combine default BLAST results and BLASTn-short results for 2-donor candidates, sorting by the 'chr:qstart:qend' of the primary donor locus (leftmost donor)
cat ${SampleID}_DonorNumID_fromBLASTdefault_STAT_2d.txt ${SampleID}_DonorNumID_fromBLASTshort_gapsAllowed_STAT_2d.txt | sort -k4,4V -k5,5n -k6,6n > ${SampleID}_DonorNumID_combined_qCoordSorted_STAT_2d.txt
### 3C<A> 2.2.2 Deduplicate the 2-donor complex (Strict 1-to-1 comparison for each donor, i.e. 1st vs. 1st, 2nd vs. 2nd)
perl "${srcDir}/DedupC_by_2x2x2_Coordinates_2d_ver2.pl" -i ${SampleID}_DonorNumID_combined_qCoordSorted_STAT_2d.txt -a ${max_shift_query_coord} -b ${max_shift_ref_coord} -q ../../QualityControl/${SampleID}_ReadQ.txt -r ${SampleID}_DonorNumID_combined-BLAST.tsv -x ${max_alt_loci_AO} -o ${SampleID}_DedupC-fromAssembled

### 3C<A> 2.3 [Three-donor] complex
### 3C<A> 2.3.1 Combine default BLAST results and BLASTn-short results for 3-donor candidates, sorting by the 'chr:qstart:qend' of the primary donor locus (leftmost donor)
cat ${SampleID}_DonorNumID_fromBLASTdefault_STAT_3d.txt ${SampleID}_DonorNumID_fromBLASTshort_gapsAllowed_STAT_3d.txt | sort -k4,4V -k5,5n -k6,6n > ${SampleID}_DonorNumID_combined_qCoordSorted_STAT_3d.txt
### 3C<A> 2.3.2 Deduplicate the 3-donor complex (Strict 1-to-1 comparison for each donor, i.e. 1st vs. 1st, 2nd vs. 2nd, 3rd vs. 3rd)
perl "${srcDir}/DedupC_by_2x2x2_Coordinates_3d_ver2.pl" -i ${SampleID}_DonorNumID_combined_qCoordSorted_STAT_3d.txt -a ${max_shift_query_coord} -b ${max_shift_ref_coord} -q ../../QualityControl/${SampleID}_ReadQ.txt -r ${SampleID}_DonorNumID_combined-BLAST.tsv -x ${max_alt_loci_AO} -o ${SampleID}_DedupC-fromAssembled

### 3C<A> 2.4 [Four-donor] complex
### 3C<A> 2.4.1 Combine default BLAST results and BLASTn-short results for 4-donor candidates, sorting by the 'chr:qstart:qend' of the primary donor locus (leftmost donor)
cat ${SampleID}_DonorNumID_fromBLASTdefault_STAT_4d.txt ${SampleID}_DonorNumID_fromBLASTshort_gapsAllowed_STAT_4d.txt | sort -k4,4V -k5,5n -k6,6n > ${SampleID}_DonorNumID_combined_qCoordSorted_STAT_4d.txt
### 3C<A> 2.4.2 Deduplicate the 4-donor complex (Strict 1-to-1 comparison for each donor, i.e. 1st vs. 1st, 2nd vs. 2nd, 3rd vs. 3rd, 4th vs. 4th)
perl "${srcDir}/DedupC_by_2x2x2_Coordinates_4d_ver2.pl" -i ${SampleID}_DonorNumID_combined_qCoordSorted_STAT_4d.txt -a ${max_shift_query_coord} -b ${max_shift_ref_coord} -q ../../QualityControl/${SampleID}_ReadQ.txt -r ${SampleID}_DonorNumID_combined-BLAST.tsv -x ${max_alt_loci_AO} -o ${SampleID}_DedupC-fromAssembled

### 3C<A> 2.5 Cleanup
mkdir ${SampleID}_DonorNumID
mv ${SampleID}_DonorNumID_* ${SampleID}_DonorNumID # Excluding ${SampleID}_DonorNumID-* (hyphen, not underscore after DonorNumID)
mv *DEBUG.txt ${SampleID}_DonorNumID
mv ${SampleID}_DonorNumID/*Error_Tracker.txt .

fi

if should_run_section "DedupC-BLAST3" && [ "$run_BLAST" = true ]; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationThird # for --jump or --test DedupC-BLAST3

### 3C <UnAssembled-read-origin insertions> 
### Estimate boundaries of single-donor insertions on the reference genomes based on re-BLAST results, then deduplicate donor candidates

### 3C<U> 1.1 Re-BLAST 2nd-round deduped reads against the genome (default BLAST)
# Check if BLAST database has been created for the genomic sequences
REF_GENOME_NSQ="${REF_GENOME}.nsq"
echo
if [ -f "$REF_GENOME_NSQ" ]; then
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database already exists at ${REF_GENOME}"
else
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating BLAST database"
  ${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -dbtype nucl -in ${REF_GENOME} > /dev/null # index files will be created in the same directory as ${REF_GENOME}
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database successfully created at ${REF_GENOME}"
fi
# BLAST the sequences (Dropping '-max_target_seqs' used in InsDetect BLAST)
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Re-BLASTing (default BLAST) unassembled-origin sequences for boundary estimation"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ../DeduplicationSecond/${SampleID}_DedupB-fromUnassembled_Forward.fasta -out ${SampleID}_BoundaryEst_raw-Forward-BLAST.tsv -db ${REF_GENOME} -max_hsps ${max_hsps_default_blast} -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ../DeduplicationSecond/${SampleID}_DedupB-fromUnassembled_Reverse.fasta -out ${SampleID}_BoundaryEst_raw-Reverse-BLAST.tsv -db ${REF_GENOME} -max_hsps ${max_hsps_default_blast} -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
# Modify the reference sequence name in the BLAST results
awk -F'\t' '{if ($2 ~ /^gb\|/) {split($2, array, "|"); $2 = array[2];} OFS="\t"; print}' ${SampleID}_BoundaryEst_raw-Forward-BLAST.tsv > ${SampleID}_BoundaryEst_Forward-BLAST.tsv
awk -F'\t' '{if ($2 ~ /^gb\|/) {split($2, array, "|"); $2 = array[2];} OFS="\t"; print}' ${SampleID}_BoundaryEst_raw-Reverse-BLAST.tsv > ${SampleID}_BoundaryEst_Reverse-BLAST.tsv

### 3C<U> 1.2 Sort the BLAST results by query sequence ID, then by bitscore
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Sorting default BLAST results by bitscore"
sort -k1,1 -k14,14nr ${SampleID}_BoundaryEst_Forward-BLAST.tsv > ${SampleID}_BoundaryEst_bitsorted_Forward_BLAST.tsv
sort -k1,1 -k14,14nr ${SampleID}_BoundaryEst_Reverse-BLAST.tsv > ${SampleID}_BoundaryEst_bitsorted_Reverse_BLAST.tsv
rm ${SampleID}_BoundaryEst_Forward-BLAST.tsv
rm ${SampleID}_BoundaryEst_Reverse-BLAST.tsv
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST results ready for boundary estimation"

### 3C<U> 1.3 Cleanup
mkdir ${SampleID}_BoundaryEst
mv ${SampleID}_BoundaryEst*BLAST*.tsv ${SampleID}_BoundaryEst/

fi

if should_run_section "DedupC-Core-UNO"; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationThird/${SampleID}_BoundaryEst # for --jump or --test DedupC-Core-UNO

### 3C <UnAssembled-read-origin insertions> 
### Estimate boundaries of single-donor insertions on the reference genomes based on BLAST results, then deduplicate donor candidates

### 3C<U> 2. Estimate insertion boundaries and find qualified insertions for downstream analyses
### [Criteria] Forward and reverse reads must map to the same chromosome, with the same orientation, and within the allowed distance (e.g. 3000bp)
perl "${srcDir}/Boundary_Estimation_for_UnassembledOrigin_Insertions_ver2.pl" -i ../../DeduplicationSecond/${SampleID}_DedupB-fromUnassembled_CLS.txt -f ${SampleID}_BoundaryEst_bitsorted_Forward_BLAST.tsv -r ${SampleID}_BoundaryEst_bitsorted_Reverse_BLAST.tsv -a ${primerF_length} -b ${primerR_length} -g ${max_donor_length_unsequenced} -x ${max_alt_loci_UNO} -o ${SampleID}_BoundaryEst

### 3C<U> 3. Deduplicate the 'single'-donor candidates
perl "${srcDir}/DedupC_BoundaryEst_Insertions.pl" -i ${SampleID}_BoundaryEst_Passed_8coordinates_STAT.txt -a ${max_shift_query_coord} -b $(( max_shift_ref_coord * 2 )) -o ${SampleID}_DedupC-fromUnassembled

### 3C<U> 4. Cleanup
mv *DedupC-fromUnassembled* ..
mv *Error_Tracker.txt ..

echo 
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") Cluster Deduplication based on ~~2x2x2 donor coordinates~~ has finished for ${SampleID}"
echo

echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBdeduplication] Cluster deduplication (rounds 1-3) completed for ${SampleID}"
echo
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"
echo "//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////"
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"

fi

### 4. iDSBannotation

if should_run_section "Annotation-AO"; then
echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBannotation] Initiating for Assembled-Read-Origin Insertions of ${SampleID} ..."

### 4<A> 0.1-0.4 Prepare files for donor annotation

mkdir ${workpath}/${SampleID}/Annotation
cd ${workpath}/${SampleID}/Annotation

### 4<A> 0.1 Retrieve the index of readIDs with Donor#ID incomplete insertions (i.e. Either no BLAST records at all, or with unresolved gaps)
known_seg2=$(find ${workpath}/${SampleID}/DeDuplication/DeduplicationThird -name '*DonorNumID_fromBLASTshort_gapsAllowed_known-segments.txt')
grep -v "all_gaps_closed" ${known_seg2} | cut -f 2 | sort > ${SampleID}_readID_Incomplete_DonorNumID.txt

### 4<A> 0.2 Export all genomic coordinates suggested by the Donor#ID reBLAST to a BED file (orientation-corrected)
# Includes lower-confidence matches. The evalue column flags edited coordinates.
combined_BLAST=$(find ${workpath}/${SampleID}/DeDuplication/DeduplicationThird -name '*DonorNumID_combined-BLAST.tsv')
perl "${srcDir}/Convert_BLAST_to_BED.pl" -i ${combined_BLAST} -o ${SampleID}_DonorIndex_forAssembled_raw.bed
### 4<A> 0.3 Sort all genomic coordinates in combined reBLAST first by chromosome name, then by chromStart
sort -k1,1V -k2,2n -k3,3n -k4,4V ${SampleID}_DonorIndex_forAssembled_raw.bed | uniq | ${softpath}/bedtools2/bin/bedtools sort -i - > ${SampleID}_DonorIndex_forAssembled.bed
rm ${SampleID}_DonorIndex_forAssembled_raw.bed

### 4<A> 0.4 Find the first closest feature for each genomic interval
${softpath}/bedtools2/bin/bedtools closest -D b -t first -a ${SampleID}_DonorIndex_forAssembled.bed -b ${REF_ANNOTATION} -nonamecheck > ${SampleID}_DonorIndexAnnotated_forAssembled.bed

### 4<A> 1-4 Annotate the single-donor insertions / multi-donor complexes
### 4<A> 1. Annotate 1-donor insertions
perl "${srcDir}/Annotate_AssembledReadOrigin_1d.pl" -s ../DeDuplication/DeduplicationThird/${SampleID}_DedupC-fromAssembled_STAT_1d.txt -q ../QualityControl/${SampleID}_ReadQ.txt -a ../DeDuplication/DeduplicationSecond/${SampleID}_DedupA-fromAssembled.fasta -r ${SampleID}_DonorIndexAnnotated_forAssembled.bed -m ${SampleID}_readID_Incomplete_DonorNumID.txt -v ${size_theoretical_upF} -e ${size_theoretical_upR} -p ${size_amp} -b ${combined_BLAST} -g ${max_shift_query_coord} -o ${SampleID}
### 4<A> 2. Annotate 2-donor insertion complexes
perl "${srcDir}/Annotate_AssembledReadOrigin_2d.pl" -s ../DeDuplication/DeduplicationThird/${SampleID}_DedupC-fromAssembled_STAT_2d.txt -q ../QualityControl/${SampleID}_ReadQ.txt -a ../DeDuplication/DeduplicationSecond/${SampleID}_DedupA-fromAssembled.fasta -r ${SampleID}_DonorIndexAnnotated_forAssembled.bed -m ${SampleID}_readID_Incomplete_DonorNumID.txt -v ${size_theoretical_upF} -e ${size_theoretical_upR} -p ${size_amp} -o ${SampleID}
### 4<A> 3. Annotate 3-donor insertion complexes
perl "${srcDir}/Annotate_AssembledReadOrigin_3d.pl" -s ../DeDuplication/DeduplicationThird/${SampleID}_DedupC-fromAssembled_STAT_3d.txt -q ../QualityControl/${SampleID}_ReadQ.txt -a ../DeDuplication/DeduplicationSecond/${SampleID}_DedupA-fromAssembled.fasta -r ${SampleID}_DonorIndexAnnotated_forAssembled.bed -m ${SampleID}_readID_Incomplete_DonorNumID.txt -v ${size_theoretical_upF} -e ${size_theoretical_upR} -p ${size_amp} -o ${SampleID}
### 4<A> 4. Annotate 4-donor insertion complexes
perl "${srcDir}/Annotate_AssembledReadOrigin_4d.pl" -s ../DeDuplication/DeduplicationThird/${SampleID}_DedupC-fromAssembled_STAT_4d.txt -q ../QualityControl/${SampleID}_ReadQ.txt -a ../DeDuplication/DeduplicationSecond/${SampleID}_DedupA-fromAssembled.fasta -r ${SampleID}_DonorIndexAnnotated_forAssembled.bed -m ${SampleID}_readID_Incomplete_DonorNumID.txt -v ${size_theoretical_upF} -e ${size_theoretical_upR} -p ${size_amp} -o ${SampleID}

fi

if should_run_section "Annotation-UNO" && [ "$run_BLAST" = true ]; then

cd ${workpath}/${SampleID}/Annotation # for --jump or --test Annotation-UNO

echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBannotation] Initiating for Unassembled-Read-Origin Insertions of ${SampleID} ..."

### 4 <Unassembled-read-origin insertions> Annotation

### 4<U> 1. Extract the hypothesized unsequenced region from the genome to construct the full inferred insertion sequence: [R1 + MidString + R2*]
perl "${srcDir}/Construct_EstSequences.pl" -g ${REF_GENOME} -f ../DeDuplication/DeduplicationSecond/${SampleID}_DedupB-fromUnassembled_Forward.fastq -r ../DeDuplication/DeduplicationSecond/${SampleID}_DedupB-fromUnassembled_Reverse.fastq -s ../DeDuplication/DeduplicationThird/${SampleID}_DedupC-fromUnassembled_STAT_8coordinates.txt -o ${SampleID}

### 4<U> 2. BLAST [R1 + MidString + R2*] against the genome to detect alternative donor loci
# Check if BLAST database has been created for the genomic sequences
REF_GENOME_NSQ="${REF_GENOME}.nsq"
echo
if [ -f "$REF_GENOME_NSQ" ]; then
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database already exists at ${REF_GENOME}"
else
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Creating BLAST database"
  ${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -dbtype nucl -in ${REF_GENOME} > /dev/null # index files will be created in the same directory as ${REF_GENOME}
  echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") BLAST database successfully created at ${REF_GENOME}"
fi
# BLAST the sequences (Dropping '-max_target_seqs' used in InsDetect BLAST)
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Initiating BLAST alignment for iDSBannotation on unassembled-read-origin insertions"
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ${SampleID}-fromUnassembled_EstFullRead.fasta -out ${SampleID}_EstFullRead_BLAST_raw.tsv -db ${REF_GENOME} -max_hsps ${max_hsps_default_blast} -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend qlen sstart send slen bitscore evalue'
# Modify the reference sequence name in the BLAST results
awk -F'\t' '{if ($2 ~ /^gb\|/) {split($2, array, "|"); $2 = array[2];} OFS="\t"; print}' ${SampleID}_EstFullRead_BLAST_raw.tsv > ${SampleID}_EstFullRead_BLAST.tsv

### 4<U> 3. Export coordinates of all donor locus (primary/alternative) for UNO insertions to a BED file 
perl -alne '{my ($start,$end)=($F[10]>$F[9])?($F[9],$F[10]):($F[10],$F[9]); my $strand=($F[10]>$F[9])?"+":"-"; my $string= join "\t", $F[1],$start,$end; next if (exists $hash{$string}) ; $hash{$string}++; print "$string\t$F[0]\t0\t$strand"}' ${SampleID}_EstFullRead_BLAST.tsv | sort -k1,1V -k2,2n -k3,3n -k4,4V | uniq | ${softpath}/bedtools2/bin/bedtools sort -i - > ${SampleID}_DonorIndex_forUnassembled.bed

### 4<U> 4. Annotate each donor with the first closest feature
${softpath}/bedtools2/bin/bedtools closest -D b -t first -a ${SampleID}_DonorIndex_forUnassembled.bed -b ${REF_ANNOTATION} -nonamecheck > ${SampleID}_DonorIndexAnnotated_forUnassembled.bed

### 4<U> 5. Annotate unassembled-read-origin insertions and keep track of unqualified insertions
# Compare the donor boundaries from the individual reads and the reconstructed insertion.
perl "${srcDir}/Annotate_UnassembledReadOrigin_EstInsertions.pl" -a ${SampleID}_DonorIndexAnnotated_forUnassembled.bed -b ${SampleID}_EstFullRead_BLAST.tsv -g ${REF_GENOME} -f ../DeDuplication/DeduplicationSecond/${SampleID}_DedupB-fromUnassembled_Forward.fastq -r ../DeDuplication/DeduplicationSecond/${SampleID}_DedupB-fromUnassembled_Reverse.fastq -s ../DeDuplication/DeduplicationThird/${SampleID}_DedupC-fromUnassembled_STAT_8coordinates.txt -v ${size_theoretical_upF} -e ${size_theoretical_upR} -o ${SampleID}

echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBannotation] Insertion annotation completed for ${SampleID}"
echo
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"
echo "//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////"
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"

fi

### 5. iDSBdeduplication — Final full-read cluster deduplication
# Self-BLAST full-length reads with detected insertions, including reads with unidentified donors.
# Form duplicate clusters from the full-read alignments.
# For unassembled reads, reconstruct the full-length sequence from R1, the inferred genomic sequence, and R2.

if should_run_section "DedupD-Prep"; then
echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBdeduplication-Final] Initiating for ${SampleID} ..."
echo
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Starting Final Cluster Deduplication: Based on ~~self-BLAST of full-length reads~~"

mkdir ${workpath}/${SampleID}/DeDuplication/DeduplicationFinal
cd ${workpath}/${SampleID}/DeDuplication/DeduplicationFinal

### 5.1.1 Concatenate the five donor-identifiable Ftables (four assembled, one unassembled)
cat ../../Annotation/*Ftable* > ${SampleID}_Ftable1_DonorIdentifiable_combined.txt

### 5.1.2 Extract complete read sequences from the combined Ftable file
perl -ne '{chomp; my ($readID,$seq_FullRead,$iden,$cov,$qual)=(split/\t/,$_)[1,3,7,8,9]; next if (exists $hash{$readID}); $hash{$readID}++; print ">$readID\t$cov\t$qual\t$iden\n$seq_FullRead\n" }' ${SampleID}_Ftable1_DonorIdentifiable_combined.txt > ${SampleID}_forDedupFinal_DonorIdentifiable.fasta

### 5.2.1 Retrieve the donor-unidentifiable reads from the second round of donor identification
cp ../DeduplicationThird/${SampleID}_forDedupFinal_DonorUnidentifiable.fasta .
### 5.2.2 Add identity 0 to match the donor-identifiable FASTA header format
perl -ne '{ chomp; if ($_=~/>/) { print "$_\t0\n" } else { print "$_\n" } }' ${SampleID}_forDedupFinal_DonorUnidentifiable.fasta > ${SampleID}_forDedupFinal_DonorUnidentifiable_Edited.fasta

### 5.3 Combine all sequences with detected insertions (i.e. donor-identifiable + donor-unidentifiable)
cat ${SampleID}_forDedupFinal_DonorIdentifiable.fasta ${SampleID}_forDedupFinal_DonorUnidentifiable_Edited.fasta > ${SampleID}_forDedupFinal_AllCombined.fasta

fi

if should_run_section "DedupD-BLAST" && [ "$run_BLAST" = true ] ; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationFinal # for --jump or --test DedupD-BLAST

### 5.4 Prepare self-BLAST results for final deduplication
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Initiating final self-BLAST for full-length reads"
${softpath}/ncbi-blast-2.16.0+/bin/makeblastdb -in ${SampleID}_forDedupFinal_AllCombined.fasta -dbtype nucl > /dev/null
${softpath}/ncbi-blast-2.16.0+/bin/blastn -query ${SampleID}_forDedupFinal_AllCombined.fasta -db ${SampleID}_forDedupFinal_AllCombined.fasta -out ${SampleID}_DedupFinal_BLAST.tsv -num_threads ${n_threads} -outfmt '6 qseqid sseqid pident length mismatch gapopen gaps qstart qend qlen sstart send slen bitscore evalue'
echo "------------------------------------------------ >>>>>>> $(date +"%Y-%m-%d %H:%M:%S") Final self-BLAST for full-length assembled reads finished"

fi

if should_run_section "DedupD-Core"; then

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationFinal # for --jump or --test DedupD-Core

### 5.5 Deduplicate full-length reads using the final self-BLAST results
perl "${srcDir}/DedupFinal_selfBLAST_FullRead.pl" -b ${SampleID}_DedupFinal_BLAST.tsv -i ${SampleID}_Ftable1_DonorIdentifiable_combined.txt -f ${SampleID}_forDedupFinal_AllCombined.fasta -a ${size_amp} -u ${size_theoretical_upF} -d ${size_theoretical_upR} -g ${selfblast_max_frameshift} -c ${selfblast_min_pctCovered} -r ${max_read_length} -o ${SampleID}

### 5.6 Move makeblastdb files to a new folder
mkdir blastdb
mv *.fasta.[a-zA-Z][a-zA-Z][a-zA-Z] blastdb

echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBdedupication-Final] Cluster deduplication (final round) completed for ${SampleID}"
echo
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"
echo "//////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////"
echo "--------------------------------------------------------------------------------------------------------------------------------------------------------------"

fi

### 6. iDSBFinal
# Perform final deduplication using coordinate offsets between consecutive insertions
# Output final result tables with unique insertion events

if should_run_section "Final"; then
echo
echo "------------------------------------------------ $(date +"%Y-%m-%d %H:%M:%S") [iDSBFinal] Initiating for ${SampleID} ..."
echo

cd ${workpath}/${SampleID}/DeDuplication/DeduplicationFinal # for --jump or --test Final

### 6.1 Apply final QC and split the result table by donor number
# Final QC removes insertions with read count ≤2 and read quality <25.
perl "${srcDir}/Final_QualityControl_and_DonorGrouping.pl" -i ${SampleID}_Ftable2_DedupFinal.txt -o ${SampleID}

### 6.2 Calculate donor start and end offsets between consecutive insertions
# Single-donor insertions
sort -k11,11V -k12,12n -k13,13n ${SampleID}_Ftable3_DedupFinal_QcFinal_1d.txt | perl -ne '{chomp; my ($chr,$start,$end)=(split/\t/,$_)[10,11,12]; my $up; my $down; if (exists $hash{$chr}) {$up=$start-$start0; $down=$end-$end0} else {$up=$start; $down=$end} print "$_\t$up\t$down\n"; $start0=$start; $end0=$end; $hash{$chr}++;}' > ${SampleID}_Ftable4_DedupFinal_QcFinal_plusOffset_1d.txt
# Multi-donor insertions
sort -k11,11V -k12,12n -k13,13n ${SampleID}_Ftable3_DedupFinal_QcFinal_md.txt | perl -ne '{chomp; my ($chr,$start,$end)=(split/\t/,$_)[10,11,12]; if ($start eq "Unknown" || $start eq "NA") {print "$_\tNA\tNA\n"; next}; my $up; my $down; if (exists $hash{$chr}) {$up=$start-$start0; $down=$end-$end0} else {$up=$start; $down=$end} print "$_\t$up\t$down\n"; $start0=$start; $end0=$end; $hash{$chr}++;}' > ${SampleID}_Ftable4_DedupFinal_QcFinal_plusOffset_md.txt

### 6.3 Final point deduplication using offsets
# Single-donor insertions
perl "${srcDir}/DedupFinal_usingOffsets_1d.pl" -i ${SampleID}_Ftable4_DedupFinal_QcFinal_plusOffset_1d.txt -o ${SampleID}
# Multi-donor insertions
perl "${srcDir}/DedupFinal_usingOffsets_md.pl" -i ${SampleID}_Ftable4_DedupFinal_QcFinal_plusOffset_md.txt -o ${SampleID}

### 6.4 Correct donor origin and classify insertions by donor chromosome

### 6.4.1 Identify readIDs with incomplete donor identification
cp ${workpath}/${SampleID}/Annotation/${SampleID}_readID_Incomplete_DonorNumID.txt ./${SampleID}_readID_Incomplete_DonorID.txt
awk '$1 ~ /^ES1/ {print $2}' ${SampleID}_Ftable5_Final_md_as1d.txt >> ${SampleID}_readID_Incomplete_DonorID.txt

### 6.4.2 Correct donor origin and classify each inserted segment by donor chromosome (i.e. perCaseID classification)
# A contaminant-derived sequence can also align to the source genome.
perl "${srcDir}/Summarize_Donor_byChr_1d.pl" -i ${SampleID}_Ftable5_Final_1d.txt -e ${expected_seq} -m ${mapping_file} -b ${blacklist} -g ${SampleID}_readID_Incomplete_DonorID.txt -s ${SampleID} -o 1d
perl "${srcDir}/Summarize_Donor_byChr_1d.pl" -i ${SampleID}_Ftable5_Final_md.txt -e ${expected_seq} -m ${mapping_file} -b ${blacklist} -g ${SampleID}_readID_Incomplete_DonorID.txt -s ${SampleID} -o md_as1d

### 6.4.3 Combine perCaseID classifications
cat ${SampleID}_perCaseID_Classification_1d.txt ${SampleID}_perCaseID_Classification_md_as1d.txt | sort -k1,1V -k2,2V > ${SampleID}_perCaseID_Classification.txt
rm ${SampleID}_perCaseID_Classification_1d.txt
rm ${SampleID}_perCaseID_Classification_md_as1d.txt

### 6.4.4 Classify each insertion pattern by donor origin (i.e. perReadID classification)
source_org_species=$(awk -F'\t' 'NR>1 && $7=="source_organism" {print $6}' "${ref_meta}")
perl "${srcDir}/Recode_DonorChr_for_PerReadID_Classification.pl" -i ${SampleID}_perCaseID_Classification.txt -m ${mapping_file} -s ${SampleID} -l ${source_org_species}

### 6.5 Generate final result tables stratified by donor identification status
ftable_header="1_CaseID\t2_ReadID\t3_SampleID\t4_FullReadSeq\t5_InsertedSeq\t6_InsertedBP\t7_DonorNumber\t8_AlignIdentity\t9_ReadCount\t10_ReadQuality\t11_DonorChrom\t12_DonorStart\t13_DonorEnd\t14_DonorStrand\t15_ClosestFeature\t16_ClosestFeatureDist\t17_ClosestFeatureDistBin\t18_ClosestFeatureOverlap\t19_AltDonorLociNum\t20_AltDonorLoci_Max10\t21_JunctionSeq5\t22_JunctionSeq3\t23_InsNotFullySpanned\t24_DistToUpstreamDonor5\t25_DistToUpstreamDonor3"
echo -e $ftable_header > ${workpath}/${SampleID}/STATS/${SampleID}_Final_CompleteDonorID_1d.txt
echo -e $ftable_header > ${workpath}/${SampleID}/STATS/${SampleID}_Final_CompleteDonorID_md.txt
echo -e $ftable_header > ${workpath}/${SampleID}/STATS/${SampleID}_Final_IncompleteDonorID.txt
echo -e $ftable_header > ${workpath}/${SampleID}/STATS/${SampleID}_Final_FailedDonorID.txt
# Complete donor ID, single-donor
awk '$1 == "woGAP" {print $3}' ${SampleID}_perReadID_Classification.txt | grep -F -f - ${SampleID}_Ftable5_Final_1d.txt | sort -k11,11V -k12,12n -k13,13n | perl -ne '{chomp; $n++; my @array = split /\t/; my ($type, undef) = split /_/, $array[0]; $array[0] = "Case$n\_$type"; print join("\t", @array), "\n" }' >> ${workpath}/${SampleID}/STATS/${SampleID}_Final_CompleteDonorID_1d.txt
# Complete donor ID, multiple-donor
awk '$1 == "woGAP" {print $3}' ${SampleID}_perReadID_Classification.txt | grep -F -f - ${SampleID}_Ftable5_Final_md.txt | perl -ne 'chomp; my @array=split/\t/,$_; my ($type,$old_id)=split/_/,$array[0]; if (!exists $hash{$array[1]}) { $n++; $array[0]="Case${n}_$type"; print join("\t", @array), "\n" } else { my (undef,$seg_id)=split/\./,$old_id; $array[0]="Case${n}_$type.$seg_id"; print join("\t", @array), "\n" } $hash{$array[1]}++;' >> ${workpath}/${SampleID}/STATS/${SampleID}_Final_CompleteDonorID_md.txt
# Partial donor ID
awk '$1 == "wGAP" && $2 !~ /^ID0/ {print $3}' ${SampleID}_perReadID_Classification.txt | grep -F -f - ${SampleID}_Ftable5_Final_md.txt | perl -ne 'chomp; my @array=split/\t/,$_; my ($type,$old_id)=split/_/,$array[0]; if (!exists $hash{$array[1]}) { $n++; $array[0]="Case${n}_$type"; print join("\t", @array), "\n" } else { my (undef,$seg_id)=split/\./,$old_id; $array[0]="Case${n}_$type.$seg_id"; print join("\t", @array), "\n" } $hash{$array[1]}++;' >> ${workpath}/${SampleID}/STATS/${SampleID}_Final_IncompleteDonorID.txt
# Failed donor ID
awk '$1 ~ /^ID0/ ' ${SampleID}_Ftable5_Final_md.txt | perl -ne '{chomp; $n++; my @array = split /\t/; my ($type, undef) = split /_/, $array[0]; $array[0] = "Case$n\_$type"; print join("\t", @array), "\n" }' >> ${workpath}/${SampleID}/STATS/${SampleID}_Final_FailedDonorID.txt

### 6.6 Move classification and summary files to STATS folder
mv ${SampleID}_per*ID_Classification.txt ${workpath}/${SampleID}/STATS/
mv ${SampleID}_byChr*.csv ${workpath}/${SampleID}/STATS/

fi

### Downstream-CLS: Final sequence tracker
if should_run_section "Downstream-CLS"; then
echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBDownstream] Creating the final CLS file for ${SampleID} ..."
echo

cp ${workpath}/${SampleID}/DeDuplication/DeduplicationFirst/${SampleID}_InsDetected_Sequence_Tracker.txt ${workpath}/${SampleID}/STATS/

cd ${workpath}/${SampleID}/DeDuplication
CLS_complete=$(find DeduplicationFirst DeduplicationSecond DeduplicationThird DeduplicationFinal -name '*Dedup*-*CLS.txt')
cat $CLS_complete | grep -v "DedupRound" | cut -f1-4,7,11 | sort -k1,1V -k2,2V >> ${workpath}/${SampleID}/STATS/${SampleID}_InsDetected_Sequence_Tracker.txt

cd ${workpath}/${SampleID}/DeDuplication
CLS_lite=$(find DeduplicationFirst DeduplicationSecond DeduplicationThird DeduplicationFinal -name '*Dedup*-*CLS_lite.txt')
cat $CLS_lite | cut -f1-4,7-8 | sort -k1,1V -k2,2V >> ${workpath}/${SampleID}/STATS/${SampleID}_InsDetected_Sequence_Tracker.txt

cd ${workpath}/${SampleID}/
ERR_trackers=$(find Detection D*/DeduplicationFirst D*/DeduplicationSecond D*/DeduplicationThird D*/DeduplicationFinal -name '*_Error_Tracker.txt')
cat $ERR_trackers >> ${workpath}/${SampleID}/STATS/${SampleID}_InsDetected_Sequence_Tracker.txt

fi

### Downstream-Local: Classify local insertions by distance
if should_run_section "Downstream-Local"; then
echo
echo "------------------------------------------------ ~~~~~~~ $(date +"%Y-%m-%d %H:%M:%S") [iDSBDownstream] Classifying location insertions for ${SampleID} ..."
echo

mkdir -p ${workpath}/${SampleID}/Downstream

cd ${workpath}/${SampleID}/STATS

# 1. Retrieve source organism label from the reference genome metadata TSV file
source_org_species=$(awk -F'\t' 'NR>1 && $7=="source_organism" {print $6}' "${ref_meta}")

# 2. Retrieve local insertions (i.e. insertions whose donor originates from the same chromosome as the induced DSB)
awk -v chr=${amp_chr} -v so_species="${source_org_species}" '$6 == so_species && $11 == chr {print $3}' ${SampleID}_perReadID_Classification.txt | grep -F -f - ${SampleID}_Final_CompleteDonorID_1d.txt > ${workpath}/${SampleID}/Downstream/${SampleID}_Final_CompleteDonorID_1d_Local.txt

# 3.1 Define a function to convert bp to user-friendly format
bp_to_label() {
    local bp=$1
    if [ $((bp % 1000000000)) -eq 0 ]; then
        echo "$((bp / 1000000000))Gb"
    elif [ $((bp % 1000000)) -eq 0 ]; then
        echo "$((bp / 1000000))Mb"
    elif [ $((bp % 1000)) -eq 0 ]; then
        echo "$((bp / 1000))kb"
    else
        echo "${bp}bp"
    fi
}

# 3.2 Derive a distance suffix from the command-line input --distcut (e.g., "1000,10000,100000,1000000")

# Extract first and last cutpoints
first_cutpoint=$(echo "${dist_cutpoints}" | cut -d',' -f1)
last_cutpoint=$(echo "${dist_cutpoints}" | rev | cut -d',' -f1 | rev)

# Convert to user-friendly labels
first_label=$(bp_to_label ${first_cutpoint})
last_label=$(bp_to_label ${last_cutpoint})

# Create the suffix
dist_suffix="${first_label}_${last_label}_1d"

# 4. Classify local insertions by donor distance to the DSB
cd ${workpath}/${SampleID}/Downstream
perl "${srcDir}/Classify_Local_Insertions_by_Distance.pl" -i ${SampleID}_Final_CompleteDonorID_1d_Local.txt -c ${amp_chr} -u ${amp_upBound} -d ${amp_downBound} -k ${dist_cutpoints} -n ${dist_suffix} -o ${SampleID}

fi

### Downstream-YeastClass: Summarize yeast donor groups
if should_run_section "Downstream-YeastClass" && [ "$run_YeastClass" = true ]; then

mkdir -p ${workpath}/${SampleID}/Downstream
cd ${workpath}/${SampleID}/Downstream

python "${srcDir}/Summarize_Donor_Yeast_3Groups.py" -i ../STATS/${SampleID}_Final_CompleteDonorID_1d.txt -s ${SampleID} -x 1d
python "${srcDir}/Summarize_Donor_Yeast_3Groups.py" -i ../STATS/${SampleID}_Final_CompleteDonorID_md.txt -s ${SampleID} -x md

cat ${SampleID}_perReadID_Classification_3Groups_Summary_1d.csv <(tail -n +2 ${SampleID}_perReadID_Classification_3Groups_Summary_md.csv) > ${SampleID}_perReadID_Classification_3Groups_Summary.csv
rm ${SampleID}_perReadID_Classification_3Groups_Summary_*d.csv

cat ${SampleID}_perReadID_Classification_3Groups_*d.txt > ${SampleID}_perReadID_Classification_3Groups.txt
rm ${SampleID}_perReadID_Classification_3Groups_*d.txt

python "${srcDir}/Summarize_Donor_Yeast_6Groups.py" -i ../STATS/${SampleID}_Final_CompleteDonorID_1d.txt -s ${SampleID} -c ${amp_chr} -u ${amp_upBound} -d ${amp_downBound} -y ${homology_string} -x 1d

fi

echo
echo
if [ -n "${test_only}" ]; then
   echo "------------------------------------------------ $(date +"%Y-%m-%d %H:%M:%S") Partial iDSB pipeline (${test_only}) finished for ${SampleID}!"
else
   echo "------------------------------------------------ $(date +"%Y-%m-%d %H:%M:%S") iDSB pipeline finished for ${SampleID}!"
fi
echo
echo
