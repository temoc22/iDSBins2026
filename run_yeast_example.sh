#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: bash run_yeast_example.sh WORK_DIR SOFTWARE_DIR REFERENCE_DIR" >&2
    exit 1
fi

root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
work_dir="$(cd -- "$1" && pwd)"
software_dir="$(cd -- "$2" && pwd)"
ref_dir="$(cd -- "$3" && pwd)"

# Yeast MAT assay.
bash "$root/Master.sh" --sample Test --workpath "$work_dir" --softpath "$software_dir" \
    --fq1 Test_L001_R1_001.fastq --fq2 Test_L001_R2_001.fastq \
    --index1 ACC --index2 TTC \
    --primer1 GCATAGTCGGGTTTTTCTTTTAGTTTCAGC --primer2 CAACCACTCTACAAAACCAAAACCAGGGT \
    --ref-meta "$ref_dir/yeast_reference.tsv" \
    --ampchr chrIII --ampup 294340 --ampdown 294433 --sizeamp 90 --sizeup1 44 --sizeup2 50 \
    --sizeins 10 --homologies 'chrIII:13682-13745;chrIII:200842-200907' \
    --distcut 1000,2000,5000,10000,100000 --blast --yclass
