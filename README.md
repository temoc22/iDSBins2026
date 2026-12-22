# iDSBins

iDSBins identifies large and complex DNA insertions at a targeted double-strand break from paired-end Break-Ins sequencing reads. This release analyzes insertions at the yeast MAT locus.

The main pipeline filters reads by home index and quality, removes PhiX, and detects insertions by aligning reads to the reference. It then groups reads supporting the same event, identifies single- and multi-donor insertions, and annotates donor loci with their closest genomic features.

## Dependencies

The master expects the following paths under the software directory supplied with `--softpath`.

| Tool | Path under the software directory |
| --- | --- |
| BBDuk | `bbmap/bbduk.sh` and `bbmap/resources/phix_adapters.fa.gz` |
| PEAR 0.9.11 | `pear-0.9.11-linux-x86_64/bin/pear` |
| NCBI BLAST+ 2.16.0 | `ncbi-blast-2.16.0+/bin/blastn` and `makeblastdb` in the same directory |
| BEDTools | `bedtools2/bin/bedtools` |

The optional indel analysis also requires `bwa` on PATH.

## Run the yeast example

From the repository root, run

```bash
bash run_yeast_example.sh /path/to/work /path/to/software ./Database
```

- Place the paired input FASTQ files in the working directory.
- Keep the reference genome FASTA, matching annotation BED and `yeast_reference.tsv` in the writable reference directory. Use the [bundled TSV](Database/yeast_reference.tsv) as a template.

## Usage

| Required arguments | What to supply |
| --- | --- |
| `--sample` | Sample ID used for the sample directory and filenames. |
| `--workpath`, `--softpath` | Absolute paths to the working directory and the software directory. |
| `--fq1`, `--fq2` | Forward and reverse FASTQ filenames relative to the working directory. |
| `--index1`, `--index2` | Forward and reverse home index sequences, as read (5′ to 3′). |
| `--primer1`, `--primer2` | Forward and reverse primer sequences (5′ to 3′). Supply the reverse primer in its original orientation. |
| `--ref-meta` | Absolute path to the TSV listing the reference FASTAs. It can also flag contaminant FASTAs for building a blacklist of matching genomic regions. The yeast example lists only the yeast genome (`blast=no`). |
| `--sizeamp` | Expected length in bp of the amplicon without an insertion, including both home indices. |
| `--sizeup1`, `--sizeup2` | Expected bp upstream of the break on the forward and reverse reads, respectively, including the corresponding home index. |

The example enables `--blast` to run the BLAST stages on a fresh sample and `--yclass` for yeast donor classification. For `--indel`, supply the chromosome FASTA at `Database/iDSBindel_chr3.fasta` or pass its absolute path with `--ref-dsbchr`. The default MAT amplicon bounds are `chrIII:294340–294433`. Use `--ampchr`, `--ampup` and `--ampdown` for a different target.

## References

This yeast release adapts the [original iDSBins pipeline](https://github.com/gucascau/iDSBins).

- Yu et al. (2024). [Yeast EndoG prevents genome instability by degrading extranuclear DNA species](https://doi.org/10.1038/s41467-024-52147-2).
- Yu et al. (2025). [RPA and Rad27 limit templated and inverted insertions at DNA breaks](https://doi.org/10.1093/nar/gkae1159).
- Fox et al. (2025). [Deficits in mitochondrial dynamics and iron balance result in templated insertions](https://doi.org/10.1038/s41467-025-60546-2).
