# VCF Liftover with Picard

A simple Snakemake pipeline to liftover VCF files from hg19/GRCh37 to hg38 using Picard.

## Dependencies
This workflow uses the following tools:
- snakemake
- picard
- bcftools
- samtools
- tabix

## How to Run

1. Create a file list:
   Create a file named `vcf_list.txt` with the paths to VCF files (one per line):
   ```text
   /path/to/file1.vcf.gz
   /path/to/file2.vcf.gz
   ```

2. Run the pipeline:
   Run snakemake:
   ```bash
   snakemake --cores 4
   ```

## Results
- Preprocessed VCFs: Stored temporarily in `intermediates/`.
- Final VCFs: Saved in `remapped/`.
- Variants that picard didn't manage to convert: Saved in `remapped/*.picard_rejected.vcf`.
