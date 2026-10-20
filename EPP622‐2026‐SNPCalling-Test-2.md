# SNP Calling Pipeline

**Each command needs a comment.** What are you running and why? No need to be too long, but something like "Running FastQC to check the quality of the reads."


Your Name: Lily Cooper

Server: Isaac

Repository URL: -

## Setup

Create a conda environment and install needed packages.

```bash
conda create --name snp_calling_pipe
conda activate snp_calling_pipe
conda install bioconda::fastqc bioconda::multiqc bioconda::bwa-mem2 bioconda::fastp bioconda::samtools bioconda::bcftools
```
Create directories
Data directory will be the working directory where all codes are ran and where all linked files will live

```bash
mkdir Data
mkdir -p Data/fastqc_output
mkdir -p Data/fastp_output
mkdir -p Data/bwa_output
mkdir -p Data/bcftools_output
mkdir -p Data/bcftools_output/filtered
```
Symbolically link provided files to Data directory
```bash
cd Data
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*.gz .
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa* .
```

## Step 1: Quality Control (FastQC + MultiQC)

In the Data directory run FastQC on all sequences using:

```bash
for file in *fastq.gz
do
    fastqc -t 2 "$file" -o fastqc_output
done

multiqc fastqc_output -o fastqc_output
mv fastqc_output/multiqc_report.html fastqc_output/multiqc_report_fastqc.html
```

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/fastqc_output/multiqc_report_fastqc.html`

| Sample | Total reads | Total bases | Average read length | Quality Issues? |
| --- | --- | --- | --- | --- |
| A_R1 | 804650 | 120697500 | 150 | All Good |
| A_R2 | 804650 | 120697500 | 150 | All Good |
| B_R1 | 160930 | 24139500 | 150 | Low-Coverage |
| B_R2 | 160930 | 24139500 | 150 | Low-Coverage |
| C_R1 | 788629 | 120697500  | 150| Poly-G |
| C_R2 | 788629 | 120697500  | 150| Poly-G |
| D_R1 | 804650 | 120697500 | 150 | Low-Qual |
| D_R2 | 804650 | 120697500 | 150 | Low-Qual |

## Step 2: Read Trimming and Filtering (fastp)

ADVICE: Its easier to compare the reads pre and post trimming if you run multiqc on the results of fastqc of the trimmed files (and do not use the .json files from fastp).

Still in Data directory to run Fastp: 

```bash
for R1 in *_R1.fastq.gz
do
    basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')
    echo $R1
    echo $basename


    fastp   --in1 "${basename}_R1.fastq.gz" \
        --out1 fastp_output/${basename}_R1.trimmed.fastq.gz \
        --in2 "${basename}_R2.fastq.gz" \
        --out2 fastp_output/${basename}_R2.trimmed.fastq.gz \
        --trim_poly_g \
        --detect_adapter_for_pe \
        --thread 2 \
        --json fastp_output/${basename}_R1.fastp.json \
        --html fastp_output/${basename}_R1.fastp.html

done

multiqc fastp_output -o fastp_output
mv fastp_output/multiqc_report.html fastp_output/multiqc_report_fastp.html
```
### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/fastp_output/multiqc_report_fastp.html`


| Sample | Reads before | Reads after | Mean length before | Mean length after |
| --- | --- | --- | --- | --- |
| A_R1 | 804650 | 804650 | 120697500 | 150 | 
| A_R2 | 804650 | 804650 | 120697500 | 150 | 
| B_R1 | 160930 | 160930 | 24139500 | 150 | 
| B_R2 | 160930 | 160930 | 24139500 | 150 | 
| C_R1 | 788629 | 788629 | 120697500  | 125.9 | 
| C_R2 | 788629 | 788629 | 120697500  | 125.8 | 
| D_R1 | 804650 | 804650 | 120697500 | 150 | 
| D_R2 | 804650 | 804650 | 120697500 | 150 | 


## Step 3: Alignment (bwa-mem2 + samtools)

I find it easier to ``nano`` a script file ``bwa_mem.sh`` and insert the code below. 
Run via ``bash bwa_mem.sh``

```bash
# Index genome if needed

GENOME="sacCer3.fa"

## BWA-mem2

for R1 in fastp_output/*_R1.trimmed.fastq.gz
do
    # Get filename only
    R1_FILENAME="${R1##*/}"

    # Remove _R1.trimmed.fastq.gz to get sample name
    SAMPLE="${R1_FILENAME%_R1.trimmed.fastq.gz}"

    # Find corresponding R2
    R2="fastp_output/${SAMPLE}_R2.trimmed.fastq.gz"

    echo "Processing sample: $SAMPLE"
    echo "R1: $R1"
    echo "R2: $R2"

    if [ ! -f "$R2" ]; then
        echo "ERROR: R2 file not found: $R2"
        continue
    fi

    bwa-mem2 mem \
        -t 2 \
        "$GENOME" \
        "$R1" \
        "$R2" \
    | samtools sort \
        -@ 2 \
        -o "bwa_output/${SAMPLE}.sorted.bam" \
        -

    samtools index "bwa_output/${SAMPLE}.sorted.bam"

done


## BAM statistics

for bamfile in bwa_output/*.sorted.bam
do
    SAMPLE=$(basename "$bamfile" .sorted.bam)

    echo "Generating statistics for: $SAMPLE"

    samtools stats \
        -@ 2 \
        "$bamfile" \
        > "bwa_output/${SAMPLE}.stats.txt"

    samtools flagstat \
        -@ 2 \
        "$bamfile" \
        > "bwa_output/${SAMPLE}.flagstat.txt"

    samtools coverage \
        "$bamfile" \
        > "bwa_output/${SAMPLE}.coverage.txt"

done


## MultiQC

multiqc bwa_output -o bwa_output

mv bwa_output/multiqc_report.html bwa_output/multiqc_report_bwamem.html
```


### Results
MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bwa_output/multiqc_report_bwamem.html`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | 100 | 100 | 20.0x |
| B | 100 | 100 | 4.0x |
| C | 100 | 100 | 16.4x |
| D | 100 | 100 | 19.1x |

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

Comments 

```bash
GENOME="sacCer3.fa"
VCF_PREFIX="sacCer3"

echo "BAM files:"
ls -lh bwa_output/*.sorted.bam


bcftools mpileup \
    -Ou \
    -f "$GENOME" \
    -q 20 \
    -Q 20 \
    -a FORMAT/DP,FORMAT/AD,FORMAT/SP \
    bwa_output/*.sorted.bam \
| bcftools call \
    -m \
    -v \
    --ploidy 2 \
    -Ob \
    -o "bcftools_output/${VCF_PREFIX}.raw.vcf.gz"

#Use if keeping indels
#bcftools norm \
#    -f "$GENOME" \
#    -m -any \
#    "bcftools_output/${VCF_PREFIX}.raw.vcf.gz" \
#    -Oz \
#    -o "bcftools_output/normalized/${VCF_PREFIX}.norm.vcf.gz"



```


## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stingent filtering.

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

```bash
VCF_PREFIX="sacCer3"
INPUT_VCF="bcftools_output/${VCF_PREFIX}.raw.vcf.gz"

# Gentle Filtering

bcftools filter \
    -e 'QUAL < 20 || INFO/DP < 5' \
    -s LOWQUAL \
    -Oz \
    -o "bcftools_output/filtered/${VCF_PREFIX}_gentle.filtered.vcf.gz" \
    "$INPUT_VCF"

# Keep only variants that PASS the filter
bcftools view \
    -f PASS \
    -Oz \
    -o "bcftools_output/filtered/${VCF_PREFIX}_gentle.PASS.vcf.gz" \
    "bcftools_output/filtered/${VCF_PREFIX}_gentle.filtered.vcf.gz"

bcftools index \
    "bcftools_output/filtered/${VCF_PREFIX}_gentle.PASS.vcf.gz"

# Stats
bcftools stats \
    "bcftools_output/filtered/${VCF_PREFIX}_gentle.PASS.vcf.gz" \
    > "bcftools_output/filtered/${VCF_PREFIX}_gentle.PASS.stats.txt"

# Stringent Filtering

bcftools filter \
    -e 'QUAL < 30 || INFO/DP < 10 || INFO/MQ < 40' \
    -s LOWQUAL \
    -Oz \
    -o "bcftools_output/filtered/${VCF_PREFIX}_stringent.filtered.vcf.gz" \
    "$INPUT_VCF"

# Keep only variants that PASS the filter
bcftools view \
    -f PASS \
    -Oz \
    -o "bcftools_output/filtered/${VCF_PREFIX}_stringent.PASS.vcf.gz" \
    "bcftools_output/filtered/${VCF_PREFIX}_stringent.filtered.vcf.gz"

bcftools index \
    "bcftools_output/filtered/${VCF_PREFIX}_stringent.PASS.vcf.gz"

# Stats
bcftools stats \
    "bcftools_output/filtered/${VCF_PREFIX}_stringent.PASS.vcf.gz" \
    > "bcftools_output/filtered/${VCF_PREFIX}_stringent.PASS.stats.txt"
```

### Results

bcftools stats report path and name for lenient filtering: `/lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bcftools_output/filtered`

bcftools stats report path and name: for stringent filtering: `/lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bcftools_output/filtered`

| VCF | number of SNPs |
| --- | --- |
| raw | 5038 | 
| gentle | 4868 |
| stringent | 4784 | 


## Step 6: Evaluation Against the Truth Set

### Commands

Link to the provided evaluate_snps_v4.py and truth_snps.vcf. Find the precision, recall and F1 for gently filtered and stringently filtered SNP sets.
```bash
ln -s /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py
ln -s /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf
```

Example of how to run evaluate_snps_v4.py:

```bash
#Gentle filtering check
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls /lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bcftools_output/filtered/sacCer3_gentle.PASS.vcf.gz \
    --all-samples --tag strict --outdir gentle_SNP_check

#Stringet filtering check
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls /lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bcftools_output/filtered/sacCer3_stringent.PASS.vcf.gz \
    --all-samples --tag strict --outdir stringnet_SNP_check

#Unfiltered check
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls /lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bcftools_output/sacCer3.raw.vcf.gz \
    --all-samples --tag strict --outdir unfiltered_SNP_check
```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | unfiltered | 4867 | 1 | 133 | 0.9998 | 0.9734 | 0.9864 |
| A | gentle | 4860 | 0 | 140 | 1.00| 0.972 | 0.9858 |
| A | strict | 4781 | 0 | 219 | 1.00 | 0.9562 | 0.9776 |
| B | unfiltered | 4398 | 31 | 602 | 0.993 | 0.8796 | 0.9329 |
| B | gentle | 4396 | 0 | 604 | 1.00 | 0.8792 | 0.9357 |
| B | strict | 4340 | 0 | 660 | 1.00 | 0.8680 | 0.9293 |
| C | unfiltered | 4866 | 3 | 134 | 0.994 | 0.9732 | 0.9861 |
| C | gentle | 4862 | 0 | 138 | 1.00 | 0.9724 | 0.986 |
| C | strict | 4782 | 0 | 218 | 1.00 | 0.9564 | 0.9777 |
| D | unfiltered | 4822 | 134 | 178 | 0.973 | 0.9644 | 0.9687 |
| D | gentle | 4818 | 3 | 182 | 0.9994 | 0.9636 | 0.9812 |
| D | strict | 4748 | 0 | 252 | 1.00 | 0.9496 | 0.9741 |

## Directory structure

From `Data` that holds all my analysis, here is the directory structure (output of: `tree .`):

```
.
├── bcftools_output
│   ├── filtered
│   │   ├── sacCer3_gentle.filtered.vcf.gz
│   │   ├── sacCer3_gentle.PASS.stats.txt
│   │   ├── sacCer3_gentle.PASS.vcf.gz
│   │   ├── sacCer3_gentle.PASS.vcf.gz.csi
│   │   ├── sacCer3_stringent.filtered.vcf.gz
│   │   ├── sacCer3_stringent.PASS.stats.txt
│   │   ├── sacCer3_stringent.PASS.vcf.gz
│   │   └── sacCer3_stringent.PASS.vcf.gz.csi
│   ├── sacCer3.raw.stats.txt
│   └── sacCer3.raw.vcf.gz
├── bwa_mem.sh
├── bwa_output
│   ├── multiqc_data
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc_samtools_coverage.txt
│   │   ├── multiqc_samtools_flagstat.txt
│   │   ├── multiqc_samtools_stats.txt
│   │   ├── multiqc_software_versions.txt
│   │   ├── multiqc_sources.txt
│   │   ├── samtools_alignment_plot.txt
│   │   ├── samtools-coverage_Bases.txt
│   │   ├── samtools-coverage_BQ.txt
│   │   ├── samtools-coverage_Coverage.txt
│   │   ├── samtools-coverage_Mean_depth.txt
│   │   ├── samtools-coverage_MQ.txt
│   │   ├── samtools-coverage_Reads.txt
│   │   ├── samtools-coverage-table.txt
│   │   ├── samtools-flagstat-dp.txt
│   │   └── samtools-stats-dp.txt
│   ├── multiqc_report_bwamem.html
│   ├── Sample_A.coverage.txt
│   ├── Sample_A.flagstat.txt
│   ├── Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai
│   ├── Sample_A.stats.txt
│   ├── Sample_B.coverage.txt
│   ├── Sample_B.flagstat.txt
│   ├── Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai
│   ├── Sample_B.stats.txt
│   ├── Sample_C.coverage.txt
│   ├── Sample_C.flagstat.txt
│   ├── Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai
│   ├── Sample_C.stats.txt
│   ├── Sample_D.coverage.txt
│   ├── Sample_D.flagstat.txt
│   ├── Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai
│   └── Sample_D.stats.txt
├── evaluate_snps_v4.py -> /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py
├── fastp_output
│   ├── multiqc_data
│   │   ├── fastp_filtered_reads_plot.txt
│   │   ├── fastp-insert-size-plot.txt
│   │   ├── fastp-seq-content-gc-plot_Read_1_After_filtering.txt
│   │   ├── fastp-seq-content-gc-plot_Read_1_Before_filtering.txt
│   │   ├── fastp-seq-content-gc-plot_Read_2_After_filtering.txt
│   │   ├── fastp-seq-content-gc-plot_Read_2_Before_filtering.txt
│   │   ├── fastp-seq-content-n-plot_Read_1_After_filtering.txt
│   │   ├── fastp-seq-content-n-plot_Read_1_Before_filtering.txt
│   │   ├── fastp-seq-content-n-plot_Read_2_After_filtering.txt
│   │   ├── fastp-seq-content-n-plot_Read_2_Before_filtering.txt
│   │   ├── fastp-seq-quality-plot_Read_1_After_filtering.txt
│   │   ├── fastp-seq-quality-plot_Read_1_Before_filtering.txt
│   │   ├── fastp-seq-quality-plot_Read_2_After_filtering.txt
│   │   ├── fastp-seq-quality-plot_Read_2_Before_filtering.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_fastp.txt
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc_software_versions.txt
│   │   └── multiqc_sources.txt
│   ├── multiqc_report_fastp.html
│   ├── Sample_A_R1.fastp.html
│   ├── Sample_A_R1.fastp.json
│   ├── Sample_A_R1.trimmed.fastq.gz
│   ├── Sample_A_R2.trimmed.fastq.gz
│   ├── Sample_B_R1.fastp.html
│   ├── Sample_B_R1.fastp.json
│   ├── Sample_B_R1.trimmed.fastq.gz
│   ├── Sample_B_R2.trimmed.fastq.gz
│   ├── Sample_C_R1.fastp.html
│   ├── Sample_C_R1.fastp.json
│   ├── Sample_C_R1.trimmed.fastq.gz
│   ├── Sample_C_R2.trimmed.fastq.gz
│   ├── Sample_D_R1.fastp.html
│   ├── Sample_D_R1.fastp.json
│   ├── Sample_D_R1.trimmed.fastq.gz
│   └── Sample_D_R2.trimmed.fastq.gz
├── fastqc_output
│   ├── multiqc_data
│   │   ├── fastqc_adapter_content_plot.txt
│   │   ├── fastqc_overrepresented_sequences_plot.txt
│   │   ├── fastqc_per_base_n_content_plot.txt
│   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   ├── fastqc_sequence_counts_plot.txt
│   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   ├── fastqc-status-check-heatmap.txt
│   │   ├── fastqc_top_overrepresented_sequences_table.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_fastqc.txt
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc_software_versions.txt
│   │   └── multiqc_sources.txt
│   ├── multiqc_report_fastqc.html
│   ├── Sample_A_R1_fastqc.html
│   ├── Sample_A_R1_fastqc.zip
│   ├── Sample_A_R2_fastqc.html
│   ├── Sample_A_R2_fastqc.zip
│   ├── Sample_B_R1_fastqc.html
│   ├── Sample_B_R1_fastqc.zip
│   ├── Sample_B_R2_fastqc.html
│   ├── Sample_B_R2_fastqc.zip
│   ├── Sample_C_R1_fastqc.html
│   ├── Sample_C_R1_fastqc.zip
│   ├── Sample_C_R2_fastqc.html
│   ├── Sample_C_R2_fastqc.zip
│   ├── Sample_D_R1_fastqc.html
│   ├── Sample_D_R1_fastqc.zip
│   ├── Sample_D_R2_fastqc.html
│   └── Sample_D_R2_fastqc.zip
├── filtering_stats.sh
├── gentle_SNP_check
│   ├── Sample_A_strict_false_negatives.tsv
│   ├── Sample_A_strict_false_positives.tsv
│   ├── Sample_A_strict_genotype_confusion.tsv
│   ├── Sample_B_strict_false_negatives.tsv
│   ├── Sample_B_strict_false_positives.tsv
│   ├── Sample_B_strict_genotype_confusion.tsv
│   ├── Sample_C_strict_false_negatives.tsv
│   ├── Sample_C_strict_false_positives.tsv
│   ├── Sample_C_strict_genotype_confusion.tsv
│   ├── Sample_D_strict_false_negatives.tsv
│   ├── Sample_D_strict_false_positives.tsv
│   ├── Sample_D_strict_genotype_confusion.tsv
│   └── summary_all_runs.tsv
├── sacCer3.fa -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa
├── sacCer3.fa.0123
├── sacCer3.fa.amb
├── sacCer3.fa.ann
├── sacCer3.fa.bwt.2bit.64
├── sacCer3.fa.fai
├── sacCer3.fa.pac
├── Sample_A_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R1.fastq.gz
├── Sample_A_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_A_R2.fastq.gz
├── Sample_B_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R1.fastq.gz
├── Sample_B_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_B_R2.fastq.gz
├── Sample_C_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R1.fastq.gz
├── Sample_C_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_C_R2.fastq.gz
├── Sample_D_R1.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R1.fastq.gz
├── Sample_D_R2.fastq.gz -> /lustre/isaac24/proj/UTK0505/test2/reads/Sample_D_R2.fastq.gz
├── stringnet_SNP_check
│   ├── Sample_A_strict_false_negatives.tsv
│   ├── Sample_A_strict_false_positives.tsv
│   ├── Sample_A_strict_genotype_confusion.tsv
│   ├── Sample_B_strict_false_negatives.tsv
│   ├── Sample_B_strict_false_positives.tsv
│   ├── Sample_B_strict_genotype_confusion.tsv
│   ├── Sample_C_strict_false_negatives.tsv
│   ├── Sample_C_strict_false_positives.tsv
│   ├── Sample_C_strict_genotype_confusion.tsv
│   ├── Sample_D_strict_false_negatives.tsv
│   ├── Sample_D_strict_false_positives.tsv
│   ├── Sample_D_strict_genotype_confusion.tsv
│   └── summary_all_runs.tsv
├── truth_snps.vcf -> /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf
├── unfiltered_SNP_chec
│   ├── Sample_A_strict_false_negatives.tsv
│   ├── Sample_A_strict_false_positives.tsv
│   ├── Sample_A_strict_genotype_confusion.tsv
│   ├── Sample_B_strict_false_negatives.tsv
│   ├── Sample_B_strict_false_positives.tsv
│   ├── Sample_B_strict_genotype_confusion.tsv
│   ├── Sample_C_strict_false_negatives.tsv
│   ├── Sample_C_strict_false_positives.tsv
│   ├── Sample_C_strict_genotype_confusion.tsv
│   ├── Sample_D_strict_false_negatives.tsv
│   ├── Sample_D_strict_false_positives.tsv
│   ├── Sample_D_strict_genotype_confusion.tsv
│   └── summary_all_runs.tsv
├── unfiltered_SNP_check
└── variant_calling.sh

12 directories, 182 files
```



## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> Explain how parameters "-q" and "-Q" can influence variant calling results?

The -q and -Q parameters influence variant calling by filtering sequencing data based on quality. The -q parameter sets a minimum mapping quality threshold, which measures how confidently a sequencing read is aligned to the correct location in the reference genome. Increasing this threshold can reduce false positives caused by incorrectly mapped reads, but it may also increase false negatives by removing reads that support genuine variants. 
In contrast, the -Q parameter sets a minimum base quality threshold, which measures how confidently an individual nucleotide was identified during sequencing. Increasing this threshold should reduce false positives caused by sequencing errors, but it may also increase false negatives by filtering out low-quality bases that support real SNPs. 
Although increasing the -Q threshold is expected to remove low-quality bases and potentially reduce false-positive SNP calls, the run using -Q 1 produced fewer false positives than the run using -Q 20. This suggests that the stricter base-quality threshold may have removed useful supporting evidence.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

The four samples differed in both read count and read quality, which can affect the accuracy and reliability of SNP calling. Samples A and D each had approximately 804,650 reads per sequencing direction (R1 and R2), while sample C had approximately 788,629 reads per direction. Sample B had the lowest read count, with only 160,930 reads per direction, approximately one-fifth the number of reads in the other samples. 
Read quality also varied: sample A had no reported quality issues, sample B was flagged for low coverage, sample C had poly-G sequences, and sample D had low-quality reads. These differences matter because read count influences sequencing depth, or how many reads cover a particular genomic position. Higher sequencing depth provides more evidence to distinguish true variants from sequencing errors, while low depth makes SNP calls less reliable and increases the likelihood of missing true variants. Read quality matters because errors in base identification or sequencing artifacts can produce false-positive SNPs. For example, sample C's poly-G sequences could introduce technical artifacts, while sample D's low-quality reads could increase incorrect base calls. Although all four samples had 100% mapped reads and 100% properly paired reads, their mean sequencing depths differed: sample A had 20.0× coverage, sample B had 4.0×, sample C had 16.4×, and sample D had 19.1×. Therefore, successful alignment does not necessarily mean that every SNP call is reliable. Both adequate sequencing depth and high-quality reads are necessary to identify true genetic variation accurately.

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives. 

Filtering SNP calls improves reliability by removing variants that do not meet quality thresholds, reducing false positives caused by sequencing errors, insufficient read depth, or uncertain mapping. However, filtering can also remove actual variants, increasing false negatives and reducing SNP recall. The results demonstrate this, because before filtering, sample A had 4,867 true positives, only one false positive, and 133 false negatives, producing a precision of 0.9998, recall of 0.9734, and F1 score of 0.9864. Sample C had similarly strong results, with 4,866 true positives, three false positives, and 134 false negatives. In contrast, sample D had 134 false positives, the highest of all four samples, consistent with its initial low-quality-read warning. Sample B had 31 false positives and 602 false negatives, reflecting the difficulty of accurately identifying variants at its much lower sequencing depth of 4.0×. After stringent filtering, all four samples had zero false positives and a precision of 1.00. However, the number of false negatives increased to 219 for sample A, 660 for sample B, 218 for sample C, and 252 for sample D. These results indicate that stringent filtering eliminated false-positive calls but also discarded true variants. The improvement in sample D's F1 score suggests that filtering was particularly beneficial for a sample with substantial read-quality problems, whereas samples A and C already had high precision and recall before filtering. Sample B remained the most challenging because its low coverage contributed to many missed variants, and stringent filtering increased its false negatives further. Filtering is a good idea when sequencing errors or uncertain variant calls threaten the reliability of downstream analyses, especially when false positives could lead to incorrect conclusions. However, overly stringent filtering can cause more problem when trying to detect rare variants or analyzing low-coverage samples because genuine SNPs may fail to meet the thresholds. The best filtering strategy therefore depends on the research and the quality of the sequencing data. Stringent filtering is appropriate when minimizing false positives is the priority, while more permissive filtering may be preferable when retaining true variants is more important, provided that the remaining calls are carefully evaluated.

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.
<img width="1440" height="771" alt="False negative 1 Sample D" src="https://github.com/user-attachments/assets/d4d0567b-173c-4f7c-a8c0-ccd4d224d604" />
Bcftools did not make a call at this position when there is a SNP variation with 9 reads (69%) support the alternative allele T and 4 reads (31%) support C.
<img width="1440" height="771" alt="False negative 2 Sample D" src="https://github.com/user-attachments/assets/b1f00974-6b94-4a84-923a-111895859c2a" />
Bcftools did not make a call at this position where SNP variation can be seen with 15 reads (88%) supporting G and 2 reads (12%) supporting A. Although the truth dataset indicates that the sample should be homozygous for A, most observed reads support the reference allele A which is most likely do to mis-aligned reads.
<img width="1440" height="771" alt="False positive 1 Sample D" src="https://github.com/user-attachments/assets/fcc91c7b-35db-4166-8831-209daef8c758" />
This call is likely a false positive because the alternate base does not appear consistently supported across the reads in the pileup and the reads do not fully cover this region, suggesting a sequencing or alignment artifact rather than a true variant.
<img width="1440" height="771" alt="False positive 2 Sample D" src="https://github.com/user-attachments/assets/45bb23f8-04e8-476f-8105-c8124ce8a161" />
The SNP is likely a false positive because only 3 of 18 reads (17%) support C, while 15 (83%) support G. With such weak support, the C reads may reflect sequencing or alignment errors rather than a true variant.

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used: Claude Opus 5

Date generated: 9/11/2026

Exact prompt: Write a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired FASTQ and ending at a filtered VCF. Provide the output as a txt file

Minimum one paragraph each.

> Three things it got right.
The script starts by creating an environment and installing the needed packages and dependencies, which I feel is very helpful because it is easy to miss those things. It accounts for haploidy. It explicitly sets ploidy to 1 in the GATK calling steps and explains why default diploid assumptions can produce misleading heterozygous calls for a haploid fungus. It includes quality checks before and after variant calling. It checks read quality, alignment and coverage, and recommends flagging samples that do not meet specified read-survival, duplication, or coverage criteria. 

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.
"Haploid-specific allele-fraction purge" The script uses bcftools +setGT based on allele depths and a 0.90 threshold. The script itself says the threshold may remove true signal in mixed or hybrid samples, but I would want to test how that affects false positives and negatives. It also includes two programs for variant calling, both gatk and bcftools. I do not believe this is necessary since we feel comfortable using bcftools alone for a fungal genome. It also has A LOT of filtering steps that I feel can be condensed into one.

> How specifically would you assess the results of this pipeline for accuracy?
Thankfully or unthankfully this script has a lot of analysis steps with output files so I can review the FastQC/MultiQC, inspect the VCF summary statistics, per-sample counts, and genotype depth and quality. As well as view it manually in IGV to check for calls in repeats or other hard-to-map regions.

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?
This lab taught me that not all this code is necessary, especially the crazy amount of "hard" filtering. Starting with a more simple code is usually the right way and adjusting for each organism when needed. 

> What is the value of learning about a computational genomics task before using AI for it — or is there none?
Understanding the basic principles allows you to recognize errors and be able to fix them, as well as, evaluate results, and determine whether AI-generated commands and explanations are accurate. Learning the underlying concepts makes troubleshooting more efficient because you can ask more specific questions and evaluate potential solutions. I think we don't necessarily want to become independent of AI but to use it as a computational assistant while being able to correctly judge that the results are accurate and support valid biological conclusions.
