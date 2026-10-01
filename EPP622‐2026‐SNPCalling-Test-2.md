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

| Sample | Total reads | Quality issues? | Average Genome Coverage |
| --- | --- | --- | --- |
| A | \- | \- | \- |
| B | \- | \- | \- |
| C | \- | \- | \- |
| D | \- | \- | \- |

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

| Sample | Reads before | Reads after | Mean length before | Mean length after | Average Genome Coverage After |
| --- | --- | --- | --- | --- | --- |
| A | \- | \- | \- | \- | \- |
| B | \- | \- | \- | \- | \- |
| C | \- | \- | \- | \- | \- |
| D | \- | \- | \- | \- | \- |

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
MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/fastp_output/multiqc_report_bwamem.html`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | \- | \- | \- |
| B | \- | \- | \- |
| C | \- | \- | \- |
| D | \- | \- | \- |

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

### Results
bcftools stats report path and name: `_______`

| Sample | Raw records | SNP records | Indel records | Multiallelic records |
| --- | --- | --- | --- | --- |
| A | \- | \- | \- | \- |
| B | \- | \- | \- | \- |
| C | \- | \- | \- | \- |
| D | \- | \- | \- | \- |

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stingent filtering.

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

```bash
# Gentle Filtering
INPUT_VCF="bcftools_output/sacCer3.raw.vcf.gz"
VCF_PREFIX="sacCer3"

bcftools filter \
    -e 'QUAL < 20 || INFO/DP < 5' \
    -s LOWQUAL \
    -Oz \
    -o "bcftools_output/filtered/${VCF_PREFIX}_gentle.filtered.vcf.gz" \
    "INPUT_VCF"
# Stringent Filtering
bcftools filter \
    -e 'QUAL < 30 || INFO/DP < 10 || INFO/MQ < 40' \
    -s LOWQUAL \
    -Oz \
    -o "bcftools_output/filtered/${VCF_PREFIX}_stringent.filtered.vcf.gz" \
    "INPUT_VCF"
```

```bash
# Gentle
bcftools stats \
    "bcftools_output/filtered/${VCF_PREFIX}_gentle.filtered.vcf.gz" \
    > "bcftools_output/filtered/${VCF_PREFIX}_gentle.filtered.stats.txt"
#Stringent
bcftools stats \
    "bcftools_output/filtered/${VCF_PREFIX}_stringent.filtered.vcf.gz" \
    > "bcftools_output/filtered/${VCF_PREFIX}_stringent.filtered.stats.txt"
```

### Results

bcftools stats report path and name for lenient filtering: `/lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bcftools_output/filtered`

bcftools stats report path and name: for stringent filtering: `/lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bcftools_output/filtered`

| Sample | SNP records raw | SNP records gentle | SNP records stringent |
| --- | --- | --- | --- |
| A | \- | \- | \- |
| B | \- | \- | \- |
| C | \- | \- | \- |
| D | \- | \- | \- |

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
    --truth truth_snps.vcf --calls /lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bcftools_output/filtered/sacCer3_gentle.filtered.vcf.gz \
    --all-samples --tag strict --SNP_check SNP_check

#Stringet filtering check
python3 evaluate_snps_v4.py \
    --truth truth_snps.vcf --calls /lustre/isaac24/proj/UTK0505/lcoope33/Test2/Data/bcftools_output/filtered/sacCer3_stringnet.filtered.vcf.gz \
    --all-samples --tag strict --SNP_check SNP_check
```

## Directory structure

From `this folder` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```
#output of tree command:
```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | unfiltered | \- | \- | \- | \- | \- | \- |
| A | gentle | \- | \- | \- | \- | \- | \- |
| A | strict | \- | \- | \- | \- | \- | \- |
| B | unfiltered | \- | \- | \- | \- | \- | \- |
| B | gentle | \- | \- | \- | \- | \- | \- |
| B | strict | \- | \- | \- | \- | \- | \- |
| C | unfiltered | \- | \- | \- | \- | \- | \- |
| C | gentle | \- | \- | \- | \- | \- | \- |
| C | strict | \- | \- | \- | \- | \- | \- |
| D | unfiltered | \- | \- | \- | \- | \- | \- |
| D | gentle | \- | \- | \- | \- | \- | \- |
| D | strict | \- | \- | \- | \- | \- | \- |

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives. 

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used:

Date generated:

Exact prompt:

Minimum one paragraph each.

> Three things it got right.

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.

> How specifically would you assess the results of this pipeline for accuracy?

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?

> What is the value of learning about a computational genomics task before using AI for it — or is there none?
