Welcome to the EPP622-2026-SNPCalling wiki!

# Lab Notebook Wiki

Your Name: - Nandiny Ghosh

Server: - ISAAC

Repository URL: - https://github.com/Ngo06/EPP622-2026-SNPCalling/

## Setup

Create directory and symbolically link provided files.

### Commands

```bash
cd /lustre/isaac24/proj/UTK0505/nghosh2
mkdir test2
cd test2/
mkdir reads
cd reads/
cp /lustre/isaac24/proj/UTK0505/test2/reads/ .
```
The files can be copied to desired folder which I did for the first folder. But they can be symbolically linked also.

```bash
ln -s /lustre/isaac24/proj/UTK0505/test2/reads/*gz
```

## Step 1: Quality Control (FastQC + MultiQC)

### Commands

Running Quality check on the read files with fastqc
```
mkdir fastqc_output
module load fastqc
cd reads/
for file in *fastq.gz; 
do     
    fastqc -t 2 "$file" -o /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastqc_output; 
done
```
Running Multiqc to generate a compiled report
```
conda activate snps
module avail multiqc
which multiqc
multiqc .
```
Secure copy the files in computer after getting to the appropriate folder in local computer
```
scp nghosh2@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/nghosh2/test2/fastqc_output/multiqc_report.html .

```
MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.

### Results

MultiQC report path and name: `lustre/isaac24/proj/UTK0505/nghosh2/test2/fastqc_output/multiqc_report.html`

One sample has adapter and polyG issues, one sample has low quality, one sample has low coverage, and one is problem free. Label each sample below with its quality issues.
For each sample, report R1 + R2.

| Sample | Total reads | Total bases | Quality issues? |
| --- | --- | --- | --- |
| A | 1609300 | 241395000| Problem free |
| B | 321860 | 48279000 | Low coverage|
| C | 1609300 | 241395000 | Adapter and polyG issues|
| D | 1609300 | 2413950000 | low quality |

## Step 2: Read Trimming and Filtering (fastp)

WARNING: Because these reads are simulated, fastp fails to identify that they need poly-G tail trimming. Turn that on with a flag.

ADVICE: Its easier to compare the reads pre and post trimming if you run multiqc on the results of fastqc of the trimmed files (and do not use the .json files from fastp).

Ran fastp without poly-G tail triming and on .json files. Will run again following the instructions.
### Commands

Running fastp to do read trimming

```
mkdir fastp
cd fastp
ln -s ../reads/*gz .
ls -l
```

```
for R1 in *_R1.fastq.gz; 
do     
        basename=$(echo "$R1" | sed 's/_R1.fastq.gz//');     
        echo $R1;    
        echo $basename;      
        fastp   --in1 ${basename}_R1.fastq.gz        
                --out1 ${basename}_R1.trimmed.fastq.gz        
                --in2 ${basename}_R2.fastq.gz       
                --out2 ${basename}_R2.trimmed.fastq.gz       
                --detect_adapter_for_pe         
                --thread 2         
                --json ${basename}.fastp.json        
                --html ${basename}.fastp.html; 
 done
```
```
multiqc .
```
MultiQC gives a rounded number for total reads and does not report total bases per sample. To find out those numbers use this:

```
for f in *.fastq.gz; do
  echo -ne "$f\t"
  zcat "$f" | awk 'NR%4==2{r++; b+=length($0)} END{printf "%d\t%d\t%.1f\n", r, b, b/r}'
done | column -t
```

This gives the total reads, then the total bases, then the average read length for each file.

Better way following the instructions as we had polyG issue in one sample
```
for R1 in *_R1.fastq.gz;
do
    basename=$(echo "$R1" | sed 's/_R1.fastq.gz//')
    echo $R1
    echo $basename

    fastp \
        --in1 ${basename}_R1.fastq.gz \
        --out1 ${basename}_R1.trimmed.fastq.gz \
        --in2 ${basename}_R2.fastq.gz \
        --out2 ${basename}_R2.trimmed.fastq.gz \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --thread 2 \
        --json ${basename}.fastp.json \
        --html ${basename}.fastp.html
done
```
make a new directory and move the trimmed files to that to run multiqc on them
```
mkdir new_trimmed
cd new_trimmed/
cd ..
mv *.trimmed.fastq.gz new_trimmed/
cd new_trimmed/
for file in *trimmed.fastq.gz; 
do     
    fastqc -t 2 "$file" -o /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed; 
done
multiqc .
```
### Results

MultiQC report path and name: `lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/json/multiqc_report.html` (before adding polyG trimming)

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/multiqc_report.html` (after polyG trimming)

For each sample, report R1 + R2. Use the reference genome size above to calculate coverage.

| Sample | Reads before | Reads after | Mean length before | Mean length after |
| --- | --- | --- | --- | --- |
| A | 1609300 | 1609300 | 150 | 150 |
| B | 321860 | 321860 | 150 | 150 |
| C | 1609300 | 1577258 | 150 | 125.9 |
| D | 1609300 | 1609300 | 150 | 150 |

## Step 3: Alignment (bwa-mem2 + samtools)

### Commands
Setup and indexing reference genome to do bwa-mem2

```
mkdir bwamem2
cd bwamem2/
ln -s /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa
which bwa-mem2
bwa-mem2 index sacCer3.fa
```
Linking the trimmed files and aligning them to reference genome with bwa-mem2

```
ln -s /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/*.trimmed.fastq.gz .

for R1 in *_R1.trimmed.fastq.gz
do
    R2="${R1/_R1/_R2}"

    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_R1.trimmed.fastq.gz}"

    echo "$R1"
    echo "$R2"
    echo "$SAMPLE"

    bwa-mem2 mem \
        sacCer3.fa \
        -t 2 \
	$R1 \
	$R2 \
      | samtools sort \
        -@ 2 \
        -o $SAMPLE.sorted.bam \
        -

    samtools index "$SAMPLE.sorted.bam"

done
```
generating statistics, alignment summaries and coverage

```
for bamfile in *bam
do
    # The ${VAR%pattern} syntax removes "pattern" from the END of the value.
    SAMPLE=${bamfile%.sorted.bam}
    echo $SAMPLE

    samtools stats -@ 2 $bamfile > $SAMPLE.stats.txt
    samtools flagstat -@ 2 $bamfile > $SAMPLE.flagstat.txt
    samtools coverage $bamfile > $SAMPLE.coverage.txt

done
```

### Results

MultiQC report path and name: `/lustre/isaac24/proj/UTK0505/nghosh2/test2/bwamem2/multiqc_report.html`

| Sample | % mapped | % properly paired | Mean depth |
| --- | --- | --- | --- |
| A | %100 | %100 | 20.00X |
| B | %100 | %100 | 4.00X |
| C | %100 | %100 | 16.44X |
| D | %100 | %100 | 19.13X |

To get one single mean depth for each sample, I used the following code taking help from AI, as I got confused here

```
for sample in A B C D
do
    echo -n "Sample_$sample: "
    awk 'NR>1 {sum += $7 * ($3-$2+1); total += ($3-$2+1)} END {printf "%.2f X\n", sum/total}' Sample_${sample}.coverage.txt
done
```

## Step 4: Variant Calling (bcftools mpileup + call)

### Commands

Installing bcftools and Setting up
```
conda install bioconda::bcftools
mkdir bcftools
cd bcftools/
ln -s ../bwamem2/*.sorted.bam .
ln -s ../bwamem2/*.sorted.bam.bai .
```
mpileup and call using bcftools

```
for SAMPLE in Sample_A Sample_B Sample_C Sample_D
do
    bcftools mpileup \
      -f ../bwamem2/sacCer3.fa \
      -a AD,ADF,ADR,DP,SP \
      -q 5 \
      -d 250 \
      -Ou \
      -o ${SAMPLE}.pileup.bcf \
      ${SAMPLE}.sorted.bam

    bcftools index ${SAMPLE}.pileup.bcf

    bcftools view -r Chr1:10000-200000 ${SAMPLE}.pileup.bcf | tail

    bcftools call \
      -m \
      -v \
      -Ob \
      -o ${SAMPLE}.raw.bcf \
      ${SAMPLE}.pileup.bcf

    bcftools index ${SAMPLE}.raw.bcf

    bcftools view -r Chr1:10000-200000 ${SAMPLE}.raw.bcf | tail

    bcftools stats ${SAMPLE}.raw.bcf > ${SAMPLE}.raw.stats.txt

done
```

### Results

bcftools stats report path and name: `/lustre/isaac24/proj/UTK0505/nghosh2/test2/bcftools/multiqc_report.html`

## Step 5: Filtering (bcftools filter)

### Commands

I am going to try a gentle filtering and more stingent filtering. (WARNING: These are different filters than what we have seen in class.)

Gentle: exclude variants with a QUAL less than 20 or less than 5 total read depth across all samples.

Stringent: exclude variants with a QUAL less than 30 or less than 10 total read depth across all samples or a site level mapping quality (root mean square) of less than 40

To measure across all samples, we need to do call all together. We will list the bam files first
```
ls ../bwamem2/*bam > bam_list.txt
```
Then calling together and gentle filtering

```
bcftools mpileup \
  -f ../bwamem2/sacCer3.fa \
  -a AD,ADF,ADR,DP,SP \
  -q 5 \
  -b bam_list.txt \
  -Ou | \
bcftools call \
  -m \
  -v \
  -Oz \
  -o All_Samples.raw.vcf.gz

bcftools stats All_Samples.raw.vcf.gz > All_Samples.raw.stats.txt

bcftools filter -i 'TYPE="snp" & QUAL>=20 & INFO/DP>=5' \
  -Oz \
  -o All_Samples.gentle.vcf.gz \
  All_Samples.raw.vcf.gz
```

stringent filtering
```
bcftools filter -i 'TYPE="snp" & QUAL>=30 & INFO/DP>=10 & INFO/MQ>=40' \
  -Oz \
  -o All_Samples.stringent.vcf.gz \
  All_Samples.raw.vcf.gz
```


bcftools stats on gentle
```
bcftools stats All_Samples.gentle.vcf.gz > All_Samples.gentle.stats.txt
```
bcftools stats on stringent
```
bcftools stats All_Samples.stringent.vcf.gz > All_Samples.stringent.stats.txt
```

### Results

bcftools stats report path and name for gentle filtering: `/lustre/isaac24/proj/UTK0505/nghosh2/test2/bcftools/All_Samples.gentle.stats.txt`

bcftools stats report path and name: for stringent filtering: `/lustre/isaac24/proj/UTK0505/nghosh2/test2/bcftools/All_Samples.stringent.stats.txt`

| VCF | number of SNPs |
| --- | --- |
| raw | 4920 |
| gentle | 4869 |
| stringent | 4774 |

## Step 6: Evaluation Against the Truth Set

### Commands

Link to the provided evaluate_snps_v4.py and truth_snps.vcf. Find the precision, recall and F1 for gently filtered and stringently filtered SNP sets.

linked evaluate_snps_v4.py and truth_snps.vcf to my working directory

```
ln -s /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py .
ln -s /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf .
```
Using these precision, recall and F1 for raw, gently filtered and stringently filtered were found.
```
python3 evaluate_snps_v4.py \
--truth truth_snps.vcf \
--calls All_Samples.gentle.vcf.gz \
--all-samples \
--tag gentle \
--outdir gentle_evaluation

```
```
python3 evaluate_snps_v4.py \
--truth truth_snps.vcf \
--calls All_Samples.stringent.vcf.gz \
--all-samples \
--tag stringent \
--outdir stringent_evaluation

```

```
python3 evaluate_snps_v4.py \
--truth truth_snps.vcf \
--calls All_Samples.raw.vcf.gz \
--all-samples \
--tag raw \
--outdir raw_evaluation
```

## Directory structure

From `this folder` that holds all my analysis, here is the directory structure (paste the output of: `tree .`):

```
.
├── bcftools
│   ├── --all-samples
│   ├── All_Samples.gentle.stats.txt
│   ├── All_Samples.gentle.vcf.gz
│   ├── All_Samples.raw.stats.txt
│   ├── All_Samples.raw.vcf.gz
│   ├── All_Samples.stringent.stats.txt
│   ├── All_Samples.stringent.vcf.gz
│   ├── bam_list.txt
│   ├── bcftools.sh
│   ├── --calls
│   ├── evaluate_snps_v4.py -> /lustre/isaac24/proj/UTK0505/test2/check/evaluate_snps_v4.py
│   ├── gentle_evaluation
│   │   ├── Sample_A_gentle_false_negatives.tsv
│   │   ├── Sample_A_gentle_false_positives.tsv
│   │   ├── Sample_A_gentle_genotype_confusion.tsv
│   │   ├── Sample_B_gentle_false_negatives.tsv
│   │   ├── Sample_B_gentle_false_positives.tsv
│   │   ├── Sample_B_gentle_genotype_confusion.tsv
│   │   ├── Sample_C_gentle_false_negatives.tsv
│   │   ├── Sample_C_gentle_false_positives.tsv
│   │   ├── Sample_C_gentle_genotype_confusion.tsv
│   │   ├── Sample_D_gentle_false_negatives.tsv
│   │   ├── Sample_D_gentle_false_positives.tsv
│   │   ├── Sample_D_gentle_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   ├── gentle_filtering.sh
│   ├── multiqc_data
│   │   ├── bcftools_stats_indel-lengths.txt
│   │   ├── bcftools-stats-subtypes.txt
│   │   ├── bcftools_stats_variant_depths.txt
│   │   ├── bcftools_stats_vqc_Count_Indels.txt
│   │   ├── bcftools_stats_vqc_Count_SNP.txt
│   │   ├── bcftools_stats_vqc_Count_Transitions.txt
│   │   ├── bcftools_stats_vqc_Count_Transversions.txt
│   │   ├── llms-full.txt
│   │   ├── multiqc_bcftools_stats.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_software_versions.txt
│   │   └── multiqc_sources.txt
│   ├── multiqc_report.html
│   ├── --outdir
│   ├── raw_evaluation
│   │   ├── Sample_A_raw_false_negatives.tsv
│   │   ├── Sample_A_raw_false_positives.tsv
│   │   ├── Sample_A_raw_genotype_confusion.tsv
│   │   ├── Sample_B_raw_false_negatives.tsv
│   │   ├── Sample_B_raw_false_positives.tsv
│   │   ├── Sample_B_raw_genotype_confusion.tsv
│   │   ├── Sample_C_raw_false_negatives.tsv
│   │   ├── Sample_C_raw_false_positives.tsv
│   │   ├── Sample_C_raw_genotype_confusion.tsv
│   │   ├── Sample_D_raw_false_negatives.tsv
│   │   ├── Sample_D_raw_false_positives.tsv
│   │   ├── Sample_D_raw_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   ├── Sample_A.filteredMQ40DP10.bcf
│   ├── Sample_A.filteredMQ40DP10Biallelic.stats.txt
│   ├── Sample_A.filteredMQ40DP10Biallelic.vcf.gz
│   ├── Sample_A.filteredMQ40DP10.stats.txt
│   ├── Sample_A.pileup.bcf
│   ├── Sample_A.pileup.bcf.csi
│   ├── Sample_A.raw.bcf
│   ├── Sample_A.raw.bcf.csi
│   ├── Sample_A.raw.stats.txt
│   ├── Sample_A.sorted.bam -> ../bwamem2/Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai -> ../bwamem2/Sample_A.sorted.bam.bai
│   ├── Sample_B.pileup.bcf
│   ├── Sample_B.pileup.bcf.csi
│   ├── Sample_B.raw.bcf
│   ├── Sample_B.raw.bcf.csi
│   ├── Sample_B.raw.stats.txt
│   ├── Sample_B.sorted.bam -> ../bwamem2/Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai -> ../bwamem2/Sample_B.sorted.bam.bai
│   ├── Sample_C.pileup.bcf
│   ├── Sample_C.pileup.bcf.csi
│   ├── Sample_C.raw.bcf
│   ├── Sample_C.raw.bcf.csi
│   ├── Sample_C.raw.stats.txt
│   ├── Sample_C.sorted.bam -> ../bwamem2/Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai -> ../bwamem2/Sample_C.sorted.bam.bai
│   ├── Sample_D.pileup.bcf
│   ├── Sample_D.pileup.bcf.csi
│   ├── Sample_D.raw.bcf
│   ├── Sample_D.raw.bcf.csi
│   ├── Sample_D.raw.stats.txt
│   ├── Sample_D.sorted.bam -> ../bwamem2/Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai -> ../bwamem2/Sample_D.sorted.bam.bai
│   ├── stringent_evaluation
│   │   ├── Sample_A_stringent_false_negatives.tsv
│   │   ├── Sample_A_stringent_false_positives.tsv
│   │   ├── Sample_A_stringent_genotype_confusion.tsv
│   │   ├── Sample_B_stringent_false_negatives.tsv
│   │   ├── Sample_B_stringent_false_positives.tsv
│   │   ├── Sample_B_stringent_genotype_confusion.tsv
│   │   ├── Sample_C_stringent_false_negatives.tsv
│   │   ├── Sample_C_stringent_false_positives.tsv
│   │   ├── Sample_C_stringent_genotype_confusion.tsv
│   │   ├── Sample_D_stringent_false_negatives.tsv
│   │   ├── Sample_D_stringent_false_positives.tsv
│   │   ├── Sample_D_stringent_genotype_confusion.tsv
│   │   └── summary_all_runs.tsv
│   ├── stringent_filtering.sh
│   ├── --tag
│   ├── --truth
│   └── truth_snps.vcf -> /lustre/isaac24/proj/UTK0505/test2/check/truth_snps.vcf
├── bwamem2
│   ├── bwamem2.sh
│   ├── multiqc_data
│   │   ├── llms-full.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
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
│   │   ├── samtools-flagstat-pct-table.txt
│   │   ├── samtools-flagstat-table.txt
│   │   ├── samtools_insert_size.txt
│   │   └── samtools-stats-dp.txt
│   ├── multiqc_report.html
│   ├── sacCer3.fa -> /lustre/isaac24/proj/UTK0505/test2/ref/sacCer3.fa
│   ├── sacCer3.fa.0123
│   ├── sacCer3.fa.amb
│   ├── sacCer3.fa.ann
│   ├── sacCer3.fa.bwt.2bit.64
│   ├── sacCer3.fa.fai
│   ├── sacCer3.fa.pac
│   ├── Sample_A.coverage.txt
│   ├── Sample_A.flagstat.txt
│   ├── Sample_A_R1.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/Sample_A_R1.trimmed.fastq.gz
│   ├── Sample_A_R2.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/Sample_A_R2.trimmed.fastq.gz
│   ├── Sample_A.sorted.bam
│   ├── Sample_A.sorted.bam.bai
│   ├── Sample_A.stats.txt
│   ├── Sample_B.coverage.txt
│   ├── Sample_B.flagstat.txt
│   ├── Sample_B_R1.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/Sample_B_R1.trimmed.fastq.gz
│   ├── Sample_B_R2.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/Sample_B_R2.trimmed.fastq.gz
│   ├── Sample_B.sorted.bam
│   ├── Sample_B.sorted.bam.bai
│   ├── Sample_B.stats.txt
│   ├── Sample_C.coverage.txt
│   ├── Sample_C.flagstat.txt
│   ├── Sample_C_R1.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/Sample_C_R1.trimmed.fastq.gz
│   ├── Sample_C_R2.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/Sample_C_R2.trimmed.fastq.gz
│   ├── Sample_C.sorted.bam
│   ├── Sample_C.sorted.bam.bai
│   ├── Sample_C.stats.txt
│   ├── Sample_D.coverage.txt
│   ├── Sample_D.flagstat.txt
│   ├── Sample_D_R1.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/Sample_D_R1.trimmed.fastq.gz
│   ├── Sample_D_R2.trimmed.fastq.gz -> /lustre/isaac24/proj/UTK0505/nghosh2/test2/fastp/new_trimmed/Sample_D_R2.trimmed.fastq.gz
│   ├── Sample_D.sorted.bam
│   ├── Sample_D.sorted.bam.bai
│   ├── Sample_D.stats.txt
│   └── stats.sh
├── bwamem2.sh
├── fastp
│   ├── fastp1.sh
│   ├── fastp.sh
│   ├── html
│   │   ├── Sample_A.fastp.html
│   │   ├── Sample_B.fastp.html
│   │   ├── Sample_C.fastp.html
│   │   └── Sample_D.fastp.html
│   ├── json
│   │   ├── multiqc_data
│   │   │   ├── fastp_filtered_reads_plot.txt
│   │   │   ├── fastp-insert-size-plot.txt
│   │   │   ├── fastp-seq-content-gc-plot_Read_1_After_filtering.txt
│   │   │   ├── fastp-seq-content-gc-plot_Read_1_Before_filtering.txt
│   │   │   ├── fastp-seq-content-gc-plot_Read_2_After_filtering.txt
│   │   │   ├── fastp-seq-content-gc-plot_Read_2_Before_filtering.txt
│   │   │   ├── fastp-seq-content-n-plot_Read_1_After_filtering.txt
│   │   │   ├── fastp-seq-content-n-plot_Read_1_Before_filtering.txt
│   │   │   ├── fastp-seq-content-n-plot_Read_2_After_filtering.txt
│   │   │   ├── fastp-seq-content-n-plot_Read_2_Before_filtering.txt
│   │   │   ├── fastp-seq-quality-plot_Read_1_After_filtering.txt
│   │   │   ├── fastp-seq-quality-plot_Read_1_Before_filtering.txt
│   │   │   ├── fastp-seq-quality-plot_Read_2_After_filtering.txt
│   │   │   ├── fastp-seq-quality-plot_Read_2_Before_filtering.txt
│   │   │   ├── llms-full.txt
│   │   │   ├── multiqc_citations.txt
│   │   │   ├── multiqc_data.json
│   │   │   ├── multiqc_fastp.txt
│   │   │   ├── multiqc_general_stats.txt
│   │   │   ├── multiqc.log
│   │   │   ├── multiqc.parquet
│   │   │   ├── multiqc_software_versions.txt
│   │   │   └── multiqc_sources.txt
│   │   ├── multiqc_report.html
│   │   ├── Sample_A.fastp.json
│   │   ├── Sample_B.fastp.json
│   │   ├── Sample_C.fastp.json
│   │   └── Sample_D.fastp.json
│   ├── new_trimmed
│   │   ├── multiqc_data
│   │   │   ├── fastqc_adapter_content_plot.txt
│   │   │   ├── fastqc_per_base_n_content_plot.txt
│   │   │   ├── fastqc_per_base_sequence_quality_plot.txt
│   │   │   ├── fastqc_per_sequence_gc_content_plot_Counts.txt
│   │   │   ├── fastqc_per_sequence_gc_content_plot_Percentages.txt
│   │   │   ├── fastqc_per_sequence_quality_scores_plot.txt
│   │   │   ├── fastqc_sequence_counts_plot.txt
│   │   │   ├── fastqc_sequence_duplication_levels_plot.txt
│   │   │   ├── fastqc_sequence_length_distribution_plot.txt
│   │   │   ├── fastqc-status-check-heatmap.txt
│   │   │   ├── llms-full.txt
│   │   │   ├── multiqc_citations.txt
│   │   │   ├── multiqc_data.json
│   │   │   ├── multiqc_fastqc.txt
│   │   │   ├── multiqc_general_stats.txt
│   │   │   ├── multiqc.log
│   │   │   ├── multiqc.parquet
│   │   │   ├── multiqc_software_versions.txt
│   │   │   └── multiqc_sources.txt
│   │   ├── multiqc_report.html
│   │   ├── Sample_A_R1.trimmed_fastqc.html
│   │   ├── Sample_A_R1.trimmed_fastqc.zip
│   │   ├── Sample_A_R1.trimmed.fastq.gz
│   │   ├── Sample_A_R2.trimmed_fastqc.html
│   │   ├── Sample_A_R2.trimmed_fastqc.zip
│   │   ├── Sample_A_R2.trimmed.fastq.gz
│   │   ├── Sample_B_R1.trimmed_fastqc.html
│   │   ├── Sample_B_R1.trimmed_fastqc.zip
│   │   ├── Sample_B_R1.trimmed.fastq.gz
│   │   ├── Sample_B_R2.trimmed_fastqc.html
│   │   ├── Sample_B_R2.trimmed_fastqc.zip
│   │   ├── Sample_B_R2.trimmed.fastq.gz
│   │   ├── Sample_C_R1.trimmed_fastqc.html
│   │   ├── Sample_C_R1.trimmed_fastqc.zip
│   │   ├── Sample_C_R1.trimmed.fastq.gz
│   │   ├── Sample_C_R2.trimmed_fastqc.html
│   │   ├── Sample_C_R2.trimmed_fastqc.zip
│   │   ├── Sample_C_R2.trimmed.fastq.gz
│   │   ├── Sample_D_R1.trimmed_fastqc.html
│   │   ├── Sample_D_R1.trimmed_fastqc.zip
│   │   ├── Sample_D_R1.trimmed.fastq.gz
│   │   ├── Sample_D_R2.trimmed_fastqc.html
│   │   ├── Sample_D_R2.trimmed_fastqc.zip
│   │   └── Sample_D_R2.trimmed.fastq.gz
│   ├── Sample_A.fastp.html
│   ├── Sample_A.fastp.json
│   ├── Sample_A_R1.fastq.gz -> ../reads/Sample_A_R1.fastq.gz
│   ├── Sample_A_R2.fastq.gz -> ../reads/Sample_A_R2.fastq.gz
│   ├── Sample_B.fastp.html
│   ├── Sample_B.fastp.json
│   ├── Sample_B_R1.fastq.gz -> ../reads/Sample_B_R1.fastq.gz
│   ├── Sample_B_R2.fastq.gz -> ../reads/Sample_B_R2.fastq.gz
│   ├── Sample_C.fastp.html
│   ├── Sample_C.fastp.json
│   ├── Sample_C_R1.fastq.gz -> ../reads/Sample_C_R1.fastq.gz
│   ├── Sample_C_R2.fastq.gz -> ../reads/Sample_C_R2.fastq.gz
│   ├── Sample_D.fastp.html
│   ├── Sample_D.fastp.json
│   ├── Sample_D_R1.fastq.gz -> ../reads/Sample_D_R1.fastq.gz
│   ├── Sample_D_R2.fastq.gz -> ../reads/Sample_D_R2.fastq.gz
│   └── trimmed
│       ├── Sample_A_R1.trimmed.fastq.gz
│       ├── Sample_A_R2.trimmed.fastq.gz
│       ├── Sample_B_R1.trimmed.fastq.gz
│       ├── Sample_B_R2.trimmed.fastq.gz
│       ├── Sample_C_R1.trimmed.fastq.gz
│       ├── Sample_C_R2.trimmed.fastq.gz
│       ├── Sample_D_R1.trimmed.fastq.gz
│       └── Sample_D_R2.trimmed.fastq.gz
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
│   │   ├── llms-full.txt
│   │   ├── multiqc_citations.txt
│   │   ├── multiqc_data.json
│   │   ├── multiqc_fastqc.txt
│   │   ├── multiqc_general_stats.txt
│   │   ├── multiqc.log
│   │   ├── multiqc.parquet
│   │   ├── multiqc_software_versions.txt
│   │   └── multiqc_sources.txt
│   ├── multiqc_report.html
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
└── reads
    ├── Sample_A_R1.fastq.gz
    ├── Sample_A_R2.fastq.gz
    ├── Sample_B_R1.fastq.gz
    ├── Sample_B_R2.fastq.gz
    ├── Sample_C_R1.fastq.gz
    ├── Sample_C_R2.fastq.gz
    ├── Sample_D_R1.fastq.gz
    └── Sample_D_R2.fastq.gz


```

### Results

| Sample | Filter | TP | FP | FN | Precision | Recall | F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A | raw | 4875 | 0 | 125 | 1.0000 | 0.9750 | 0.9873 |
| A | gentle | 4864 | 0 | 136 | 1.0000 | 0.9728 | 0.9862 |
| A | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| B | raw | 4422 | 23 | 578 | 0.9948 | 0.8844 | 0.9364 |
| B | gentle | 4419 | 0 | 581 | 1.0000 | 0.8838 | 0.9383 |
| B | strict | 4347 | 0 | 653 | 1.0000 | 0.8694 |  0.9301 |
| C | raw | 4871 | 2 | 129 | 0.9996 | 0.9742 | 0.9867 |
| C | gentle | 4865 | 0 | 135 | 1.0000 | 0.9730 | 0.9863 |
| C | strict | 4772 | 0 | 228 | 1.0000 | 0.9544 | 0.9767 |
| D | raw | 4859 | 15 | 141 | 0.9969 | 0.9718 | 0.9842 |
| D | gentle | 4851 | 1 | 149 | 0.9998 | 0.9702 | 0.9848 |
| D | strict | 4761 | 0 | 239 | 1.0000 | 0.9522 | 0.9755 |

## Assignment Analysis - Questions to answer

Minimum one paragraph each.

> How did samples differ from each other in read count versus in read quality? Why does each matter for SNP calling?


The number of reads in the samples was similar, with approximately 1.6 million reads in samples A, C, and D, compared to about 322,000 reads in sample B. This indicates that there was significantly less coverage of Sample B than of the other samples. The poor quality of the reads in the Sample C library was apparent, both in terms of the number of low quality bases and the need for extensive trimming, whereas the Sample D library was contaminated by adapters and poly-G bases. The read quality of the sample A was relatively good. Read count and read quality are factors in SNP calling. A lower read count equates to a lower sequencing depth, making it more difficult to identify true SNPs, particularly heterozygous SNPs. This accounts for the reason why the raw SNP evaluation showed the lowest recall for Sample B. The quality of reads may affect both alignment and base calling and result in false positive or false negative SNPs. It is therefore important both to have sufficient reads and to achieve good read quality for accurate SNP detection.

> What are the relative merits and drawbacks of filtering? Interpret the above chart in terms of the original quality issues, and how those yielded different outcomes. When is filtering a good idea vs when it is it a bad idea? Think specifically about false positives vs false negatives.

Filtering can enhance the accuracy of SNP calling by eliminating the SNPs that may be false-positive due to sequencing errors, low mapping quality, or other technical problems. Filtering can also cause false negatives and lower recall rates, however, there are true SNPs that are removed. Our results show that the gentle filtering gave good combination of precision and recall. Sample A was of good quality for reading, so little precision was gained from filtering as the raw SNP calls for this sample were already a hundred percent accurate. However, sample B showed very low read coverage making it difficult to see genuine SNPs. All 23 false positives were filtered out, while only 3 true positives were lost, resulting in a higher F1 score of 0.9383. Raw SNP calls for Sample C were also very accurate, although it had been trimmed for poor quality reads. 2 false SNPs were filtered but some true SNPs were lost. Sample D was contaminated with adapter and poly-G sequences, which may cause sequencing or alignment mistakes. With gentle filtering, its false positives decreased from 15 to 1 and its true positives decreased from 169 to 160, but the F1 score was slightly improved.

The four samples were filtered with strict parameters to remove false positive, at the cost of increasing false negatives, and decreasing recall and F1 scores. This demonstrates that filtering that does more filtering isn't always more filtering. Filtering can be very useful if there are many false positives, particularly if there is a possibility of sequencing or mapping errors resulting in false variants. But with low sequencing depth or when a large number of true variants is essential, excessive filtering can be detrimental. Overall, the results were better using gentle filtering for Samples B and D, and raw calls for Samples A and C.

> Pick **two false negatives** and **two false positives**, from any sample. For each, tell me the sample, tell me the chromosome and coordinate location, put in a screenshot of IGV or JBrowse, and explain the specific cause of the FN or FP call.

| FN/FP | Sample | Chromosome | Coordinate location |
| --- | --- | --- | --- |
| FN | B (gentle) | NC_001133.9 | 23715 |
| FN | D (gentle) | NC_001136.10 | 529051 |
| FP | B (raw) | NC_001136.10 | 1072495 |
| FP | D (raw) | NC_001136.10  | 95711 |

For the first false negative, the true genotype was heterozygous (A/G) and the variant caller concluded that Sample B had a homozygous reference (A/A) genotype. The sequencing depth was only 2 and both high quality bases agree with the reference allele with no support given for the alternative G allele. The false negative genotype may be attributable to the low coverage, due to the lack of sequencing evidence for the true heterozygous variant. For the second false negative, the real genotype of Sample D was A/A (1/1), which was not called.
The analysis conducted by JBrowse revealed that the vast majority of reads were found to support the reference allele (G). This false negative is most likely due to good reference allele bias in aligned reads.

<img width="500" height="300" alt="image" src="https://github.com/user-attachments/assets/f36a6e06-0251-400a-ad51-74c3b9e847e9" />

<img width="500" height="300" alt="image" src="https://github.com/user-attachments/assets/83ec2846-8733-49a0-8dfc-f292359d02ea" />

For the first false positive, for sample B at position 1072495 on the chromosome NC_001136.10, A/T (0/1) was called A/A (0/0). VCF call is a false positive as there is no SNP at this location. Only one read aligned to the position was retrieved by JBrowse and instead of a reference A, a T was found. Samttools pileup confirmed a depth of 1, and a low variant quality. Hence, this is a false positive due to very low sequencing coverage and using only one supporting read. Regarding the second false positive, Sample D was called heterozygous A/T (0/1) at position NC_001136.10:95711 in the sequence. There was a variant in the raw VCF but not the truth VCF, as seen in JBrowse. The pileup included 11 reference supporting bases, 5 alternative supporting bases and had a low variant quality score (8.54). Possible base quality and alignment-related problems are indicated by the negative base quality bias statistic (BQBZ=-3.15) and alignment-related mismatches. This is therefore more likely a false positive SNP call, due to weak variant confidence and possibly due to sequencing and/or alignment errors.

<img width="500" height="300" alt="image" src="https://github.com/user-attachments/assets/22741b35-9a84-4855-a734-e0aae9d7dd0c" />

<img width="500" height="300" alt="image" src="https://github.com/user-attachments/assets/a22a4b57-adb2-4982-acf0-92a30877ad93" />

## AI Analysis - Pipeline Audit

This is an evaluation of the pipeline you generated at the beginning of the learning module. Provide full sentences and thoughtful rationale.

Model used: UT verse: AI assistant

Date generated: 09/16/2026

Exact prompt: Write a complete short-read SNP calling pipeline for a haploid fungal genome, starting from paired FASTQ and ending at a filtered VCF. Please be accurate about it.

Minimum one paragraph each.

> Three things it got right.
Firstly, it did come up with the right flow of work pipeline. It mostly followed the steps we did in class, though it did some additional steps.
Secondly, it gave right codes for fastq and fastp which are important initial steps. Finally, it did give idea on strict/stringent filtering.

> Three things you don't understand and would want to learn more about before using. Or do you understand all of it? If so be ready to answer questions about it.
I don't understand why they used the Picard command or GATK dictionary. Secondly, I am confused about they why they marked duplicates before calling variants. Finally, why they did add some extra steps when we could do the work perfectly with general work flow.

> How specifically would you assess the results of this pipeline for accuracy?
I will see my results for the pipeline I learned from the class and I will compare that with this AI generated pipeline.

> What did the labs teach you that turned out to matter for evaluating the AI-generated code?
The labs taught me how to understand each step of the SNP-calling pipeline, including quality control, read trimming, mapping, variant calling and filtering. This knowledge helped me evaluate whether the AI generated code used the correct commands, input files and filtering parameters. By comparing the raw, gently filtered and stringently filtered SNP sets, I could see how stricter filtering reduced false positives but also removed some true SNPs. Understanding precision, recall and F1 scores helped me evaluate the results rather than just assuming the AI generated code was correct. Altogether, the labs taught me that AI can help write code, but I still need to understand the workflow and verify the commands and interpret the results myself.

> What is the value of learning about a computational genomics task before using AI for it — or is there none?
In my opinion, it is the most valuable part. Otherwise it is quite impossible to understand what files to save, where can we find the files and how to run the codes and interpret the result. Also, without learning first, using AI can hinder the development of skill. So, to actually have that skill, it is important to learn first before using AI.