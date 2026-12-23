#RNA-seq Team 2
# RNA-seq Team 2
<!-- START TOC -->
## Table of Contents

- [The environement-task sheet](#the-environement-task-sheet)
  - [1 Connecting to de.NBI](#1-connecting-to-denbi)
  - [2 Getting to know the system](#2-getting-to-know-the-system)
  - [3 Tips & Tricks](#3-tips--tricks)
  - [4 Command Line & awk](#4-command-line--awk)
    - [2 To see the first lines of the file:](#2-to-see-the-first-lines-of-the-file)
    - [3 Count he number of lines in this file:](#3-count-he-number-of-lines-in-this-file)
    - [4 Count the number of "exon" in this file:](#4-count-the-number-of-exon-in-this-file)
  - [5 Conda and Bioconda task](#5-conda-and-bioconda-task)
  - [6 SLURM](#6-slurm)
  - [7 Basics in R](#7-basics-in-r)
  - [8 Nextflow pipelines (RNA-seq)](#8-nextflow-pipelines-rna-seq)
  - [10 IGV Genome Browser](#10-igv-genome-browser)
- [RNA-seq (assay-specific sheet)](#rna-seq-assay-specific-sheet)
  - [1 Nextflow RNA-seq pipeline](#1-nextflow-rna-seq-pipeline)
  - [2 Quality Control](#2-quality-control)
  - [3 Exploratory Analysis using IGV](#3-exploratory-analysis-using-igv)
  - [4 Exploration and Differential analysis with edgeR](#4-exploration-and-differential-analysis-with-edger)
- [6 Differential expression using IGV](#6-differential-expression-using-igv)
  - [6.1 Enrichment](#61-enrichment)
    - [Liver upregulated gene network](#liver-upregulated-gene-network)
    - [Enriched biological processes in liver](#enriched-biological-processes-in-liver)
    - [Kidney upregulated gene network](#kidney-upregulated-gene-network)
    - [Enriched biological processes in kidney](#enriched-biological-processes-in-kidney)
- [7 Summary](#7-summary)
- [Integrative analysis](#integrative-analysis)
  - [2) Integrative data exploration in IGV](#2-integrative-data-exploration-in-igv)
  - [3 Integrative analysis](#3-integrative-analysis)
    - [Task 7, Correlation only promotor region](#task-7-correlation-only-promotor-region)
    - [Task 7, Correlation in the whole genome](#task-7-correlation-in-the-whole-genome)
    - [Task 7, Correlation between differential accessibility](#task-7-correlation-between-differential-accessibility)
    - [Task 4a](#task-4a)
    - [Task 4b](#task-4b)
    - [Task 5b](#task-5b)

<!-- END TOC -->

# The environement-task sheet
## 1 Connecting to de.NBI
creat a user name
send the key and the user name to the team to be added to the cloud instance

## 2 Getting to know the system
```sinfo -lN```
TOTAL 5 Nodes
Master node: 2 CPUS/ 2000 MEMORY
Workers: 14 CPUS /112000 MEMORY

```df -h /vol/COMPEPIWS/```
Volume size is 4.9T 

```echo $TMPDIR```
The temp folder location: /vol/COMPEPIWS/tmp/

Our working directory:
 /vol/COMPEPIWS/groups/rnaseq2
 
 Creat Directories:
 ```mkdir data```
 ```mkdir conda```
 ```mkdir task```
 
 fastq files available at the following path:
```/vol/COMPEPIWS/data/reduced/RNA-seq```
 
We have to make a sample sheet before running the pipeline using the following samples. Each tissue and timepoint of the embryonic kidney and liver has 2 replicates, samples with the names mentioned as below:

kidney_14.5_RNA_1.fastq.gz,
kidney_15.5_RNA_1.fastq.gz,
liver_14.5_RNA_1.fastq.gz,
liver_15.5_RNA_1.fastq.gz,
kidney_14.5_RNA_2.fastq.gz, 
kidney_15.5_RNA_2.fastq.gz,
liver_14.5_RNA_2.fastq.gz,
liver_15.5_RNA_2.fastq.gz

 
## 3 Tips & Tricks
Start a Screen
```screen -S screen_name```

De-attach from a screen
```Ctrl-a d```

List your screens
```screen -ls```

Force resume screen
```screen -rd screen_name```

Create a new window inside the screen
```Ctrl-a c```

Name screen window
```Ctrl-a A```

List all screen windows

```Ctrl-a "```

Switch between next/previous windows
```Ctrl-a n and Ctrl-a p```

Terminate a screen
```screen -XS screen_name quit```

For file transfer:
```scp ELIXIR_LOGIN@134.176.27.88:/PATH/TO/FILE DESTINATION_ON_LOCAL_MACHINE```

For Mounting: 
```sshfs -oIdentityFile=PATH_PRIVATEKEY ELIXIR_LOGIN@134.176.27.88:/vol/COMPEPIWS/groups DESTINATION_ON_LOCAL_MACHINE```



## 4 Command Line & awk
### 2 To see the first lines of the file:
```head /vol/COMPEPIWS/pipelines/references/mm10.reduced.refGene.gtf```
```
chr18   refGene transcript      47245254        47368870        .       -       .       gene_id "Sema6a"; transcript_id "NM_001311097";  gene_name "Sema6a";
chr18   refGene exon    47245254        47249584        .       -       .       gene_id "Sema6a"; transcript_id "NM_001311097"; exon_number "1"; exon_id "NM_001311097.1"; gene_name "Sema6a";
chr18   refGene 3UTR    47245254        47248382        .       -       .       gene_id "Sema6a"; transcript_id "NM_001311097"; exon_number "1"; exon_id "NM_001311097.1"; gene_name "Sema6a";
chr18   refGene CDS     47248386        47249584        .       -       2       gene_id "Sema6a"; transcript_id "NM_001311097"; exon_number "1"; exon_id "NM_001311097.1"; gene_name "Sema6a";
chr18   refGene exon    47276586        47276606        .       -       .       gene_id "Sema6a"; transcript_id "NM_001311097"; exon_number "2"; exon_id "NM_001311097.2"; gene_name "Sema6a";
chr18   refGene CDS     47276586        47276606        .       -       2       gene_id "Sema6a"; transcript_id "NM_001311097"; exon_number "2"; exon_id "NM_001311097.2"; gene_name "Sema6a";
chr18   refGene exon    47279116        47279174        .       -       .       gene_id "Sema6a"; transcript_id "NM_001311097"; exon_number "3"; exon_id "NM_001311097.3"; gene_name "Sema6a";
chr18   refGene CDS     47279116        47279174        .       -       1       gene_id "Sema6a"; transcript_id "NM_001311097"; exon_number "3"; exon_id "NM_001311097.3"; gene_name "Sema6a";
chr18   refGene exon    47281120        47281200        .       -       .       gene_id "Sema6a"; transcript_id "NM_001311097"; exon_number "4"; exon_id "NM_001311097.4"; gene_name "Sema6a";
chr18   refGene CDS     47281120        47281200        .       -       1       gene_id "Sema6a"; transcript_id "NM_001311097"; exon_number "4"; exon_id "NM_001311097.4"; gene_name "Sema6a";
```

### 3 Count he number of lines in this file:
```wc -l $f```
There are **58239** lines in the file.

### 4 Count the number of "exon" in this file:
```awk '$3=="exon"' $f | wc -l```
This is **24556**

5.Count the number of "exon" that are longer than 1000bp considering cloumns 4 and 5 as coordinate of the exon:
```awk '$3=="exon" && ($5-$4+1)>1000' $f | wc -l```
this is **1663**

6.Count the number of "exon" that has Sox17 as gene_id:
```awk '$3=="exon"' $f | grep -c 'gene_id "Sox17";'```
This is **zero**

7.Count the number of "exon" in chr2:
```awk '$3=="exon" && $1=="chr2"' $f | wc -l```
This is **zero**

8.Count the frequency of each feature in column 3:
```cut -f3 $f | sort | uniq -c```
the results are as below:
  2260 3UTR
   3363 5UTR
  21278 CDS
  24556 exon
   2146 start_codon
   2139 stop_codon
   2497 transcript
   
9.Sort the file according to column1 and then column3. redirect the output into a new file:
   ```sort -k1,1 -k3,3 $f > mm10.sorted.gtf```
   


## 5 Conda and Bioconda task
Navigating base, core, and rnbeads environment:
```
source /vol/COMPEPIWS/conda/miniconda3/bin/activate   /vol/COMPEPIWS/conda/miniconda3/envs/core
```
Working with rnaseq2 environment (we created):
```
conda activate /vol/COMPEPIWS/groups/rnaseq2/conda/rnaseq2
```

Task:
- Environment **rnaseq2** is created, including the r-ggplot2, fastqc, and bedtools.
- Things to note about package update is to make sure the conda channels is added to the environment. Otherwise add the conda channels prior to the update:
    - ```conda config --add channels <channel_name>```

## 6 SLURM
Creat a new workfolder:
```mkdir workfolder```
```mkdir elnaz```
```mkdir fadlilah```

Check the presence of any job wth our name:
``` squeue -u Elab00003```

Submitting a job:
```for i in $(seq 1 15); do     sbatch -J test_${i} -o /vol/COMPEPIWS/groups/rnaseq2/workfolder/output_${i}.out --wrap="sleep 20 && hostname"; done```

Output:
The work is spread among the worker nodes depending to their availability. Hence, the numbers mentioned at the end of the *machine name* in the test job output can be different. e.g,

bibigrid-worker-aorkgacx5hn960m-1, 
bibigrid-worker-aorkgacx5hn960m-2
etc.


Working routines:
- We open 1 session for master node and 1 session for 1 worker node.
- On the master node,  we start **screen session**, and then we go to the workfolder directory. This is where we submit massive jobs like nextflow.
- On the worker node, we make another screen session for quick computation (bash one liners, simple R sessions, etc.) and start it. Then, we go to the project folder (can also be workfolder) to perform the work & general scripting.

## 7 Basics in R
R cheat sheet

- Loading library: ```library("<libname>")```
- loading table: ```read.table("<filename>", header=TRUE)``` pay attention to the table format and adapt the parameter accordingly.
- Dimension: ```dim(<table_name>)```. Both have the same dimension, which is 1362728 x 6
- Genome length: 
```sum(tapply(liver.table$End, liver.table$Chr, max))``` 
This gives the maximum value per chromosome and sum them up to give the approximate total length. Liver and kidney samples both give the same genome length: 2725498000.
- Column names: Chr, Start, End, H3K27me3, H3K36me3, H3K9me3
- ```liver.table$cell_type``` was used to add cell_type column to the liver table, and to the kidney table similarly.
- ```rbind()``` To stack two tables vertically. The dimension of the merged: 2725456 x 7
- Reshaping with melt function: 

```
long.table <- melt(
  combined.table[, !(names(combined.table) %in% c("Chr", "Start", "End"))],
  id.vars = "cell_type"
)
dim(long.table)

-----------------
8176368       3
-----------------
> head(long.table)
------------------
  cell_type variable value
1     liver H3K27me3     0
2     liver H3K27me3     0
3     liver H3K27me3     0
4     liver H3K27me3     0
5     liver H3K27me3     0
6     liver H3K27me3     0

```
Here, we use the melt function to invert wide formatted table into long formatted able and specified "cell_type" column as the variable id. We exclude explicitely the column "Chr", "Start", and "End".

- Density plot of each variable
```
p1 <- ggplot(long.table, aes(x = value, fill = variable)) +
  geom_density(alpha = 0.4) +
  facet_wrap(~cell_type) +
  theme_bw()
p1
ggsave("density_plot.pdf", plot = p1, width = 8, height = 5)
```

![density_plot](images/rjbmfcfsgl.png)

- Limit x-axis using ```xlim```

```
 p2 <- p1 + xlim(0, 100)
 p2
```
Here we only see a sharp peak regarding the presence of the histone marks in our results but as the value is high on a very small range, we cannot see any more details.
![limit_x_100](images/sy5sm0fhgg.png)

In this plot, the density distribution is consentrated in low x value. As we limit the x-axis, the peaks are more distinguishable. 
The density plots show that  for all three histone marks, the x values are small. This means most genomic bins have low signal, which is what we expect because histone marks are only found in specific regions of the genome. In kidney, the three marks have almost the same distribution and overlap strongly. In liver, the marks separate more clearly: H3K36me3 peaks at lower values, while the repressive marks H3K9me3 and H3K27me3 peak at higher values. The liver distributions are also shifted a bit toward higher signal overall. From this we can conclude that the two tissues have different histone-mark patterns across the genome, which fits with the fact that liver and kidney also have different gene expression.
- Horizontally bind the dataset and rename using ```cbind``` and ```colnames() <- c()```
```
> horiz.table <- cbind(
+   liver.table[, c("H3K27me3", "H3K36me3", "H3K9me3")],
+   kidney.table[, c("H3K27me3", "H3K36me3", "H3K9me3")]
+ )
> head(horiz.table)
  H3K27me3 H3K36me3 H3K9me3 H3K27me3 H3K36me3 H3K9me3
1        0        0       0        0        0       0
2        0        0       0        0        0       0
3        0        0       0        0        0       0
4        0        0       0        0        0       0
5        0        0       0        0        0       0
6        0        0       0        0        0       0
> colnames(horiz.table) <- c("H3K27me3_liver", "H3K36me3_liver", "H3K9me3_liver", "H3K27me3_kidney", "H3K36me3_kidney", "H3K9me3_kidney2")
> head(horiz.table)
  H3K27me3_liver H3K36me3_liver H3K9me3_liver H3K27me3_kidney H3K36me3_kidney
1              0              0             0               0               0
2              0              0             0               0               0
3              0              0             0               0               0
4              0              0             0               0               0
5              0              0             0               0               0
6              0              0             0               0               0
  H3K9me3_kidney2
1               0
2               0
3               0
4               0
5               0
6               0

```

- PCA on the horizontal data frame using ```prcomp```

```
> pca.res <- prcomp(horiz.table, scale. = TRUE)
> summary(pca.res)
Importance of components:
                          PC1    PC2    PC3     PC4     PC5     PC6
Standard deviation     1.7429 1.1818 0.9590 0.51405 0.47017 0.40092
Proportion of Variance 0.5063 0.2328 0.1533 0.04404 0.03684 0.02679
Cumulative Proportion  0.5063 0.7391 0.8923 0.93637 0.97321 1.00000
```

- Taking variance explained from PC1 and PC2 (take col 1 and 2)
```
> var.explained <- (pca.res$sdev^2) / sum(pca.res$sdev^2)
> round(var.explained[1:2] * 100, 2)
[1] 50.63 
23.28
```
PCA1 explains 50.63% of the variance and PCA2 explains 23.28% of it.

- Screeplot and cumulative screeplot

```
screeplot(pca.res, type = "lines", main = "Screeplot")
```
![screeplot](images/h1uhaafsmx.png)

```
cum.var <- cumsum(var.explained)
plot(cum.var, type = "b",
+      xlab = "Principal Component", ylab = "Cumulative Variance Explained",
+      main = "Cumulative Screeplot")
```
![cum_scree](images/r1zejk9hml.png)
These two plots clearly indicate the treshhold which are variance and comulative variance, according to which the cut point to select the PC numbers.

- Principle components loadings
```
> loadings <- pca.res$rotation
> loadings
               PC1        PC2         PC3        PC4         PC5         PC6
H3K27me3 0.3935663  0.3142792  0.55916907  0.4352998 -0.49328735 -0.02908241
H3K36me3 0.3498908 -0.6240856  0.03701709  0.2055902  0.06581651  0.66341857
H3K9me3  0.3913792  0.2408017 -0.61831028  0.5601117  0.26763539 -0.14551798
H3K27me3 0.4485001  0.3102365  0.36790178 -0.3404584  0.66772450  0.07403625
H3K36me3 0.3860667 -0.5717082  0.08314178 -0.1090391 -0.01629870 -0.71065782
H3K9me3  0.4682997  0.1751095 -0.40173102 -0.5715945 -0.48434018  0.16534399
```

The dimension is 6 x 6 

- Plot the PC loadings
```
p3 <- ggplot(loadings.df, aes(x = PC1, y = PC2, label = variable)) +
+   geom_point() +
+   geom_text(vjust = -0.5) +
+   geom_hline(yintercept = 0, linetype = "dashed") +
+   geom_vline(xintercept = 0, linetype = "dashed") +
+   theme_bw()
> p3
> ggsave("PCA_loadings_PC1_PC2.pdf", plot = p3, width = 6, height = 6)
```
![image](images/sjct6g98ze.png)


This plot shows that the variable distribution between PC1 and PC2.
There are two principle components. 

GenomicRanges:

We created two GenomicRange objects from the liver and kidney data frames using columns 4,5 and 6 as metadata:
```
liver_gr  <- makeGRangesFromDataFrame(liver[, 1:6],
               seqnames.field = "chr", start.field = "start", end.field = "end",
               keep.extra.columns = TRUE)
kidney_gr <- makeGRangesFromDataFrame(kidney[, 1:6],
               seqnames.field = "chr", start.field = "start", end.field = "end",
               keep.extra.columns = TRUE)
```
The  total number of bases covered in these two objects is the same for both liver and kidney and it is equal to **2725456021**.

Subset the liver to have only chromosome 2:
```liver_chr2 <- liver_gr[seqnames(liver_gr) == "chr2"]```

Shift kidney's ranges by 100 upstream:
```kidney_shift <- shift(kidney_gr, -100)```

Overlapping regions between kidney and liver:
``` 
hits <- findOverlaps(liver_gr, kidney_gr)```
overlaps <- subsetByOverlaps(liver_gr, kidney_gr)
lenght(hits)
length(overlaps)
```

number of overlapping pairs: **4088142**
number of liver ranges that overlap a kidney ranges: **1362728**

 GRangeList object from the two GRange objects:
 ```grl <- GRangesList(liver = liver_gr, kidney = kidney_gr)```
 
![image](images/sjjk60tbgl.png)

## 8 Nextflow pipelines (RNA-seq)

Nextflow nf-core provided a pipeline called rnaseq which encompasses essential data preprocessing,  quantification, and extensive quality control reports. 

Steps in nf-core/rnaseq
1. Data Pre-processing
    - Firstly, we have to check if the raw data has  technical replicates. If we have technical replicates, we should merge the data per sample. Otherwise we can proceed to the next step. 
    - In FastQC, we will inspect the read quality, the bases distribution, check if adapters are still there, etc.
    - We might need to infer library strandedness (forward, reverse, or unstranded) by doing subsampling & pseudoalignment. This information is important for the aligner & quantification tools. But, if information is given we can just continue.
    - UMI-tools is integrated in this pipeline mainly for cleaning the samples from PCR copy errors.
    - Next, there are adapter & quality trimming step where the adapter sequence and low quality sequences will be removed.
    - Additionally, there are also tools such as BBSplit to remove contaminant and SortMeRNA that removes ribosomal RNA.
2. Genome Alignment & Quantification
    - **Alignment**: in this pipeline, there are **STAR**, **HISAT2**, and **Bowtie2**. All 3 alignment tools options are widely used and considered standard tool for alignment. STAR is highly accurate, splice-aware, but require extensive resource and high memory consumption. HISAT2 is also splice-aware, with accuracy slighly behind STAR, and we do not get quantification. Meanwhile Bowtie2 is not splice-aware, this tool is suitable for cases where we do not need splice awareness (most likely not suitable for our current project).
    - For the **quantification**, there are **RSEM** and **Salmon** tools that can be used to estimate the transcript & gene-level abundance from RNA-seq reads (**TPM**).
    - We will then summarize the quality after Salmon quantification using MultiQC, or summerize the gene expression profile for differential expression analysis using txImport.
3. Pseudo-alignment Quantification
    - As an alternative to extensive alignment with the options above, there are much faster & lighter tools that can also quantify gene expression from RNA-seq data using pseudo-alignment approach and statistical estimate such as EM-algorithm. In this pipeline Salmon & Kallisto can do the job. Accordingly, we can use txImport and MultiQC on them to summarize the quality and expression quantification result and inspect the quality before going further with the post-processing analysis.
4. Post-processing
    - Samtools are used to sorts, indexes, filters, and converts between formats, plus quick QC stats. It manipulates files in the formats: SAM (text)
BAM (compressed binary), CRAM (compressed reference-based).
    - Picard performs quality-control and cleanup tasks on BAM files. It is used to manipulate high-throughput sequencing data and perform essential quality control (QC). It is primarily used to process and clean aligned sequencing data (such as BAM/SAM files) and to generate diagnostic metrics regarding library complexity and alignment efficiency. To omit the PCR duplicates as well.
    - BEDTools can be used to clarifying which reads overlap genes, which variants overlap exons, which peaks overlap promoters.
    - A bedGraph file is a simple text file that stores this coverage information. Instead of listing every sequencing read individually, it summarizes the coverage over genomic intervals. The bedGraphToBigWig program converts this plain-text bedGraph file into a BigWig file.
    - StringTie examines all of the aligned reads and tries to reconstruct the original transcript structures from which they originated. It identifies which exons are connected by splice junctions, groups reads that belong to the same transcript, and assembles complete transcript models. The output of StringTie is a GTF file containing the reconstructed transcript models, together with files reporting transcript abundance.


5. Quality control and reporting
    - In this steps, several tools and packages are available to inspect RNA-seq BAM files quality. For example we can use **RSeQC** to check read distribution across genomic features. **Preseq** to predict library complexity. **Qualimap** provides QC reports such as coverage, mapping quality, GC content, etc. The tool **dupRadar** assess PCR duplication that account for gene expression level. **featureCounts** is a part of an R package that will produce the count matrix. **DESeq2** **PCA** for quality control helps us check if there are confounding factors, batch effects, and outliers.
    - **Kraken2/Bracken** are metagenomic tools for taxonomic profiling. In the purpose of RNA-seq quality control, this will commmonly be used for quantifying unmapped reads. This will give us information, if the unmapped reads belong to micriobiome or something else. If yes, which microbiome and how much are their composition. 
    - **Sylph** is also a taxonomic profiling tool that identifies microorganisms present in sequencing data by comparing short DNA subsequences (k-mers) from sequencing reads to reference microbial genomes. Unlike traditional alignment-based methods, Sylph uses genome sketching to perform rapid and memory-efficient classification while maintaining high accuracy. In the nf-core RNA-seq pipeline, it is used to assess the microbial composition of samples and detect possible contamination.

    - **MultiQC** is a reporting and quality control tool that aggregates the outputs of multiple bioinformatics programs into a single interactive HTML report. Rather than performing sequence analysis itself, MultiQC scans the results generated by previous pipeline steps,extracts key quality metrics, and presents them in unified tables and visualizations.This enables efficient comparison of multiple samples, facilitates the identification of outliers or quality issues, and provides sequencing quality, alignment performance, duplication rates, read assignment statistics etc.
## 10 IGV Genome Browser
The IGV browsers is installed and used with a sample bam & bai files. Here, we can observe gene expression mapping results on specific chromosome regions and gene regions. 

# RNA-seq (assay-specific sheet)
## 1 Nextflow RNA-seq pipeline
There are 2 files per cell_type per time point per replicate (and in total 8 files).
The link to the data:
```
ln -s /vol/COMPEPIWS/data/reduced/RNA-seq/*.fastq.gz 

/vol/COMPEPIWS/groups/<group>/data/
```


Generate the samplesheet

```
cd /vol/COMPEPIWS/groups/rnaseq2/data

# Add header
echo "sample,fastq_1,fastq_2,strandedness" > samplesheet.csv

# Add content

for fastq1 in /vol/COMPEPIWS/groups/rnaseq2/data/*.fastq.gz do ample=$(basename "$fastq1" | cut -d'.' -f1-2 | cut -d '_' - f1,2,4) echo "$sample,$fastq1,,unstranded" >> samplesheet.csv done

```
    
    
Run the pipline 
```
nextflow run nf-core/rnaseq 
-r 3.19.0 
-profile singularity 
-c /vol/COMPEPIWS/pipelines/config/rnaseq.config 
--input /vol/COMPEPIWS/groups/rnaseq2/data/samplesheet_test_1.csv 
--aligner star_rsem 
--outdir /vol/COMPEPIWS/groups/rnaseq2/results 
```

    
Remove hidden files:
- For directory:
```rm -rf -- <dirname>```
- For file:
```rm -- <filename>```





## 2 Quality Control
It took **18.34** to finish.
The execution was killed in the middle, and continued with ```--resume``` flag. So, we only have the second runtime data, which already have some of the process cached.

**RSEM_CALCULATEEXPRESSION** took the most CPU usage (in the second run).

The Bam files are located at this path:
```/vol/COMPEPIWS/groups/rnaseq2/results/star_rsem```

The signal tracks are located at the below path:
```/vol/COMPEPIWS/groups/rnaseq2/results/star_rsem/bigwig```

The  quantification results are located (.genes.results) are located at the same path of .bam files.
These contain quantification results of the genes against the reference genome in raw counts and normalized in TPM.

columns:
```gene_id transcript_id(s)  length  effective_length expected_count  TPM  FPKM```

**MultiQC**

The reads ranges from **1584391** to **2969779**.
The quality of reads are good and above 30 Phred score.
![image](images/sk3pmz5ifg.png)

The majority read lengths for the samples is 100 bp.

Refering to the plot below, we can see that reads with the length more than 65 bps has  increasing adapter contamination up to above 7%.

![image](images/sjyv-vcbgx.png)

The sequence percentage elevation due to adapter contamination drop from 7% to below 2% after trimming.
 
 ![image](images/hjks-v5hfe.png)
 The number of reads after trimming is still around 1.58 million to 2.1 million. During trimming we lost between 748 to 1699 reads per sample. The  mapping efficiency across samples is above 98%. The duplication rate is between 52% to 67%.
 
In the RSEM section below shows very few multimapping reads.
The vast majority of reads in all 8 samples are uniquely mapped, which is a good sign for RNA-seq quantification quality. Low multi-mapping overall means our downstream expression estimates (TPM/counts) should be fairly reliable, since heavily multi-mapped reads are the ones that introduce ambiguity in assigning expression to specific genes.
![image](images/skap8wj8ze.png)


Read distribution: most reads across all 8 samples fall into CDS exons (45–60%), 3'UTR exons (15–25%), and introns (15–30%), with 5'UTR and flanking/intergenic regions being minor. Kidney samples show noticeably more intronic reads than liver samples, suggesting a tissue difference or possible quality variation.

![image](images/sjpk_ncrzl.png)


This DupRadar plot helps us determine whether duplicate reads come from biological reasons or from technical problems during library preparation. As expected, genes with low expression show very few duplicate reads, while highly expressed genes have a higher duplication rate because more reads are generated from the same transcripts. We can also see that all eight samples have very similar curves, which indicates good and consistent sequencing quality. Overall, this plot suggests that the duplication we observe is expected and is mainly related to gene expression rather than PCR artifacts or low library complexity.

![image](images/rkvmhtprfl.png)

## 3 Exploratory Analysis using IGV
In general, there is agreement between the two replicates of the same cell type. However, there are some minor differences in the expression level. here we can brefily see an example of that in our kidney samples on chr19.


Before comparing the sequesnces as each of the samples have different scaling, first we normalized them. We select the samples, right click and select Autoscale. Then we go ahead with comparing the plots.


GAL (Galanin) is a neuropeptide-encoding gene located on mouse chromosome 19. It is primarily known for its roles in the nervous system, where it regulates neuronal development, neurotransmission, hormone secretion, cell proliferation, and differentiation. Although GAL is generally expressed at very low levels in the adult kidney and is more prominent in neural tissues, its expression pattern during embryonic development can differ substantially from that of adult tissues.

In our RNA-seq data, GAL is more highly expressed in the embryonic kidney than in the embryonic liver although normally in adult cells it is shonw to be more in liver. This observation is not necessarily unexpected because many developmental genes are transiently activated during organogenesis and later become downregulated or completely silenced once the organs mature. During embryonic development, also we can see that in earlier time point in both kidney and liver the expression level is lower than the late time point.


Gal![gal_all_tracks](images/h19im0asml.png)

![gal_overlayed](images/rjkz4c6szl.png)
![tissue_overlay](images/b1ufvaahgl.png)
![Desain tanpa judul (1)](images/b1f-laahgl.png)
![Desain tanpa judul (2)](images/hko5vaaszx.png)

Such difference between replicates is expected considering the short read high throughput sequencing technology that were used. Another reason, we are seeing a quantification of bulk RNA-seq, which aggregates mRNAs from a group of cells. These reasons may causes some variability in the exact read counts between replicates. In overall, the replicates agrees on positive expression and negative expression at different tissue/different timepoints.

## 4 Exploration and Differential analysis with edgeR
First we loead the libraries below:
```
library(edgeR)
library(tximport)
library(biomaRt)
library(ggplot2)
library(ComplexHeatmap)
```

```
rsem_dir <- "/vol/COMPEPIWS/groups/rnaseq2/results/star_rsem"
```

 Full paths to the two file types
```
gene_files    <- list.files(rsem_dir, pattern = "\\.genes\\.results$",
                            full.names = TRUE)
                           
isoform_files <- list.files(rsem_dir, pattern = "\\.isoforms\\.results$",
                            full.names = TRUE)
                            
```
To build the annotation data frame:
```
sampleID <- basename(gene_files)
sampleID <- sub("\\.genes\\.results$", "", sampleID)


samplesheet <- data.frame(
  genes    = gene_files,
  isoforms = isoform_files,
  sampleID = sampleID,
  stringsAsFactors = FALSE
)

```

Parse the remaining columns out of sampleID
```
parts <- strsplit(sample_sheet$sampleID, "_")
sample_sheet$timepoint <- as.numeric(sapply(parts, `[`, 2))  # take the timepoint 14.5 and 15.5
sample_sheet$replicate <- sapply(parts, `[`, 3)              # "1" or "2"
sample_sheet$group     <- sapply(parts, `[`, 1)              # "liver" / "kidney"
sample_sheet$group     <- factor(sample_sheet$group)
```
Genes and isoforms to be character, not factor:
```
sample_sheet$genes    <- as.character(sample_sheet$genes)
sample_sheet$isoforms <- as.character(sample_sheet$isoforms)
```
Load data with tximport :
```
names(sample_sheet$genes) <- sample_sheet$sampleID   

txi <- tximport(sample_sheet$genes,
                type  = "rsem",
                txIn  = FALSE,   # RSEM .genes.results are already gene-level
                txOut = FALSE)
```
To design matrix + DGEList:
```
design <- model.matrix(~ group, data = annotation)
design
```

```
y <- DGEList(counts = txi$counts, group = sample_sheet$group)

nrow(y)
```

There are **1436** genes there. This is our pre-filtering gene count.

Filtering:
```
cpm_vals <- cpm(y)

keep <- rowSums(cpm_vals > 0.5) >= 3

n_before <- nrow(y)
y <- y[keep, , keep.lib.sizes = FALSE]
n_after  <- nrow(y)
```
we have filtered out **289** genes.

PCA:
```
pdf("results/MDS_plot.pdf")
mds <- plotMDS(y, col = as.integer(sample_sheet$group), pch = 16)
legend("topright", legend = levels(sample_sheet$group),
       col = 1:2, pch = 16)
dev.off()

mds$var.explained[1:2]          
[1] 0.85495588 0.07463586

round(mds$var.explained[1:2] * 100, 1)
[1] 85.5  7.5

```
![image](images/skdlmwcrmg.png)

The plot shows how similar the eight samples are based on overall gene expression. Along the first dimension (x-axis), which captures the largest source of variation, the samples separate completely by tissue: all kidney samples on the left and all liver samples on the right. This confirms that tissue type is the main driver of expression differences and that liver and kidney have distinct transcriptomes. The second dimension explains only 7% of the variation and reflects a smaller difference, most likely the two developmental time points, since within each tissue the samples split into two pairs.

Normalization:
```
y <- calcNormFactors(y)
y$samples  
```
Differential Analysis:
The quasi-likelihood (QL) method is highly recommended by the documentation for differential expression analyses of bulk RNA-seq data as it gives stricter error rate control by accounting for the uncertainty in dispersion estimation.
```

design <- model.matrix(~ group, data = annotation)


y <- estimateDisp(y, design)


fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit)   

results <- topTags(qlf, n = Inf)$table
results$gene_ID <- rownames(results)   

head(results)
           logFC    logCPM         F       PValue          FDR gene_ID
Pde6c   8.950862  7.321067  493.3275 7.397722e-13 8.485187e-10   Pde6c
Emx2   -9.478815  8.451270  405.5339 2.781980e-12 1.595466e-09    Emx2
Gypc    3.603263 12.149496 1339.2435 5.549244e-12 2.096377e-09    Gypc
Emx2os -9.617491  7.434057  671.2184 7.310818e-12 2.096377e-09  Emx2os
Vwa2   -9.796315  8.110104  387.0430 9.759242e-12 2.238770e-09    Vwa2
Fech    5.210557 14.461850  976.2397 2.661309e-11 5.087536e-09    Fech

dim(results)
[1] 1147    6

```
![image](images/rjtxpkcugx.png)
Positive direction -> highly expressed in liver
Negative direction -> highly expressed in kidney


The table shows the genes most highly expressed in liver and kidney. Two of our top hits, Emx2 and its antisense partner Emx2os, fit well with the known role of Emx2, which is essential for kidney development (Miyamoto et al., 1997). On the liver side, Fech encodes ferrochelatase, the final enzyme in heme production (Ferreira, 1995), and Gypc encodes glycophorin C, a protein found in the red blood cell membrane (UniProt Consortium, n.d.). Together these two genes point to heme and blood-cell biology, which matches the known function of the fetal liver as a site of blood formation (haematopoiesis) at this stage of development, as also reported in the ENCODE mouse fetal chromatin atlas (Gorkin et al., 2020). This gives us confidence that our differential expression results reflect real developmental biology rather than technical artifacts.
Pde6c stands out as an open question in our results. It is a highly significant liver-enriched hit (logFC = +8.95, FDR ≈ 8.5 × 10⁻¹⁰), yet it is as a cone-photoreceptor gene: PDE6C encodes the alpha-prime subunit of cone cGMP phosphodiesterase and functions in phototransduction in the retina, with no established role in liver or kidney (GeneCards; Chang et al., 2009). A strong liver signal for this gene is therefore biologically unexpected. One possibility is that it reflects genuine low-level developmental expression, since fetal tissues sometimes transcribe genes broadly before expression becomes tissue-restricted, and our samples are early embryonic (E14.5/E15.5).

References:

Chang, B., et al. (2009). A homologous genetic basis of the murine cpfl1 mutant and human achromatopsia linked to mutations in the PDE6C gene. PNAS, 106(46), 19581–19586.

Ferreira, G. C. (1995). Ferrochelatase. The International Journal of Biochemistry & Cell Biology, 27(3), 227–234.

Gorkin, D. U., Barozzi, I., Zhao, Y., Zhang, Y., Huang, H., Lee, A. Y., ... Ren, B. (2020). An atlas of dynamic chromatin landscapes in mouse fetal development. Nature, 583(7818), 744–751.

Miyamoto, N., Yoshida, M., Kuratani, S., Matsuo, I., & Aizawa, S. (1997). Defects of urogenital development in mice lacking Emx2. Development, 124(9), 1653–1664.



BiomaRt annotation
```
biomartConnection <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")

geneAnnotation <- getBM(
  attributes = c("ensembl_gene_id", "external_gene_name", "description",
                 "chromosome_name", "start_position", "end_position"),
  mart = biomartConnection
)

head(geneAnnotation)
     ensembl_gene_id external_gene_name
1 ENSMUSG00000064336              mt-Tf
2 ENSMUSG00000064337            mt-Rnr1
3 ENSMUSG00000064338              mt-Tv
4 ENSMUSG00000064339            mt-Rnr2
5 ENSMUSG00000064340             mt-Tl1
6 ENSMUSG00000064341             mt-Nd1
                                                                      description
1   mitochondrially encoded tRNA phenylalanine [Source:MGI Symbol;Acc:MGI:102487]
2             mitochondrially encoded 12S rRNA [Source:MGI Symbol;Acc:MGI:102493]
3          mitochondrially encoded tRNA valine [Source:MGI Symbol;Acc:MGI:102472]
4             mitochondrially encoded 16S rRNA [Source:MGI Symbol;Acc:MGI:102492]
5       mitochondrially encoded tRNA leucine 1 [Source:MGI Symbol;Acc:MGI:102482]
6 mitochondrially encoded NADH dehydrogenase 1 [Source:MGI Symbol;Acc:MGI:101787]
  chromosome_name start_position end_position
1              MT              1           68
2              MT             70         1024
3              MT           1025         1093
4              MT           1094         2675
5              MT           2676         2750
6              MT           2751         3707


```
```
merged <- merge(results, geneAnnotation,
                by.x = "gene_ID", by.y = "external_gene_name",
                all.x = TRUE)
 nrow(merged)
[1] 1151
 dim(merged)
[1] 1151   11
sum(is.na(merged$ensembl_gene_id))
[1] 45
sum(!is.na(merged$ensembl_gene_id))
[1] 1106

```
bedgraph file:
```
merged$FDR_safe <- merged$FDR
merged$FDR_safe[merged$FDR_safe == 0] <- 1e-10

merged$negLog10FDR <- -log10(merged$FDR_safe)


bg <- data.frame(
  chrom = paste0("chr", merged$chromosome_name),  
  start = merged$start_position,
  end   = merged$end_position,
  value = merged$negLog10FDR
)
bg <- bg[!is.na(bg$start) & !is.na(bg$end), ]

write.table(bg, "results/DEGs_complete.bedGraph",
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
```
Regarding the plot, we can see that we have significant gene expresion on chr 18 and 19.
![image](images/hjzsjfrszl.png)

CPM table
```
cpm_out <- cpm(y)                   
colnames(cpm_out) <- annotation$sampleID 
cpm_df <- data.frame(gene_ID = rownames(cpm_out), cpm_out,
                     check.names = FALSE)

write.csv(cpm_df, "results/CPM_expression.csv", row.names = FALSE)

head(cpm_out)
              kidney_14.5_1 kidney_14.5_2 kidney_15.5_1 kidney_15.5_2
1110059E24Rik    794.444846   1261.881319   731.8931249   710.3973513
1500015A07Rik    120.145889    159.492021   177.8736914   173.5436971
1700001K23Rik      0.529277      1.222161     0.8159344     0.7545378
1700018L02Rik     10.363245     11.298879    12.9488784    13.3855008
1700020D05Rik      1.058554      1.833242     2.4478031     2.6408823
1700023D09Rik      1.868348     10.541139     7.6861017     6.2702092
              liver_14.5_1 liver_14.5_2 liver_15.5_1 liver_15.5_2
1110059E24Rik   509.062995   478.342914   403.907458   438.598617
1500015A07Rik    97.159873    78.078487   129.124412   118.911614
1700001K23Rik     7.526469     1.794908     1.574688     1.792637
1700018L02Rik    11.050225     2.091068    11.660564    16.378730
1700020D05Rik     0.000000     0.000000     1.574688     2.390183
1700023D09Rik     4.577462     4.182135     5.582269     8.156500

```
Generating BED file
```
cpm_mat <- cpm(y)


kidney_cols <- sample_sheet$group == "kidney"
liver_cols  <- sample_sheet$group == "liver"

meanCPM <- data.frame(
  gene_ID       = rownames(cpm_mat),
  meanCPMKidney = apply(cpm_mat[, kidney_cols], 1, mean),
  meanCPMLiver  = apply(cpm_mat[, liver_cols],  1, mean)
)


final <- merge(merged, meanCPM, by = "gene_ID", all.x = TRUE)


bed <- data.frame(
  Chromosome    = paste0("chr", final$chromosome_name),
  Start         = final$start_position,
  End           = final$end_position,
  gene_ID       = final$gene_ID,
  negLog10FDR   = final$negLog10FDR,
  logFC         = final$logFC,
  meanCPMKidney = final$meanCPMKidney,
  meanCPMLiver  = final$meanCPMLiver,
  EnsembleID    = final$ensembl_gene_id
)
bed <- bed[!is.na(bed$Start) & !is.na(bed$End), ]

write.table(bed, file.path(RESULTS_DIR, "DEGs_complete.bed"),
            sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
```

Significant-genes BED
```
bed_sig <- bed[bed$negLog10FDR >= -log10(0.01) & abs(bed$logFC) >= 2, ]
final_sig <- final[final$FDR <= 0.01 & abs(final$logFC) >= 2, ]
bed_sig <- data.frame(
Chromosome    = paste0("chr", final_sig$chromosome_name),
Start         = final_sig$start_position,
End           = final_sig$end_position,
gene_ID       = final_sig$gene_ID,
negLog10FDR   = final_sig$negLog10FDR,
logFC         = final_sig$logFC,
meanCPMKidney = final_sig$meanCPMKidney,
meanCPMLiver  = final_sig$meanCPMLiver,
EnsembleID    = final_sig$ensembl_gene_id
)
nrow(bed_sig)
[1] 327
write.table(bed_sig, file.path(RESULTS_DIR, "DEGs_sig_01FDR_2FC.bed"),
sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)


```
Volcano plot
```
library(ggplot2)

final$significant <- with(final, FDR <= 0.01 & abs(logFC) >= 2)

volcano <- ggplot(final, aes(x = logFC, y = negLog10FDR, color = significant)) +
  geom_point(alpha = 0.5, size = 1) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red")) +
  geom_vline(xintercept = c(-2, 2), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.01), linetype = "dashed") +
  labs(x = "log2 fold change (liver vs kidney)",
       y = "-log10(FDR)", color = "Significant") +
  theme_bw()

ggsave(file.path(RESULTS_DIR, "volcano_plot.pdf"), volcano, width = 7, height = 6)

```

![image](images/hkltfmrbze.png)

The explanation for the results of this plot is answered in the summary section under question 6.


Heatmap of significant genes
```
library(pheatmap)


sig_rows <- with(final, FDR <= 0.01 & abs(logFC) >= 2 & !is.na(meanCPMLiver))

mat <- as.matrix(final[sig_rows, c("meanCPMKidney", "meanCPMLiver")])
rownames(mat) <- final$gene_ID[sig_rows]


mat_log <- log2(mat + 1)

png(file.path(RESULTS_DIR,"heatmap_sig_genes.pdf", width = 5, height = 8)
pheatmap(mat_log,
         scale = "row",              
         show_rownames = FALSE,   
         cluster_cols = FALSE,       
         main = "Significant genes: mean CPM by tissue")
         
dev.off()
```
![image](images/hjufblyugl.png)

The heatmap suggests that the genes identified as significantly differentially expressed between kidney and liver largely fall into tissue-restricted expression patterns. Several gene clusters appear to be expressed almost exclusively in one tissue. There are some cluster of genes which is highly expressed in liver where it is not in kidney and there are other which are partially expressed in both but showing consistent differences.






# 6 Differential expression using IGV
Comparing the results via bigwig files and the bed files we have in our results (of course after applying scale normalization) we can see that the tops genes which we determined in the previous steps have high expression regarding the tissue samples there.

![image](images/b1g9cf1umg.png)
regarding this image, we can see some wide regions although that is present in our bed file, but it is not significant according to what was defined by the threshold.

The image shows the differential expression for our 4 top genes.

First top gene: Pde6c
![Pde6c](images/r1_ej7yige.png)
Second top gene: Emx2
![Emx2](images/hku4ymyimg.png)
Fourth top gene: Vwa2
![Vwa2](images/rj_e1myizl.png)
Fifth top gene: Emx2os
![Emx2os](images/h1_4kq1ufl.png)




## 6.1 Enrichment
To utilize STRING website for gene network interaction analysis, we need to extract gene lists for each tissue: upregulated genes in kidney and upregulated genes in liver. The following code was used to produce these lists:

```

sig <- final[with(final, FDR <= 0.01 & abs(logFC) >= 2 & !is.na(external_gene_name)), ]


liver_up  <- unique(sig$external_gene_name[sig$logFC >= 2])
kidney_up <- unique(sig$external_gene_name[sig$logFC <= -2])

length(liver_up); length(kidney_up)  


writeLines(liver_up,  file.path(RESULTS_DIR, "liver_up_genes.txt"))
writeLines(kidney_up, file.path(RESULTS_DIR, "kidney_up_genes.txt"))

sig[sig$external_gene_name %in% c("Rbp4","Ttr","Cpt1a"),
    c("external_gene_name","logFC")]
    
cat(liver_up,  sep = "\n")
cat(kidney_up, sep = "\n")
```

Upon getting the gene lists, we uploaded them to STRING website.

After that, we have STRING protein–protein association network for genes up-regulated in embryonic liver (top) and kidney (bottom) at timepoint E14.5–E15.5. Nodes represent proteins and edges represent functional associations, with edge colour denoting evidence type (experimental, database, co-expression, text-mining) and thickness denoting confidence.
The other kind of graph is GO Biological Process enrichment for genes up-regulated in embryonic liver (top) and kidney (bottom) at timepoint E14.5–E15.5. Terms were obtained from STRING and are grouped at 0.8 similarity (right-hand bars). The point size indicates the number of DE genes annotated to each term and colour indicates FDR.
### Liver upregulated gene network
![up_liver_gene_network](images/rylrce5lml.png)
The dense lower-central module comprises the *Cyp2c* cytochrome P450 cluster (*Cyp2c23/29/37/etc*) together with glutathione S-transferases (*Gstp1*, *Gstp2*), *Aldh3b1* and the efflux transporter *Abcc2*, and directly accounts for the epoxygenase P450 and xenobiotic metabolism terms in the GO enrichment. A second connected arm links lipid-handling and mitochondrial ß-oxidation enzymes (*Acsl5*, *Acaa2*, *Scd1*, etc), consistent with the onset of hepatic lipid metabolism, while a smaller module of immune and coagulation factors (*Csf1r*, *Cd274*, *Fas*, *Fermt3*, *Proc*, *Habp2*, *Mbl2*) reflects the fetal liver's dual role as a haematopoietic organ and the emerging source of plasma proteins.
### Enriched biological processes in liver
![enrichment_Process_sim0.8_graph](images/sk8b_gcufl.png)
The strongest signal, the epoxygenase P450 pathway, together with xenobiotic and long-chain fatty acid metabolism, reflects the onset of hepatocyte metabolic differentiation and cytochrome P450 expression during late gestation.

### Kidney upregulated gene network
![up_kidney_gene_network](images/r1rnqx9ifg.png)

The upper-right module contains the canonical nephrogenic regulatory programme, such as *Emx2*, *Pax2*, *Lhx1*, *Gata3*, *Wnt9b*, *Dkk1* and *Foxd1*. They belong to ureteric bud signalling, nephron progenitor specification and stromal identity, and provides independent confirmation that the differential expression direction is correctly assigned. The dense cluster at lower left comprises the clustered protocadherins (*Pcdha/b/g*)
### Enriched biological processes in kidney
![enrichment_Process_sim0.8_graph_kidney](images/hkhwig5ifl.png)




# 7 Summary
1.Here we used STAR alignment tool which is a gold standard for RNA-seq alignment. This tool is spliced aware meaning it considers exons, entrons, splicing. Another tool is HISAT2 whic is also spliced-aware but the accuracy is less than the STAR. Also using HISAT2 we can not get quantification of the reads.

2.The ***star_rsem*** folder contains two types of RSEM output files: .genes.results and .isoforms.results. The .genes.results files give the expression values summarized at the gene level, meaning all transcripts belonging to the same gene are combined into one value per gene. The .isoforms.results files instead give the expression at the transcript level, reporting a separate value for each individual isoform of a gene. The main difference is therefore the resolution: gene-level results describe the overall expression of a gene, while isoform-level results show how expression is split between the different transcript variants produced by alternative splicing. Gene-level values are generally more reliable, because assigning reads to specific isoforms is more uncertain, which is why the gene-level files are used for the differential expression analysis.

3.The purpose of tximport is to import the quantification output from tools such as RSEM into R and convert it into a format that can be used for downstream differential expression analysis. Instead of reading each sample's results file manually, tximport collects the expression estimates (such as counts and transcript lengths) from all samples and combines them into a single matrix of genes by samples. It can also summarize transcript-level estimates up to the gene level when needed. Importantly, it passes along information about transcript lengths, which allows tools like edgeR to correct for biases and produce more accurate results. In our workflow, tximport was used to load the RSEM .genes.results files and build the count matrix that served as the input for the edgeR analysis.

https://www.bioconductor.org/packages//release/bioc/vignettes/tximport/inst/doc/tximport.html


4.The purpose of this step is to add genomic coordinates and gene information to our differential expression results, which are needed later to create the bedGraph and BED files for visualization in IGV.

```
#The useMart opens a link to Ensembl's BioMart database. "ensembl" picks the Ensembl gene database, and dataset = "mmusculus_gene_ensembl" narrows it to the mouse dataset

biomartConnection <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")
```
```
#getBM runs the query. attributes lists the columns you want back — for every mouse gene: its Ensembl ID, gene name/symbol, text description, chromosome, and start/end coordinates. mart = biomartConnection tells it to use the mouse connection you just opened. The result, geneAnnotation, is a data.frame with one row per gene and those six columns. This is where the genomic coordinates come from
geneAnnotation <- getBM(
  attributes = c("ensembl_gene_id", "external_gene_name", "description",
                 "chromosome_name", "start_position", "end_position"),
  mart = biomartConnection
)
```
```
#The merge function then joins this annotation to our edgeR results, matching the gene identifier in our results (gene_ID) to the gene name in the annotation (external_gene_name). Using all.x = TRUE keeps all genes from our results even if no annotation was found, so no genes are lost
merged <- merge(results, geneAnnotation,
                by.x = "gene_ID", by.y = "external_gene_name",
                all.x = TRUE)
merged
```
However, biomaRt server is often down and inaccessible. In that case, we would access the annotation using useEnsamble() function. This will not get the external_gene_name, but it fetches gene regions with gene_ID and Ensamble_ID that we can use for downstream analysis as well.

5.The purpose of exploratory analysis is to get a general overview of the data and check its quality before performing the main differential expression analysis. It helps to identify any problems early, such as low-quality samples or outliers, and to confirm that the samples group together in the expected way. For example, the MDS/PCA plot showed that the liver and kidney samples separated clearly and that replicates clustered together, which confirmed that tissue type is the main source of variation and that the data are of good quality.

6.The volcano plot shows each gene's log2 fold change (x-axis) against its significance as -log10(FDR) (y-axis), comparing liver and kidney. The dashed lines mark the thresholds (|log2FC| ≥ 2 and FDR ≤ 0.01), and genes passing both are coloured red: those on the right are higher in liver, those on the left higher in kidney. Significant genes appear on both sides in similar numbers, showing that each tissue has its own set of strongly enriched genes. The genes in the top corners (large fold change and high significance) are the most robust tissue-specific markers, while the grey points near the centre show no meaningful difference. Overall, the plot confirms a strong, widespread gene expression difference between the two tissues.

7.log2FC stands for log2 fold change, and it measures how strongly a gene's expression differs between two conditions, here liver and kidney.

log2FC = log2​(liver expression​)−log2​(kidneyexpression​)

8.P-adjusted values are used instead of raw p-values because in differential expression analysis we test thousands of genes at the same time. A p-value of 0.05 means there is a 5% chance of a false positive for a single test, but when thousands of tests are performed, many genes will appear significant just by chance. For example, testing 10,000 genes at p < 0.05 would give around 500 false positives even if no genes were truly different. To correct for this multiple testing problem, the p-values are adjusted (for example using the Benjamini-Hochberg method to control the false discovery rate). The adjusted value, or FDR, tells us the expected proportion of false positives among the genes we call significant, so an FDR of 0.01 means about 1% of the selected genes are expected to be false. Using adjusted values therefore makes the list of significant genes much more reliable, which is why we filtered our results using FDR instead of the raw p-value.







# Integrative analysis
## 2) Integrative data exploration in IGV
We tried to look at our highly expressed genes in the IGV.
Regarding gene vwa2 in kidney at time point 15.5, the promoter region is highly methylated, where the gene body is partially methylated. Also we can see that the methylation activation marks (H3K4me1,H3K4me3,H3K9ac) are highly methylatedwhere as the repression marks(H3K9me3,H3K27me3)are partially methylated.

![FastQC on raw data (11)](images/by7pk2xife.png)

Active promoters (Pr_B in ChromHMM) consistently overlap with unmethylated regions (UMR) in the MethylSeekR segmentation, as seen at the Vwa2 promoter. The flanking Polycomb-repressed state (Het_P) instead overlaps with hypomethylated regions (HMR), showing a slightly higher intermediate methylation level at the promoter's borders. Elsewhere in the locus, weak enhancer, transcription, and no-signal ChromHMM states all just default to the background partially methylated domain (PMD), with no distinct methylation signature. This agreement between two independent assays (ChIP-seq vs. bisulfite sequencing) confirms that active promoters are reliably marked by local DNA hypomethylation.

There is no concesus pattern seen in promoter and gene body regarding UMR and PMD, HMR regions.
For example, in Emx2 gene both the promoter and the gene bodyare placed in UMR region.

We have accessiblity peaks at promoter regions and in exon regions ans some are scattered with in the gene body.

Here we can see the two example of genes in our data, where the first gene Vwa2 is unmethylated and have high accecibility but at the same time not expressed in liver. Most likely it is in bivalent chromatin/domain state, which in this case is expressed highly in kidney driven by high acetylation in H3K9ac.

![FastQC on raw data (13)](images/syl8lazz8mx.png)

![FastQC on raw data (12)](images/h1wc-zzlmx.png)


However, the second unexpressed gene example is Tdrd1. It is fully high methylated from promoter to gene bod. This gene is highly methylated in liver and partially in kidney so we have distinct expression in kindey.
In this gene, we have highly methylation in liver promote while partially methylated in kidney. While there are several enhancer regions in the kidney that can lead to ghigh expression of this gene in kidney although it is partially methylated.

![image](images/sj86kmfuzx.png)

## 3 Integrative analysis
```
WORK_DIR = "/vol/COMPEPIWS/groups/rnaseq2/workfolder"
setwd(WORK_DIR)
getwd()

RESULTS_DIR = "/vol/COMPEPIWS/groups/rnaseq2/results"
RESULTS_INT = file.path(WORK_DIR, "downstream/integration")

atac <- read.table(file.path(WORK_DIR, "diffTab_consensuspeaks_annotated_8969.tsv"), header=TRUE, sep="\t")
degs <- read.table(file.path(RESULTS_DIR, "downstream/DEGs_complete.bed"), header=FALSE, sep="\t")
colnames(degs) <- c("Chromosome","Start","End","gene_ID","negLog10FDR",
                    "logFC","meanCPMKidney","meanCPMLiver","EnsembleID")

idx <- match(atac$nearest_gene, degs$gene_ID)

combined <- data.frame(
  gene_name    = atac$nearest_gene,
  distance     = atac$distance_to_tss,
  logCPM_liver  = log10(degs$meanCPMLiver[idx]  + 1),
  logCPM_kidney = log10(degs$meanCPMKidney[idx] + 1),
  logFPKM_liver  = atac$meanLog10FpkmGrp2_liver,
  logFPKM_kidney = atac$meanLog10FpkmGrp1_kidney,
  logFC_expr = degs$logFC[idx],          # RNA logFC (kidney vs liver)
  logFC_acc  = atac$log2FoldChange        # ATAC logFC (kidney vs liver)
)

library(ggplot2)
p_liver <- ggplot(combined, aes(x = logFPKM_liver, y = logCPM_liver)) +
  geom_point(alpha = 0.4, color = "firebrick") +
  labs(x = "log accessibility FPKM (liver)", y = "log expression CPM (liver)",
       title = "Liver: accessibility vs expression") +
  theme_bw()
ggsave(file.path(RESULTS_INT, "scatter_acc_expr_liver.pdf"), p_liver, create.dir = TRUE)

p_kidney <- ggplot(combined, aes(x = logFPKM_kidney, y = logCPM_kidney)) +
  geom_point(alpha = 0.4, color = "steelblue") +
  labs(x = "log accessibility FPKM (kidney)", y = "log expression CPM (kidney)",
       title = "Kidney: accessibility vs expression") +
  theme_bw()
ggsave(file.path(RESULTS_INT, "scatter_acc_expr_kidney.pdf"), p_kidney)

cor(combined$logFPKM_liver,  combined$logCPM_liver,  use = "complete.obs")
cor(combined$logFPKM_kidney, combined$logCPM_kidney, use = "complete.obs")


promoter <- combined[abs(combined$distance) < 1000, ]
nrow(promoter)

cor(promoter$logFPKM_liver,  promoter$logCPM_liver,  use = "complete.obs")
cor(promoter$logFPKM_kidney, promoter$logCPM_kidney, use = "complete.obs")

plot <- ggplot(promoter, aes(x = logFPKM_liver, y = logCPM_liver)) +
  geom_point(alpha = 0.4, color = "firebrick") + theme_bw() +
  labs(title = "Liver promoters (<1kb): accessibility vs expression")
ggsave(file.path(RESULTS_INT, "promoter_liver_acc_expr.pdf"), plot, width = 7, height = 6)

plot_kidney <- ggplot(promoter, aes(x = logFPKM_kidney, y = logCPM_kidney)) +
  geom_point(alpha = 0.4, color = "steelblue") + theme_bw() +
  labs(title = "Kidney promoters (<1kb): accessibility vs expression")
ggsave(file.path(RESULTS_INT, "promoter_kidney_acc_expr.pdf"), plot_kidney, width = 7, height = 6)

# flag which quadrant / agreement each point is in
promoter$direction <- ifelse(promoter$logFC_acc > 0 & promoter$logFC_expr > 0, "Up in kidney",
                             ifelse(promoter$logFC_acc < 0 & promoter$logFC_expr < 0, "Up in liver",
                                    "Discordant"))

diff_cor <- ggplot(promoter, aes(x = logFC_acc, y = logFC_expr, color = direction)) +
  geom_point(alpha = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("Up in kidney" = "steelblue",
                                "Up in liver"  = "firebrick",
                                "Discordant"   = "grey60")) +
  labs(x = "log2FC accessibility (kidney vs liver)",
       y = "log2FC expression (kidney vs liver)",
       color = "Direction",
       title = "Differential accessibility vs expression (promoters)") +
  theme_bw()
ggsave(file.path(RESULTS_INT, "diff_acc_exp_promoters.pdf"), diff_cor, width = 7, height = 6)
```

### Task 7, Correlation only promotor region
```
cor(promoter$logFPKM_liver,  promoter$logCPM_liver,  use = "complete.obs")
[1] 0.7007231
cor(promoter$logFPKM_kidney, promoter$logCPM_kidney, use = "complete.obs")
[1] 0.5565936
```
![image](images/r130l0x8zx.png)
![image](images/r1qzv0eimx.png)


Within each tissue, promoter accessibility and expression show the expected positive correlation — genes with more open promoters tend to be more highly expressed. But the relationship isn't perfectly tight, especially at low accessibility, which reflects that promoter accessibility alone doesn't fully determine expression level — other regulatory inputs like transcription factor availability and enhancer activity also can play a role.

### Task 7, Correlation in the whole genome
```
cor(combined$logFPKM_liver,  combined$logCPM_liver,  use = "complete.obs")
[1] 0.3209137

cor(combined$logFPKM_kidney, combined$logCPM_kidney, use = "complete.obs")
[1] 0.110447
```

![image](images/skumdrg8me.png)
![image](images/sjpvp0eifx.png)

This shows the same accessibility-versus-expression relationship as before, but now across all accessible regions genome-wide — not just promoters. Each dot is one region, kidney on the left, liver on the right, plotting chromatin accessibility on the x-axis against expression of the nearby gene on the y-axis.
we can still see the same overall trend — more accessible regions tend to be associated with higher expression — but the relationship is noticeably noisier and more spread out than the promoter-only version. That's expected: this set includes distal elements like enhancers, which regulate expression more indirectly and less predictably than a gene's own promoter. An open enhancer doesn't guarantee high expression the way an open promoter does — it depends on which gene it's actually targeting, how far away that gene is, and whether other regulatory inputs are also active.


### Task 7, Correlation between differential accessibility 
```
cor(promoter$logFC_acc, promoter$logFC_expr, use = "complete.obs")
[1] 0.6236562
```


![image](images/by1zvfmifl.png)

This plot shows differential promoter accessibility versus differential gene expression (log2 fold change, kidney vs liver). Each point is a gene promoter: points to the right are more accessible in kidney, points in the upper half more expressed in kidney (left/bottom = liver). Points are colored by agreement between the two measures — blue (upper right) = concordant kidney-up, red (lower left) = concordant liver-up, grey = discordant. Most points fall along the diagonal (blue upper-right, red lower-left) rather than scattering across all quadrants, showing that genes gaining promoter accessibility in a tissue also tend to gain expression in that tissue. This positive correspondence is consistent with chromatin accessibility at promoters playing a regulatory role in establishing tissue-specific expression programs.



### **Task 4a**
![image](images/hj_g0bquzx.png)

Here, we see that most DMRs fall in open regulatory chromatin 
(promoter/enhancer) in kidney (4051, 65.9%), while in liver the same regions are more often closed (2873, 46.8%) or heterochromatic (441, 7.2%). This suggests that a large 
part of the differentially methylated regions act as active regulatory elements in the kidney but are repressed in the liver, which fits with the morphogenesis and nephron patterning programme still running at E14.5–E15.5. However, we should keep in mind that the "Closed" category here mixes non-signal, transcription and mixed states, so part of it may still be transcriptionally active gene body rather than truly inactive 
chromatin.

### Task 4b
![image](images/rytxcz58zl.png)

Number of DMRs associated with differential peak chromatin accesibility:
```
n_acc_kidney; n_acc_liver
 [1] 105
 [1] 498
```

If we look only at the number, we see that liver has higher differential chromatin accessibility peaks compared to kidney. Although this seems to suggests higher dynamic happening in the liver that has dual biological functionality at fetal stage and highly producing red blood cells, but we cannot be sure of this information by only looking at the number/the plot. However, from the barplot, we can infer that not all DMRs are associated with peaks, but almost all peaks are associated with DMRs.

### **Task 5b**
![image](images/rygf4gclmg.png)
![image](images/sj-cnf5uge.png)


Regarding the heat map,the figure shows that DNA methylation is linked to gene expression, but the direction depends on the region. At promoters the relationship is negative (more methylation, less expression), while in gene bodies it is positive (more methylation, more expression). This is why looking at all DMRs together gave a weaker or mixed correlation — the promoter and gene-body regions pull in opposite directions, and separating them makes each relationship much clearer.what we can see in promoter part in clusters 3 and 4 we can can obviously see more expression where there is low methylation(despite some minor exceptions)Where in cluster of 1 and 2 the low expression and we see more methylation although some bends looks blue.
In the gene body regardless of expression the methylation is high.



> n_dmrs
[1] 9921
> n_unique_gene
[1] 1681



![image](images/b1b7x6bifg.png)
As dnmr > unique genes ,then many genes have multiple DMRs — meaning methylation changes cluster around certain genes rather than being one-per-gene. That suggests some genes are heavily targeted by differential methylation (multiple regulatory regions changing), which often marks strongly tissue-regulated genes. 

```

library(dplyr)
library(ComplexHeatmap)


## ---------------------------------------------------------------------------
## Config
## ---------------------------------------------------------------------------

degs_file         <- "/vol/COMPEPIWS/groups/rnaseq2/results/downstream/DEGs_complete.bed"
promoter_dmr_file <- "/vol/COMPEPIWS/groups/shared/WGBS/wgbs2/differential/differential_methylation_data/diffMethTable_region_cmp1_promoters.csv"
genebody_dmr_file <- "/vol/COMPEPIWS/groups/shared/WGBS/wgbs2/differential/differential_methylation_data/diffMethTable_region_cmp1_genes.csv"

out_dir <- "."

## Set TRUE to restrict heatmaps to significant DEGs only (FDR/logFC
## cutoffs below), as one of the variants explored in the original session.
filter_sig_degs <- FALSE
fdr_cutoff      <- 0.01
logfc_cutoff    <- 2

n_clusters <- 4   # row_km for the clustered heatmap in each pair

dmr_group1_label <- "Kidney"
dmr_group2_label <- "Liver"

deg_colnames <- c("Chromosome", "Start", "End", "gene_ID",
                  "negLog10FDR", "logFC", "meanCPMKidney", "meanCPMLiver",
                  "EnsemblID")

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------

# Pick the first column name (from a set of plausible candidates) that
# actually exists in `df`; stop with a clear message otherwise.
resolve_col <- function(df, candidates, field_label, file_path) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) {
    stop(
      "Could not find a column for '", field_label, "' in:\n  ", file_path,
      "\nTried: ", paste(candidates, collapse = ", "),
      "\nColumns present: ", paste(colnames(df), collapse = ", "),
      "\n-> add the correct column name to the candidates list in load_dmr_region()."
    )
  }
  hit[1]
}

# Load one diffMethTable_region_cmp1_*.csv file and standardize the columns
# we need down to: symbol, meth_g1, meth_g2, fdr, diff.
load_dmr_region <- function(path) {
  d <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  
  symbol_col <- resolve_col(d, c("symbol", "Symbol", "gene_symbol", "external_gene_name"),
                            "gene symbol", path)
  # RnBeads sometimes names the group columns "g1"/"g2", and sometimes uses
  # the actual group label (e.g. "mean.mean.kidney"/"mean.mean.liver") -
  # try both, driven by dmr_group1_label / dmr_group2_label from the config.
  g1_col     <- resolve_col(d, c("mean.mean.g1", "mean.g1", "meth.g1", "mean.diffmeth.g1",
                                 paste0("mean.mean.", tolower(dmr_group1_label)),
                                 paste0("mean.", tolower(dmr_group1_label)),
                                 paste0("mean.mean.", dmr_group1_label)),
                            "mean methylation, group 1", path)
  g2_col     <- resolve_col(d, c("mean.mean.g2", "mean.g2", "meth.g2", "mean.diffmeth.g2",
                                 paste0("mean.mean.", tolower(dmr_group2_label)),
                                 paste0("mean.", tolower(dmr_group2_label)),
                                 paste0("mean.mean.", dmr_group2_label)),
                            "mean methylation, group 2", path)
  fdr_col    <- resolve_col(d, c("comb.p.adj.fdr", "combinedRank.p.adj.fdr", "p.adj.fdr"),
                            "adjusted p-value / FDR", path)
  diff_col   <- resolve_col(d, c("mean.mean.diff", "mean.diff", "meth.diff"),
                            "methylation difference", path)
  
  out <- data.frame(
    symbol   = d[[symbol_col]],
    meth_g1  = d[[g1_col]],
    meth_g2  = d[[g2_col]],
    meth_fdr = d[[fdr_col]],
    meth_diff = d[[diff_col]],
    stringsAsFactors = FALSE
  )
  
  out <- out[!is.na(out$symbol) & out$symbol != "", ]
  out
}

# Join a region's DMR table to the DEGs, collapse to one row per gene, and
# build the aligned methylation / expression matrices used for the heatmaps.
build_gene_matrices <- function(dmr, degs, filter_sig = FALSE,
                                fdr_cutoff = 0.01, logfc_cutoff = 2) {
  joined <- merge(dmr, degs, by.x = "symbol", by.y = "gene_ID", all.x = TRUE)
  joined <- joined[!is.na(joined$meanCPMKidney) & !is.na(joined$meanCPMLiver), ]
  
  if (filter_sig) {
    joined <- joined[joined$FDR <= fdr_cutoff & abs(joined$logFC) >= logfc_cutoff, ]
  }
  
  per_gene <- joined %>%
    group_by(symbol) %>%
    summarise(
      meth_g1       = mean(meth_g1, na.rm = TRUE),
      meth_g2       = mean(meth_g2, na.rm = TRUE),
      meanCPMKidney = first(meanCPMKidney),
      meanCPMLiver  = first(meanCPMLiver)
    ) %>%
    as.data.frame()
  
  per_gene <- per_gene[order(per_gene$meanCPMLiver), ]
  
  meth_mat <- as.matrix(per_gene[, c("meth_g1", "meth_g2")])
  rownames(meth_mat) <- per_gene$symbol
  colnames(meth_mat) <- c(dmr_group1_label, dmr_group2_label)
  
  cpm_mat <- log2(as.matrix(per_gene[, c("meanCPMKidney", "meanCPMLiver")]) + 1)
  rownames(cpm_mat) <- per_gene$symbol
  colnames(cpm_mat) <- c("Kidney", "Liver")
  
  stopifnot(identical(rownames(meth_mat), rownames(cpm_mat)))
  
  list(meth = meth_mat, cpm = cpm_mat, per_gene = per_gene)
}

# Produce the two paired heatmaps for a region: one clustered on expression
# (methylation panel follows that row order), one clustered on methylation
# (expression panel follows that row order).
make_paired_heatmaps <- function(meth_mat, cpm_mat, region_label, out_dir, n_clusters) {
  
  ## 1. Clustered on expression
  ht_expr <- Heatmap(cpm_mat, name = "log2 CPM", row_km = n_clusters,
                     cluster_columns = FALSE, show_row_names = FALSE,
                     column_title = paste(region_label, "- Expression (clustered)"))
  ht_meth <- Heatmap(meth_mat, name = "methylation", cluster_rows = FALSE,
                     cluster_columns = FALSE, show_row_names = FALSE,
                     column_title = paste(region_label, "- Methylation"))
  
  pdf(file.path(out_dir, paste0(region_label, "_clustered_by_expression.pdf")),
      width = 7, height = 9)
  draw(ht_expr + ht_meth)
  dev.off()
  
  ## 2. Clustered on methylation
  ht_meth_cl <- Heatmap(meth_mat, name = "methylation", row_km = n_clusters,
                        cluster_columns = FALSE, show_row_names = FALSE,
                        column_title = paste(region_label, "- Methylation (clustered)"))
  ht_expr_fx <- Heatmap(cpm_mat, name = "log2 CPM", cluster_rows = FALSE,
                        cluster_columns = FALSE, show_row_names = FALSE,
                        column_title = paste(region_label, "- Expression"))
  
  pdf(file.path(out_dir, paste0(region_label, "_clustered_by_methylation.pdf")),
      width = 7, height = 9)
  draw(ht_meth_cl + ht_expr_fx)
  dev.off()
  
  invisible(NULL)
}

## ---------------------------------------------------------------------------
## Run: DEGs are shared across both regions, DMRs differ
## ---------------------------------------------------------------------------

degs <- read.table(degs_file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(degs) <- deg_colnames
degs$FDR <- 10^(-degs$negLog10FDR)

regions <- list(
  list(label = "promoter", file = promoter_dmr_file),
  list(label = "genebody", file = genebody_dmr_file)
)

for (region in regions) {
  message("Processing region: ", region$label)
  
  dmr  <- load_dmr_region(region$file)
  mats <- build_gene_matrices(dmr, degs,
                              filter_sig = filter_sig_degs,
                              fdr_cutoff = fdr_cutoff,
                              logfc_cutoff = logfc_cutoff)
  
  message("  genes with matched methylation + expression data: ", nrow(mats$per_gene))
  
  make_paired_heatmaps(mats$meth, mats$cpm, region$label, out_dir, n_clusters)
}

message("Plots as PDFs written to: ", normalizePath(out_dir))
```
