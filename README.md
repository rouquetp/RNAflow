
# RNAFlow : a SLURM optimised RNAseq analysis pipeline

This bioinformatic pipeline analyses human paired-end RNA sequencing data (compatible with Illumina). It takes a samplesheet and FASTQ files as input, performs trimming, reads quality control, alignment, quantification, detection of aberrant expression, aberrant splicing, and allele-specific expression. This pipeline also includes variant calling from RNAseq data and produces IGV reports for candidate variants.

## Table of Contents
  * [Main Steps](#main-steps)
  * [RNA Variant Calling](#rna-variant-calling)
  * [Reference files](#reference-files)
  * [Usage](#usage)
  * [Parameters](#parameters)
  * [Allele Specific Expression](#allele-specific-expression)
  * [Requirements](#requirements)
  * [Bugs](#bugs)

## Main Steps

### Pre-processing reads

- ```01_Trimming.sh```

Pre-process FastQ files using [fastp](https://github.com/OpenGene/fastp), it removes low quality reads and trim automatically adapter sequences.

### Quality control

- ```02_FastQC.sh```

This step uses [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) and [MultiQC](https://multiqc.info/) for quality control. FastQC provide a simple way to do some quality control checks on FastQ reads. It gives a quick overview of whether the data has any problems of which you should be aware before doing any further analysis. MultiQC aggragate results across all samples into a single HTML report.

### STAR alignment

- ```03_1_STAR_Alignment.sh```

FastQ RNA-seq data will be aligned to the reference genome using the splice-aware aligner, [STAR](https://github.com/alexdobin/STAR). STAR has a high accuracy and outperforms other aligners (especially for INDELS), and get better alignments around novel splice junctions.

The reference genome sequence used is the primary assembly GRCh38 excluding ALT, HLA, and Decoy contigs (which may cause fragments to map in multiple locations). ALT, HLA, and Decoy contigs were excluded from the reference genome FASTA using the Python code described in the GTEx pipeline [here](https://github.com/broadinstitute/gtex-pipeline/blob/master/TOPMed_RNAseq_pipeline.md).

The comprehensive gene annotation used is the GENCODE 42 annotation. To simplify the quantification step, the annotation was collapsed with the script ```collapse_annotation.py``` used in the [GTEx pipeline](https://github.com/broadinstitute/gtex-pipeline/tree/master/gene_model). All isoforms of a gene are combined into a single transcript, and the gene-level quantification is only based on this collapsed gene model according to the following rules:
- Transcripts annotated as “retained_intron” or “read_through” are excluded.
- The union of all exon intervals of each gene is calculated.
- Overlapping intervals between genes are included from all genes.

The reference genome should be indexed with STAR. Here, the reference genome was previously indexed with STAR using the script ```STAR_Index.sh``` with the command ```sbatch STAR_Index.sh``` (adjust path).

- ```03_2_Markduplicates.sh```

This script uses [MarkDuplictes](https://gatk.broadinstitute.org/hc/en-us/articles/13832748517275-MarkDuplicates-Picard-) (Picard) to locate and tag duplicate reads in a BAM file, where duplicate reads are defined as originating from a single fragment of DNA. It is generally recommended to not remove duplicates when working with RNA-seq data, unless using UMIs. Here, duplicate reads are annotated but not removed from BAM files.

### Quantification

- ```04_1_FeatureCounts.sh```

[FeatureCounts](https://subread.sourceforge.net/featureCounts.html#:~:text=featureCounts%20is%20a%20highly%20efficient,and%20genomic%20DNA%2Dseq%20reads.) assigns and counts mapped sequencing reads to genomic features such as genes, exons and introns. Here, quantification is done at gene-level, exon-level and intron-level. Annotation file is required to count the reads from the BAM files. The collapsed gene model GTF annotation was used to extract only gene, exon and intron chromosomal coordinates separately using an in-house python script ```GTF_conversion.py``` for gene-level, exon-level and intron-level quantification. Here, only protein coding genes were concerned and analyzed afterward.

- ```04_2_TPMcounts.sh```

This script merge counts from all sample into a single count file for each fragment quantification (gene, exon, intron). Then TPM normalization is performed on gene-level quantification, this normalization will be used to remove genes with low expression level.

### OUTRIDER: detection of aberrant expression and aberrant splicing

- ```05_Outrider_analysis.sh```

[OUTRIDER](https://github.com/gagneurlab/OUTRIDER) (Outlier in RNA-Seq Finder) is a tool to find aberrantly expressed genes in RNA-seq samples. It does so by fitting a negative binomial model to RNA-seq read counts, correcting for variations in sequencing depth and apparent co-variations across samples. To capture commonly seen biological and technical contexts, an autoencoder models co-variations in an unsupervised fashion and predicts read count expectations. The algorithm detects outliers in gene expression where the read counts significantly deviate from the expected patterns observed across genes in an RNA sequencing dataset.

Here, OUTRIDER will be run to detect outliers at gene-level, exon-level, intron-level. Gene-level outlier detection will reveal aberrant expression of genes. At Exon-level and intron-level, aberrant expression of exon or intron is related to aberrant splicing event. 
At least 60 samples are required for the detection of outliers, a larger cohort size is recommanded. Thus, [GTEx Analysis V8](https://gtexportal.org/home/datasets) skeletal muscle RNA-seq samples were retrieved and quantification was done on BAM files. 117 GTEx samples will be added to the cohort during OUTRIDER analysis. GTEx sample selection is as follows :
- Fast death only (violent and natural causes)
- No autolysis or minimal autolysis (autolysis score = 0)
- No atrophy phenotype
- RNA integrity number > 7

To obtain the best fitting model, OUTRIDER requires to discard genes that are not expressed or lowly expressed in samples. The default threshold (see Parameters) is to remove genes in which 95% of samples have a TPM value less than 1 TPM value. ```QC_gene_filter.py``` generates a heatmap corresponding to genes left in the analysis with different threshold value of percentile and TPM.

### Plots results

- ```06_PlotResults.sh```

This script will generate for samples containing outliers (genes, exons and introns) different plots including PCA plot before and after normalization, volcano plot, [sashimi plot](https://github.com/guigolab/ggsashimi), expression rank plot.

## RNA Variant Calling

The variant calling on RNA-seq data is mainly done with [GATK4](https://gatk.broadinstitute.org/hc/en-us/articles/360035531192-RNAseq-short-variant-discovery-SNPs-Indels-). This pipeline will keep candidate RNA variants from OUTRIDER results. However if the coverage is low or the outlier is a loss of expression, there will be no variants detected from RNA-seq data. Thus, DNA-seq variant calling can give more insight compared to RNA-seq variant calling (see [Appendix: DNA Variant Calling]).

- ```vcf_01_AddRG.sh```

[AddOrReplaceReadGroups](https://gatk.broadinstitute.org/hc/en-us/articles/360037226472-AddOrReplaceReadGroups-Picard-)
Assigns all the reads in a BAM file to a single new read-group. Required for further analysis.

- ```vcf_01_Intervals.sh```

Generate BED file for each sample containing genomic intervals over which to operate. Genomic intervals of interest correspond to outlier genes coordinates (+/- 1000 bp flanking genes) from OUTRIDER.

- ```vcf_02_SplitNCigarReads.sh```

[SplitNCigarReads](https://gatk.broadinstitute.org/hc/en-us/articles/13832774383643-SplitNCigarReads)
Splits reads (BAM file) that contain Ns in their cigar string (e.g. spanning splicing events in RNAseq data). This step splits reads with N in the cigar into multiple supplementary alignments (exon segments) and hard clips mismatching overhangs. To speed up analysis, intervals over which to operate are provided (ie, only outliers coordinates).

- ```vcf_03_BaseRecalibrator.sh```

[BaseRecalibrator](https://gatk.broadinstitute.org/hc/en-us/articles/13832708374939-BaseRecalibrator)
Generates recalibration table for Base Quality Score Recalibration (BQSR). This step is performed per-sample and consists of applying machine learning to detect and correct for patterns of systematic errors in the base quality scores, which are confidence scores emitted by the sequencer for each base. Then, [ApplyBQSR](https://gatk.broadinstitute.org/hc/en-us/articles/13832692459163-ApplyBQSR) tool recalibrates the base qualities of the input reads based on the recalibration table produced by the BaseRecalibrator tool, and outputs a recalibrated BAM file. To speed up analysis, intervals over which to operate are provided (ie, only outliers coordinates).

- ```vcf_04_HaplotypeCaller.sh```

[HaplotypeCaller ](https://gatk.broadinstitute.org/hc/en-us/articles/13832687299739-HaplotypeCaller)
Call germline SNPs and indels via local re-assembly of haplotypes in an active region. To speed up analysis, intervals over which to operate are provided (ie, only outliers coordinates).

- ```vcf_05_VariantFiltration.sh```

[VariantFiltration](https://gatk.broadinstitute.org/hc/en-us/articles/13832750065947-VariantFiltration) [bcftools](https://samtools.github.io/bcftools/bcftools.html)
Filter variant calls based on allele depth (AD), depth of coverage (DP) and Phred-scaled probability that a REF/ALT polymorphism exists at this site (QUAL).
Analyzed intervals correspond to outliers coordinates, thus variants were already filtered once at the beginning.

- ```vcf_06_AnnotVEP.sh```

Annotate filtered vcf using [VEP108](https://www.ensembl.org/info/docs/tools/vep/script/index.html).

- ```vcf_07_vcf_to_tsv.sh```

Convert annotated vcf format to tsv format.

- ```vcf_08_Priorization.sh```

Prioritize annotated variants based on gnomAD allele frequency (AF) and rank variants by [CADD score](https://cadd.gs.washington.edu/).

- ```vcf_09_Reports.sh```

Generate [IGV reports](https://github.com/igvteam/igv-reports) for annotated variants.

### Appendix: DNA Variant Calling 

If you want to prioritize variants from DNA-seq data, you need a VEP annotated VCF (from DNA-seq) file and outlier tsv files from OUTRIDER.
Modify manually ```Genome_vcf_outliers.sh``` and run with ```sbatch Genome_vcf_outliers.sh```.

## Reference files

The reference folder contains the following files needed for this pipeline:
- ```GRCh38.p13.genome.fa```: GRCh38 reference genome with its index and dictionary 
- ```gencode.v42.annotation.gtf```: GENCODE 42 annotation
- ```gencode.v42.collapsed.version.gtf```: Collapsed gene model annotation
- ```annot_sashimi.gtf```: Annotation for sashimiplot (the same as GENCODE 42 annotation but Ensembl IDs are replaced by HGNC name)
- ```gene_positions.tsv```: TSV containing genes coordinates
- ```samplesheet_GTEX.csv```: Samplesheet containing GTEx samples infos 
- ```samplesheet_example.csv```: Example of samplesheet for OUTRIDER

Folders:
- ```protein_coding```: contains GTF annotation for genes, exons and introns separately (used for quantification). Contains ```gencode.v42.protein.coding.genes.gtf```, ```gencode.v42.protein.coding.exons.gtf```, ```gencode.v42.protein.coding.introns.gtf```
- ```STAR-index```: STAR index generated by ```STAR_Index.sh``` (used for alignment)
- ```vcf_known_sites```: Known variant sites from dbSNP and ClinVar ([NIH](https://www.ncbi.nlm.nih.gov/variation/docs/human_variation_vcf/)), used during ```vcf_03_BaseRecalibrator.sh```. Contains ```All_20180418.vcf```, ```clinvar_20170905.vcf```, ```common_all_20180418.vcf``` (with vcf index)

## Usage

### Samplesheet

First, prepare a samplesheet with your input data that looks as follows (an example is available at ```/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference/samplesheet_example.csv```) :

Samples can be from different sequencing batch, OUTRIDER should correct this biais. However, sequencing technique have to be similar and limiting the diversity of sequencing batch would improve the results.

In this example, there are 3 conditions (Myopathy, Control, Myalgia), 2 different sequencing batches or sets (Malrarwglap, Gentaumix), and no info on age. 
```csv
sampleID;condition;set;sex;age
B00IOBH;Myopathy;Malrarwglap;Male;
B00IOBI;Myopathy;Malrarwglap;Female;
B00IOBM;Control;Malrarwglap;Male;
C0009J7;Control;Malrarwglap;Male;
C001K93;Myopathy;Gentaumix;Male;
C001K5S;Myalgia;Gentaumix;Male;
C001K65;Myalgia;Gentaumix;Male;
```
The samplesheet format is csv (separator ";") and must contains ```sampleID```, ```condition```, ```set```, ```sex```, ```age``` columns, leave blank if no info but keep column names order. ```sampleID``` must match with ```SampleName``` from fastq filename (see below [FastQ files format](#fastq-files-format)).

### FastQ files format

Requirement for fastq files: 
- Paired-end sequencing with only one file R1 and R2 per sample (concatenation must be done before if multiple files). R1 and R2 files are paired with one other (R1 file contains “forward” reads, R2 file contains “reverse” reads)
- Format fastq or fastq.gz
- Illumina naming convention: SampleName_SampleNumber_LaneNumber_Read_Segment (e.g. ```SampleName_S1_L001_R1_001.fastq.gz``` and ```SampleName_S1_L001_R2_001.fastq.gz```).

### Run the pipeline

The following command will ask the user to set the inputs (samplesheet path, fastq folder path, parameters, ect...) and run all jobs as dependencies:
```
bash Main.sh
# Use absolute path to the script Main.sh, replace /path/to/script/ by the path
bash /path/to/script/Main.sh
```

### Output

In the user defined ```workdir``` folder, you will find the following folders and files:
- ```01_Trimming```: fastq files after trimming with fastp
- ```02_QC```: quality control of reads with fastQC and multiQC
- ```03_Alignment```: mapping of RNA-seq reads with STAR
- ```04_Counts```: quantification of genes, exons and introns with featurecounts
- ```05_Results```: detection of outliers genes, exons and introns with OUTRIDER 
- ```06_VariantCalling```: call RNA-seq variants present in outliers with GATK
- ```logs```: sbatch output logs
- ```script_log.txt```: contains user inputs

## Parameters

Run ```Main.sh```

The user will be asked to enter the following parameters in order to run all the pipeline.

* ```email```: email to receive notification on job states, to remove email notification type anything else. Input example: ```zhugec@igbmc.fr```
  
* ```workdir```: working directory path, will create and contain all outputs. Input example: ```/shared/mendel/projects/T01_NGS/03_Analysis/Myocapture```
  
* ```input_fastq_folder```: raw fastq files directory path. Input example: ```/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/rawdata```

* ```samplesheet```: samplesheet (.csv format) filepath. See samplesheet example in [Samplesheet](#samplesheet). Input example: ```/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/TEST/test_samplesheet.csv```

* ```featurecounts_mincoverage```: Minimum number of overlapping bases required to be counted (quantificaiton). Default value: ```6```

* ```featurecounts_Q```: Minimum mapping quality score to be counted (quantificaiton). Default value: ```0```
  
* ```condition_of_interest```: Condition (from samplesheet) that needs outlier results, this will plot results separately for specified condition (if multiple, separate by ":"). Input example: ```Myopathy``` or ```Myopathy:Myalgia:Control```
  
* ```padjust_threshold```: P-adjust Cutoff to be defined as outlier (OUTRIDER). Default value: ```0.05``` 
  
* ```zscore_threshold```: Z-score Cutoff to be defined as outlier (OUTRIDER). Default value: ```3```
  
* ```percentile```: Gene TPM value on given percentile below TPM cutoff will be filtered out during OUTRIDER analysis. Default value: ```0.05```
  
* ```tpm_threshold```: Gene TPM value on given percentile below TPM cutoff will be filtered out during OUTRIDER analysis. Default value: ```1```
  
* ```condition_vcf```: Condition of interest (from samplesheet) to make sample variant calling, for example this can exclude variant calling on control samples (if multiple, separate by ":"). Input example: ```Myopathy``` or ```Myopathy:Myalgia```

* ```minDP```: Minimum depth of coverage (VCF). Default value: ```8```

* ```minAD```: Minimum alternative allele coverage (VCF). Default value: ```8```

* ```AF_cutoff```: Allele frequency cutoff (VCF). Default value: ```0.01```

* ```scripts_folder```: Directory path containing all scripts required for this analysis. Default input: ```/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/scripts```

* ```star_index```: Index directory path for STAR alignment. Default input: ```/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference/STAR-index```

* ```reference_folder```: Directory path containing all files (fasta, GTF, known SNPs, ect...) required for this analysis. Default input: ```/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference```

* ```GTEXcontrol```: Directory path containing GTEXcontrol counts (GTEX controls will be pooled with other samples during OUTRIDER analysis). Default input: ```/shared/mendel/projects/T01_NGS/03_Analysis/ControlGTEX```

* ```samplesheet_gtex```: Samplesheet filepath for GTEXcontrol samples. Default input: ```$reference_folder/samplesheet_GTEX.csv```

The user can also decide to skip the following steps or not:
- Mapping step : raw fastq to bam files
- Outlier analysis step : bam files to outliers (gene-level, exon-level or intron-level)
- Variant calling step : bam files to RNAseq variants

At the end, a file ```script_log.txt``` wil be created in the workdir and contains all the parameters input.

## Allele Specific Expression

Allele-specific expression (ASE) or allelic imbalance quantifies the relative expression of two alleles in a diploid individual, and such expression imbalance potentially contributes to phenotypic variation and disease pathophysiology among individuals.

### ASE Main steps

- ```ase_01_FilterGenomeHET.sh```: Subset for heterozygous SNVs only from genome variant calls.
- ```ase_02_ASEReadCounter.sh```: Count RNA reads assigned to each allele using [ASEReadCounter](https://gatk.broadinstitute.org/hc/en-us/articles/360037428291-ASEReadCounter).
- ```ase_03_FilterASE.sh```: Perform negative binomial test on allele-specific counts with [tMAE](https://github.com/mumichae/tMAE), prioritize with gnomAD allele frequency and rank by CADD score.
- ```ase_04_Reports.sh```: Generate [IGV reports](https://github.com/igvteam/igv-reports) for ASE variants with DNA and RNA BAM tracks.

### ASE Usage

The script ```run_ASE.sh``` for ASE analysis needs the following prerequisites to be run:
- Genome BAM (WES or WGS)
- Genome VCF (vcf format)
- Genome VCF annotated by VEP (tsv format)
- Transcriptome BAM (RNAseq)

This script will perfom ASE analysis for the specified sample.
To run the script use the following command after setting parameters inside the script:
```
bash run_ASE.sh
# Use absolute path to the script run_ASE.sh, replace /path/to/script/ by the path
bash /path/to/script/run_ASE.sh
```

### ASE Output

In the user defined ```ASEworkdir``` folder, you will find the following folders and files:
- ```logs```: sbatch output logs
- ```ASE_plot.pdf```: allelic counts figures
- ```ASE_rare.tsv```: rare and significant ASE
- ```ASE_report.html```: IGV report
- ```ASE_table.tsv```: raw ASE table
- ```ASE_vep.tsv```: annotated rare and significant ASE
- ```genome_het.vcf.gz```: heterozygous genome vcf
- ```genome.vcf.gz```: genome vcf
- ```script_log.txt```: contains user inputs

### ASE Parameters

Change parameters directly inside the script ```run_ASE.sh``` or make a copy of the script.

* ```email```: email to receive notification on job states. Input example: ```zhugec@igbmc.fr```
  
* ```ASEworkdir```: working directory path, will create and contain all outputs. Input example: ```/shared/mendel/projects/T01_NGS/03_Analysis/MAE```

* ```sample_name```: sample/folder name in ASEworkdir, should be the sampleID in the RNAseq vcf file. Input example: ```B00IOBI```

* ```sample_genome_name```: sample ID in the genome vcf file. Input example: ```B00IOAB```

* ```sample_genome_vcf```: genome vcf filepath (.vcf or .vcf.gz format). Input example: ```/shared/space2/laporte/labo6_laporte1/veve_MarieV/221121_NEW_ANALYSES/MOREAU/06.filter_split/genome/variants.DP8.GQ5.PASS.vcf```

* ```genome_annot_vep```: genome annotated vcf using vep filepath. Input example: ```/shared/space2/laporte/labo6_laporte1/veve_MarieV/221121_NEW_ANALYSES/MOREAU/10.tsv/genome/MORge_DP8.GQ5.PASS.vep.1perc.tsv```

* ```genome_bam```: genome bam filepath. Input example: ```/shared/space2/laporte/labo6_laporte1/veve_MarieV/221121_NEW_ANALYSES/MOREAU/04.markduplicated/genome/B00IOAB.trimmed.align.view.sort.add.marked.bam```

* ```RNA_bam```: transcriptome bam filepath. Input example: ```/shared/mendel/projects/T01_NGS/03_Analysis/Myocapture/03_Alignment/B00IOBI/B00IOBI_dupmarked.bam```

* ```ASE_mincoverage```: ASE variants minimum coverage in transcriptome bam. Default value: ```10```

* ```ASE_ratio```: ASE variants ratio in transcriptome bam. Default value: ```0.7```

* ```ASE_maxAF```: ASE variants maximum alelle frequency. Default value: ```0.01```

* ```ASE_padjust```: ASE padjust threshold. Default value: ```0.05```

* ```scripts_folder```: scripts directory path. ```/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/scripts```

* ```reference```: genome reference filepath. Default input: ```/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference/GRCh38.p13.genome.fa```

## Requirements

### Ressources

Disk space: make sure there is enough free disk space to avoid errors
- At least 30Go per sample for fasp, alignment, OUTRIDER analysis and RNA variant calling (~80M total reads)
- At least 1Go per sample for ASE analysis 

Expected runtime: keep in mind some jobs/tasks are run in parallel to save time (depending on the ressources available on the cluster)
- Fastp: 20 min per sample (jobs run in parallel)
- RNA-seq data STAR alignment: 2 hours per sample (~80M total reads) (jobs run in parallel)
- Quantification: 20 min per sample (jobs run in parallel)
- OUTRIDER analysis: gene-level 2 hours, exon-level 16-28 hours, intron-level 12-24 hours (depending on the sample size)
- RNA Variant calling: 20-60 min per sample (jobs run in parallel)
- ASE analysis: 2 hours (one sample)

### Dependencies

The pipeline is executed on HPC clusters and requires R (4.2.1), Python (3.9.15), several modules and dependencies listed below. It is recommanded to use a dedicated conda environment (here, ```/shared/space2/laporte/labo6_laporte1/Christophe/conda/conda_envs/CZ_R```).

| Software |	Version |
| -------- |	------- |
| bcftools	| 1.16 |
| fastp	|	0.23.1 |
| fastqc	|	0.11.9 |
| gatk4	|	4.2.6.1 |
| multiqc	|	1.13 |
| singularity	| 3.7.1 |
| star	|	2.7.10b |
| subread	|	2.0.1 |

| R package (R version 4.2.1) |	Version |
| -------- |	------- |
| AnnotationDbi	|	1.60.0 |
| BBmisc		|	1.13 |
| BiocParallel	|	1.32.5 |
| data.table	|	1.14.8 |
| DESeq2		|	1.38.3 |
| dplyr		|	1.1.0 |
| EnsDb.Hsapiens.v79	| 2.99.0 |
| farver		|	2.1.1 |
| genefilter	|	1.80.3 |
| GenomicFeatures | 1.50.4 |
| ggplot2		|	3.4.2 |
| ggrepel		|	0.9.3 |
| Glimma		|	2.8.0 |
| grid		|	4.2.1 |
| labeling	|	0.4.2 |
| MafH5.gnomAD.v3.1.2.GRCh38 | 3.15.0 |
| OUTRIDER	|	1.17.2 |
| pheatmap	|	1.0.12 |
| RColorBrewer	|	1.1-3 |
| readr		|	2.1.4 |
| tMAE | 1.0.4 |
| stats		|	4.2.1 |
| stringr		|	1.5.0 |
| tibble		|	3.2.1 |
| tidyr		|	1.3.0 |

| Python package (Python version 3.9.15) |	Version |
| -------- |	------- |
| bx-python | 0.9.0 |
| matplotlib | 3.7.0 |
| numpy	|	1.24.2 |
| pandas	|	1.5.3 |
| pysam	|	0.20.0 |
| scipy | 1.10.0 |
| seaborn | 0.12.2 |

For more details on installed tools, please check ```environment.yml```, ```R_packages.csv```, ```pip_list.txt```.

## Bugs

If you encounter errors during the analysis, you can take a look at the following points and try to figure out the issue:
- Check sbatch output (logs folder) and localize at which steps errors appear
- Verify user inputs
- Check Disk spaces
- Check Memory usage, if out of memory, adjust memory in scripts
- If the issue comes from a python or R script, try to fix it (good luck)
