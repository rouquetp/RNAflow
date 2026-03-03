#! /bin/bash

#################################
### RNA-SEQ ANALYSIS PIPELINE ###
#################################

#mail to receive notification on job states
email="zhugec@igbmc.fr"

#INPUT PATHS

#working directory
workdir="/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/OUTPUT"

#all fastq samples in one directory
input_fastq_folder="/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/TEST/fastq"

#samplesheet with "sampleID", "condition", "set", "sex", "age" columns, follow samplesheet_example.csv, don't modify column names (used in outrider_analysis.R)
samplesheet="/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/TEST/test_samplesheet.csv"

#Parameters

#job 5: count genes, exons, introns
#featurecounts: minimum  number  of  overlapping  bases  required  between  a  read  and a meta-feature/feature that the read is assigned to, default=6
featurecounts_mincoverage=6
#featurecounts: minimum mapping quality score, default=0
featurecounts_Q=0

#job 7: outlier detection genes/exons/introns levels
#condition_of_interest from the samplesheet, list of condition that need outlier results (if multiple, separate by ":", eg. "Myopathy:Myalgia:Control")
condition_of_interest="Myopathy" 
#padjust cutoff, default=0.05
padjust_threshold=0.05
#zscore cutoff, default=3
zscore_threshold=3
#genes with percentile X% < tpm_threshold will be filtered out, default=0.05
percentile=0.05
#genes with percentile X% < tpm_threshold will be filtered out, default=1
tpm_threshold=1

#vcf
#condition of interest in the samplesheet to make sample variant calling (if multiple, separate by ":")
condition_vcf="Myopathy"
#minimum position coverage, default=8
minDP=8
#minimum alternative allele coverage, default=8
minAD=8
#allele frequency cutoff, default=0.01
AF_cutoff=0.01

#############################
### SHOULD NOT BE CHANGED ###
#############################

#directory containing all scripts
scripts_folder="/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/scripts"

#star index for rna-seq alignment/mapping
star_index="/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference/STAR-index"

#reference and annotations
reference_folder="/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference"

#GTEx control to add in the cohort analysis (counts)
GTEXcontrol="/shared/mendel/projects/T01_NGS/03_Analysis/ControlGTEX"

#samplesheet for GTEX controls
samplesheet_gtex="$reference_folder/samplesheet_GTEX.csv"

logs="${workdir}/logs"

mkdir -p $logs
array=$(($(find $input_fastq_folder -type f -name "*_R1*.fastq*" | wc -l)-1))

###############
### SCRIPTS ###
###############

# FASTQ TO BAM

#job 1: preprocess fastQ files, adapter trimming
jid1=$(sbatch  --output="$logs/01_Trimming_%A_%a.out.out" --mail-user=$email --array=0-$array --export=workdir=$workdir,input_fastq_folder=$input_fastq_folder $scripts_folder/01_Trimming.sh | awk '{print $4}')

#job 2: fastQ quality control
jid2=$(sbatch  --dependency=afterok:$jid1 --output="$logs/02_FastQC_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir $scripts_folder/02_FastQC.sh | awk '{print $4}')

#job 3: Spliced Transcripts Alignment to a Reference
jid3=$(sbatch  --dependency=afterok:$jid2 --output="$logs/03_1_STAR_alignment_%A_%a.out.out" --mail-user=$email --array=0-$array --export=workdir=$workdir,star_index=$star_index,input_fastq_folder=$input_fastq_folder $scripts_folder/03_1_STAR_Alignment.sh | awk '{print $4}')

#job 4: annotate duplicated reads
jid4=$(sbatch  --dependency=afterok:$jid3 --output="$logs/03_2_Markduplicates_%A_%a.out.out" --mail-user=$email --array=0-$array --export=workdir=$workdir,input_fastq_folder=$input_fastq_folder $scripts_folder/03_2_Markduplicates.sh | awk '{print $4}')

# OUTLIER DETECTION

#job 5: count genes, exons, introns, only paired-end reads
jid5=$(sbatch  --dependency=afterok:$jid4 --output="$logs/04_1_FeatureCounts_%A_%a.out.out" --mail-user=$email --array=0-$array --export=workdir=$workdir,reference=$reference_folder $scripts_folder/04_1_FeatureCounts.sh | awk '{print $4}')

#job 6: normalize genes counts using TPM
jid6=$(sbatch  --dependency=afterok:$jid5 --output="$logs/04_2_TPMcounts_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder $scripts_folder/04_2_TPMcounts.sh | awk '{print $4}')

#job 7: outlier detection genes/exons/introns levels
jid7b=$(sbatch  --dependency=afterok:$jid6 --output="$logs/05_Outrider_analysis_exons_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="exons",GTEXcontrol=$GTEXcontrol,samplesheet=$samplesheet,samplesheet_gtex=$samplesheet_gtex,percentile=$percentile,tpm_threshold=$tpm_threshold,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,condition_analysis=$condition_of_interest $scripts_folder/05_Outrider_analysis.sh | awk '{print $4}')
jid7c=$(sbatch  --dependency=afterok:$jid6 --output="$logs/05_Outrider_analysis_introns_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="introns",GTEXcontrol=$GTEXcontrol,samplesheet=$samplesheet,samplesheet_gtex=$samplesheet_gtex,percentile=$percentile,tpm_threshold=$tpm_threshold,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,condition_analysis=$condition_of_interest $scripts_folder/05_Outrider_analysis.sh | awk '{print $4}')
jid7a=$(sbatch  --dependency=afterok:$jid6 --output="$logs/05_Outrider_analysis_genes_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="genes",GTEXcontrol=$GTEXcontrol,samplesheet=$samplesheet,samplesheet_gtex=$samplesheet_gtex,percentile=$percentile,tpm_threshold=$tpm_threshold,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,condition_analysis=$condition_of_interest $scripts_folder/05_Outrider_analysis.sh | awk '{print $4}')

#job 8: make results/plots per sample
jid8a=$(sbatch  --dependency=afterok:$jid7a --output="$logs/06_PlotResults_genes_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="genes",samplesheet=$samplesheet,reference_folder=$reference_folder,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,samplesheet_gtex=$samplesheet_gtex,condition_analysis=$condition_of_interest $scripts_folder/06_PlotResults.sh | awk '{print $4}')
jid8b=$(sbatch  --dependency=afterok:$jid7b --output="$logs/06_PlotResults_exons_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="exons",samplesheet=$samplesheet,reference_folder=$reference_folder,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,samplesheet_gtex=$samplesheet_gtex,condition_analysis=$condition_of_interest $scripts_folder/06_PlotResults.sh | awk '{print $4}')
jid8c=$(sbatch  --dependency=afterok:$jid7c --output="$logs/06_PlotResults_introns_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="introns",samplesheet=$samplesheet,reference_folder=$reference_folder,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,samplesheet_gtex=$samplesheet_gtex,condition_analysis=$condition_of_interest $scripts_folder/06_PlotResults.sh | awk '{print $4}')

# VARIANT CALLING

# Read the samplesheet CSV file line by line and keep sample for which their condition are required for variant calling
vcf_samples=()
while IFS=$';' read -r -a fields; do
  sampleID=${fields[0]} #first column = sampleID
  condition=${fields[1]} #second column = condition
  # Split the condition_vcf into an array
  IFS=':' read -r -a conditions_of_interest_vcf_array <<< "$condition_vcf"
  # Check if the condition variable contains any of the matches
  for interest_condition in "${conditions_of_interest_vcf_array[@]}"; do
    if [[ "$condition" = "$interest_condition" ]]; then
      vcf_samples+=("$sampleID")
    fi
  done
done < "$samplesheet"

vcf_array=$((${#vcf_samples[@]}-1))

#job 9a: Assigns all the reads in a file to a single new read-group
jid9a=$(sbatch  --dependency=afterok:$jid4 --output="$logs/vcf_01_AddRG_%A_%a.out.out" --mail-user=$email --array=0-$vcf_array --export=workdir=$workdir,samplesheet=$samplesheet,condition_vcf=$condition_vcf $scripts_folder/vcf_01_AddRG.sh | awk '{print $4}')

#job 9b: Create genomic intervals (from outliers) over which to operate, this will speed up vcf analysis
jid9b=$(sbatch  --dependency=afterok:$jid9a:$jid7a:$jid7b:$jid7c --output="$logs/vcf_01_Intervals_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,reference_folder=$reference_folder,scripts_folder=$scripts_folder $scripts_folder/vcf_01_Intervals.sh | awk '{print $4}')

#job 10: Split reads
jid10=$(sbatch  --dependency=afterok:$jid9a:$jid9b --output="$logs/vcf_02_SplitNCigarReads_%A_%a.out.out" --mail-user=$email --array=0-$vcf_array --export=workdir=$workdir,reference_folder=$reference_folder,samplesheet=$samplesheet,condition_vcf=$condition_vcf  $scripts_folder/vcf_02_SplitNCigarReads.sh | awk '{print $4}')

#job 11: Base quality score recalibration
jid11=$(sbatch  --dependency=afterok:$jid10 --output="$logs/vcf_03_BaseRecalibrator_%A_%a.out.out" --mail-user=$email --array=0-$vcf_array --export=workdir=$workdir,reference_folder=$reference_folder,samplesheet=$samplesheet,condition_vcf=$condition_vcf  $scripts_folder/vcf_03_BaseRecalibrator.sh | awk '{print $4}')

#job 12: Call germline SNPs and indels via local re-assembly of haplotypes
jid12=$(sbatch  --dependency=afterok:$jid11 --output="$logs/vcf_04_HaplotypeCaller_%A_%a.out.out" --mail-user=$email --array=0-$vcf_array --export=workdir=$workdir,reference_folder=$reference_folder,samplesheet=$samplesheet,condition_vcf=$condition_vcf  $scripts_folder/vcf_04_HaplotypeCaller.sh | awk '{print $4}')

#job 13: Filter low quality variants
jid13=$(sbatch  --dependency=afterok:$jid12 --output="$logs/vcf_05_VariantFiltration_%A_%a.out.out" --mail-user=$email --array=0-$vcf_array --export=workdir=$workdir,reference_folder=$reference_folder,samplesheet=$samplesheet,condition_vcf=$condition_vcf,minDP=$minDP,minAD=$minAD  $scripts_folder/vcf_05_VariantFiltration.sh | awk '{print $4}')

#job 14: Variants annotation with vep
jid14=$(sbatch  --dependency=afterok:$jid13 --output="$logs/vcf_06_AnnotVEP_%A_%a.out.out" --mail-user=$email --array=0-$vcf_array --export=workdir=$workdir,samplesheet=$samplesheet,condition_vcf=$condition_vcf $scripts_folder/vcf_06_AnnotVEP.sh | awk '{print $4}')

#job 15: Convert vcf to tsv table
jid15=$(sbatch  --dependency=afterok:$jid14 --output="$logs/vcf_07_vcf_to_tsv_%A_%a.out.out" --mail-user=$email --array=0-$vcf_array --export=workdir=$workdir,reference_folder=$reference_folder,samplesheet=$samplesheet,condition_vcf=$condition_vcf $scripts_folder/vcf_07_vcf_to_tsv.sh | awk '{print $4}')

#job 16: Prioritize variants with allele frequency and CADD score
jid16=$(sbatch  --dependency=afterok:$jid15:$jid7a:$jid7b:$jid7c --output="$logs/vcf_08_Priorization_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,reference_folder=$reference_folder,scripts_folder=$scripts_folder,AF_cutoff=$AF_cutoff $scripts_folder/vcf_08_Priorization.sh | awk '{print $4}')

#job 17: IGV report in .html
jid17=$(sbatch  --dependency=afterok:$jid16 --output="$logs/vcf_09_Reports_%A_%a.out.out" --mail-user=$email --array=0-$vcf_array --export=workdir=$workdir,samplesheet=$samplesheet,condition_vcf=$condition_vcf  $scripts_folder/vcf_09_Reports.sh | awk '{print $4}')

#END