#! /bin/bash

#### INFORMATION ####
# Project name: T01_NGS
# File content: code to run Allele-Specific Expression analysis using RNA and DNA seq data
# Author: Christophe ZHUGE
# Date: 2023-06-31

###############################################################
### ALLELIC SPECIFIC EXPRESSION ANALYSIS - ONE SAMPLE INPUT ###
###############################################################

#mail to receive notification on job states, to avoid spam you can disable email notification and put anything else (for instance "x")
email="zhugec@igbmc.fr"

#PATH TO SAMPLE FILES

#working directory
ASEworkdir="/shared/mendel/projects/T01_NGS/03_Analysis/MAE"

#sample/folder name in workdir
sample_name="B00IOBI"

#sample ID in the genome vcf file
sample_genome_name="B00IOAB"

#genome .vcf or .vcf.gz
sample_genome_vcf="/shared/space2/laporte/labo6_laporte1/veve_MarieV/221121_NEW_ANALYSES/MOREAU/06.filter_split/genome/variants.DP8.GQ5.PASS.vcf"

#genome vcf annotated using vep
genome_annot_vep="/shared/space2/laporte/labo6_laporte1/veve_MarieV/221121_NEW_ANALYSES/MOREAU/10.tsv/genome/MORge_DP8.GQ5.PASS.vep.1perc.tsv"

#genome bam
genome_bam="/shared/space2/laporte/labo6_laporte1/veve_MarieV/221121_NEW_ANALYSES/MOREAU/04.markduplicated/genome/B00IOAB.trimmed.align.view.sort.add.marked.bam"

#transcriptome bam
RNA_bam="/shared/mendel/projects/T01_NGS/03_Analysis/Myocapture/03_Alignment/B00IOBI/B00IOBI_dupmarked.bam"

#Parameters

#ASE variants minimum coverage, default=10
ASE_mincoverage=10
#ASE variants ratio, default=0.7
ASE_ratio=0.7
#ASE variants maximum alelle frequency, default=0.01
ASE_maxAF=0.01
#padjust threshold, default=0.05
ASE_padjust=0.05

#############################
### SHOULD NOT BE CHANGED ###
#############################

#scripts and genome reference paths
scripts_folder="/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/scripts"
reference="/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference/GRCh38.p13.genome.fa"

################################################
### SCRIPTS ASE: ALLELIC SPECIFIC EXPRESSION ###
################################################

currentDate=`date +"%Y-%m-%d-%T"`

#logs
ase_folder="$ASEworkdir/$sample_name"
logs="${ase_folder}/logs"
mkdir -p $logs

log_file=$workdir"/script_log_$currentDate.txt"

# Function to log variable values
log_variable() {
    echo "$1 = $2" >> "$log_file"
}

# Create or clear the log file
> "$log_file"

log_variable "Date" "$currentDate"
echo "" >> "$log_file"
echo "*** Input ***" >> "$log_file"
echo "" >> "$log_file"
log_variable "email" "$email"
log_variable "ASEworkdir" "$ASEworkdir"
log_variable "sample_name" "$sample_name"
log_variable "sample_genome_name" "$sample_genome_name"
log_variable "sample_genome_vcf" "$sample_genome_vcf"
log_variable "genome_annot_vep" "$genome_annot_vep"
log_variable "genome_bam" "$genome_bam"
log_variable "RNA_bam" "$RNA_bam"
log_variable "scripts_folder" "$scripts_folder"
log_variable "reference" "$reference"

echo "" >> "$log_file"
echo "*** Parameters ***" >> "$log_file"
echo "" >> "$log_file"

log_variable "ASE_mincoverage" "$ASE_mincoverage"
log_variable "ASE_ratio" "$ASE_ratio"
log_variable "ASE_maxAF" "$ASE_maxAF"
log_variable "ASE_padjust" "$ASE_padjust"


#job 1: keep only heterozygous variants from genome vcf
jid1=$(sbatch  --output="$logs/ase_01_FilterGenomeHET_%A_%a.out.out" --mail-user=$email
 --export=ase_folder=$ase_folder,sample_name=$sample_name,sample_vcf=$sample_genome_vcf,reference=$reference,sample_genome_name=$sample_genome_name $scripts_folder/ase_01_FilterGenomeHET.sh | awk '{print $4}')

#job 2: count het variants in transcriptome bam
jid2=$(sbatch  --dependency=afterok:$jid1 --output="$logs/ase_02_ASEReadCounter_%A_%a.out.out" --mail-user=$email
 --export=ase_folder=$ase_folder,sample_name=$sample_name,RNA_bam=$RNA_bam $scripts_folder/ase_02_ASEReadCounter.sh | awk '{print $4}')

#job 3: remove low coverage variants and keep significant ASE variants, classified by CADD_PHRED
jid3=$(sbatch  --dependency=afterok:$jid2 --output="$logs/ase_03_FilterASE_%A_%a.out.out" --mail-user=$email
 --export=ase_folder=$ase_folder,sample_name=$sample_name,genome_vep=$genome_annot_vep,scripts_folder=$scripts_folder,ASE_mincoverage=$ASE_mincoverage,ASE_ratio=$ASE_ratio,ASE_padjust=$ASE_padjust $scripts_folder/ase_03_FilterASE.sh | awk '{print $4}')

#job 4: create igv report in .html
jid4=$(sbatch  --dependency=afterok:$jid3 --output="$logs/ase_04_Reports_%A_%a.out.out" --mail-user=$email
 --export=ase_folder=$ase_folder,sample_name=$sample_name,genome_vcf=$sample_genome_vcf,genome_bam=$genome_bam,RNA_bam=$RNA_bam $scripts_folder/ase_04_Reports.sh | awk '{print $4}')

#END
