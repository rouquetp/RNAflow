#!/bin/bash

#### INFORMATION ####
#Project name: T01_NGS
#File content: code to run RNAseq pipline from fastq to genes outliers and candidate variants
#Author: Christophe ZHUGE
#Date: 2023-06-31

################################## DEFINING FUNCTIONS ##################################

# Function to prompt user for variable value or use default
prompt_variable() {
    read -p "$1 
[Default: $2 (if default press Enter)]: " input
    echo "${input:-$2}"
}

prompt_variable_with_example() {
    read -p "$1 
[Input example: $2]: " input
    echo "$input"
}

# Check input variable
check_variable() {
  local var="$1"
  if [ -z "$var" ]; then
    echo "Error: Input is required. Exiting script..."
    exit 1
  fi
}

# Function to check if the samplesheet contains required columns
check_csv_columns() {
  local file="$1"
  local required_columns=("sampleID" "condition" "set" "sex" "age")
  local columns_present=()

  # Get the header line of the CSV file
  header=$(head -n 1 "$file")

  # Check if each required column is present in the header
  for column in "${required_columns[@]}"; do
    if echo "$header" | grep -wq "$column"; then
      columns_present+=("$column")
    fi
  done

  # Check if all required columns are present
  if [ ${#columns_present[@]} -ne ${#required_columns[@]} ]; then
    echo "The CSV file '$file' is missing one or more required columns:"
    for column in "${required_columns[@]}"; do
      if ! echo "${columns_present[@]}" | grep -qw "$column"; then
        echo "  - $column"
      fi
    done
    exit 1
  fi
}

# Function to detect the separator used in the CSV file
detect_separator() {
  local file="$1"
  local separators=("," ";" "\t" "|" " ")  # List of common separators to check
  local max_count=0
  local detected_separator=";"  # Default separator if detection fails

  # Loop through each separator and count occurrences in the first line of the file
  for sep in "${separators[@]}"; do
    count=$(awk -F"$sep" '{print NF-1}' "$file" | sort -rn | head -1)
    if [ "$count" -gt "$max_count" ]; then
      max_count="$count"
      detected_separator="$sep"
    fi
  done

  echo "$detected_separator"
}

# Function to check if there are two fastq files (R1 and R2) starting with each sampleID (from the samplesheet) in the given fastq directory
check_fastq_in_directory() {
  local directory="$1"
  local samplesheet="$2"
  local sampleIDs=()

  # Detect the separator used in the samplesheet
  separator=$(detect_separator "$samplesheet")

  # Read the "sampleID" column from the samplesheet
  sampleIDs=($(awk -F"$separator" 'NR>1 {print $1}' "$samplesheet"))

  # Loop through each sampleID and check for two files starting with it in the directory
  for sampleID in "${sampleIDs[@]}"; do
    # Find files matching the sampleID and containing "_R1" or "_R2" and ".fastq"
    r1_file_count=$(find "$directory" -maxdepth 1 -type f -name "${sampleID}"*_R1*fastq* | wc -l)
    r2_file_count=$(find "$directory" -maxdepth 1 -type f -name "${sampleID}"*_R2*fastq* | wc -l)

    # Check if exactly one file contains "_R1" and exactly one file contains "_R2"
    if [ "$r1_file_count" -ne 1 ] || [ "$r2_file_count" -ne 1 ]; then
      echo "The directory '$directory' does not have exactly one fastq file with '_R1' and one file with '_R2' for '$sampleID'."
      exit 1
    fi
  done
}

# Function to prompt user for yes/no confirmation
# Returns 0 for Yes (Y/y), 1 for No (N/n), and defaults to 1 (No) if no input given (Enter pressed)
confirm_action() {
  local prompt="$1"
  local default_value="$2"

  while true; do
    read -p "$prompt" choice
    case "$choice" in
      [Yy]* ) return 0;;
      [Nn]* ) return 1;;
      "" ) return "$default_value";;
      * ) echo "Please enter Y/y or N/n.";;
    esac
  done
}

# Function to check if the user input condition(s) exist in the samplesheet
check_user_input_condition() {
  local samplesheet_file="$1"
  local user_input="$2"

  # Detect the separator used in the samplesheet
  separator=$(detect_separator "$samplesheet")
  
  # Read the condition column from the samplesheet
  conditions=($(awk -F"$separator" 'NR>1 {print $2}' "$samplesheet"))

  # Convert user_input to an array (split by ':')
  IFS=':' read -r -a user_conditions_array <<< "$user_input"

  # Loop through each user input condition and check if it exists in the samplesheet
  for user_condition in "${user_conditions_array[@]}"; do
    if [[ ! " ${conditions[@]} " =~ " ${user_condition} " ]]; then
      echo "Condition '$user_condition' does not exist in the samplesheet."
      exit 1
    fi
  done

  # If all conditions pass, echo the user input for further use in the script
  echo "Condition(s) '$user_input' exist in the samplesheet"
}

# Function checkpoint to validate the presence of bam file for each sample
check_bam_file() {
  local main_directory="$1"
  local samplesheet_file="$2"

  separator=$(detect_separator "$samplesheet")

  # Read the sampleID column from the samplesheetm
  sampleIDs=($(awk -F"$separator" 'NR>1 {print $1}' "$samplesheet"))

  # Check each sampleID subdirectory and its contents in the main directory
  for sampleID in "${sampleIDs[@]}"; do
    sample_dir="$main_directory/03_Alignment/$sampleID"

    # Check if the sampleID subdirectory exists
    if [ ! -d "$sample_dir" ]; then
      echo "Subdirectory '$sampleID' for sampleID does not exist in the main directory. Please do not skip mapping step."
      exit 1
    fi

    # Check if the sampleID subdirectory contains files ending with "dupmarked.bam"
    if ! ls "$sample_dir"/*dupmarked.bam &>/dev/null; then
      echo "Subdirectory '$sampleID' does not contain any files ending with 'dupmarked.bam'. Please do not skip mapping step."
      exit 1
    fi
  done

  # If the script reaches this point, the checkpoint has been passed
  echo "Checkpoint passed: The main directory contains subdirectories with sampleIDs from the samplesheet, and each subdirectory contains bam files ending with 'dupmarked.bam'."
}

# Function to check if a folder exists and is not empty
check_folder_exists_and_not_empty() {
    folder_path="$1"
    if [ -d "$folder_path" ]; then
        if [ -n "$(ls -A "$folder_path")" ]; then
            echo "Error: Folder '$folder_path' exists and is not empty. To avoid overwriting files, try with a new folder name or delete useless folder. Exiting script."
            exit 1
        fi
    fi
}

# Function to create symbolic links for all folders inside a source folder to a target folder
create_symbolic_links() {
    source_folder="$1"
    target_folder="$2"

    # Check if the source folder exists
    if [ ! -d "$source_folder" ]; then
        echo "Error: Source folder '$source_folder' does not exist."
        exit 1
    fi

    # Check if the target folder exists
    if [ ! -d "$target_folder" ]; then
        echo "Error: Target folder '$target_folder' does not exist."
        exit 1
    fi

    # Folders to create symbolic links for
    specific_folders=("01_Trimming" "02_QC" "03_Alignment")

    # Iterate through all folders in the source folder and create symbolic links for specific folders
    for folder in "$source_folder"/*/; do
        folder_name=$(basename "$folder")
        if [ -d "$folder" ] && [[ " ${specific_folders[@]} " =~ " $folder_name " ]]; then
            ln -s "$folder" "$target_folder/$folder_name"
            echo "Created symbolic link for folder: $folder_name"
        fi
    done
}
################################## DEFINING VARIABLES ##################################

#mail to receive notification on job states
description_email="Mail to receive notifications on job states"
email=$(prompt_variable_with_example "Enter email address to receive job states notifications" "zhugec@igbmc.fr")
check_variable $email
echo

# working directory
description_workdir="Working directory path"
workdir=$(prompt_variable_with_example "Enter path for working directory (will contain all outputs)" "/shared/mendel/projects/T01_NGS/03_Analysis/Myocapture")
check_variable $workdir
check_folder_exists_and_not_empty $workdir
echo

# all fastq samples in one directory
description_input_fastq_folder="Raw fastq files directory path"
input_fastq_folder=$(prompt_variable_with_example "Enter path for raw fastq files directory (requirement for fastq files: paired-end sequencing with only one file R1 and R2 per sample (concatenation must be done before), .fastq or .fastq.gz; Illumina naming convention: SampleName_SampleNumber_LaneNumber_Read_Segment (e.g. SampleName_S1_L001_R1_001.fastq.gz, SampleName_S1_L001_R2_001.fastq.gz)" "/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/rawdata")
check_variable $input_fastq_folder
echo

# samplesheet with "sampleID", "condition", "set", "sex", "age" columns, follow samplesheet_example.csv, don't modify column names (used in outrider_analysis.R)
description_samplesheet="Samplesheet filepath"
samplesheet=$(prompt_variable_with_example "Enter samplesheet (.csv format) filepath, contains \"sampleID\", \"condition\", \"set\", \"sex\", \"age\" columns, sampleID corresponds to SampleName from fastq filename, leave blank if no info but keep column names order. Samplesheet example: '/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference/samplesheet_GTEX.csv' " "/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/TEST/test_samplesheet.csv")
check_variable $samplesheet
check_csv_columns $samplesheet
check_fastq_in_directory $input_fastq_folder $samplesheet
echo

# Parameters

# job 5: count genes, exons, introns
# featurecounts: minimum  number  of  overlapping  bases  required  between  a  read  and a meta-feature/feature that the read is assigned to, default=6
description_featurecounts_mincoverage="Featurecounts: Minimum number of overlapping bases required"
featurecounts_mincoverage=$(prompt_variable "Enter Featurecounts minimum overlapping base" 6)
echo

# featurecounts: minimum mapping quality score, default=0
description_featurecounts_Q="Featurecounts: Minimum mapping quality score"
featurecounts_Q=$(prompt_variable "Enter Featurecounts minimum mapping quality score" 0)
echo

# job 7: outlier detection genes/exons/introns levels
# condition_of_interest from the samplesheet, list of condition that needs outlier results (if multiple, separate by ":")
description_condition_of_interest="OUTRIDER: Condition of interest from the samplesheet"
condition_of_interest=$(prompt_variable_with_example "Enter condition of interest (from samplesheet) for outlier analysis output (if multiple, separate by \":\", e.g. Myopathy or Myopathy:Myalgia:Control")
check_variable $condition_of_interest
check_user_input_condition "$samplesheet" "$condition_of_interest"
echo

# padjust threshold, default=0.05
description_padjust_threshold="Padjust Cutoff"
padjust_threshold=$(prompt_variable "Enter padjust cutoff for outliers" 0.05)
echo

# zscore threshold, default=3
description_zscore_threshold="Z-score Cutoff"
zscore_threshold=$(prompt_variable "Enter zscore cutoff for outliers" 3)
echo

# genes with percentile X% < tpm_threshold will be filtered out, default=0.05
description_percentile="Sample Percentile"
percentile=$(prompt_variable "Enter sample percentile, gene TPM value on given percentile below TPM cutoff will be filtered out" 0.05)

# genes with percentile X% < tpm_threshold will be filtered out, default=1
description_tpm_threshold="TPM Cutoff"
tpm_threshold=$(prompt_variable "Enter TPM cutoff, gene TPM value on given percentile below TPM cutoff will be filtered out" 1)
echo

# vcf


# condition of interest in the samplesheet to make sample variant calling (if multiple, separate by ":")
description_condition_vcf="VCF: Condition of interest for variant calling"
condition_vcf=$(prompt_variable_with_example "Enter condition of interest from the samplesheet to make sample variant calling (if multiple, separate by \":\", e.g. Myopathy or Myopathy:Myalgia:Control")
check_variable $condition_vcf
check_user_input_condition "$samplesheet" "$condition_vcf"
echo

# minimum position coverage, default=8
description_minDP="VCF: Minimum position coverage"
minDP=$(prompt_variable "Enter minimum position coverage for VCF" 8)
echo

# minimum alternative allele coverage, default=8
description_minAD="VCF: Minimum alternative allele coverage"
minAD=$(prompt_variable "Enter minimum alternative allele coverage for VCF" 8)
echo

# allele frequency cutoff, default=0.01
description_AF_cutoff="VCF: Allele frequency cutoff"
AF_cutoff=$(prompt_variable "Enter allele frequency cutoff for VCF" 0.01)
echo

#directory containing all scripts
description_scripts_folder="Directory path containing all scripts required for this analysis"
scripts_folder=$(prompt_variable "Enter scripts directory path" "/shared/mendel/projects/T01_NGS/03_Analysis/PIPELINE/scripts")
echo 

#star index for rna-seq alignment/mapping
description_star_index="Index for STAR alignment"
star_index=$(prompt_variable "Enter star index path" "/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference/STAR-index")
echo

#reference and annotations
description_reference_folder="Directory path containing all files required for this analysis"
reference_folder=$(prompt_variable "Enter reference folder path" "/shared/space2/laporte/labo6_laporte1/Christophe/RNAseq_pipeline/reference")
echo

#GTEx control to add in the cohort analysis (counts)
description_GTEXcontrol="Directory path containing GTEXcontrol counts"
GTEXcontrol=$(prompt_variable "Enter GTEXcontrol path" "/shared/mendel/projects/T01_NGS/03_Analysis/ControlGTEX")
echo

#samplesheet for GTEX controls
description_samplesheet_gtex="Samplesheet for GTEXcontrol samples"
samplesheet_gtex=$(prompt_variable "Samplesheet filepath for GTEXcontrol" "$reference_folder/samplesheet_GTEX.csv")
echo

################################## LOG FILE ##################################
currentDate=`date +"%Y_%m_%d_%H%M%S"`
# Define the log file path
mkdir -p $workdir
log_file=$workdir"/script_log_${currentDate}.txt"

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
log_variable "$description_email" "$email"
log_variable "$description_workdir" "$workdir"
log_variable "$description_input_fastq_folder" "$input_fastq_folder"
log_variable "$description_samplesheet" "$samplesheet"
log_variable "$description_scripts_folder" "$scripts_folder"
log_variable "$description_star_index" "$star_index"
log_variable "$description_reference_folder" "$reference_folder"
log_variable "$description_GTEXcontrol" "$GTEXcontrol"
log_variable "$description_samplesheet_gtex" "$samplesheet_gtex"

echo "" >> "$log_file"
echo "*** Parameters ***" >> "$log_file"
echo "" >> "$log_file"

log_variable "$description_featurecounts_mincoverage" "$featurecounts_mincoverage"
log_variable "$description_featurecounts_Q" "$featurecounts_Q"
log_variable "$description_condition_of_interest" "$condition_of_interest"
log_variable "$description_padjust_threshold" "$padjust_threshold"
log_variable "$description_zscore_threshold" "$zscore_threshold"
log_variable "$description_percentile" "$percentile"
log_variable "$description_tpm_threshold" "$tpm_threshold"
log_variable "$description_condition_vcf" "$condition_vcf"
log_variable "$description_minDP" "$minDP"
log_variable "$description_minAD" "$minAD"
log_variable "$description_AF_cutoff" "$AF_cutoff"

samples=()
while IFS=$';' read -r -a fields; do
  sampleID=${fields[0]} #first column = sampleID
  condition=${fields[1]} #second column = condition
  # Split the condition_vcf into an array
  IFS=':' read -r -a conditions_of_interest_array <<< "$condition_of_interest"
  # Check if the condition variable contains any of the matches
  for interest_condition in "${conditions_of_interest_array[@]}"; do
    if [[ "$condition" = "$interest_condition" ]]; then
      samples+=("$sampleID")
    fi
  done
done < "$samplesheet"

log_variable "Outlier analysis sample of interest" "${samples[*]}"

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

log_variable "Variant valling sample of interest" "${vcf_samples[*]}"

echo "" >> "$log_file"
echo "*** Pipeline steps ***" >> "$log_file"
echo "" >> "$log_file"


################################## RNASEQ PIPELINE ##################################

# Skipping steps
# Prompt the user whether to skip the step or not (default is No)

if confirm_action "Do you want to skip the mapping step (raw fastq to bam files) ? (y/N): " 1; then
  echo "Mapping step will be skipped"
  skip_mapping="Y"
  log_variable "Skipping mapping step" "Yes"

  description_workdir_map="Working directory path which contains mapping results (01_Trimming, 02_QC, 03_Alignment folders)"
  workdir_map=$(prompt_variable_with_example "Enter path for previous working directory which contains mapping results (01_Trimming, 02_QC, 03_Alignment folders), symbolic links will be created in the current working directory" "/shared/mendel/projects/T01_NGS/03_Analysis/Myocapture")
  check_variable $workdir_map
  log_variable "$description_workdir_map" "$workdir_map"
  create_symbolic_links $workdir_map $workdir

else
  echo "Mapping step will be performed"
  skip_mapping="N"
  log_variable "Skipping mapping step" "No"
fi

if confirm_action "Do you want to skip the outlier analysis step (bam files to outliers) ? (y/N): " 1; then
  echo "OUTRIDER: outlier analysis will be skipped"
  skip_outlier="Y"
  log_variable "Skipping outlier analysis step" "Yes"
else
  echo "OUTRIDER: outlier analysis will be performed"
  skip_outlier="N"
  log_variable "Skipping outlier analysis step" "No"
  if confirm_action "OUTRIDER: Skip outlier analysis at GENE-level ? (y/N): " 1; then
    skip_gene="Y"
    log_variable "  Skipping outlier analysis at GENE-level" "Yes"
    echo "Yes"
  else
    skip_gene="N"
    log_variable "  Skipping outlier analysis at GENE-level" "No"
    echo "No"
  fi
  if confirm_action "OUTRIDER: Skip outlier analysis at EXON-level ? (y/N): " 1; then
    skip_exon="Y"
    log_variable "  Skipping outlier analysis at EXON-level" "Yes"
    echo "Yes"
  else
    skip_exon="N"
    log_variable "  Skipping outlier analysis at EXON-level" "No"
    echo "No"
  fi
  if confirm_action "OUTRIDER: Skip outlier analysis at INTRON-level ? (y/N): " 1; then
    skip_intron="Y"
    log_variable "  Skipping outlier analysis at INTRON-level" "Yes"
    echo "Yes"
  else
    skip_intron="N"
    log_variable "  Skipping outlier analysis at INTRON-level" "No"
    echo "No"
  fi
fi

if confirm_action "Do you want to skip the variant calling step (bam files to RNAseq variants) ? (y/N): " 1; then
  echo "Variant calling step will be skipped"
  skip_vcf="Y"
  log_variable "Skipping variant calling step" "Yes"
else
  echo "RNA Variant calling will be performed"
  skip_vcf="N"
  log_variable "Skipping variant calling step" "No"
fi

logs="${workdir}/logs"

mkdir -p $logs
array=$(($(find $input_fastq_folder -type f -name "*_R1*.fastq*" | wc -l)-1))

if [ "$skip_mapping" == "Y" ]; then
  check_bam_file "$workdir" "$samplesheet"
  jid1=-1
  jid2=-1
  jid3=-1
  jid4=-1
elif [ "$skip_mapping" == "N" ]; then
  #job 1: preprocess fastQ files, adapter trimming
  jid1=$(sbatch  --output="$logs/01_Trimming_%A_%a.out.out" --mail-user=$email --array=0-$array --export=workdir=$workdir,input_fastq_folder=$input_fastq_folder $scripts_folder/01_Trimming.sh | awk '{print $4}')
  #job 2: fastQ quality control
  jid2=$(sbatch  --dependency=afterok:$jid1 --output="$logs/02_FastQC_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir $scripts_folder/02_FastQC.sh | awk '{print $4}')
  #job 3: Spliced Transcripts Alignment to a Reference
  jid3=$(sbatch  --dependency=afterok:$jid2 --output="$logs/03_1_STAR_alignment_%A_%a.out.out" --mail-user=$email --array=0-$array --export=workdir=$workdir,star_index=$star_index,input_fastq_folder=$input_fastq_folder $scripts_folder/03_1_STAR_Alignment.sh | awk '{print $4}')
  #job 4: annotate duplicated reads
  jid4=$(sbatch  --dependency=afterok:$jid3 --output="$logs/03_2_Markduplicates_%A_%a.out.out" --mail-user=$email --array=0-$array --export=workdir=$workdir,input_fastq_folder=$input_fastq_folder $scripts_folder/03_2_Markduplicates.sh | awk '{print $4}')
fi

if [ "$skip_outlier" == "Y" ]; then
  jid5=-1
  jid6=-1
  jid7a=-1
  jid7b=-1
  jid7c=-1
  jid8a=-1
  jid8b=-1
  jid8c=-1
elif [ "$skip_outlier" == "N" ]; then
  #job 5: count genes, exons, introns, only paired-end reads
  jid5=$(sbatch  --dependency=afterok:$jid4 --output="$logs/04_1_FeatureCounts_%A_%a.out.out" --mail-user=$email --array=0-$array --export=workdir=$workdir,reference=$reference_folder,featurecounts_mincoverage=$featurecounts_mincoverage,featurecounts_Q=$featurecounts_Q $scripts_folder/04_1_FeatureCounts.sh | awk '{print $4}')
  #job 6: normalize genes counts using TPM
  jid6=$(sbatch  --dependency=afterok:$jid5 --output="$logs/04_2_TPMcounts_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,GTEXcontrol=$GTEXcontrol $scripts_folder/04_2_TPMcounts.sh | awk '{print $4}')
  if [ "$skip_gene" == "Y" ]; then
    jid7a=-1
    jid8a=-1
  elif [ "$skip_gene" == "N" ]; then
    jid7a=$(sbatch  --dependency=afterok:$jid6 --output="$logs/05_Outrider_analysis_genes_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="genes",GTEXcontrol=$GTEXcontrol,samplesheet=$samplesheet,samplesheet_gtex=$samplesheet_gtex,percentile=$percentile,tpm_threshold=$tpm_threshold,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,condition_analysis=$condition_of_interest $scripts_folder/05_Outrider_analysis.sh | awk '{print $4}')
    jid8a=$(sbatch  --dependency=afterok:$jid7a --output="$logs/06_PlotResults_genes_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="genes",samplesheet=$samplesheet,reference_folder=$reference_folder,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,samplesheet_gtex=$samplesheet_gtex,condition_analysis=$condition_of_interest $scripts_folder/06_PlotResults.sh | awk '{print $4}')
  fi
  if [ "$skip_exon" == "Y" ]; then
    jid7b=-1
    jid8b=-1
  elif [ "$skip_exon" == "N" ]; then
    jid7b=$(sbatch  --dependency=afterok:$jid6 --output="$logs/05_Outrider_analysis_exons_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="exons",GTEXcontrol=$GTEXcontrol,samplesheet=$samplesheet,samplesheet_gtex=$samplesheet_gtex,percentile=$percentile,tpm_threshold=$tpm_threshold,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,condition_analysis=$condition_of_interest $scripts_folder/05_Outrider_analysis.sh | awk '{print $4}')
    jid8b=$(sbatch  --dependency=afterok:$jid7b --output="$logs/06_PlotResults_exons_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="exons",samplesheet=$samplesheet,reference_folder=$reference_folder,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,samplesheet_gtex=$samplesheet_gtex,condition_analysis=$condition_of_interest $scripts_folder/06_PlotResults.sh | awk '{print $4}')
  fi
  if [ "$skip_intron" == "Y" ]; then
    jid7c=-1
    jid8c=-1
  elif [ "$skip_intron" == "N" ]; then
    jid7c=$(sbatch  --dependency=afterok:$jid6 --output="$logs/05_Outrider_analysis_introns_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="introns",GTEXcontrol=$GTEXcontrol,samplesheet=$samplesheet,samplesheet_gtex=$samplesheet_gtex,percentile=$percentile,tpm_threshold=$tpm_threshold,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,condition_analysis=$condition_of_interest $scripts_folder/05_Outrider_analysis.sh | awk '{print $4}')
    jid8c=$(sbatch  --dependency=afterok:$jid7c --output="$logs/06_PlotResults_introns_%A_%a.out.out" --mail-user=$email --export=workdir=$workdir,scripts_folder=$scripts_folder,fragment="introns",samplesheet=$samplesheet,reference_folder=$reference_folder,padjust_threshold=$padjust_threshold,zscore_threshold=$zscore_threshold,samplesheet_gtex=$samplesheet_gtex,condition_analysis=$condition_of_interest $scripts_folder/06_PlotResults.sh | awk '{print $4}')
  fi
fi

if [ "$skip_vcf" == "Y" ]; then
  echo ""
elif [ "$skip_vcf" == "N" ]; then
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
fi

echo "" >> "$log_file"
echo "*** Requirements ***" >> "$log_file"
echo "
Software	Version
-----------	---------
fastp		0.23.1
fastqc		0.11.9
multiqc		1.13
star		2.7.10b
gatk4		4.2.6.1
singularity	3.7.1
subread		2.0.1
bcftools	1.16

R library (R version 4.2.1):
Package			Version
-----------		---------
genefilter		1.80.3
pheatmap		1.0.12
RColorBrewer		1.1-3
AnnotationDbi		1.60.0
OUTRIDER		1.17.2
labeling		0.4.2
farver			2.1.1
stats			4.2.1
BiocParallel		1.32.5
EnsDb.Hsapiens.v79	2.99.0
tidyr			1.3.0
Glimma			2.8.0
ggplot2			3.4.2
ggrepel			0.9.3
readr			2.1.4
dplyr			1.1.0
stringr			1.5.0
DESeq2			1.38.3
grid			4.2.1
tibble			3.2.1
data.table		1.14.8
BBmisc			1.13
tMAE			1.0.4
MafH5.gnomAD.v3.1.2.GRCh38	3.15.0
GenomicFeatures	1.50.4

Python library (Python 3.9.15):
Package		Version
-----------	---------
bx-python	0.9.0
matplotlib	3.7.0
numpy	1.24.2
pandas	1.5.3
pysam	0.20.0
seaborn	0.12.2
" >> "$log_file"

echo "$(squeue -u $USER)"
