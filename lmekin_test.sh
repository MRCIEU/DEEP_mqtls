#!/bin/bash

source resources/setup.sh "$@"
set -- $concatenated

exec &> >(tee ${lmekin_test_logfile})
print_version


echo "Starting analysis: $(date +"%H:%M:%S")"


	echo "Running lmekin - mcigarette cpgs"
	${R_directory}Rscript resources/methylation/lmekin_ewas_test.R \
  		"${grmfile_all}" \
  		"${methylation_no_outliers_ewas}" \
  		"${updated_phenotype_file}" \
  		"${cellcounts_cov}" \
		  "${lmekin_ewas_test_output_file}" \
		  "${study_specific_vars}" \
		  "${scripts_directory}" \
		  "10" \
		  "${study_name}" \
		  "mcigarette"

	echo "Running lmekin - random cpgs"
	${R_directory}Rscript --verbose resources/methylation/lmekin_ewas_test.R \
  		"${grmfile_all}" \
  		"${methylation_no_outliers_ewas}" \
  		"${updated_phenotype_file}" \
  		"${cellcounts_cov}" \
		  "${lmekin_ewas_test_output_file}" \
		  "${study_specific_vars}" \
		  "${scripts_directory}" \
		  "10" \
		  "${study_name}" \
	  	"random"


	echo "Running evaluation"
	${R_directory}Rscript --verbose resources/methylation/lmekin_ewas_test_evaluation.R \
		"${lmekin_ewas_test_output_file}" \
		"${qc1_ewas_stats}"\
  	"${lmekin_ewas_test_output_file}" \
		"${lmekin_ewas_test_output_file}" \
		"${study_name}"
  	


echo "Ended analysis: $(date +"%H:%M:%S")"
