# Run from the root of the reproducibility package.
source('generate_all_biplot_figures_annotated.R')
source('SM4_appropriate_correlation_PCA_case.R')
writeLines(capture.output(sessionInfo()), 'sessionInfo_R.txt')
