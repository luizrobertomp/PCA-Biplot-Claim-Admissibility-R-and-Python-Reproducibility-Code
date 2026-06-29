# ============================================================
# execute__clean.R
# Clean execution and reproducibility audit for submission version
# Designed for Windows + Tinn-R
# ============================================================

rm(list = ls(all.names = TRUE))
gc()

# ------------------------------------------------------------
# 1. SET THE PROJECT FOLDER
# ------------------------------------------------------------
# Change ONLY the path below.
# Use forward slashes "/" in Windows paths.
#
# Example:
# PROJECT_DIR <- "C:/Users/Luiz/Documents/Data and R"

PROJECT_DIR <- "C:/Users/Luiz/Documents/Data and R"

if (!dir.exists(PROJECT_DIR)) {
  stop(
    "The folder does not exist:\n",
    PROJECT_DIR,
    "\nEdit PROJECT_DIR at the beginning of execute__clean.R."
  )
}

setwd(PROJECT_DIR)

cat("Working directory:\n", getwd(), "\n\n")

# ------------------------------------------------------------
# 2. REQUIRED INPUT FILES AND FOLDERS
# ------------------------------------------------------------

required_files <- c(
  "run_all.R",
  "generate_all_biplot_figures_annotated.R",
  "SM4_appropriate_correlation_PCA_case.R"
)

missing_required_files <- required_files[!file.exists(required_files)]

if (length(missing_required_files) > 0) {
  stop(
    "The following required files were not found:\n",
    paste(missing_required_files, collapse = "\n")
  )
}

if (!dir.exists("reference_")) {
  stop(
    "The folder 'reference_' was not found inside:\n",
    getwd()
  )
}

# Create output folders if they do not exist.
dir.create("generated_main_figures", showWarnings = FALSE)
dir.create("generated_supplement_figures", showWarnings = FALSE)

# ------------------------------------------------------------
# 3. LOCATE RSCRIPT
# ------------------------------------------------------------

rscript <- file.path(R.home("bin"), "Rscript.exe")

if (!file.exists(rscript)) {
  rscript <- file.path(R.home("bin"), "x64", "Rscript.exe")
}

if (!file.exists(rscript)) {
  stop(
    "Rscript.exe was not found. Checked:\n",
    file.path(R.home("bin"), "Rscript.exe"),
    "\nand\n",
    file.path(R.home("bin"), "x64", "Rscript.exe")
  )
}

cat("Rscript executable:\n", rscript, "\n\n")

# ------------------------------------------------------------
# 4. EXECUTE run_all.R IN AN INDEPENDENT CLEAN R SESSION
# ------------------------------------------------------------

log_file <- "run_all_console_log.txt"

if (file.exists(log_file)) {
  file.remove(log_file)
}

start_time <- Sys.time()

status <- system2(
  command = rscript,
  args = c("--vanilla", "run_all.R"),
  stdout = log_file,
  stderr = log_file,
  wait = TRUE
)

end_time <- Sys.time()

cat("Execution exit code:", status, "\n")
cat("Start:", format(start_time), "\n")
cat("End:", format(end_time), "\n\n")

if (!identical(as.integer(status), 0L)) {
  cat(
    "run_all.R finished with an error.\n",
    "Open the file 'run_all_console_log.txt' and inspect the final lines.\n"
  )
  stop("Execution failed with exit code ", status)
}

cat("run_all.R completed successfully.\n\n")

# ------------------------------------------------------------
# 5. SAVE SESSION INFORMATION FOR THIS AUDIT SESSION
# ------------------------------------------------------------

writeLines(
  capture.output(sessionInfo()),
  "sessionInfo_R_audit.txt"
)

# run_all.R is expected to create sessionInfo_R.txt.
if (!file.exists("sessionInfo_R.txt")) {
  warning(
    "run_all.R did not create 'sessionInfo_R.txt'. ",
    "The audit-session file 'sessionInfo_R_audit.txt' was created."
  )
}

# ------------------------------------------------------------
# 6. CHECK EXPECTED OUTPUTS
# ------------------------------------------------------------

expected_outputs <- c(
  "all_biplot_coordinates.csv",
  "all_pairwise_angles.csv",
  "explained_inertia_by_plane.csv",
  "main_text_biplot_coordinates.csv",
  "main_text_pairwise_angles.csv",
  "scenario_eigenvalues.csv",
  "scenario_eigenvectors.csv",
  "scenario_C_F_biplot_coordinates.csv",
  "scenario_C_F_pairwise_angles.csv",
  "scenario_C_F_eigenvalues.csv",
  "scenario_C_F_eigenvectors.csv",
  "scenario_C_alternative_basis_coordinates.csv",
  "scenario_C_alternative_basis_angles.csv",
  "SM4_PC1_PC2_coordinates.csv",
  "SM4_eigenvalues.csv",
  "SM4_projected_diagnostics.csv",
  "sessionInfo_R.txt"
)

output_check <- data.frame(
  file = expected_outputs,
  exists = file.exists(expected_outputs),
  size_bytes = ifelse(
    file.exists(expected_outputs),
    file.info(expected_outputs)$size,
    NA_real_
  ),
  modified = ifelse(
    file.exists(expected_outputs),
    as.character(file.info(expected_outputs)$mtime),
    NA_character_
  ),
  stringsAsFactors = FALSE
)

write.csv(
  output_check,
  "_generated_outputs_check.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 7. FILES TO COMPARE WITH reference_
# ------------------------------------------------------------

csv_files <- expected_outputs[grepl("\\.csv$", expected_outputs)]

reference_exists <- file.exists(file.path("reference_", csv_files))

if (!all(reference_exists)) {
  warning(
    "Some reference CSV files are missing from reference_:\n",
    paste(csv_files[!reference_exists], collapse = "\n")
  )
}

# ------------------------------------------------------------
# 8. BYTE-BY-BYTE COMPARISON
# ------------------------------------------------------------

compare_raw <- function(new_file, reference_file) {
  if (!file.exists(new_file) || !file.exists(reference_file)) {
    return(FALSE)
  }

  new_size <- file.info(new_file)$size
  ref_size <- file.info(reference_file)$size

  if (is.na(new_size) || is.na(ref_size) || new_size != ref_size) {
    return(FALSE)
  }

  new_raw <- readBin(new_file, what = "raw", n = new_size)
  ref_raw <- readBin(reference_file, what = "raw", n = ref_size)

  identical(new_raw, ref_raw)
}

byte_comparison <- data.frame(
  file = csv_files,
  identical = vapply(
    csv_files,
    function(f) {
      compare_raw(
        f,
        file.path("reference_", f)
      )
    },
    logical(1)
  ),
  stringsAsFactors = FALSE
)

write.csv(
  byte_comparison,
  "_byte_comparison.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 9. NUMERIC COMPARISON WITH TOLERANCE
# ------------------------------------------------------------

compare_csv_numeric <- function(
  new_file,
  reference_file,
  tolerance = 1e-10
) {
  if (!file.exists(new_file) || !file.exists(reference_file)) {
    return(data.frame(
      file = basename(new_file),
      same_dimensions = FALSE,
      same_column_names = FALSE,
      max_numeric_difference = NA_real_,
      all_within_tolerance = FALSE,
      non_numeric_identical = FALSE,
      stringsAsFactors = FALSE
    ))
  }

  new <- read.csv(
    new_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  ref <- read.csv(
    reference_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  same_dimensions <- identical(dim(new), dim(ref))
  same_names <- identical(names(new), names(ref))

  if (!same_dimensions || !same_names) {
    return(data.frame(
      file = basename(new_file),
      same_dimensions = same_dimensions,
      same_column_names = same_names,
      max_numeric_difference = NA_real_,
      all_within_tolerance = FALSE,
      non_numeric_identical = FALSE,
      stringsAsFactors = FALSE
    ))
  }

  numeric_columns <- vapply(new, is.numeric, logical(1))
  text_columns <- !numeric_columns

  max_difference <- 0
  numeric_ok <- TRUE

  if (any(numeric_columns)) {
    differences <- Map(
      function(x, y) abs(x - y),
      new[numeric_columns],
      ref[numeric_columns]
    )

    finite_differences <- unlist(differences, use.names = FALSE)
    finite_differences <- finite_differences[is.finite(finite_differences)]

    if (length(finite_differences) > 0) {
      max_difference <- max(finite_differences)
    }

    numeric_ok <- all(
      vapply(
        differences,
        function(x) all(x <= tolerance | is.na(x)),
        logical(1)
      )
    )
  }

  text_ok <- TRUE

  if (any(text_columns)) {
    text_ok <- identical(
      new[text_columns],
      ref[text_columns]
    )
  }

  data.frame(
    file = basename(new_file),
    same_dimensions = same_dimensions,
    same_column_names = same_names,
    max_numeric_difference = max_difference,
    all_within_tolerance = numeric_ok,
    non_numeric_identical = text_ok,
    stringsAsFactors = FALSE
  )
}

numeric_comparison <- do.call(
  rbind,
  lapply(
    csv_files,
    function(f) {
      compare_csv_numeric(
        new_file = f,
        reference_file = file.path("reference_", f),
        tolerance = 1e-10
      )
    }
  )
)

write.csv(
  numeric_comparison,
  "_numeric_comparison.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. MD5 HASH COMPARISON
# ------------------------------------------------------------

generated_md5 <- tools::md5sum(csv_files)
reference_md5 <- tools::md5sum(file.path("reference_", csv_files))

hash_comparison <- data.frame(
  file = csv_files,
  generated_md5 = unname(generated_md5),
  reference_md5 = unname(reference_md5),
  identical_md5 = unname(generated_md5) == unname(reference_md5),
  stringsAsFactors = FALSE
)

write.csv(
  hash_comparison,
  "_hash_comparison.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. FIGURE SOURCE CHECK
# ------------------------------------------------------------

figure_directories <- c(
  "figures",
  "generated_main_figures",
  "generated_supplement_figures"
)

figure_files <- unlist(
  lapply(
    figure_directories[dir.exists(figure_directories)],
    function(d) {
      list.files(
        d,
        pattern = "\\.tex$",
        full.names = TRUE
      )
    }
  ),
  use.names = FALSE
)

figure_check <- data.frame(
  file = figure_files,
  size_bytes = if (length(figure_files) > 0) {
    file.info(figure_files)$size
  } else {
    numeric(0)
  },
  modified = if (length(figure_files) > 0) {
    as.character(file.info(figure_files)$mtime)
  } else {
    character(0)
  },
  stringsAsFactors = FALSE
)

write.csv(
  figure_check,
  "_generated_figures_check.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 12. FINAL REPORT
# ------------------------------------------------------------

maximum_difference <- suppressWarnings(
  max(
    numeric_comparison$max_numeric_difference,
    na.rm = TRUE
  )
)

if (!is.finite(maximum_difference)) {
  maximum_difference <- NA_real_
}

report_lines <- c(
  " R CLEAN EXECUTION REPORT",
  paste("Date:", format(Sys.time())),
  paste("Working directory:", getwd()),
  paste("R executable:", rscript),
  paste("R version:", R.version.string),
  "",
  paste("Execution status: SUCCESS"),
  paste(
    "Expected outputs present:",
    sum(output_check$exists),
    "of",
    nrow(output_check)
  ),
  paste(
    "Byte-identical CSV files:",
    sum(byte_comparison$identical),
    "of",
    nrow(byte_comparison)
  ),
  paste(
    "Numerically equal CSV files within tolerance 1e-10:",
    sum(numeric_comparison$all_within_tolerance),
    "of",
    nrow(numeric_comparison)
  ),
  paste(
    "Maximum numerical difference:",
    format(maximum_difference, scientific = TRUE)
  ),
  "",
  paste("Console log:", log_file),
  paste("R session file:", if (file.exists("sessionInfo_R.txt")) {
    "sessionInfo_R.txt"
  } else {
    "sessionInfo_R_audit.txt"
  })
)

writeLines(
  report_lines,
  "_R_execution_report.txt"
)

cat("\n")
cat(report_lines, sep = "\n")
cat("\n\nAudit completed.\n")
