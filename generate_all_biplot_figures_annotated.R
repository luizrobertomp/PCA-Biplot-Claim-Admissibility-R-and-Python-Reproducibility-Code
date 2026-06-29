################################################################################
# generate_all_biplot_figures_annotated.R
#
# Supplementary Material SM2
# Reproducible and didactic R code for PCA-biplot figures
#
# Purpose
# -------
# This script reproduces the PCA-biplot vector figures used in the manuscript
# and in the Supplementary Material. It was written to be both reproducible and
# didactic. A reader can use it in two ways:
#
#   (1) Reproduce exactly the figures used in the manuscript.
#   (2) Adapt the same workflow to a new covariance or correlation matrix by
#       replacing only the matrix supplied in the USER SECTION.
#
# No external R package is required. The script uses only base R.
#
# Important conceptual point
# --------------------------
# The script draws variable vectors in a PCA-biplot plane by using the variable
# principal-coordinate convention
#
#       v_j^(a,b) = ( sqrt(lambda_a) q_{j,a}, sqrt(lambda_b) q_{j,b} ),
#
# where lambda_a and lambda_b are the eigenvalues associated with PCs a and b,
# and q_{j,a}, q_{j,b} are entries of the corresponding eigenvectors.
#
# This is the same convention used in the manuscript figures. Therefore, the
# length of a vector in a displayed plane depends on two quantities:
#
#   - how much the variable participates in that PC direction, through q_{j,k};
#   - how large that PC direction is, through sqrt(lambda_k).
#
# If a variable has zero projection in a displayed plane, its angle with another
# vector in that plane is undefined. In the output captions and CSV files, this
# is recorded as NA or as the label "ud" (undefined).
################################################################################


################################################################################
# 0. GLOBAL OPTIONS
################################################################################

# Print enough digits in exported numerical tables to make checks reproducible.
options(digits = 12)

# Tolerance used to treat very small numerical values as zero. This prevents
# harmless floating-point noise such as 1e-16 from appearing in the TikZ files.
ZERO_TOL <- 1e-10


################################################################################
# 1. USER SECTION: USE THIS PART FOR YOUR OWN DATA
################################################################################
#
# A reader who wants to use this script for a regular PCA-biplot analysis can
# start here. The only essential replacement is MY_MATRIX.
#
# Case 1: covariance-PCA
# ----------------------
# If MY_MATRIX is a covariance matrix, use matrix_type = "cov".
#
# Case 2: correlation-PCA
# -----------------------
# If MY_MATRIX is a correlation matrix, use matrix_type = "cor".
#
# Case 3: raw data matrix
# -----------------------
# If you have the original data matrix, with rows = observations and columns =
# variables, first compute either cov(data_matrix) or cor(data_matrix), and then
# use the resulting matrix in this script.
#
# Example:
#
#   data_matrix <- read.csv("my_data.csv")
#   MY_MATRIX   <- cov(data_matrix)  # covariance-PCA
#   MY_MATRIX   <- cor(data_matrix)  # correlation-PCA
#
# The matrix must be numeric, square, symmetric, and positive semi-definite.
# Variable names may be supplied through variable_names. If omitted, the script
# uses X1, X2, ..., Xp or Z1, Z2, ..., Zp depending on the selected prefix.
################################################################################

# Example matrix for a user. Replace this matrix by the covariance or correlation
# matrix of interest. This example is intentionally simple and is not used to
# reproduce the manuscript figures unless the user explicitly runs the user
# example section near the end of the script.
MY_MATRIX <- matrix(c(
  5, 0, 0, 0,
  0, 20, 0, 0,
  0, 0, 50, 0,
  0, 0, 0, 80
), nrow = 4, byrow = TRUE)

# Choose how the matrix should be interpreted in labels and captions.
# Use "cov" for covariance-PCA and "cor" for correlation-PCA.
MY_MATRIX_TYPE <- "cov"

# Prefix used for variable labels in the figure.
# Suggested: "X" for raw/covariance-scale variables; "Z" for standardized variables.
MY_VARIABLE_PREFIX <- "X"

# Optional variable names. Set to NULL to use X1, X2, ..., or Z1, Z2, ...
MY_VARIABLE_NAMES <- NULL

# Planes to be drawn. For p >= 4, these are the six two-dimensional planes among
# the first four PCs. For p = 3, use only c(1,2), c(1,3), c(2,3). For p = 2, use
# only c(1,2).
MY_PLANES <- list(c(1, 2), c(1, 3), c(1, 4), c(2, 3), c(2, 4), c(3, 4))

# Output folder for user-generated figures and numerical tables.
MY_OUTPUT_DIR <- "generated_user_figures"

# To generate figures for your own matrix, run the following command after all
# functions have been defined:
#
#   generate_user_biplot_atlas(
#     M              = MY_MATRIX,
#     matrix_type    = MY_MATRIX_TYPE,
#     variable_prefix= MY_VARIABLE_PREFIX,
#     variable_names = MY_VARIABLE_NAMES,
#     planes         = MY_PLANES,
#     output_dir     = MY_OUTPUT_DIR
#   )
#
# This command is shown again near the end of the file, but commented out so that
# manuscript reproduction is the default behavior.
################################################################################


################################################################################
# 2. SMALL UTILITY FUNCTIONS
################################################################################

# Format numbers for TikZ output.
# Values close to zero are printed as 0.00000 to avoid visual artifacts.
fmt <- function(x, digits = 5) {
  x <- ifelse(abs(x) < 5e-6, 0, x)
  sprintf(paste0("%.", digits, "f"), x)
}

# Convert a vector norm to a scalar.
vec_norm <- function(u) {
  sqrt(sum(u^2))
}

# Compute the angle, in degrees, and the cosine between two projected vectors.
# If one vector is zero, the angle is undefined.
angle_deg <- function(u, v, zero_tol = ZERO_TOL) {
  nu <- vec_norm(u)
  nv <- vec_norm(v)

  if (nu < zero_tol || nv < zero_tol) {
    return(c(angle = NA_real_, cos = NA_real_))
  }

  cc <- sum(u * v) / (nu * nv)

  # Numerical protection against values such as 1.0000000002.
  cc <- max(-1, min(1, cc))

  c(angle = acos(cc) * 180 / pi, cos = cc)
}

# Write a highlighted angle in LaTeX/TikZ form.
# Example output: \angle(X_3,X_4)=90.0^\circ, \cos=0.00
angle_tex <- function(prefix, pair, C) {
  a <- angle_deg(C[pair[1], ], C[pair[2], ])

  if (is.na(a["angle"])) {
    return(sprintf("$\\angle(%s_%d,%s_%d)=\\mathrm{ud}$",
                   prefix, pair[1], prefix, pair[2]))
  }

  sprintf("$\\angle(%s_%d,%s_%d)=%.1f^\\circ,\\ \\cos=%.2f$",
          prefix, pair[1], prefix, pair[2], a["angle"], a["cos"])
}

# Build a compact list of all pairwise angles in one displayed plane.
# The function assumes that the matrix C has one row per variable and two columns
# representing the coordinates in the displayed PC plane.
pairwise_summary <- function(prefix, C) {
  p <- nrow(C)
  pairs <- combn(seq_len(p), 2, simplify = FALSE)

  paste(vapply(pairs, function(pair) {
    a <- angle_deg(C[pair[1], ], C[pair[2], ])

    if (is.na(a["angle"])) {
      sprintf("(%d,%d)=ud", pair[1], pair[2])
    } else {
      sprintf("(%d,%d)=%.1f\\,deg", pair[1], pair[2], a["angle"])
    }
  }, character(1)), collapse = "; ")
}

# Determine a label position for a vector in a biplot panel.
# The purpose is purely graphical: keep labels close to their arrows, while
# avoiding exact overlap at the origin when a variable has zero projection.
node_pos <- function(x, y, idx, is_cov, p = 4) {
  if (sqrt(x^2 + y^2) < 1e-8) {
    if (is_cov) {
      offsets <- matrix(c(
         0.35,  0.35,
         0.35, -0.35,
        -0.45,  0.35,
        -0.45, -0.35
      ), ncol = 2, byrow = TRUE)
    } else {
      offsets <- matrix(c(
         0.12,  0.12,
         0.12, -0.12,
        -0.18,  0.12,
        -0.18, -0.12
      ), ncol = 2, byrow = TRUE)
    }

    # If the user has more than four variables, recycle the offsets.
    idx2 <- ((idx - 1) %% nrow(offsets)) + 1
    return(offsets[idx2, ])
  }

  off <- if (is_cov) 0.25 else 0.06
  c(1.08 * x + ifelse(x >= 0, off, -off),
    1.08 * y + ifelse(y >= 0, off, -off))
}


################################################################################
# 3. MATRIX CHECKS AND EIGENSYSTEM HANDLING
################################################################################

# Check whether a matrix is suitable for PCA based on covariance or correlation.
validate_pca_matrix <- function(M, matrix_name = "M", tol = 1e-8) {
  if (!is.matrix(M)) {
    stop(matrix_name, " must be a matrix.")
  }
  if (!is.numeric(M)) {
    stop(matrix_name, " must be numeric.")
  }
  if (nrow(M) != ncol(M)) {
    stop(matrix_name, " must be square.")
  }
  if (max(abs(M - t(M))) > tol) {
    stop(matrix_name, " must be symmetric.")
  }

  eig <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
  if (min(eig) < -tol) {
    stop(matrix_name, " must be positive semi-definite. Minimum eigenvalue = ",
         signif(min(eig), 6))
  }

  invisible(TRUE)
}

# Compute the eigensystem for a user-supplied matrix.
# For ordinary matrices with distinct eigenvalues, eigen() gives a stable basis.
# For repeated eigenvalues, the eigenspace is unique but the individual axes are
# not. In such cases, different software may return different bases. That is not
# a computational error; it is a mathematical non-identifiability of axes.
compute_user_eigensystem <- function(M) {
  validate_pca_matrix(M)

  E <- eigen(M, symmetric = TRUE)

  # eigen() returns values in decreasing order for symmetric matrices in R.
  lam <- E$values
  Q   <- E$vectors

  # Remove tiny negative values caused by floating-point noise.
  lam[abs(lam) < ZERO_TOL] <- 0

  list(lam = lam, Q = Q)
}

# Given eigenvalues and eigenvectors, compute variable coordinates in a plane.
# plane is a vector such as c(1,2), c(1,3), or c(3,4).
compute_coordinates <- function(lam, Q, plane) {
  cbind(
    sqrt(lam[plane[1]]) * Q[, plane[1]],
    sqrt(lam[plane[2]]) * Q[, plane[2]]
  )
}


################################################################################
# 4. FUNCTIONS FOR USER-GENERATED FIGURES
################################################################################

# Write one generic TikZ biplot figure for a user matrix.
write_user_biplot_figure <- function(C, lam, plane, matrix_type, variable_prefix,
                                     variable_names, output_file,
                                     title = NULL, label = NULL) {
  p <- nrow(C)
  is_cov <- matrix_type == "cov"

  if (is.null(variable_names)) {
    variable_names <- paste0(variable_prefix, seq_len(p))
  }

  if (is.null(title)) {
    title <- if (is_cov) "Covariance-PCA" else "Correlation-PCA"
  }

  if (is.null(label)) {
    label <- paste0("fig:user_PC", plane[1], "PC", plane[2])
  }

  # Axis limits are chosen automatically from the largest absolute coordinate.
  max_abs <- max(abs(C), na.rm = TRUE)
  if (!is.finite(max_abs) || max_abs < 1) max_abs <- 1
  lim <- 1.20 * max_abs

  highlighted_pair <- c(1, min(2, p))

  lines <- c(
    "% This file was generated by generate_all_biplot_figures_annotated.R.",
    "% It can be included in LaTeX with \\input{...}.",
    "\\begin{figure}[htbp]",
    "\\centering",
    "\\begin{tikzpicture}",
    "\\begin{axis}[",
    "  width=0.65\\linewidth,height=0.55\\linewidth,",
    "  axis lines=middle, xtick=\\empty, ytick=\\empty,",
    "  ticklabel style={font=\\scriptsize}, label style={font=\\scriptsize}, title style={font=\\small},",
    sprintf("  title={%s}, xlabel={PC%d}, ylabel={PC%d},", title, plane[1], plane[2]),
    sprintf("  xmin=%s, xmax=%s, ymin=%s, ymax=%s,", fmt(-lim), fmt(lim), fmt(-lim), fmt(lim)),
    "]"
  )

  for (j in seq_len(p)) {
    lines <- c(lines,
      sprintf("\\addplot[thick, -{Stealth[length=2.2mm,width=1.6mm]}] coordinates {(0,0) (%s,%s)};",
              fmt(C[j, 1]), fmt(C[j, 2]))
    )

    lp <- node_pos(C[j, 1], C[j, 2], j, is_cov, p = p)
    lines <- c(lines,
      sprintf("\\node[font=\\scriptsize] at (axis cs:%s,%s) {$%s$};",
              fmt(lp[1]), fmt(lp[2]), variable_names[j])
    )
  }

  lines <- c(lines,
    sprintf("\\node[font=\\scriptsize,anchor=north west,fill=white,inner sep=1pt] at (rel axis cs:0.02,0.98) {$\\lambda=(%.3f,%.3f)$};",
            lam[plane[1]], lam[plane[2]]),
    sprintf("\\node[font=\\scriptsize,anchor=south west,fill=white,inner sep=1pt] at (rel axis cs:0.02,0.02) {%s};",
            angle_tex(variable_prefix, highlighted_pair, C)),
    "\\end{axis}",
    "\\end{tikzpicture}",
    sprintf("\\caption{User-generated %s biplot for PC%d--PC%d. Pairwise angles in the displayed plane: %s.}",
            if (is_cov) "covariance-PCA" else "correlation-PCA",
            plane[1], plane[2], pairwise_summary(variable_prefix, C)),
    sprintf("\\label{%s}", label),
    "\\end{figure}"
  )

  writeLines(lines, output_file, useBytes = TRUE)
}

# Main user-level function.
# This is the function a reader can call after replacing MY_MATRIX.
generate_user_biplot_atlas <- function(M,
                                       matrix_type = c("cov", "cor"),
                                       variable_prefix = "X",
                                       variable_names = NULL,
                                       planes = list(c(1, 2)),
                                       output_dir = "generated_user_figures") {
  matrix_type <- match.arg(matrix_type)
  validate_pca_matrix(M, matrix_name = "M")

  p <- nrow(M)
  if (is.null(variable_names)) {
    variable_names <- paste0(variable_prefix, seq_len(p))
  }
  if (length(variable_names) != p) {
    stop("variable_names must have length equal to ncol(M).")
  }

  E <- compute_user_eigensystem(M)
  lam <- E$lam
  Q   <- E$Q

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  # Export eigenvalues and eigenvectors so that readers can check the numerical
  # basis used to create the figures.
  write.csv(data.frame(PC = seq_along(lam), eigenvalue = lam),
            file.path(output_dir, "user_eigenvalues.csv"), row.names = FALSE)
  write.csv(Q, file.path(output_dir, "user_eigenvectors.csv"), row.names = FALSE)

  coord_rows <- list()
  angle_rows <- list()

  for (plane in planes) {
    if (max(plane) > p) {
      warning("Skipping plane PC", plane[1], "--PC", plane[2],
              " because the matrix has only ", p, " variables.")
      next
    }

    C <- compute_coordinates(lam, Q, plane)

    out_file <- file.path(output_dir,
                          sprintf("User_biplot_PC%d_PC%d.tex", plane[1], plane[2]))

    write_user_biplot_figure(
      C = C,
      lam = lam,
      plane = plane,
      matrix_type = matrix_type,
      variable_prefix = variable_prefix,
      variable_names = variable_names,
      output_file = out_file
    )

    for (j in seq_len(p)) {
      coord_rows[[length(coord_rows) + 1]] <- data.frame(
        pc_x = plane[1], pc_y = plane[2], variable = variable_names[j],
        x = C[j, 1], y = C[j, 2]
      )
    }

    for (pair in combn(seq_len(p), 2, simplify = FALSE)) {
      a <- angle_deg(C[pair[1], ], C[pair[2], ])
      angle_rows[[length(angle_rows) + 1]] <- data.frame(
        pc_x = plane[1], pc_y = plane[2],
        var1 = variable_names[pair[1]], var2 = variable_names[pair[2]],
        angle_deg = a["angle"], cos = a["cos"]
      )
    }
  }

  if (length(coord_rows) > 0) {
    write.csv(do.call(rbind, coord_rows),
              file.path(output_dir, "user_biplot_coordinates.csv"),
              row.names = FALSE)
  }

  if (length(angle_rows) > 0) {
    write.csv(do.call(rbind, angle_rows),
              file.path(output_dir, "user_biplot_pairwise_angles.csv"),
              row.names = FALSE)
  }

  message("User biplot files written to: ", normalizePath(output_dir))
  invisible(list(eigenvalues = lam, eigenvectors = Q))
}


################################################################################
# 5. MANUSCRIPT-SPECIFIC EIGENSYSTEMS
################################################################################
#
# The manuscript uses six controlled population scenarios: A, B, C, E, F, and G.
# The eigensystems below are fixed explicitly so that the figures are exactly
# reproducible. This is essential in cases with repeated eigenvalues, because
# different valid orthonormal bases can lead to different visual orientations.
################################################################################

scenarios <- list(
  A = list(
    prefix = "X",
    title  = "Scenario A (cov-PCA)",
    kind   = "cov",
    lam    = c(80, 50, 20, 5),
    Q      = matrix(c(
      0, 0, 0, 1,
      0, 0, 1, 0,
      0, 1, 0, 0,
      1, 0, 0, 0
    ), nrow = 4, byrow = TRUE),
    lim    = c(-10, 10)
  ),

  # Scenario B has R_B = I_4. All eigenvalues are equal to one.
  # Any orthonormal basis is mathematically admissible. The following basis is
  # fixed only to make the figures exactly reproducible.
  B = list(
    prefix = "Z",
    title  = "Scenario B (cor-PCA)",
    kind   = "cor",
    lam    = c(1, 1, 1, 1),
    Q      = matrix(c(
      -0.48298417,  0.87001419,  0.08950150,  0.04232129,
      -0.14493514, -0.13169650,  0.03464186,  0.98002540,
       0.19435098,  0.20185278, -0.95574360,  0.08965108,
       0.84139634,  0.43010092,  0.27810715,  0.17240016
    ), nrow = 4, byrow = TRUE),
    lim    = c(-1.40, 1.40)
  ),

  C = list(
    prefix = "X",
    title  = "Scenario C (cov-PCA; isotropic)",
    kind   = "cov",
    lam    = rep(63.245553203368, 4),
    Q      = diag(4),
    lim    = c(-9.5, 9.5)
  ),

  E = list(
    prefix = "X",
    title  = "Scenario D (cov-PCA; $\\rho_{34}=0.5$)",
    kind   = "cov",
    lam    = c(100, 30, 20, 5),
    Q      = matrix(c(
      0,          0,          0, 1,
      0,          0,          1, 0,
      0.53452248, -0.84515425, 0, 0,
      0.84515425,  0.53452248, 0, 0
    ), nrow = 4, byrow = TRUE),
    lim    = c(-10, 10)
  ),

  # Scenario D has one repeated eigenvalue equal to one. The displayed basis is
  # fixed to keep all supplementary figures consistent.
  F = list(
    prefix = "Z",
    title  = "Scenario D (cor-PCA; $\\rho_{34}=0.5$)",
    kind   = "cor",
    lam    = c(1.5, 1, 1, 0.5),
    Q      = matrix(c(
      0,         1, 0,          0,
      0,         0, 1,          0,
      1/sqrt(2), 0, 0, -1/sqrt(2),
      1/sqrt(2), 0, 0,  1/sqrt(2)
    ), nrow = 4, byrow = TRUE),
    lim    = c(-1.40, 1.40)
  ),

  G = list(
    prefix = "X",
    title  = "Scenario E (cov-PCA; equal variances, $\\rho_{34}=0.5$)",
    kind   = "cov",
    lam    = c(1.5*63.245553203368, 63.245553203368, 63.245553203368, 0.5*63.245553203368),
    Q      = matrix(c(
      0,         1, 0,          0,
      0,         0, 1,          0,
      1/sqrt(2), 0, 0, -1/sqrt(2),
      1/sqrt(2), 0, 0,  1/sqrt(2)
    ), nrow = 4, byrow = TRUE),
    lim    = c(-9.5, 9.5)
  )
)

# Coordinates for one manuscript scenario and one PC plane.
scenario_coords <- function(scen, plane) {
  S <- scenarios[[scen]]
  compute_coordinates(S$lam, S$Q, plane)
}


################################################################################
# 6. MANUSCRIPT FIGURE SPECIFICATION
################################################################################
#
# Each row defines one paired figure:
#   - left and right scenarios;
#   - PC plane;
#   - highlighted pair of variables;
#   - output filename;
#   - LaTeX label.
#
# The highlighted pair is specified by indices. For example, pair1 = 3 and
# pair2 = 4 means X3-X4 in the cov-PCA panel and Z3-Z4 in the paired cor-PCA
# panel. This rule is deliberately used to make the comparison transparent.
################################################################################

figure_specs <- data.frame(
  file = c(
    "Figure06_A_vs_B_PC1PC2.tex",
    "Figure10_A_vs_B_PC1PC3.tex",
    "Figure11_A_vs_B_PC1PC4.tex",
    "Figure12_A_vs_B_PC2PC3.tex",
    "Figure13_A_vs_B_PC2PC4.tex",
    "Figure07_A_vs_B_PC3PC4.tex",
    "Figure08_D_vs_E_PC1PC2.tex",
    "Figure14_D_vs_E_PC1PC3.tex",
    "Figure15_D_vs_E_PC1PC4.tex",
    "Figure16_D_vs_E_PC2PC3.tex",
    "Figure17_D_vs_E_PC2PC4.tex",
    "Figure09_D_vs_E_PC3PC4.tex"
  ),
  contrast = c(rep("AB", 6), rep("EF", 6)),
  left     = c(rep("A", 6), rep("E", 6)),
  right    = c(rep("B", 6), rep("F", 6)),
  pc1      = c(1, 1, 1, 2, 2, 3, 1, 1, 1, 2, 2, 3),
  pc2      = c(2, 3, 4, 3, 4, 4, 2, 3, 4, 3, 4, 4),
  pair1    = c(3, 4, 4, 3, 3, 1, 3, 3, 3, 3, 3, 1),
  pair2    = c(4, 2, 1, 2, 1, 2, 4, 4, 4, 4, 4, 2),
  label    = c(
    "fig:A_B_PC1PC2",
    "fig:A_B_PC1PC3",
    "fig:A_B_PC1PC4",
    "fig:A_B_PC2PC3",
    "fig:A_B_PC2PC4",
    "fig:A_B_PC3PC4",
    "fig:D_E_PC1PC2",
    "fig:D_E_PC1PC3",
    "fig:D_E_PC1PC4",
    "fig:D_E_PC2PC3",
    "fig:D_E_PC2PC4",
    "fig:D_E_PC3PC4"
  ),
  main = c(TRUE, FALSE, FALSE, FALSE, FALSE, TRUE,
           TRUE, FALSE, FALSE, FALSE, FALSE, TRUE),
  stringsAsFactors = FALSE
)

figure_captions <- c(
  "Scenario A vs Scenario B: PC1--PC2 biplots. Left: population covariance-PCA under independence. Right: correlation-PCA after unit-variance standardization, displaying one admissible orientation of the isotropic standardized geometry.",
  "Scenario A vs Scenario B: PC1--PC3 biplots. Left: mixed covariance-PCA plane for Scenario A. Right: correlation-PCA after unit-variance standardization, using the same fixed admissible orthonormal orientation as the other Scenario A--B displays.",
  "Scenario A vs Scenario B: PC1--PC4 biplots. Left: mixed covariance-PCA plane for Scenario A. Right: correlation-PCA after unit-variance standardization, using the same fixed admissible orthonormal orientation as the other Scenario A--B displays.",
  "Scenario A vs Scenario B: PC2--PC3 biplots. Left: mixed covariance-PCA plane for Scenario A. Right: correlation-PCA after unit-variance standardization, using the same fixed admissible orthonormal orientation as the other Scenario A--B displays.",
  "Scenario A vs Scenario B: PC2--PC4 biplots. Left: mixed covariance-PCA plane for Scenario A. Right: correlation-PCA after unit-variance standardization, using the same fixed admissible orthonormal orientation as the other Scenario A--B displays.",
  "Scenario A vs Scenario B: PC3--PC4 biplots. Left: population covariance-PCA under independence, with the complementary plane driven by the lower-variance block $(X_1,X_2)$. Right: correlation-PCA after unit-variance standardization, showing the complementary plane associated with the same fixed admissible orthonormal orientation used for Scenario B.",
  "Scenario D vs Scenario D: PC1--PC2 biplots. Left: population covariance-PCA under positive linear association in $(X_3,X_4)$. Right: correlation-PCA after unit-variance standardization.",
  "Scenario D vs Scenario D: PC1--PC3 biplots. Left: mixed covariance-PCA plane for Scenario D. Right: corresponding correlation-PCA plane after unit-variance standardization.",
  "Scenario D vs Scenario D: PC1--PC4 biplots. Left: mixed covariance-PCA plane for Scenario D. Right: corresponding correlation-PCA plane after unit-variance standardization.",
  "Scenario D vs Scenario D: PC2--PC3 biplots. Left: mixed covariance-PCA plane for Scenario D. Right: corresponding correlation-PCA plane after unit-variance standardization.",
  "Scenario D vs Scenario D: PC2--PC4 biplots. Left: mixed covariance-PCA plane for Scenario D. Right: corresponding correlation-PCA plane after unit-variance standardization.",
  "Scenario D vs Scenario D: PC3--PC4 biplots. Left: complementary population covariance-PCA display for Scenario D. Right: complementary correlation-PCA display after unit-variance standardization."
)


################################################################################
# 7. FUNCTIONS THAT WRITE THE MANUSCRIPT FIGURES
################################################################################

write_manuscript_panel <- function(scen, plane, pair, xlab, ylab) {
  S <- scenarios[[scen]]
  C <- scenario_coords(scen, plane)
  is_cov <- S$kind == "cov"

  out <- c(
    "\\nextgroupplot[",
    "  width=0.47\\linewidth,height=0.42\\linewidth,",
    "  axis lines=middle, xtick=\\empty, ytick=\\empty,",
    "  ticklabel style={font=\\scriptsize}, label style={font=\\scriptsize}, title style={font=\\small},",
    sprintf("  title={%s}, xlabel={%s}, ylabel={%s},", S$title, xlab, ylab),
    sprintf("  xmin=%.1f, xmax=%.1f, ymin=%.1f, ymax=%.1f,",
            S$lim[1], S$lim[2], S$lim[1], S$lim[2]),
    "]"
  )

  for (i in 1:4) {
    out <- c(out,
      sprintf("\\addplot[thick, -{Stealth[length=2.2mm,width=1.6mm]}] coordinates {(0,0) (%s,%s)};",
              fmt(C[i, 1]), fmt(C[i, 2]))
    )

    lp <- node_pos(C[i, 1], C[i, 2], i, is_cov)
    out <- c(out,
      sprintf("\\node[font=\\scriptsize] at (axis cs:%s,%s) {$ %s_%d $};",
              fmt(lp[1]), fmt(lp[2]), S$prefix, i)
    )
  }

  out <- c(out,
    sprintf("\\node[font=\\scriptsize,anchor=north west,fill=white,inner sep=1pt] at (rel axis cs:0.02,0.98) {$\\lambda=(%.3f,%.3f)$};",
            S$lam[plane[1]], S$lam[plane[2]]),
    sprintf("\\node[font=\\scriptsize,anchor=south west,fill=white,inner sep=1pt] at (rel axis cs:0.02,0.02) {%s};",
            angle_tex(S$prefix, pair, C))
  )

  out
}

write_manuscript_figure <- function(i, mode = c("main", "supplement"), out_dir = ".") {
  mode <- match.arg(mode)
  sp <- figure_specs[i, ]

  plane <- c(sp$pc1, sp$pc2)
  pair  <- c(sp$pair1, sp$pair2)
  xlab  <- sprintf("PC%d", sp$pc1)
  ylab  <- sprintf("PC%d", sp$pc2)

  left_coords  <- scenario_coords(sp$left,  plane)
  right_coords <- scenario_coords(sp$right, plane)

  cap <- paste0(
    figure_captions[i],
    " Annotation reports the angle for the highlighted pair in each panel. "
  )

  if (mode == "main") {
    cap <- paste0(
      cap,
      "Complete pairwise angle lists for the variables displayed in this plane ",
      "are provided in the Supplementary Material. The left panel is a raw ",
      "covariance-scale display, whereas the right panel is a standardized ",
      "correlation-scale display."
    )
  } else {
    cap <- paste0(
      cap,
      "The left panel is a raw covariance-scale display, whereas the right ",
      "panel is a standardized correlation-scale display. \\newline ",
      "\\textit{All pairwise angles in the displayed plane ",
      "(degrees; $\\mathrm{ud}$ if at least one projected vector is zero):} ",
      "Left/", scenarios[[sp$left]]$prefix, ": ",
      pairwise_summary(scenarios[[sp$left]]$prefix, left_coords),
      ". \\newline Right/", scenarios[[sp$right]]$prefix, ": ",
      pairwise_summary(scenarios[[sp$right]]$prefix, right_coords),
      "."
    )
  }

  lines <- c(
    "% This file was generated by generate_all_biplot_figures_annotated.R.",
    "% Do not edit manually if exact reproducibility is required.",
    sprintf("\\begin{figure}[%s]", ifelse(mode == "main", "htbp", "H")),
    "\\centering",
    "\\begin{tikzpicture}",
    "\\begin{groupplot}[group style={group size=2 by 1, horizontal sep=1.2cm}]",
    write_manuscript_panel(sp$left,  plane, pair, xlab, ylab),
    "",
    write_manuscript_panel(sp$right, plane, pair, xlab, ylab),
    "\\end{groupplot}",
    "\\end{tikzpicture}",
    sprintf("\\caption{%s}", cap),
    sprintf("\\label{%s}", sp$label),
    "\\end{figure}"
  )

  writeLines(lines, file.path(out_dir, sp$file), useBytes = TRUE)
}


################################################################################
# 8. REPRODUCE ALL MANUSCRIPT AND SUPPLEMENTARY FIGURE FILES
################################################################################

reproduce_manuscript_figures <- function(main_dir = "generated_main_figures",
                                         supp_dir = "generated_supplement_figures") {
  dir.create(main_dir, showWarnings = FALSE, recursive = TRUE)
  dir.create(supp_dir, showWarnings = FALSE, recursive = TRUE)

  for (i in seq_len(nrow(figure_specs))) {
    if (figure_specs$main[i]) {
      write_manuscript_figure(i, mode = "main", out_dir = main_dir)
    }
    write_manuscript_figure(i, mode = "supplement", out_dir = supp_dir)
  }

  # Export numerical tables for independent verification.
  coord_rows <- list()
  angle_rows <- list()

  for (i in seq_len(nrow(figure_specs))) {
    sp <- figure_specs[i, ]
    plane <- c(sp$pc1, sp$pc2)

    for (sc in c(sp$left, sp$right)) {
      C <- scenario_coords(sc, plane)

      for (j in 1:4) {
        coord_rows[[length(coord_rows) + 1]] <- data.frame(
          file = sp$file, scenario = sc,
          pc_x = plane[1], pc_y = plane[2],
          variable = j, x = C[j, 1], y = C[j, 2]
        )
      }

      for (pair in list(c(1, 2), c(1, 3), c(1, 4),
                        c(2, 3), c(2, 4), c(3, 4))) {
        a <- angle_deg(C[pair[1], ], C[pair[2], ])
        angle_rows[[length(angle_rows) + 1]] <- data.frame(
          file = sp$file, scenario = sc,
          pc_x = plane[1], pc_y = plane[2],
          var1 = pair[1], var2 = pair[2],
          angle_deg = a["angle"], cos = a["cos"]
        )
      }
    }
  }

  write.csv(do.call(rbind, coord_rows),
            "biplot_coordinates.csv", row.names = FALSE)
  write.csv(do.call(rbind, angle_rows),
            "biplot_pairwise_angles.csv", row.names = FALSE)

  # Export the raw amount and percentage of variance/inertia represented by each
  # two-dimensional biplot panel. This table is useful for checking how much of
  # the PCA target matrix is shown in each displayed plane. It should not be
  # confused with representational well-posedness: a plane may explain a large
  # percentage and still be angularly ill posed if the axes are not identifiable.
  explained_rows <- list()
  for (sc in c("A", "B", "E", "F")) {
    S <- scenarios[[sc]]
    target <- switch(sc, A = "Sigma_A", B = "R_B", E = "Sigma_E", F = "R_F")
    for (pl in list(c(1,2), c(1,3), c(1,4), c(2,3), c(2,4), c(3,4))) {
      raw_amount <- sum(S$lam[pl])
      explained_rows[[length(explained_rows) + 1]] <- data.frame(
        scenario = sc, target_matrix = target,
        plane = paste0("PC", pl[1], "-PC", pl[2]),
        raw_amount = raw_amount,
        percentage = 100 * raw_amount / sum(S$lam)
      )
    }
  }
  write.csv(do.call(rbind, explained_rows),
            "biplot_explained_inertia.csv", row.names = FALSE)

  message("Manuscript figure files written to: ", normalizePath(main_dir))
  message("Supplementary figure files written to: ", normalizePath(supp_dir))
  message("Numerical verification tables written to current working directory.")
}


################################################################################
# 8A. EXPORT ADDITIONAL NUMERICAL TABLES FOR SUPPLEMENTARY MATERIAL S1
################################################################################
#
# In addition to the full-plane coordinate and angle tables exported by
# reproduce_manuscript_figures(), the following function exports a compact set
# of tables used for documentary verification:
#
#   - main_text_biplot_coordinates.csv
#   - main_text_pairwise_angles.csv
#   - scenario_eigenvalues.csv
#   - scenario_eigenvectors.csv
#
# The CSV files are generated by base R. XLSX versions of the same tables are
# supplied with Supplementary Material SM1 as S1_numeric_tables_all.xlsx. The XLSX
# workbook mirrors the CSV files in separate worksheets.
################################################################################

export_additional_numeric_tables <- function() {
  coord_rows <- list()
  angle_rows <- list()
  eigenvalue_rows <- list()
  eigenvector_rows <- list()

  for (sc in names(scenarios)) {
    S <- scenarios[[sc]]
    target <- switch(sc, A = "Sigma_A", B = "R_B", C = "Sigma_C", E = "Sigma_E", F = "R_F", G = "Sigma_G")

    for (k in seq_along(S$lam)) {
      eigenvalue_rows[[length(eigenvalue_rows) + 1]] <- data.frame(
        scenario = sc,
        target_matrix = target,
        PC = paste0("PC", k),
        eigenvalue = S$lam[k]
      )
    }

    for (j in 1:nrow(S$Q)) {
      for (k in 1:ncol(S$Q)) {
        eigenvector_rows[[length(eigenvector_rows) + 1]] <- data.frame(
          scenario = sc,
          target_matrix = target,
          variable = paste0(S$prefix, "_", j),
          PC = paste0("PC", k),
          loading_q_jk = S$Q[j, k]
        )
      }
    }
  }

  for (i in seq_len(nrow(figure_specs))) {
    sp <- figure_specs[i, ]

    if (!isTRUE(sp$main)) {
      next
    }

    plane <- c(sp$pc1, sp$pc2)

    for (panel_info in list(
      list(panel = "left", scenario = sp$left),
      list(panel = "right", scenario = sp$right)
    )) {
      sc <- panel_info$scenario
      S <- scenarios[[sc]]
      C <- scenario_coords(sc, plane)
      target <- switch(sc, A = "Sigma_A", B = "R_B", C = "Sigma_C", E = "Sigma_E", F = "R_F", G = "Sigma_G")

      for (j in 1:4) {
        coord_rows[[length(coord_rows) + 1]] <- data.frame(
          figure_file = sp$file,
          contrast = sp$contrast,
          panel = panel_info$panel,
          scenario = sc,
          target_matrix = target,
          plane = paste0("PC", plane[1], "-PC", plane[2]),
          pc_x = plane[1],
          pc_y = plane[2],
          variable = paste0(S$prefix, "_", j),
          x_coordinate = C[j, 1],
          y_coordinate = C[j, 2]
        )
      }

      for (pair in list(c(1, 2), c(1, 3), c(1, 4),
                        c(2, 3), c(2, 4), c(3, 4))) {
        a <- angle_deg(C[pair[1], ], C[pair[2], ])
        angle_rows[[length(angle_rows) + 1]] <- data.frame(
          figure_file = sp$file,
          contrast = sp$contrast,
          panel = panel_info$panel,
          scenario = sc,
          target_matrix = target,
          plane = paste0("PC", plane[1], "-PC", plane[2]),
          var1 = paste0(S$prefix, "_", pair[1]),
          var2 = paste0(S$prefix, "_", pair[2]),
          angle_deg = a["angle"],
          cos = a["cos"],
          angle_label = ifelse(is.na(a["angle"]), "ud", sprintf("%.1f", a["angle"]))
        )
      }
    }
  }

  write.csv(do.call(rbind, coord_rows),
            "main_text_biplot_coordinates.csv", row.names = FALSE)
  write.csv(do.call(rbind, angle_rows),
            "main_text_pairwise_angles.csv", row.names = FALSE)
  write.csv(do.call(rbind, eigenvalue_rows),
            "scenario_eigenvalues.csv", row.names = FALSE)
  write.csv(do.call(rbind, eigenvector_rows),
            "scenario_eigenvectors.csv", row.names = FALSE)

  message("Additional numerical tables for Supplementary Material SM1 written to current working directory.")
}




################################################################################
# 8B. ADDITIONAL SCENARIOS C AND G
################################################################################

export_C_F_tables <- function() {
  rows_coord <- list(); rows_angle <- list(); rows_eval <- list(); rows_evec <- list()
  planes <- list(c(1,2),c(1,3),c(1,4),c(2,3),c(2,4),c(3,4))
  for (sc in c("C","G")) {
    S <- scenarios[[sc]]
    target <- if (sc == "C") "Sigma_C" else "Sigma_G"
    for (k in seq_along(S$lam)) rows_eval[[length(rows_eval)+1]] <- data.frame(scenario=sc,target_matrix=target,PC=paste0("PC",k),eigenvalue=S$lam[k])
    for (j in 1:4) for (k in 1:4) rows_evec[[length(rows_evec)+1]] <- data.frame(scenario=sc,target_matrix=target,variable=paste0("X_",j),PC=paste0("PC",k),loading_q_jk=S$Q[j,k])
    for (pl in planes) {
      Cc <- scenario_coords(sc,pl)
      for (j in 1:4) rows_coord[[length(rows_coord)+1]] <- data.frame(scenario=sc,target_matrix=target,plane=paste0("PC",pl[1],"-PC",pl[2]),variable=paste0("X_",j),x_coordinate=Cc[j,1],y_coordinate=Cc[j,2])
      for (pair in combn(1:4,2,simplify=FALSE)) {
        a <- angle_deg(Cc[pair[1],],Cc[pair[2],])
        rows_angle[[length(rows_angle)+1]] <- data.frame(scenario=sc,target_matrix=target,plane=paste0("PC",pl[1],"-PC",pl[2]),var1=paste0("X_",pair[1]),var2=paste0("X_",pair[2]),angle_deg=a["angle"],cos=a["cos"],angle_label=ifelse(is.na(a["angle"]),"ud",sprintf("%.1f",a["angle"])))
      }
    }
  }
  write.csv(do.call(rbind,rows_coord),"scenario_C_F_biplot_coordinates.csv",row.names=FALSE)
  write.csv(do.call(rbind,rows_angle),"scenario_C_F_pairwise_angles.csv",row.names=FALSE)
  write.csv(do.call(rbind,rows_eval),"scenario_C_F_eigenvalues.csv",row.names=FALSE)
  write.csv(do.call(rbind,rows_evec),"scenario_C_F_eigenvectors.csv",row.names=FALSE)

  # Scenario C: two admissible orthonormal bases for the same isotropic target.
  Q_C_aligned <- diag(4)
  # Use the same fixed admissible basis as Scenario B, at full stored
  # precision.  Earlier package versions retyped this matrix to five decimal
  # places, which introduced avoidable discrepancies in the coordinates and
  # angles exported for the second Scenario C display.
  Q_C_rotated <- scenarios$B$Q

  stopifnot(
    max(abs(crossprod(Q_C_rotated) - diag(4))) < 1e-7
  )
  basis_list <- list(
    coordinate_aligned = Q_C_aligned,
    rotated_admissible = Q_C_rotated
  )
  alt_coord <- list(); alt_angle <- list()
  for (basis_name in names(basis_list)) {
    Qc <- basis_list[[basis_name]]
    Cc <- sweep(Qc[,1:2,drop=FALSE], 2, sqrt(rep(scenarios$C$lam[1],2)), `*`)
    for (j in 1:4) alt_coord[[length(alt_coord)+1]] <- data.frame(
      scenario="C", basis=basis_name, target_matrix="Sigma_C", plane="PC1-PC2",
      variable=paste0("X_",j), x_coordinate=Cc[j,1], y_coordinate=Cc[j,2]
    )
    for (pair in combn(1:4,2,simplify=FALSE)) {
      a <- angle_deg(Cc[pair[1],],Cc[pair[2],])
      alt_angle[[length(alt_angle)+1]] <- data.frame(
        scenario="C", basis=basis_name, target_matrix="Sigma_C", plane="PC1-PC2",
        var1=paste0("X_",pair[1]), var2=paste0("X_",pair[2]),
        angle_deg=a["angle"], cos=a["cos"],
        angle_label=ifelse(is.na(a["angle"]),"ud",sprintf("%.1f",a["angle"]))
      )
    }
  }
  write.csv(do.call(rbind,alt_coord),"scenario_C_alternative_basis_coordinates.csv",row.names=FALSE)
  write.csv(do.call(rbind,alt_angle),"scenario_C_alternative_basis_angles.csv",row.names=FALSE)
}


################################################################################
# 8C. CANONICAL REPRODUCIBILITY TABLES
################################################################################
#
# These files constitute the stable public output interface documented in S1
# and README.md.  Their names, columns, row order, and scenario coverage are
# fixed deliberately so that an independently rerun package can be compared
# directly with the archived reference files.
################################################################################

canonical_target_name <- function(sc) {
  switch(sc,
         A = "Sigma_A", B = "R_B", C = "Sigma_C",
         E = "Sigma_E", F = "R_F", G = "Sigma_G")
}

canonical_variable_name <- function(sc, j) {
  paste0(scenarios[[sc]]$prefix, "_", j)
}

export_canonical_reproducibility_tables <- function() {
  planes <- list(c(1,2), c(1,3), c(1,4), c(2,3), c(2,4), c(3,4))
  pairs <- combn(1:4, 2, simplify = FALSE)

  all_coord <- list()
  all_angle <- list()
  inertia <- list()

  # Complete atlas: six scenarios x six planes.
  for (sc in names(scenarios)) {
    S <- scenarios[[sc]]
    target <- canonical_target_name(sc)

    for (pl in planes) {
      plane_label <- paste0("PC", pl[1], "-PC", pl[2])
      Cc <- scenario_coords(sc, pl)

      for (j in 1:4) {
        all_coord[[length(all_coord) + 1]] <- data.frame(
          scenario = sc,
          target_matrix = target,
          plane = plane_label,
          variable = canonical_variable_name(sc, j),
          x_coordinate = Cc[j, 1],
          y_coordinate = Cc[j, 2],
          stringsAsFactors = FALSE
        )
      }

      for (pair in pairs) {
        a <- angle_deg(Cc[pair[1], ], Cc[pair[2], ])
        all_angle[[length(all_angle) + 1]] <- data.frame(
          scenario = sc,
          target_matrix = target,
          plane = plane_label,
          var1 = canonical_variable_name(sc, pair[1]),
          var2 = canonical_variable_name(sc, pair[2]),
          angle_deg = unname(a["angle"]),
          cos = unname(a["cos"]),
          angle_label = ifelse(is.na(a["angle"]), "ud", sprintf("%.1f", a["angle"])),
          stringsAsFactors = FALSE
        )
      }

      raw_amount <- sum(S$lam[pl])
      inertia[[length(inertia) + 1]] <- data.frame(
        scenario = sc,
        target_matrix = target,
        plane = plane_label,
        raw_amount = raw_amount,
        percentage = 100 * raw_amount / sum(S$lam),
        stringsAsFactors = FALSE
      )
    }
  }

  write.csv(do.call(rbind, all_coord),
            "all_biplot_coordinates.csv", row.names = FALSE, na = "")
  write.csv(do.call(rbind, all_angle),
            "all_pairwise_angles.csv", row.names = FALSE, na = "")
  write.csv(do.call(rbind, inertia),
            "explained_inertia_by_plane.csv", row.names = FALSE, na = "")

  # Main-text atlas: exactly the four displayed contrasts, in figure order.
  main_coord <- list()
  main_angle <- list()

  for (i in which(figure_specs$main)) {
    sp <- figure_specs[i, ]
    pl <- c(sp$pc1, sp$pc2)
    plane_label <- paste0("PC", pl[1], "-PC", pl[2])

    for (sc in c(sp$left, sp$right)) {
      target <- canonical_target_name(sc)
      Cc <- scenario_coords(sc, pl)

      for (j in 1:4) {
        main_coord[[length(main_coord) + 1]] <- data.frame(
          scenario = sc,
          target_matrix = target,
          plane = plane_label,
          variable = canonical_variable_name(sc, j),
          x_coordinate = Cc[j, 1],
          y_coordinate = Cc[j, 2],
          stringsAsFactors = FALSE
        )
      }

      for (pair in pairs) {
        a <- angle_deg(Cc[pair[1], ], Cc[pair[2], ])
        main_angle[[length(main_angle) + 1]] <- data.frame(
          scenario = sc,
          target_matrix = target,
          plane = plane_label,
          var1 = canonical_variable_name(sc, pair[1]),
          var2 = canonical_variable_name(sc, pair[2]),
          angle_deg = unname(a["angle"]),
          cos = unname(a["cos"]),
          angle_label = ifelse(is.na(a["angle"]), "ud", sprintf("%.1f", a["angle"])),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  write.csv(do.call(rbind, main_coord),
            "main_text_biplot_coordinates.csv", row.names = FALSE, na = "")
  write.csv(do.call(rbind, main_angle),
            "main_text_pairwise_angles.csv", row.names = FALSE, na = "")

  message("Canonical  reproducibility tables written to current working directory.")
}

################################################################################
# 9. RUN THE SCRIPT
################################################################################

# Default action: reproduce exactly the manuscript and supplementary figures.
reproduce_manuscript_figures()

# Additional documentary tables used in Supplementary Material SM1.
export_additional_numeric_tables()
export_C_F_tables()
export_canonical_reproducibility_tables()

# Optional action for readers: generate a biplot atlas for their own matrix.
# To use this, replace MY_MATRIX in the USER SECTION and then uncomment the block
# below.
#
# generate_user_biplot_atlas(
#   M               = MY_MATRIX,
#   matrix_type     = MY_MATRIX_TYPE,
#   variable_prefix = MY_VARIABLE_PREFIX,
#   variable_names  = MY_VARIABLE_NAMES,
#   planes          = MY_PLANES,
#   output_dir      = MY_OUTPUT_DIR
# )

################################################################################
# End of script
################################################################################


# -----------------------------------------------------------------------------
# Claim-admissibility diagnostic
# -----------------------------------------------------------------------------
# This helper operationalises the decision rule used in the manuscript.
# The user supplies full-space and projected relationships for the prespecified
# claim-relevant pairs, a non-negative tolerance, and two logical indicators:
# whether the analysed matrix matches the scientific target and whether the
# invoked axis/subspace is identifiable at the stated level.
evaluate_claim_admissibility <- function(full_relationship,
                                         projected_relationship,
                                         tolerance,
                                         target_aligned = TRUE,
                                         spectral_identifiable = TRUE,
                                         pair_labels = NULL) {
  stopifnot(length(full_relationship) == length(projected_relationship))
  stopifnot(is.numeric(tolerance), length(tolerance) == 1L, tolerance >= 0)
  discrepancy <- abs(projected_relationship - full_relationship)
  if (is.null(pair_labels)) pair_labels <- seq_along(discrepancy)
  critical <- pair_labels[discrepancy == max(discrepancy)]
  projection_adequate <- max(discrepancy) <= tolerance
  failures <- c(
    if (!target_aligned) "target misalignment",
    if (!spectral_identifiable) "spectral non-identifiability",
    if (!projection_adequate) "projection inadequacy"
  )
  list(
    admissible = target_aligned && spectral_identifiable && projection_adequate,
    target_aligned = target_aligned,
    spectral_identifiable = spectral_identifiable,
    projection_adequate = projection_adequate,
    tolerance = tolerance,
    maximum_discrepancy = max(discrepancy),
    mean_discrepancy = mean(discrepancy),
    critical_pairs = critical,
    failures = failures
  )
}
