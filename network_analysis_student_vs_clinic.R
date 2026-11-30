# ==============================================================================
# Relationships among psychological health indicators:
# a combined undirected (GGM) and causal discovery (FCI) network approach
# in a student and a clinical sample
#
# Analyses
#   1. Data preparation and missing data (PMM imputation); descriptives and
#      between-sample mean differences (Welch t, Hedges' g)
#   2. Gaussian graphical models (ggmModSelect, Spearman correlations)
#   3. Centrality, bridge centrality and bootstrap stability/accuracy (bootnet)
#   4. Node predictability (R2 implied by the GGM)
#   5. Network Comparison Test (student vs clinical): EBICglasso, 5000 permutations
#      (main); ggmModSelect, 1000 permutations (sensitivity)
#   6. Fast Causal Inference (FCI) on Spearman correlations (Pearson as sensitivity
#      analysis), on the full samples and across 500 subsamples (80% of each
#      sample), with stability at two levels: adjacency (edge present, any
#      orientation) and endpoint marks (arrowhead / tail / circle at each end)
#   7. Integrated edge table (GGM + NCT + FCI)
#   8. Table 1 (descriptives and group differences) in APA format, exported to Word
#
# Each step is defined once and applied to both samples (lapply / Map).
# Long computations (bootstraps, NCT) are cached as .RDS files and loaded if
# they exist; delete the corresponding .RDS file to recompute it (seed 202).
#
# Input : fci_student.sav, fci_clinic.sav (same folder as this script)
# Output: figures and tables in outputs/; full results in outputs/results_summary.txt
# Run   : Rscript network_analysis_student_vs_clinic.R   (from this folder)
# ==============================================================================

# ---- 0. Setup -----------------------------------------------------------------
suppressPackageStartupMessages({
  library(haven)                  # read SPSS files
  library(naniar)                 # missing data summaries and MCAR test
  library(mice)                   # imputation
  library(bootnet)                # network estimation and bootstraps
  library(qgraph)                 # network plots
  library(networktools)           # bridge centrality
  library(pcalg)                  # FCI algorithm
  library(NetworkComparisonTest)  # NCT
  library(ggplot2)
  library(patchwork)              # combine ggplot figures
  library(flextable)              # APA tables exported to Word
  library(officer)
})

dir_out <- "outputs"
dir.create(dir_out, showWarnings = FALSE)
out <- function(f) file.path(dir_out, f)

# Load a cached result if it exists; otherwise evaluate expr and save it
cached <- function(file, expr) {
  if (file.exists(file)) {
    message("Loading ", file)
    return(readRDS(file))
  }
  message("Computing ", file, " (this may take a while)")
  res <- expr
  saveRDS(res, file)
  res
}

# Save two ggplot figures (one per sample) side by side
# (panel titles from sample_titles, defined after the data are loaded)
side_by_side <- function(plots, file, width = 10, height = 5, png = FALSE) {
  p <- Reduce(`+`, Map(function(p, nm) p + ggtitle(sample_titles[[nm]]), plots, names(plots)))
  ggsave(out(file), p, width = width, height = height)
  if (png) ggsave(out(sub("\\.pdf$", ".png", file)), p, width = width, height = height, dpi = 600)
}

# ---- 1. Data --------------------------------------------------------------------
student <- read_sav("fci_student.sav")
clinic  <- read_sav("fci_clinic.sav")
# Exclude the student who failed the baseline attention checks (as in the study
# protocol), leaving 261 students
student <- student[student$ParticipantID != 6, ]
stopifnot(nrow(student) == 261)
# Life satisfaction (SWLS) is scored 1-5 in the student sample and 1-7 in the
# clinical sample. Student scores are rescaled to the original 1-7 metric of the
# SWLS after imputation (section 2) and used in all analyses; a linear
# transformation leaves correlations and all network results unchanged
rescale_LS <- function(x) (x - 1) * 6/4 + 1

vars <- c("PosAff", "NegAff", "LS", "SA", "EM", "AU", "DEP", "ANX", "STR")
stopifnot(all(vars %in% names(student)), all(vars %in% names(clinic)))

node_abbr   <- c("PA", "NA", "LS", "SA", "EM", "AU", "DEP", "ANX", "STR")
node_labels <- c("Positive affect", "Negative affect", "Life satisfaction",
                 "Self-acceptance", "Environmental mastery", "Autonomy",
                 "Depression", "Anxiety", "Stress")
communities <- c(rep("(1) Affect", 2),
                 rep("(2) Life satisfaction", 1),
                 rep("(3) Psychological well-being", 3),
                 rep("(4) Psychological distress", 3))
community_cols <- c("#CC79A7",   # (1) Affect
                    "#56B4E9",   # (2) Life satisfaction
                    "#F0E442",   # (3) Psychological well-being
                    "#009E73")   # (4) Psychological distress

samples_raw <- list(Student = student[, vars], Clinic = clinic[, vars])
cache_suffix <- c(Student = "st", Clinic = "cl")   # suffixes of the cached .RDS files

# ---- 2. Missing data and imputation ------------------------------------------------
missing_summary <- lapply(samples_raw, function(d) list(
  prop_missing = prop_miss(d),
  by_variable  = miss_var_summary(d),
  mcar         = tryCatch(mcar_test(d), error = function(e) conditionMessage(e))))

# FCI requires complete data: predictive mean matching (50 iterations),
# applied only to samples with missing values
impute <- function(d) {
  if (anyNA(d)) {
    set.seed(101)
    d <- complete(mice(d, m = 1, maxit = 50, meth = "pmm", printFlag = FALSE), 1)
  }
  d <- as.data.frame(zap_labels(d))
  colnames(d) <- node_labels
  d
}
data_net <- lapply(samples_raw, impute)
# Rescale student life satisfaction to 1-7 after imputation, so that the
# imputation (a random draw) is not affected by the change of metric
data_net$Student[["Life satisfaction"]] <- rescale_LS(data_net$Student[["Life satisfaction"]])
n_obs <- sapply(data_net, nrow)
sample_titles <- c(Student = sprintf("Students (n = %d)", n_obs[["Student"]]),
                   Clinic  = sprintf("Clinical sample (n = %d)", n_obs[["Clinic"]]))

# Descriptives and between-sample differences (observed, non-imputed data;
# LS on the 1-7 metric in both samples)
desc_data <- lapply(samples_raw, function(d) setNames(as.data.frame(zap_labels(d)), node_abbr))
desc_data$Student$LS <- rescale_LS(desc_data$Student$LS)
# Hedges' g (pooled SD) with a 95% CI from the large-sample variance of g
# (Hedges & Olkin, 1985): var(g) = (n1 + n2) / (n1 * n2) + g^2 / (2 * (n1 + n2))
hedges_g <- function(a, b) {
  a <- na.omit(a); b <- na.omit(b); na_ <- length(a); nb <- length(b)
  sp <- sqrt(((na_ - 1) * var(a) + (nb - 1) * var(b)) / (na_ + nb - 2))
  g  <- (mean(a) - mean(b)) / sp * (1 - 3 / (4 * (na_ + nb) - 9))
  se <- sqrt((na_ + nb) / (na_ * nb) + g^2 / (2 * (na_ + nb)))
  c(g = g, g_CI_low = g - qnorm(0.975) * se, g_CI_high = g + qnorm(0.975) * se)
}
descriptives <- do.call(rbind, lapply(node_abbr, function(v) {
  a <- desc_data$Student[[v]]; b <- desc_data$Clinic[[v]]
  tt <- t.test(a, b)   # Welch
  data.frame(Node = v, n_student = sum(!is.na(a)), M_student = mean(a, na.rm = TRUE),
             SD_student = sd(a, na.rm = TRUE), n_clinic = sum(!is.na(b)),
             M_clinic = mean(b, na.rm = TRUE), SD_clinic = sd(b, na.rm = TRUE),
             t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value,
             t(hedges_g(a, b)))   # g > 0: higher in students
}))
descriptives[, -1] <- round(descriptives[, -1], 3)

# Univariate normality per node (observed data): skewness, excess kurtosis and
# Shapiro-Wilk test. Departures from normality motivate the use of Spearman
# (rank) correlations in all network analyses, including FCI
skewness <- function(x) { x <- na.omit(x); mean((x - mean(x))^3) / sd(x)^3 }
ex_kurtosis <- function(x) { x <- na.omit(x); mean((x - mean(x))^4) / sd(x)^4 - 3 }
normality <- do.call(rbind, Map(function(d, s) data.frame(
  Sample = s, Node = node_abbr,
  skewness = sapply(d, skewness), excess_kurtosis = sapply(d, ex_kurtosis),
  shapiro_p = sapply(d, function(x) shapiro.test(na.omit(x))$p.value)),
  desc_data, names(desc_data)))
normality[, 3:5] <- round(normality[, 3:5], 3)
rownames(normality) <- NULL

# ---- 3. Gaussian graphical models (ggmModSelect, Spearman) --------------------------
networks <- lapply(data_net, estimateNetwork, default = "ggmModSelect",
                   corMethod = "spearman", verbose = FALSE)
W <- lapply(networks, `[[`, "graph")   # partial correlation (weights) matrices

network_descriptives <- t(sapply(W, function(w) {
  lt <- w[lower.tri(w)]
  c(n_edges         = sum(lt != 0),
    n_possible      = length(lt),
    density         = mean(lt != 0),           # proportion of non-zero edges
    mean_abs_weight = mean(abs(lt[lt != 0])),  # mean |weight| of non-zero edges
    small_world     = unname(smallworldIndex(qgraph(w, DoNotPlot = TRUE))$index))
}))

# ---- 4. Common layout and legend (all two-panel figures) -----------------------------
L_common <- averageLayout(cor(data_net$Student), cor(data_net$Clinic), layout = "spring")
L_common[7, 1] <- L_common[7, 1] + 0.3   # shift DEP to the right for readability

# Right-hand legend: nodes grouped by community, then edge types
draw_legend <- function(edge_labels, edge_cols, cex = 1.6) {
  par(mar = c(0, 0, 0, 0)); plot.new()
  groups <- unique(communities)
  step <- 0.04; y <- 0.5 + step * 11.5
  for (g in seq_along(groups)) {
    text(0.02, y, groups[g], adj = 0, font = 2, cex = cex); y <- y - step
    for (k in which(communities == groups[g])) {
      points(0.05, y, pch = 21, bg = community_cols[g], col = "black", cex = cex * 1.8)
      text(0.09, y, paste0(node_abbr[k], ": ", node_labels[k]), adj = 0, cex = cex)
      y <- y - step
    }
    y <- y - step / 2
  }
  text(0.02, y, "Edges", adj = 0, font = 2, cex = cex); y <- y - step
  for (a in seq_along(edge_labels)) {
    lines_a <- strsplit(sub(" (", "\n(", edge_labels[a], fixed = TRUE), "\n")[[1]]
    segments(0.02, y, 0.075, y, col = edge_cols[a], lwd = 3)
    for (l in lines_a) { text(0.09, y, l, adj = 0, cex = cex); y <- y - step }
  }
}

# Two-panel figure (student | clinical) plus legend column
# Written as PDF (vector) and as 300-dpi PNG (for inserting into Word)
two_panel_figure <- function(file, draw_panel, edge_labels, edge_cols) {
  draw_all <- function() {
    layout(matrix(1:3, nrow = 1), widths = c(5, 5, 3))
    for (s in names(data_net)) draw_panel(s, sample_titles[[s]])
    draw_legend(edge_labels, edge_cols)
  }
  pdf(out(file), width = 20, height = 11); draw_all(); dev.off()
  png(out(sub("\\.pdf$", ".png", file)), width = 20, height = 11, units = "in", res = 300)
  draw_all(); dev.off()
}

# ---- 5. Centrality ---------------------------------------------------------------------
centrality <- centralityTable(networks, standardized = FALSE)
# Figure of expected influence and bridge expected influence: section 7 (needs the CS coefficients)

# ---- 6. Bridge centrality ----------------------------------------------------------------
bridge_res <- lapply(W, bridge, communities = communities)
bridge_table <- do.call(rbind, Map(function(b, s) data.frame(
  Sample = s, Node = node_labels,
  bridgeStrength          = round(b$`Bridge Strength`, 3),
  bridgeExpectedInfluence = round(b$`Bridge Expected Influence (1-step)`, 3)),
  bridge_res, names(bridge_res)))
rownames(bridge_table) <- NULL

# ---- 7. Bootstraps: stability (case-drop) and accuracy (non-parametric) ------------------
boot_stats <- c("strength", "expectedInfluence", "bridgeStrength", "bridgeExpectedInfluence")

boot_case <- Map(function(net, suf) cached(sprintf("zsearch_boot_casedrop_%s.RDS", suf), {
  set.seed(202)
  bootnet(net, nBoots = 1000, nCores = 1,   # 1 core: set.seed is not honoured across parallel workers
          type = "case",
          statistics = boot_stats, communities = communities)
}), networks, cache_suffix)

boot_np <- Map(function(net, suf) cached(sprintf("zsearch_boot_nonparametric_%s.RDS", suf), {
  set.seed(202)
  bootnet(net, nBoots = 1000, nCores = 1,   # 1 core: set.seed is not honoured across parallel workers
          type = "nonparametric",
          statistics = c("edge", boot_stats), communities = communities)
}), networks, cache_suffix)

cs_coefficients <- t(sapply(boot_case, corStability, verbose = FALSE))

# Figure S1: bootstrapped 95% CIs of the edge weights (edges ordered by sample weight)
minus_lab <- function(x) gsub("-", "−", format(x, trim = TRUE))   # typographic minus on axes
supp_theme <- theme(text = element_text(family = "serif"), legend.position = "bottom",
                    strip.text = element_blank(), strip.background = element_blank())
side_by_side(lapply(boot_np, function(b) plot(b, order = "sample", labels = TRUE) + supp_theme +
                      scale_x_continuous(labels = minus_lab) +
                      theme(axis.text.y = element_text(size = 7))),
             "edge_accuracy_student_vs_clinic.pdf", width = 11, height = 8, png = TRUE)

# Figure S2: case-drop stability of the four centrality indices; dashed line =
# correlation of .70 used to define the CS coefficient
stat_labels <- c(strength = "Strength", expectedInfluence = "Expected influence",
                 bridgeStrength = "Bridge strength",
                 bridgeExpectedInfluence = "Bridge expected influence")
stat_cols <- c(strength = "#CC79A7", expectedInfluence = "#0072B2",
               bridgeStrength = "#E69F00", bridgeExpectedInfluence = "#009E73")   # Okabe-Ito
side_by_side(lapply(boot_case, function(b) plot(b, statistics = boot_stats) +
                      geom_hline(yintercept = 0.7, linetype = "dashed", colour = "grey40") +
                      scale_colour_manual(NULL, values = stat_cols, labels = stat_labels, breaks = names(stat_labels)) +
                      scale_fill_manual(NULL, values = stat_cols, labels = stat_labels, breaks = names(stat_labels)) +
                      scale_y_continuous(labels = minus_lab) +
                      coord_cartesian(ylim = c(-0.2, 1)) +   # same scale in both panels
                      supp_theme),
             "centrality_stability_student_vs_clinic.pdf", width = 12, height = 5, png = TRUE)

# Figure 2 (main text): expected influence and bridge expected influence, the two
# indices with CS >= .25 in both samples (strength and bridge strength are not
# interpretable in the clinical sample). Raw (unstandardized) values
fmt_cs <- function(x) sub("^0\\.", ".", formatC(x, format = "f", digits = 2))
cent_long <- rbind(
  data.frame(Sample = centrality$type[centrality$measure == "ExpectedInfluence"],
             Node   = centrality$node[centrality$measure == "ExpectedInfluence"],
             value  = centrality$value[centrality$measure == "ExpectedInfluence"],
             index  = "expectedInfluence"),
  data.frame(Sample = bridge_table$Sample, Node = bridge_table$Node,
             value = bridge_table$bridgeExpectedInfluence, index = "bridgeExpectedInfluence"))
panel_title <- function(stat, label) sprintf("%s (CS = %s; %s)", label,
  fmt_cs(cs_coefficients["Student", stat]), fmt_cs(cs_coefficients["Clinic", stat]))
cent_long$index <- factor(cent_long$index,
  levels = c("expectedInfluence", "bridgeExpectedInfluence"),
  labels = c(panel_title("expectedInfluence", "Expected influence"),
             panel_title("bridgeExpectedInfluence", "Bridge expected influence")))
cent_long$Node   <- factor(cent_long$Node, levels = rev(node_labels))   # top-down, by community
cent_long$Sample <- factor(cent_long$Sample, levels = c("Student", "Clinic"),
  labels = sprintf("%s (n = %d)", c("Students", "Clinical sample"), n_obs[c("Student", "Clinic")]))
fig_ei <- ggplot(cent_long, aes(x = value, y = Node, colour = Sample, shape = Sample,
                                group = Sample)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
  geom_path(linewidth = 0.6) +
  geom_point(size = 2.6) +
  facet_wrap(~ index, nrow = 1) +
  scale_colour_manual(values = c("#0072B2", "#D55E00")) +   # Okabe-Ito: blue / vermillion
  scale_shape_manual(values = c(16, 17)) +
  scale_x_continuous(labels = function(x) gsub("-", "−", format(x, trim = TRUE))) +
  labs(x = "Raw value", y = NULL, colour = NULL, shape = NULL) +
  theme_bw(base_size = 11, base_family = "serif") +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(out("expected_influence_student_vs_clinic.pdf"), fig_ei, width = 8, height = 4.5)
ggsave(out("expected_influence_student_vs_clinic.png"), fig_ei, width = 8, height = 4.5, dpi = 600)
side_by_side(lapply(boot_np, plot, plot = "difference", onlyNonZero = TRUE, order = "sample"),
             "edge_difference_student_vs_clinic.pdf", width = 14, height = 7)
side_by_side(lapply(boot_np, plot, "strength", plot = "difference"),
             "strength_difference_student_vs_clinic.pdf")
side_by_side(lapply(boot_np, plot, "bridgeStrength", plot = "difference"),
             "bridge_strength_difference_student_vs_clinic.pdf")

# ---- 8. Node predictability ----------------------------------------------------------------
# R2 of each node implied by the GGM: R2 = 1 - 1/diag(K), K = implied precision matrix
predictability_ggm <- function(w) {
  K <- solve(cov2cor(solve(diag(ncol(w)) - w)))
  setNames(1 - 1 / diag(K), node_abbr)
}
R2 <- sapply(W, predictability_ggm)
max_w <- max(sapply(W, function(w) max(abs(w))))   # common edge scale across samples

two_panel_figure("predictability_student_vs_clinic.pdf",
  function(s, title) qgraph(W[[s]], layout = L_common, maximum = max_w,
    groups = communities, color = community_cols, legend = FALSE,
    posCol = "#0000D5", negCol = "#BF0000", vsize = 8, labels = node_abbr,
    label.prop = 0.8, pie = R2[, s], pieColor = rep("#377EB8", length(node_abbr)),
    title = title, title.cex = 1.5),
  edge_labels = c("Positive partial correlation", "Negative partial correlation",
                  "Blue ring: node predictability (R2)"),
  edge_cols = c("#0000D5", "#BF0000", "#377EB8"))

# ---- 9. Network Comparison Test (student vs clinical) ----------------------------------------
# Edge and centrality tests with Holm correction
# (NCT is called directly: it inspects its own call, which fails through do.call)
run_nct <- function(net1, net2, it) {
  set.seed(202)
  NCT(net1, net2, it = it, test.edges = TRUE, edges = "all", test.centrality = TRUE,
      centrality = c("strength", "expectedInfluence"), p.adjust.methods = "holm")
}

# Main analysis: EBICglasso (gamma = 0.5, Spearman), the estimator with which the
# NCT was validated (van Borkulo et al., 2023); 5000 permutations
nct <- cached("nct_student_vs_clinic_EBICglasso_5000.RDS", {
  ebic <- lapply(data_net, estimateNetwork, default = "EBICglasso",
                 corMethod = "spearman", verbose = FALSE)
  run_nct(ebic$Student, ebic$Clinic, it = 5000)
})
# Sensitivity analysis: ggmModSelect, the estimator of the networks; 1000
# permutations (ggmModSelect is very slow inside the permutation loop)
nct_ggmms <- cached("nct_student_vs_clinic.RDS",
                    run_nct(networks$Student, networks$Clinic, it = 1000))

summarise_nct <- function(r) {
  e <- r$einv.pvals
  mc <- which(r$diffcen.pval == min(r$diffcen.pval), arr.ind = TRUE)[1, ]
  data.frame(permutations = length(r$nwinv.perm),
             M = r$nwinv.real, p_M = r$nwinv.pval,
             S = r$glstrinv.real, p_S = r$glstrinv.pval,
             global_strength_student = r$glstrinv.sep[1],
             global_strength_clinic  = r$glstrinv.sep[2],
             n_edges_p05 = sum(e$`p-value` < .05), min_p_edge = min(e$`p-value`),
             n_centrality_p05 = sum(r$diffcen.pval < .05),
             min_p_centrality = r$diffcen.pval[mc[1], mc[2]],
             min_p_centrality_node = rownames(r$diffcen.pval)[mc[1]],
             min_p_centrality_measure = colnames(r$diffcen.pval)[mc[2]],
             # observed difference (student minus clinical) for that node and measure
             min_p_centrality_diff = r$diffcen.real[mc[1], mc[2]])
}
nct_summary <- rbind(EBICglasso_main = summarise_nct(nct),
                     ggmModSelect_sensitivity = summarise_nct(nct_ggmms))

pdf(out("nct_student_vs_clinic.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))
plot(nct, what = "network")    # null distribution of M and observed value
plot(nct, what = "strength")   # null distribution of S and observed value
dev.off()

# ---- 10. Fast Causal Inference (FCI) -------------------------------------------------------
# Conditional independence: Fisher's z test (gaussCItest) on Spearman correlations
# (main analysis; rank-based tests, Harris & Drton, 2013) or Pearson correlations
# (sensitivity analysis). alpha = .10; selection bias assumed absent.
fci_cor_main <- "spearman"
run_fci <- function(d, method = fci_cor_main, alpha = 0.1) {
  fci(suffStat = list(C = cor(d, method = method), n = nrow(d)), indepTest = gaussCItest,
      selectionBias = FALSE, labels = node_abbr, alpha = alpha, verbose = FALSE)
}

# Subsampling: 500 subsamples of 80% of the cases. Two stability levels:
#   adj  : proportion of subsamples in which the pair is adjacent (any mark);
#          an adjacency is stable if adj >= threshold
#   marks: pcalg endpoint marks per subsample, summarised in endpoint_table()
fci_subsampling <- function(data, method = fci_cor_main, nsamples = 500, size = 0.8,
                            threshold = 0.75) {
  n <- nrow(data); subsize <- round(size * n, 0); p <- ncol(data)
  marks <- array(0, dim = c(p, p, nsamples))
  for (i in 1:nsamples) {
    sub <- data[sample(1:n, subsize, replace = FALSE), ]
    marks[, , i] <- run_fci(sub, method = method)@amat
  }
  adj <- apply(marks != 0, c(1, 2), mean)
  dimnames(adj) <- list(node_abbr, node_abbr)
  list(marks = marks, adj = adj, adj_stable = (adj >= threshold) * 1)
}
fci_threshold <- 0.75

# Main analysis (Spearman) and sensitivity analysis (Pearson), same seed
fci_full <- lapply(data_net, run_fci)
fci_subs <- lapply(data_net, function(d) { set.seed(192); fci_subsampling(d) })
fci_full_pearson <- lapply(data_net, run_fci, method = "pearson")
fci_subs_pearson <- lapply(data_net, function(d) {
  set.seed(192); fci_subsampling(d, method = "pearson") })
n_adj_full <- sapply(fci_full, function(f) sum(f@amat[lower.tri(f@amat)] != 0))

# Supplementary figure: full-sample PAGs with all three endpoint marks, drawn in
# base graphics with the common layout. amat[i, j] = mark at the j end:
# 1 circle (open dot), 2 arrowhead (filled triangle), 3 tail (no symbol)
plot_pag <- function(amat, title, r = 0.075) {
  L <- L_common; p <- nrow(L)
  node_cols <- community_cols[match(communities, unique(communities))]
  par(mar = c(1, 1, 3, 1)); plot.new()
  plot.window(xlim = range(L[, 1]) + c(-0.15, 0.15),
              ylim = range(L[, 2]) + c(-0.15, 0.15), asp = 1)
  draw_mark <- function(tip, u, mark) {   # tip: point on the node border; u: unit vector towards the node
    if (mark == 2) {
      h <- 0.07; w <- 0.035; base <- tip - u * h; perp <- c(-u[2], u[1])
      polygon(rbind(tip, base + perp * w, base - perp * w), col = "black", border = "black")
    } else if (mark == 1) {
      rc <- 0.022; ctr <- tip - u * rc
      symbols(ctr[1], ctr[2], circles = rc, inches = FALSE, add = TRUE, bg = "white", lwd = 1.5)
    }
  }
  for (i in 1:(p - 1)) for (j in (i + 1):p) {
    if (amat[i, j] == 0) next
    u <- (L[j, ] - L[i, ]) / sqrt(sum((L[j, ] - L[i, ])^2))
    a <- L[i, ] + u * r; b <- L[j, ] - u * r
    segments(a[1], a[2], b[1], b[2], lwd = 2)
    draw_mark(b, u, amat[i, j])    # mark at the j end
    draw_mark(a, -u, amat[j, i])   # mark at the i end
  }
  symbols(L[, 1], L[, 2], circles = rep(r, p), inches = FALSE, add = TRUE, bg = node_cols)
  text(L[, 1], L[, 2], node_abbr, cex = 1.1)
  title(title, adj = 0, cex.main = 1.5, font.main = 1)
}

two_panel_figure("fci_full_PAG_student_vs_clinic.pdf",
  function(s, title) plot_pag(fci_full[[s]]@amat, title),
  edge_labels = c("Arrowhead at B: B is not a cause of A",
                  "Circle: endpoint undetermined",
                  "No symbol (tail) at A: A is a cause of B"),
  edge_cols = c("black", "black", "black"))

# Endpoint marks of a pair across subsamples (proportions over ALL subsamples).
# pcalg: M[i, j, ] = mark at the j end (1 circle, 2 arrowhead, 3 tail).
# Arrowhead at j = "j does not cause i"; tail at i = "i causes j" (directly or not)
pair_marks <- function(M, i, j) {
  mj <- M[i, j, ]; mi <- M[j, i, ]
  c(Head_at_A = mean(mi == 2), Tail_at_A = mean(mi == 3), Circle_at_A = mean(mi == 1),
    Head_at_B = mean(mj == 2), Tail_at_B = mean(mj == 3), Circle_at_B = mean(mj == 1),
    A_to_B = mean(mj == 2 & mi == 3), B_to_A = mean(mi == 2 & mj == 3),
    Bidirected = mean(mi == 2 & mj == 2))
}

# Label of a pair from its robust endpoint marks (>= threshold)
#   A <-> B : robust arrowheads at both ends
#   A -> B  : robust arrowhead at B and robust tail at A
#   A *-> B : robust arrowhead at B only (B does not cause A; A end undetermined)
#   A *-* B : stable adjacency, no robust endpoint mark
pair_label <- function(fs, i, j, thr = fci_threshold) {
  if (fs$adj[i, j] < thr) return("-")
  m <- pair_marks(fs$marks, i, j); a <- node_abbr[i]; b <- node_abbr[j]
  hA <- m["Head_at_A"] >= thr; hB <- m["Head_at_B"] >= thr
  tA <- m["Tail_at_A"] >= thr; tB <- m["Tail_at_B"] >= thr
  if (hA && hB) return(paste(a, "<->", b))
  if (hB) return(paste(a, if (tA) "->" else "*->", b))
  if (hA) return(paste(b, if (tB) "->" else "*->", a))
  paste(a, "*-*", b)
}

# Endpoint table for the stable adjacencies
endpoint_table <- function(fs, sample_name, thr = fci_threshold) {
  rows <- list()
  for (i in 1:(length(node_abbr) - 1)) for (j in (i + 1):length(node_abbr)) {
    if (fs$adj[i, j] < thr) next
    rows[[length(rows) + 1]] <- data.frame(
      Sample = sample_name, A = node_abbr[i], B = node_abbr[j],
      Adjacency = fs$adj[i, j], t(pair_marks(fs$marks, i, j)),
      Robust_label = pair_label(fs, i, j, thr))
  }
  do.call(rbind, rows)
}
fci_endpoints <- do.call(rbind, Map(endpoint_table, fci_subs, names(fci_subs)))
fci_endpoints[, 4:13] <- round(fci_endpoints[, 4:13], 2)
rownames(fci_endpoints) <- NULL

# Sensitivity analysis: pairs with a stable adjacency under Spearman or Pearson
fci_sensitivity <- do.call(rbind, lapply(names(fci_subs), function(s) {
  fs <- fci_subs[[s]]; fp <- fci_subs_pearson[[s]]; rows <- list()
  for (i in 1:(length(node_abbr) - 1)) for (j in (i + 1):length(node_abbr)) {
    if (fs$adj[i, j] < fci_threshold && fp$adj[i, j] < fci_threshold) next
    rows[[length(rows) + 1]] <- data.frame(
      Sample = s, Pair = paste(node_abbr[i], node_abbr[j], sep = "-"),
      Adj_spearman = round(fs$adj[i, j], 2), FCI_spearman = pair_label(fs, i, j),
      Adj_pearson  = round(fp$adj[i, j], 2), FCI_pearson  = pair_label(fp, i, j))
  }
  do.call(rbind, rows)
}))
n_adj_full_pearson <- sapply(fci_full_pearson, function(f) sum(f@amat[lower.tri(f@amat)] != 0))

# Main figure: stable adjacencies with robust endpoint marks
#   red arrow  : robust arrowhead at one end (A *-> B; or A -> B if the tail is also robust)
#   blue       : robust arrowheads at both ends (A <-> B)
#   grey       : stable adjacency without robust endpoint marks (A *-* B)
plot_fci_stable <- function(fs, title, thr = fci_threshold) {
  p <- length(node_abbr)
  A <- matrix(0, p, p); D <- matrix(FALSE, p, p); ec <- matrix("transparent", p, p)
  for (i in 1:(p - 1)) for (j in (i + 1):p) {
    lab <- pair_label(fs, i, j, thr)
    if (lab == "-") next
    if (grepl("<->", lab, fixed = TRUE)) {
      A[i, j] <- A[j, i] <- 1; D[i, j] <- D[j, i] <- TRUE; ec[i, j] <- ec[j, i] <- "blue"
    } else if (grepl("->", lab, fixed = TRUE)) {
      from <- match(sub(" .*", "", lab), node_abbr); to <- match(sub(".* ", "", lab), node_abbr)
      A[from, to] <- 1; D[from, to] <- TRUE; ec[from, to] <- "red"
    } else {
      A[i, j] <- 1; ec[i, j] <- "grey50"
    }
  }
  qgraph(A, layout = L_common, directed = D, bidirectional = TRUE,
         edge.color = ec, fade = FALSE, esize = 2.5, asize = 5,
         groups = communities, color = community_cols, legend = FALSE,
         vsize = 8, labels = node_abbr, label.prop = 0.8,
         title = title, title.cex = 1.5)
}

# Legend lists only the edge types present in at least one sample
fci_labels_all <- unlist(lapply(fci_subs, function(fs)
  apply(combn(length(node_abbr), 2), 2, function(k) pair_label(fs, k[1], k[2]))))
fci_legend <- data.frame(
  label = c("Robust arrowhead at B (B does not cause A)",
            "Robust arrowheads at both ends (A <-> B)",
            "Stable adjacency, endpoints undetermined"),
  col = c("red", "blue", "grey50"),
  present = c(any(grepl("->", fci_labels_all, fixed = TRUE) & !grepl("<->", fci_labels_all, fixed = TRUE)),
              any(grepl("<->", fci_labels_all, fixed = TRUE)),
              any(grepl("*-*", fci_labels_all, fixed = TRUE))))
two_panel_figure("fci_stable_student_vs_clinic.pdf",
  function(s, title) plot_fci_stable(fci_subs[[s]], title),
  edge_labels = fci_legend$label[fci_legend$present],
  edge_cols = fci_legend$col[fci_legend$present])

# ---- 11. Integrated edge table: GGM + NCT + FCI ----------------------------------------------
nct_edge_p <- function(r, a, b) {
  e <- r$einv.pvals
  e$`p-value`[(e$Var1 == a & e$Var2 == b) | (e$Var1 == b & e$Var2 == a)]
}
pairs <- combn(length(node_abbr), 2)
integrated_table <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
  i <- pairs[1, k]; j <- pairs[2, k]
  data.frame(Pair = paste(node_abbr[i], node_abbr[j], sep = "-"),
             GGM_student = round(W$Student[i, j], 2),
             GGM_clinic  = round(W$Clinic[i, j], 2),
             NCT_p_Holm  = round(nct_edge_p(nct, node_labels[i], node_labels[j]), 3),
             FCI_adj_student = round(fci_subs$Student$adj[i, j], 2),
             FCI_adj_clinic  = round(fci_subs$Clinic$adj[i, j], 2),
             FCI_student = pair_label(fci_subs$Student, i, j),
             FCI_clinic  = pair_label(fci_subs$Clinic, i, j))
}))
# Keep pairs with an edge in either GGM or a stable adjacency in either FCI graph
integrated_table <- subset(integrated_table,
                           GGM_student != 0 | GGM_clinic != 0 |
                           FCI_student != "-" | FCI_clinic != "-")

# ---- 12. Save tables and results summary -------------------------------------------------------
write.csv(descriptives, out("descriptives_group_differences.csv"), row.names = FALSE)
write.csv(normality, out("normality.csv"), row.names = FALSE)
write.csv(fci_sensitivity, out("fci_sensitivity_spearman_vs_pearson.csv"), row.names = FALSE)
write.csv(network_descriptives, out("network_descriptives.csv"))
write.csv(centrality, out("centrality.csv"), row.names = FALSE)
write.csv(bridge_table, out("bridge_centrality.csv"), row.names = FALSE)
write.csv(cs_coefficients, out("cs_coefficients.csv"))
write.csv(round(R2, 3), out("predictability.csv"))
write.csv(nct_summary, out("nct_summary.csv"))
write.csv(fci_endpoints, out("fci_stable_edge_endpoints.csv"), row.names = FALSE)
write.csv(integrated_table, out("integrated_edge_table_GGM_NCT_FCI.csv"), row.names = FALSE)
for (s in names(fci_subs))
  write.csv(round(fci_subs[[s]]$adj, 2),
            out(sprintf("fci_adjacency_proportions_%s.csv", tolower(s))))

sink(out("results_summary.txt"), split = TRUE)
cat("==== Sample sizes ====\n"); print(n_obs)
cat("\n==== Missing data ====\n")
for (s in names(missing_summary)) {
  cat(s, ": proportion missing =", signif(missing_summary[[s]]$prop_missing, 3), "\n")
  print(missing_summary[[s]]$mcar)
}
cat("\n==== Descriptives and group differences (LS on 1-7; Welch t; g > 0 = higher in students) ====\n")
print(descriptives, row.names = FALSE)
cat("\n==== Normality (observed data; LS on 1-7) ====\n"); print(normality, row.names = FALSE)
cat("\n==== Network descriptives (GGM) ====\n"); print(round(network_descriptives, 3))
cat("\n==== Edge weights (partial correlations) ====\n")
for (s in names(W)) { cat(s, "\n"); print(round(W[[s]], 2)) }
cat("\n==== CS-coefficients (case-drop bootstrap) ====\n"); print(round(cs_coefficients, 3))
cat("\n==== Node predictability (R2) ====\n"); print(round(R2, 2))
cat("Mean:\n"); print(round(colMeans(R2), 2))
cat("\n==== Bridge centrality ====\n"); print(bridge_table)
cat("\n==== Network Comparison Test ====\n"); print(nct_summary)
cat("\n==== FCI (Spearman), full samples (pcalg endpoint codes: 1 circle, 2 arrowhead, 3 tail) ====\n")
cat("Adjacencies:", n_adj_full, "\n")
for (s in names(fci_full)) { cat(s, "\n"); print(fci_full[[s]]@amat) }
cat("\n==== FCI (Spearman) adjacency proportions (500 subsamples) ====\n")
for (s in names(fci_subs)) { cat(s, "\n"); print(round(fci_subs[[s]]$adj, 2)) }
cat("\n==== FCI stable adjacencies (>= .75): endpoint marks (proportion of all subsamples) ====\n")
print(fci_endpoints, row.names = FALSE)
cat("\n==== FCI sensitivity: Spearman (main) vs Pearson ====\n")
cat("Full-sample adjacencies, Pearson:", n_adj_full_pearson, "\n")
print(fci_sensitivity, row.names = FALSE)
cat("\n==== Integrated edge table ====\n"); print(integrated_table, row.names = FALSE)
cat("\n==== Session info ====\n"); print(sessionInfo())
sink()

# ---- 13. Table 1 (APA 7, Word) ---------------------------------------------------------------
# Descriptives and between-sample differences, observed data; written to
# outputs/Table 1 Descriptive statistics and group differences.docx
fmt  <- function(x, d = 2) formatC(x, format = "f", digits = d)
nolz <- function(x) sub("^(-?)0\\.", "\\1.", x)            # APA: no leading zero for p
fmt_p <- function(p) ifelse(p < .001, "< .001", nolz(fmt(p, 3)))
minus <- function(x) gsub("-", "\u2212", x)                  # typographic minus sign
d1 <- do.call(rbind, lapply(node_abbr, function(v) {
  a <- desc_data$Student[[v]]; b <- desc_data$Clinic[[v]]
  tt <- t.test(a, b); g <- hedges_g(a, b)
  data.frame(Indicator = node_labels[node_abbr == v],
             St = sprintf("%s (%s)", fmt(mean(a, na.rm = TRUE)), fmt(sd(a, na.rm = TRUE))),
             Cl = sprintf("%s (%s)", fmt(mean(b, na.rm = TRUE)), fmt(sd(b, na.rm = TRUE))),
             t = minus(fmt(tt$statistic)), df = fmt(tt$parameter, 1), p = fmt_p(tt$p.value),
             g = minus(fmt(g["g"])),
             CI = minus(sprintf("[%s, %s]", fmt(g["g_CI_low"]), fmt(g["g_CI_high"]))))
}))
blocks <- list("Affect (SPANE; 1\u20135)" = 1:2, "Life satisfaction (SWLS; 1\u20137)" = 3,
               "Psychological well-being (PWB; 1\u20136)" = 4:6,
               "Psychological distress (DASS-21; 0\u20133)" = 7:9)
tab1 <- do.call(rbind, Map(function(nm, idx) rbind(
  data.frame(Indicator = nm, St = "", Cl = "", t = "", df = "", p = "", g = "", CI = ""),
  transform(d1[idx, ], Indicator = paste0("    ", Indicator))), names(blocks), blocks))
head_rows <- which(tab1$St == "")
n_st <- nrow(desc_data$Student); n_cl <- nrow(desc_data$Clinic)
border <- fp_border(color = "black", width = 1)
ft <- flextable(tab1) |>
  set_header_labels(Indicator = "Indicator", St = "M (SD)", Cl = "M (SD)", t = "t", df = "df",
                    p = "p", g = "g", CI = "95% CI") |>
  add_header_row(values = c("", sprintf("Students (n = %d)", n_st),
                            sprintf("Clinical sample (n = %d)", n_cl), "Welch's t test", "Hedges' g"),
                 colwidths = c(1, 1, 1, 3, 2)) |>
  italic(i = 2, j = c("St", "Cl", "t", "df", "p", "g"), part = "header") |>
  italic(i = head_rows, j = 1, part = "body")
for (r in head_rows) ft <- merge_at(ft, i = r, j = 1:8, part = "body")   # block labels span the row
ft <- ft |>
  compose(i = 2, j = c("St", "Cl"), part = "header",
          value = as_paragraph(as_i("M"), " (", as_i("SD"), ")")) |>
  compose(i = 1, j = 2, part = "header", value = as_paragraph("Students", "\n(", as_i("n"), sprintf(" = %d)", n_st))) |>
  compose(i = 1, j = 3, part = "header", value = as_paragraph("Clinical", "\n(", as_i("n"), sprintf(" = %d)", n_cl))) |>
  compose(i = 1, j = 4, part = "header", value = as_paragraph("Welch's ", as_i("t"), " test")) |>
  compose(i = 1, j = 7, part = "header", value = as_paragraph("Hedges' ", as_i("g"))) |>
  font(fontname = "Times New Roman", part = "all") |> fontsize(size = 10, part = "all") |>
  align(j = 2:8, align = "center", part = "all") |> align(j = 1, align = "left", part = "all") |>
  border_remove() |>
  hline_top(border = border, part = "header") |>
  hline(i = 1, j = 2:8, border = border, part = "header") |>
  hline_bottom(border = border, part = "header") |>
  hline_bottom(border = border, part = "body") |>
  padding(padding.top = 1, padding.bottom = 1, padding.left = 3, padding.right = 3, part = "all") |>
  line_spacing(space = 1, part = "all") |>
  width(j = 1, width = 1.55) |> width(j = 2:3, width = 0.95) |> width(j = 4:7, width = 0.5) |>
  width(j = 8, width = 1.0)   # total 6.45 in: fits a portrait page with 1-in margins
# Note text: segments between asterisks are set in italics
note_txt <- paste0(
  "*Note.* Statistics were computed on the observed (non-imputed) data; *n* = ",
  sum(!is.na(desc_data$Student$PA)), " students for positive and negative affect. Score ranges ",
  "(item means) are given in parentheses for each instrument. Life satisfaction was assessed with ",
  "a 5-point format in the student sample and a 7-point format in the clinical sample; scores of ",
  "both samples are reported on the original 1\u20137 metric of the SWLS. Welch's *t* tests do not ",
  "assume equal variances. Hedges' *g* was computed with the pooled *SD*; positive values indicate ",
  "higher scores in the student sample. 95% CIs for *g* are based on the large-sample variance of ",
  "*g* (Hedges & Olkin, 1985). SPANE = Scale of Positive and Negative Experience; SWLS = ",
  "Satisfaction With Life Scale; PWB = Psychological Well-Being Scales; DASS-21 = Depression ",
  "Anxiety Stress Scales\u201321; CI = confidence interval.")
note_parts <- strsplit(note_txt, "*", fixed = TRUE)[[1]]
note_chunks <- Map(function(x, k) if (k %% 2 == 0) as_i(x) else as_chunk(x),
                   note_parts, seq_along(note_parts))
ft <- add_footer_lines(ft, values = "") |>
  compose(i = 1, j = 1, part = "footer", value = do.call(as_paragraph, unname(note_chunks))) |>
  font(fontname = "Times New Roman", part = "footer") |> fontsize(size = 10, part = "footer") |>
  align(align = "left", part = "footer")
title_fp <- fp_text(font.family = "Times New Roman", font.size = 12)
doc <- read_docx() |>
  body_add_fpar(fpar(ftext("Table 1", update(title_fp, bold = TRUE)))) |>
  body_add_fpar(fpar(ftext("Descriptive Statistics and Between-Sample Differences in Psychological Health Indicators",
                           update(title_fp, italic = TRUE)))) |>
  body_add_flextable(ft, align = "left")
print(doc, target = out("Table 1 Descriptive statistics and group differences.docx"))

