# ---- Our own functions for the project ----

# Convert new gene names to the old names used on the array
rename_genes <- function(genes, alias_map) {
  unname(ifelse(genes %in% names(alias_map), alias_map[genes], genes))
}

# AUC: probability a positive sample scores higher than a negative one
auc_manual <- function(pos, neg) {
  mean(outer(pos, neg, ">")) + 0.5 * mean(outer(pos, neg, "=="))
}

# Score = mean(up genes) - mean(down genes), per sample
score_updown <- function(expr, up, down = character(0)) {
  up   <- intersect(up, rownames(expr))
  down <- intersect(down, rownames(expr))
  s <- colMeans(expr[up, , drop = FALSE])
  if (length(down) > 0) {
    s <- s - colMeans(expr[down, , drop = FALSE])
  }
  s
}

# Normalise raw RNA-seq counts to log2 counts-per-million
log2_cpm <- function(counts, prior = 1, lib_size = colSums(counts)) {
  cpm <- sweep(counts, 2, lib_size, "/") * 1e6
  log2(cpm + prior)
}

# Keep only genes that are measured in a dataset (after renaming)
genes_available <- function(genes, alias_map, expr) {
  genes[rename_genes(genes, alias_map) %in% rownames(expr)]
}

# AUC with 95% bootstrap confidence interval
auc_ci <- function(pos, neg, n_boot = 2000, seed = 1) {
  set.seed(seed)
  boots <- replicate(n_boot, auc_manual(sample(pos, replace = TRUE),
                                        sample(neg, replace = TRUE)))
  c(auc   = auc_manual(pos, neg),
    lower = unname(quantile(boots, 0.025)),
    upper = unname(quantile(boots, 0.975)))
}

# Hedges' g: standardised mean difference (x minus y), small-sample corrected
hedges_g <- function(x, y) {
  nx <- length(x); ny <- length(y)
  sp <- sqrt(((nx - 1) * var(x) + (ny - 1) * var(y)) / (nx + ny - 2))
  d  <- (mean(x) - mean(y)) / sp
  d * (1 - 3 / (4 * (nx + ny) - 9))
}

# % of a group scoring above the cutoff that keeps `spec` of healthy controls below it
flag_rate <- function(s, grp, target, spec = 0.95) {
  cutoff <- quantile(s[grp == "Healthy"], spec)
  100 * mean(s[grp == target] > cutoff)
}

to_dataset <- function(sd, alias_map) {
  lapply(sd, function(d) list(up   = rename_genes(d$up, alias_map),
                              down = rename_genes(d$down, alias_map)))
}

# Standardise scores to the healthy controls of the same dataset
# (robust version of a z-score: median and IQR, as in Maertzdorf et al.)
z_to_healthy <- function(s, grp) {
  h <- s[which(grp == "Healthy")]
  (s - median(h)) / (IQR(h) / 1.349)
}

# Genes of a signature measured in BOTH datasets (modern names returned)
common_between <- function(g, map1, expr1, map2, expr2) {
  intersect(genes_available(g, map1, expr1), genes_available(g, map2, expr2))
}
