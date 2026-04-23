#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

fix_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[x == ""] <- NA_character_
  x <- sub("^(\\d+)-MAR$", "MARCH\\1", x)
  x <- sub("^(\\d+)-SEP$", "SEPT\\1", x)
  x
}

empirical_overlap <- function(gene_list,
                              markers,
                              universe,
                              n_perm = 5000,
                              seed = 2026,
                              q_threshold = 0.05) {
  set.seed(seed)
  gene_list <- unique(intersect(gene_list, universe))
  sets <- sort(unique(markers$set))

  out <- rbindlist(lapply(sets, function(s) {
    marker_genes <- unique(intersect(markers[set == s, gene], universe))
    obs <- length(intersect(gene_list, marker_genes))
    perm <- replicate(n_perm, {
      draw <- sample(universe, length(gene_list), replace = FALSE)
      length(intersect(draw, marker_genes))
    })
    data.table(
      set = s,
      universe_size = length(universe),
      n_list_in_univ = length(gene_list),
      n_marker_in_univ = length(marker_genes),
      obs_overlap = obs,
      exp_overlap = mean(perm),
      sd_perm = sd(perm),
      z_perm = ifelse(sd(perm) == 0, NA_real_, (obs - mean(perm)) / sd(perm)),
      enrich_direction = obs >= mean(perm),
      p_enrich = (sum(perm >= obs) + 1) / (n_perm + 1),
      p_deplete = (sum(perm <= obs) + 1) / (n_perm + 1),
      p_two = min(1, 2 * min((sum(perm >= obs) + 1) / (n_perm + 1),
                             (sum(perm <= obs) + 1) / (n_perm + 1)))
    )
  }), fill = TRUE)

  out[, q_enrich := p.adjust(p_enrich, method = "BH")]
  out[, q_deplete := p.adjust(p_deplete, method = "BH")]
  out[, q_two := p.adjust(p_two, method = "BH")]
  out[, sig_enrich_q := enrich_direction & q_enrich < q_threshold]
  setorder(out, p_enrich)
  out
}

run_marker_enrichment <- function(pls_weights_csv,
                                  marker_csv,
                                  output_csv,
                                  set_col = "set",
                                  gene_col = "gene",
                                  z_threshold = 3,
                                  fdr_threshold = 0.01,
                                  n_perm = 5000,
                                  seed = 2026) {
  pls <- fread(pls_weights_csv)
  pls[, gene := fix_gene(gene)]
  pls[, z_score := as.numeric(z_score)]
  pls[, p_fdr_bh := as.numeric(p_fdr_bh)]

  markers <- fread(marker_csv)
  setnames(markers, c(set_col, gene_col), c("set", "gene"))
  markers[, gene := fix_gene(gene)]
  markers <- unique(markers[!is.na(gene) & !is.na(set), .(set, gene)])

  bg <- unique(intersect(pls[!is.na(gene), gene], markers$gene))
  markers <- markers[gene %in% bg]

  pos <- unique(pls[z_score > z_threshold & p_fdr_bh < fdr_threshold, gene])
  neg <- unique(pls[z_score < -z_threshold & p_fdr_bh < fdr_threshold, gene])

  res_pos <- empirical_overlap(pos, markers, bg, n_perm = n_perm, seed = seed)
  res_pos[, direction := "PLS1_positive"]
  res_neg <- empirical_overlap(neg, markers, bg, n_perm = n_perm, seed = seed + 1L)
  res_neg[, direction := "PLS1_negative"]

  res <- rbindlist(list(res_pos, res_neg), fill = TRUE)
  fwrite(res, output_csv)
  invisible(res)
}

if (identical(environment(), globalenv()) && !interactive()) {
  root <- Sys.getenv("PROJECT_ROOT", ".")
  run_marker_enrichment(
    pls_weights_csv = file.path(root, "results", "ahba_pls", "PLS1_Comp1_gene_weights.csv"),
    marker_csv = file.path(root, "data", "cell_type_markers.csv"),
    output_csv = file.path(root, "results", "cell_type_enrichment.csv"),
    set_col = "cell_class",
    gene_col = "gene_symbol"
  )
  run_marker_enrichment(
    pls_weights_csv = file.path(root, "results", "ahba_pls", "PLS1_Comp1_gene_weights.csv"),
    marker_csv = file.path(root, "data", "cortical_layer_markers.csv"),
    output_csv = file.path(root, "results", "layer_enrichment.csv"),
    set_col = "layer",
    gene_col = "gene_symbol"
  )
}
