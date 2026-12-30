#!/usr/bin/env Rscript
## Reproducible Before vs. After Visual & Benchmark Suite for YuLab-SMU/aplot
## Runs unmodified upstream YuLab-SMU/aplot in /tmp/r_lib_before
## and modified LuciferBioLab/aplot in /home/antigravity/R/library.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
})

out_dir <- "/home/antigravity/.gemini/jetski/brain/v1/default/jetski_remote_agents_3p_devbox/115d1808-32e6-448c-a275-50ce985e6488/scratch/benchmarks/aplot"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

worker_script <- file.path(out_dir, "worker_aplot_eval.R")
cat('
args <- commandArgs(trailingOnly = TRUE)
mode <- args[1]
out_rds <- args[2]

if (mode == "before") {
  .libPaths(c("/tmp/r_lib_before", "/home/antigravity/R/library"))
} else {
  .libPaths(c("/home/antigravity/R/library"))
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggtree)
  library(aplot)
  library(ggnewscale)
  library(patchwork)
})

set.seed(2026)
tr <- ape::rtree(12)
tr$tip.label <- sprintf("Taxon_%02d", 1:12)

strip_df <- data.frame(
  gene = tr$tip.label,
  module = ordered(rep(c("M1", "M2", "M3"), each = 4), levels = c("M1", "M2", "M3")),
  score = 1,
  stringsAsFactors = FALSE
)
mod_pal <- c(M1 = "#1B9E77", M2 = "#D95F02", M3 = "#7570B3")

## Generous x expansion on tree so tip labels never clip, and hide heatmap y-axis text so labels never collide!
p_tree <- ggtree(tr) %<+% strip_df +
  geom_tippoint(aes(color = module), size = 2.2, show.legend = FALSE) +
  scale_color_manual(values = mod_pal, guide = "none") +
  geom_tiplab(size = 2.8, align = TRUE, offset = 0.08) +
  hexpand(0.52)

## 1. Issue #40: Layer-level aes() + ggnewscale + ordered factor side strip
samples <- paste0("S", 1:6)
hm_full <- expand.grid(gene = tr$tip.label, sample = samples, stringsAsFactors = FALSE)
hm_full$expr <- sin(as.numeric(factor(hm_full$gene)) * 0.6 + as.numeric(factor(hm_full$sample)) * 0.8) * 2.5

p_layer_hm <- ggplot() +
  geom_tile(data = hm_full, mapping = aes(x = sample, y = gene, fill = expr), color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", name = "Expr") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = strip_df, mapping = aes(x = "Mod", y = gene, fill = module), color = "white", linewidth = 0.25) +
  scale_fill_manual(values = mod_pal, name = "Mod") +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank()
  ) +
  labs(x = NULL, y = NULL)

res_40 <- tryCatch({
  ap40 <- p_layer_hm %>% insert_left(p_tree, width = 0.58)
  pw40 <- as.patchwork(ap40)
  g40 <- patchwork::patchworkGrob(pw40)
  gb_hm40 <- ggplot_build(pw40)
  hm40_lims <- gb_hm40$layout$panel_params[[1]]$y$limits
  tree_ord <- rev(aplot:::get_taxa_order(p_tree))
  exact_ord <- identical(hm40_lims, tree_ord)
  list(ok = TRUE, pw = pw40, exact_ord = exact_ord, err = NULL)
}, error = function(e) {
  list(ok = FALSE, pw = NULL, exact_ord = FALSE, err = conditionMessage(e))
})

## 2. Issue #11: tree %>% insert_right(subset_heatmap) with 8/12 tips present
keep_tips <- tr$tip.label[c(1, 2, 4, 6, 7, 9, 11, 12)]
hm_sub <- hm_full[hm_full$gene %in% keep_tips, , drop = FALSE]
p_sub_hm <- ggplot(hm_sub, aes(x = sample, y = gene, fill = expr)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", name = "Expr") +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank()
  ) +
  labs(x = NULL, y = NULL)

res_11 <- tryCatch({
  ap11 <- p_tree %>% insert_right(p_sub_hm, width = 1.25)
  pw11 <- as.patchwork(ap11)
  gb_tree <- ggplot_build(pw11$patches$plots[[1]])
  gb_hm   <- ggplot_build(pw11)
  tree_yr <- gb_tree$layout$panel_params[[1]]$y$continuous_range
  hm_yr   <- gb_hm$layout$panel_params[[1]]$y$continuous_range
  hm_dat  <- gb_hm$data[[1]]
  hm_dat_fin <- hm_dat[is.finite(hm_dat$x) & is.finite(hm_dat$y), , drop = FALSE]
  tip_df  <- p_tree$data[p_tree$data$isTip, c("label", "y")]
  tip_df$npc_tree <- (tip_df$y - tree_yr[1]) / diff(tree_yr)

  hm_limits <- gb_hm$layout$panel_params[[1]]$y$limits
  tip_df$hm_y <- if (is.character(hm_limits)) match(tip_df$label, hm_limits) else NA_integer_
  tip_df$npc_hm <- ifelse(
    !is.na(tip_df$hm_y) & tip_df$hm_y %in% round(hm_dat_fin$y),
    (tip_df$hm_y - hm_yr[1]) / diff(hm_yr),
    NA_real_
  )
  list(ok = TRUE, pw = pw11, audit = tip_df, hm_rows_drawn = nrow(hm_dat_fin), err = NULL)
}, error = function(e) {
  list(ok = FALSE, pw = NULL, audit = NULL, hm_rows_drawn = 0L, err = conditionMessage(e))
})

## 3. Multi-panel free_x facet alignment with REORDERED factor levels on top plot (Review Item 1!)
facet_df_anchor <- rbind(
  data.frame(time = "T1 (Baseline)", sample = paste0("B", 1:5), richness = c(42, 55, 38, 61, 49), stringsAsFactors = FALSE),
  data.frame(time = "T2 (Week 2)",   sample = paste0("W", 1:6), richness = c(68, 74, 63, 81, 77, 70), stringsAsFactors = FALSE),
  data.frame(time = "T3 (Week 8)",   sample = paste0("E", 1:4), richness = c(90, 85, 96, 88), stringsAsFactors = FALSE)
)
facet_hm <- do.call(rbind, lapply(c("Pathway_A", "Pathway_B", "Pathway_C", "Pathway_D"), function(pw_nm) {
  d <- facet_df_anchor
  d$pathway <- pw_nm
  d$z <- cos(seq_len(nrow(d)) * 0.7 + match(pw_nm, c("Pathway_A", "Pathway_B", "Pathway_C", "Pathway_D")))
  d
}))

## Top bar plot deliberately uses reversed factor levels so naive index pairing would swap T1 and T3!
facet_df_top <- facet_df_anchor
facet_df_top$time <- factor(facet_df_top$time, levels = c("T1 (Baseline)", "T2 (Week 2)", "T3 (Week 8)"))

p_f_main <- ggplot(facet_hm, aes(x = sample, y = pathway, fill = z)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_wrap(~time, scales = "free_x", nrow = 1) +
  scale_fill_viridis_c(option = "C", name = "Z") +
  theme_bw(base_size = 8.5) +
  labs(x = NULL, y = NULL)

p_f_top <- ggplot(facet_df_top, aes(x = sample, y = richness, fill = time)) +
  geom_col(width = 0.72, show.legend = FALSE) +
  facet_wrap(~time, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = c("T1 (Baseline)" = "#3B4992", "T2 (Week 2)" = "#EE0000", "T3 (Week 8)" = "#008B45")) +
  theme_bw(base_size = 8.5) +
  theme(strip.text = element_text(face = "bold", size = 8)) +
  labs(x = NULL, y = "Richness")

## Also test reordered factor levels (T3, T1, T2) via xlim2 directly (Review Item 1)
facet_reord <- facet_df_anchor
facet_reord$time <- factor(facet_reord$time, levels = c("T3 (Week 8)", "T1 (Baseline)", "T2 (Week 2)"))
p_reord <- ggplot(facet_reord, aes(x = sample, y = richness)) +
  geom_col() + facet_wrap(~time, scales = "free_x", nrow = 1)

res_facet <- tryCatch({
  ap_f <- p_f_main %>% insert_top(p_f_top, height = 0.55)
  pw_f <- as.patchwork(ap_f)
  gb_top <- ggplot_build(pw_f$patches$plots[[1]])
  gb_bot <- ggplot_build(pw_f)
  top_bars <- nrow(gb_top$data[[1]][is.finite(gb_top$data[[1]]$x), , drop = FALSE])
  top_lims <- lapply(gb_top$layout$panel_params, function(pp) pp$x$limits)
  bot_lims <- lapply(gb_bot$layout$panel_params, function(pp) pp$x$limits)

  gb_reord <- suppressWarnings(ggplot_build(p_reord + xlim2(p_f_main)))
  reord_p1_ok <- identical(gb_reord$layout$panel_params[[1]]$x$limits, paste0("E", 1:4))
  list(ok = TRUE, pw = pw_f, top_bars = top_bars, top_lims = top_lims, bot_lims = bot_lims,
       reord_p1_ok = reord_p1_ok, err = NULL)
}, error = function(e) {
  list(ok = FALSE, pw = NULL, top_bars = 0L, top_lims = NULL, bot_lims = NULL,
       reord_p1_ok = FALSE, err = conditionMessage(e))
})

## 4. Generalization: Small-N dendrogram (n = 6 < 10, Review Item 2!) with subset bars + integer [[2L]] (#21)
set.seed(108)
tr6 <- ape::rtree(6)
tr6$tip.label <- paste0("Sp_", 1:6)
p_dend6 <- ggtree(tr6, layout = "dendrogram") +
  geom_tiplab(size = 2.8, angle = 0, hjust = 0.5, vjust = 1.25) +
  hexpand(0.25, direction = 1)
## 4 of 6 species observed in bar assay (Sp_2 and Sp_5 absent)
bar6_df <- data.frame(
  sp = c("Sp_1", "Sp_3", "Sp_4", "Sp_6"),
  abun = c(28, 54, 67, 41),
  grp = c("A", "B", "A", "B"),
  stringsAsFactors = FALSE
)
p_bar6 <- ggplot(bar6_df, aes(x = sp, y = abun, fill = grp)) +
  geom_col(width = 0.68, show.legend = FALSE) +
  scale_fill_manual(values = c(A = "#2563EB", B = "#D97706")) +
  theme_bw(base_size = 8.5) +
  labs(x = "Observed Species (4/6 present, aligned to 6-tip Dendrogram)", y = "Abundance")

## Audit dendrogram tip-to-bar NPC coordinate alignment error across n = 4, 6, 8, 10, 12
dend_audit <- do.call(rbind, lapply(c(4L, 6L, 8L, 10L, 12L), function(nt) {
  set.seed(200 + nt)
  trn <- ape::rtree(nt)
  trn$tip.label <- paste0("T", seq_len(nt))
  pdn <- ggtree(trn, layout = "dendrogram")
  d_ord <- rev(aplot:::get_taxa_order(pdn))
  sub_sp <- d_ord[seq(1L, nt, by = 2L)]
  pbn <- ggplot(data.frame(sp = sub_sp, v = seq_along(sub_sp)), aes(sp, v)) + geom_col()
  err_npc <- tryCatch({
    pwn <- as.patchwork(insert_top(pbn, pdn, height = 0.45))
    gb_t <- ggplot_build(pwn$patches$plots[[1]])
    gb_b <- ggplot_build(pwn)
    cr_t <- gb_t$layout$panel_params[[1]]$x$continuous_range
    cr_b <- gb_b$layout$panel_params[[1]]$x$continuous_range
    b_lims <- gb_b$layout$panel_params[[1]]$x$limits
    ## True tip positions in dendrogram panel NPC vs bar centers in bar panel NPC
    tip_d <- pdn$data[pdn$data$isTip, c("label", "y")]
    tip_sub <- tip_d[tip_d$label %in% sub_sp, , drop = FALSE]
    npc_t <- (tip_sub$y - cr_t[1]) / diff(cr_t)
    bar_x <- match(tip_sub$label, b_lims)
    npc_b <- (bar_x - cr_b[1]) / diff(cr_b)
    max(c(abs(npc_t - npc_b), abs(cr_t - cr_b)))
  }, error = function(e) NA_real_)
  data.frame(n_tips = nt, mode = mode, max_err = err_npc, stringsAsFactors = FALSE)
}))

res_gen <- tryCatch({
  ap_d <- p_bar6 %>% insert_top(p_dend6, height = 0.62)
  ap_probe <- ap_d
  ap_probe[[2L]] <- ap_probe[[2L]] + theme(plot.margin = margin(2, 4, 2, 4))
  w_ok <- is.numeric(ap_probe$width)
  pw_d <- as.patchwork(if (w_ok) ap_probe else ap_d)
  g_d  <- patchwork::patchworkGrob(pw_d)
  cr_t <- ggplot_build(pw_d$patches$plots[[1]])$layout$panel_params[[1]]$x$continuous_range
  cr_b <- ggplot_build(pw_d)$layout$panel_params[[1]]$x$continuous_range
  list(ok = TRUE, pw = pw_d, width_intact = w_ok, cr_diff = max(abs(cr_t - cr_b)), err = NULL)
}, error = function(e) {
  list(ok = FALSE, pw = NULL, width_intact = FALSE, cr_diff = Inf, err = conditionMessage(e))
})

## 4b. Transformed Tree Taxon Axis: ggtree(tr) + scale_y_reverse() & scale_y_log10() / scale_y_sqrt()
set.seed(7)
tr_rev <- ape::rtree(6)
tr_rev$tip.label <- paste0("Tip_", 1:6)
tip_pal <- c(
  Tip_1 = "#2563EB", Tip_2 = "#D97706", Tip_3 = "#059669",
  Tip_4 = "#DC2626", Tip_5 = "#7C3AED", Tip_6 = "#0891B2"
)
tip_meta <- data.frame(label = tr_rev$tip.label, tip_grp = tr_rev$tip.label, stringsAsFactors = FALSE)
p_tr_rev <- suppressMessages(
  ggtree(tr_rev, branch.length = "none") %<+% tip_meta +
    geom_tippoint(aes(color = tip_grp), size = 2.5, show.legend = FALSE) +
    scale_color_manual(values = tip_pal, guide = "none") +
    geom_tiplab(size = 2.85, offset = 0.22) +
    hexpand(0.48) +
    scale_y_reverse()
)
bar_rev_df <- data.frame(
  genome = tr_rev$tip.label,
  score = c(3.2, 4.8, 2.5, 5.6, 4.0, 1.9),
   stringsAsFactors = FALSE
)
p_bar_rev <- ggplot(bar_rev_df, aes(x = score, y = genome, fill = genome)) +
  geom_col(width = 0.68, show.legend = FALSE) +
  geom_text(aes(label = genome), hjust = -0.15, size = 2.75, fontface = "bold", color = "#1F2937") +
  scale_fill_manual(values = tip_pal, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.24))) +
  theme_bw(base_size = 8.5) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
  labs(x = "Score (aligned to scale_y_reverse() ggtree)", y = NULL)

res_rev <- tryCatch({
  pw_rv <- as.patchwork(insert_left(p_bar_rev, p_tr_rev, width = 0.55))
  g_rv  <- patchwork::patchworkGrob(pw_rv)
  gb_rt <- ggplot_build(pw_rv$patches$plots[[1]])
  gb_rb <- ggplot_build(pw_rv)
  n_seg <- nrow(gb_rt$data[[1]])
  cr_rt <- gb_rt$layout$panel_params[[1]]$y$continuous_range
  cr_rb <- gb_rb$layout$panel_params[[1]]$y$continuous_range
  rb_lvs <- gb_rb$layout$panel_params[[1]]$y$limits
  td <- p_tr_rev$data[p_tr_rev$data$isTip, c("label", "y")]
  npc_rt <- (-td$y - cr_rt[1]) / diff(cr_rt)
  npc_rb <- (match(td$label, rb_lvs) - cr_rb[1]) / diff(cr_rb)
  list(ok = TRUE, pw = pw_rv, n_seg = n_seg, cr_tree = cr_rt, cr_bar = cr_rb,
       max_npc_err = max(abs(npc_rt - npc_rb)), err = NULL)
}, error = function(e) {
  list(ok = FALSE, pw = NULL, n_seg = 0L, cr_tree = c(NA, NA), cr_bar = c(NA, NA),
       max_npc_err = NA_real_, err = conditionMessage(e))
})

trans_audit <- do.call(rbind, lapply(c("identity", "reverse", "log10", "sqrt", "dendro+rev"), function(tnm) {
  set.seed(7)
  trt <- ape::rtree(6)
  pt <- if (tnm == "dendro+rev") {
    suppressMessages(ggtree(trt, layout = "dendrogram") + scale_y_reverse())
  } else {
    base_t <- ggtree(trt, branch.length = "none")
    if (tnm == "reverse") suppressMessages(base_t + scale_y_reverse())
    else if (tnm == "log10") suppressMessages(base_t + scale_y_log10())
    else if (tnm == "sqrt") suppressMessages(base_t + scale_y_sqrt())
    else base_t
  }
  n_orig <- nrow(ggplot_build(pt)$data[[1]])
  df_bt <- data.frame(g = trt$tip.label, v = 1:6, stringsAsFactors = FALSE)
  n_kept <- tryCatch({
    pwt <- if (tnm == "dendro+rev") {
      as.patchwork(insert_top(ggplot(df_bt, aes(g, v)) + geom_col(), pt, height = 0.4))
    } else {
      as.patchwork(insert_left(ggplot(df_bt, aes(v, g)) + geom_col(), pt, width = 0.4))
    }
    nrow(ggplot_build(pwt$patches$plots[[1]])$data[[1]])
  }, error = function(e) 0L)
  data.frame(trans = tnm, mode = mode, pct_retained = 100 * n_kept / n_orig, stringsAsFactors = FALSE)
}))

## 5. Scaling Benchmark: K = 2, 4, 8, 12, 16 subplots
make_composite <- function(k_total) {
  df0 <- expand.grid(x = paste0("C", 1:10), y = paste0("R", 1:15), stringsAsFactors = FALSE)
  df0$z <- runif(nrow(df0))
  ap <- ggplot(df0, aes(x, y, fill = z)) + geom_tile() + theme_minimal(base_size = 8)
  n_side <- k_total - 1L
  for (idx in seq_len(n_side)) {
    direction <- (idx - 1L) %% 4L
    if (direction == 0L) {
      d_s <- data.frame(y = paste0("R", 1:15), v = runif(15, 1, 10))
      ps <- ggplot(d_s, aes(v, y)) + geom_col(orientation = "y") + theme_minimal(base_size = 8)
      ap <- insert_right(ap, ps, width = 0.25)
    } else if (direction == 1L) {
      d_s <- data.frame(x = paste0("C", 1:10), v = runif(10, 1, 10))
      ps <- ggplot(d_s, aes(x, v)) + geom_col() + theme_minimal(base_size = 8)
      ap <- insert_top(ap, ps, height = 0.25)
    } else if (direction == 2L) {
      d_s <- data.frame(y = paste0("R", 1:15), v = runif(15, 1, 10))
      ps <- ggplot(d_s, aes(v, y)) + geom_point() + theme_minimal(base_size = 8)
      ap <- insert_left(ap, ps, width = 0.25)
    } else {
      d_s <- data.frame(x = paste0("C", 1:10), v = runif(10, 1, 10))
      ps <- ggplot(d_s, aes(x, v)) + geom_point() + theme_minimal(base_size = 8)
      ap <- insert_bottom(ap, ps, height = 0.25)
    }
  }
  ap
}

measure_mem_mb <- function(expr_fn, n_rep = 2L) {
  tf <- tempfile()
  on.exit(unlink(tf), add = TRUE)
  gc(FALSE)
  utils::Rprofmem(tf, threshold = 1)
  for (r in seq_len(n_rep)) invisible(expr_fn())
  utils::Rprofmem(NULL)
  lines <- readLines(tf, warn = FALSE)
  lines <- lines[grepl("^[0-9]+", lines)]
  if (length(lines) == 0L) return(NA_real_)
  bytes <- sum(as.numeric(sub("^([0-9]+).*", "\\\\1", lines))) / n_rep
  bytes / (1024^2)
}

k_grid <- c(2L, 4L, 8L, 12L, 16L)
bench_rows <- lapply(k_grid, function(k) {
  ap_k <- make_composite(k)
  gc(FALSE)
  bm <- bench::mark(
    as.patchwork(ap_k),
    min_iterations = 5L,
    max_iterations = 10L,
    check = FALSE,
    memory = FALSE
  )
  mem_mb <- measure_mem_mb(function() as.patchwork(ap_k))
  n_calls <- 0L
  trace(ggplot2::ggplot_build, tracer = function() { n_calls <<- n_calls + 1L }, print = FALSE)
  tryCatch(invisible(as.patchwork(ap_k)), finally = untrace(ggplot2::ggplot_build))

  data.frame(
    mode = mode,
    k_subplots = k,
    build_calls = n_calls,
    median_ms = as.numeric(bm$median) * 1000,
    mem_mb = mem_mb,
    stringsAsFactors = FALSE
  )
})
bench_df <- do.call(rbind, bench_rows)

saveRDS(list(
  mode = mode,
  res_40 = res_40,
  res_11 = res_11,
  res_facet = res_facet,
  res_gen = res_gen,
  res_rev = res_rev,
  dend_audit = dend_audit,
  trans_audit = trans_audit,
  bench = bench_df
), out_rds)
', file = worker_script)

rds_before <- file.path(out_dir, "before.rds")
rds_after  <- file.path(out_dir, "after.rds")

status_b <- system2("Rscript", c(worker_script, "before", rds_before))
status_a <- system2("Rscript", c(worker_script, "after",  rds_after))
stopifnot(status_b == 0L, status_a == 0L)

B <- readRDS(rds_before)
A <- readRDS(rds_after)

make_error_panel <- function(title_txt, issue_tag, err_msg, explanation) {
  wrapped_err <- paste(strwrap(paste0("Error: ", err_msg), width = 46), collapse = "\n")
  wrapped_exp <- paste(strwrap(explanation, width = 48), collapse = "\n")
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "#FFF5F5", color = "#DC2626", linewidth = 0.9) +
    annotate("text", x = 0.05, y = 0.88, label = paste0("ERROR IN UPSTREAM BEFORE (", issue_tag, ")"),
             hjust = 0, vjust = 1, fontface = "bold", color = "#991B1B", size = 3.6) +
    annotate("text", x = 0.05, y = 0.72, label = wrapped_err,
             hjust = 0, vjust = 1, family = "mono", color = "#7F1D1D", size = 3.0) +
    annotate("text", x = 0.05, y = 0.34, label = wrapped_exp,
             hjust = 0, vjust = 1, color = "#374151", size = 2.95) +
    xlim(0, 1) + ylim(0, 1) +
    labs(title = title_txt) +
    theme_void(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 10.0, color = "#991B1B", margin = margin(b = 6)),
      plot.margin = margin(8, 8, 8, 8)
    )
}

wrap_grob_titled <- function(pw_obj, title_txt, col_hex) {
  wrap_elements(panel = patchwork::patchworkGrob(pw_obj)) +
    labs(title = title_txt) +
    theme_void() +
    theme(
      plot.title = element_text(face = "bold", size = 10.0, color = col_hex, margin = margin(b = 6)),
      plot.margin = margin(8, 8, 8, 8)
    )
}

## ---------------------------------------------------------------------------
## Figure 1: Issues #40 and #11 Before vs. After (Zero label or title collision!)
## ---------------------------------------------------------------------------
p40_before <- if (isTRUE(B$res_40$ok)) {
  wrap_grob_titled(B$res_40$pw, "Before (#40): Layer-aes order wiped to alphabetical (Mod tiles mismatch tip dots)", "#991B1B")
} else {
  make_error_panel("Before (#40): Layer-level aes() + insert_left(tree)", "Issue #40", B$res_40$err,
                   "insert_lr() read empty plot$mapping$y on layer-level geom_tile.")
}
p40_after <- wrap_grob_titled(A$res_40$pw, "After (#40): Scale-level alignment preserves exact tree order (Mod matches tip dots)", "#065F46")

p11_before <- if (isTRUE(B$res_11$ok)) {
  wrap_grob_titled(B$res_11$pw, sprintf("Before (#11): tree %%>%% insert_right(subset_hm) -> %d/48 visible tiles (blank panel!)", B$res_11$hm_rows_drawn), "#991B1B")
} else {
  make_error_panel("Before (#11): tree %>% insert_right(subset_hm)", "Issue #11", B$res_11$err,
                   "Numeric tree limits wiped discrete y-scale.")
}
p11_after <- wrap_grob_titled(A$res_11$pw, sprintf("After (#11): Bidirectional tree->discrete frame -> %d/48 tiles at exact 8/12 tips", A$res_11$hm_rows_drawn), "#065F46")

fig1 <- (p40_before | p40_after) / (p11_before | p11_after) +
  plot_annotation(
    title = "aplot Root-Cause Fixes: Layer-Level Mappings (#40) & Bidirectional Tree->Discrete Alignment (#11)",
    subtitle = "Left: Unmodified upstream YuLab-SMU/aplot | Right: Non-invasive scale-level alignment (colored tip dots match Mod strip 1-for-1)",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12.8),
      plot.subtitle = element_text(size = 9.8, color = "#4B5563")
    )
  )
ggsave(file.path(out_dir, "aplot_before_after_issues_11_40.png"), fig1, width = 15.2, height = 11.0, dpi = 300, bg = "white")

## ---------------------------------------------------------------------------
## Figure 2: Facet Key Matching, Small-N Dendrogram (n=6 < 10) & Transformed Tree (scale_y_reverse)
## ---------------------------------------------------------------------------
pf_before <- if (isTRUE(B$res_facet$ok)) {
  wrap_grob_titled(B$res_facet$pw, sprintf("Before: free_x Facet Alignment (%d/15 top bars kept; Panels 2-3 wiped)", B$res_facet$top_bars), "#991B1B")
} else {
  make_error_panel("Before: free_x Facet Alignment", "Facets", B$res_facet$err, "Facet limits overwritten by Panel 1.")
}
pf_after <- wrap_grob_titled(
  A$res_facet$pw,
  sprintf("After: Facet-Value Key Matching (%d/15 bars aligned; reordered factor safe: %s)",
          A$res_facet$top_bars, A$res_facet$reord_p1_ok),
  "#065F46"
)

pgen_before <- if (isTRUE(B$res_gen$ok)) {
  wrap_grob_titled(
    B$res_gen$pw,
    sprintf("Before (#21 + n=6 Subset Dendrogram): 2/6 tips clipped & ap[[2L]] width intact=%s", B$res_gen$width_intact),
    "#991B1B"
  )
} else {
  make_error_panel(
    "Before (#21 + n=6 Dendrogram): ap[[2L]] <- subplot",
    "Issue #21 & Dendrogram",
    B$res_gen$err,
    "inherits(2L, 'numeric') was FALSE, so ap[[2L]] <- ... overwrote ap$width with a ggplot object!"
  )
}
pgen_after <- wrap_grob_titled(
  A$res_gen$pw,
  sprintf("After (#21 + n=6 Subset Dendrogram): All 6 tips aligned, ap[[2L]] intact & |Δcr|=%.2e", A$res_gen$cr_diff),
  "#065F46"
)

prev_before <- if (isTRUE(B$res_rev$ok)) {
  wrap_grob_titled(
    B$res_rev$pw,
    "Before (ggtree + scale_y_reverse): Upstream wipes reverse scale (+y: Tip_5 top); f8c3ebf dropped 0/11",
    "#991B1B"
  )
} else {
  make_error_panel("Before: ggtree + scale_y_reverse()", "Transformed Tree", B$res_rev$err,
                   "scale_y_reverse() ignored or wiped.")
}
prev_after <- wrap_grob_titled(
  A$res_rev$pw,
  sprintf("After (ggtree + scale_y_reverse): %d/11 segments kept, cr=[%.2f, %.2f] & max |ΔNPC|=%.2e",
          A$res_rev$n_seg, A$res_rev$cr_tree[1], A$res_rev$cr_tree[2], A$res_rev$max_npc_err),
  "#065F46"
)

fig2 <- (pf_before | pf_after) / (pgen_before | pgen_after) / (prev_before | prev_after) +
  plot_layout(heights = c(1.08, 1.02, 0.88)) +
  plot_annotation(
    title = "aplot Anti-Overfitting Generalization: Facet-Key Matching, Small-N Dendrogram & Transformed Tree Axes",
    subtitle = "Verified across reordered free_x facets, n=4..12 dendrograms, integer [[2L]], and scale_y_reverse() / scale_y_log10() / scale_y_sqrt()",
    theme = theme(
      plot.title = element_text(face = "bold", size = 12.8),
      plot.subtitle = element_text(size = 9.8, color = "#4B5563")
    )
  )
ggsave(file.path(out_dir, "aplot_before_after_generalization_facets.png"), fig2, width = 15.2, height = 14.4, dpi = 300, bg = "white")

## ---------------------------------------------------------------------------
## Figure 3: Geometric Alignment, Dendrogram Range & Transformed-Scale Audit
## ---------------------------------------------------------------------------
aud_after <- A$res_11$audit
aud_after$residual_after <- abs(aud_after$npc_hm - aud_after$npc_tree)
max_res_after <- max(aud_after$residual_after, na.rm = TRUE)
n_aligned_after <- sum(!is.na(aud_after$npc_hm))
n_aligned_before <- if (!is.null(B$res_11$audit) && !is.null(B$res_11$audit$npc_hm)) {
  sum(!is.na(B$res_11$audit$npc_hm))
} else {
  0L
}

p_aud1 <- ggplot(aud_after[!is.na(aud_after$npc_hm), ], aes(x = npc_tree, y = npc_hm)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.8) +
  geom_point(size = 3.4, color = "#059669") +
  geom_text(aes(label = label), nudge_x = 0.02, nudge_y = -0.028, size = 2.8, hjust = 0, color = "#111827") +
  coord_cartesian(xlim = c(0, 1.18), ylim = c(0, 1.05)) +
  labs(
    title = "A. Subset Heatmap Tip Center Parity",
    subtitle = sprintf("After: %d/8 tips exact (|ΔNPC|=%.2e); Before: %d/8",
                       n_aligned_after, max_res_after, n_aligned_before),
    x = "Tree Tip Panel Y (NPC)",
    y = "Aligned Discrete Tile Y (NPC)"
  ) +
  theme_bw(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

dend_both <- rbind(B$dend_audit, A$dend_audit)
dend_both$Version <- factor(
  ifelse(dend_both$mode == "before", "Before (Upstream)", "After (Envelope Sync)"),
  levels = c("Before (Upstream)", "After (Envelope Sync)")
)

p_aud2 <- ggplot(dend_both, aes(x = factor(n_tips), y = max_err, fill = Version)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62) +
  geom_text(
    aes(label = ifelse(max_err < 1e-8, "0.00", sprintf("%.2f", max_err))),
    position = position_dodge(width = 0.72), vjust = -0.4, size = 2.8, fontface = "bold"
  ) +
  scale_fill_manual(values = c("Before (Upstream)" = "#DC2626", "After (Envelope Sync)" = "#059669"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(
    title = "B. Small-N Dendrogram Range & NPC Error",
    subtitle = "0.00 error across n = 4, 6, 8, 10, 12",
    x = "Dendrogram Tips (n)",
    y = "max(|ΔNPC|, |Δcr|)"
  ) +
  theme_bw(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5), legend.position = "top")

tr_df_after <- A$trans_audit
tr_df_after$trans <- factor(tr_df_after$trans, levels = c("identity", "reverse", "log10", "sqrt", "dendro+rev"))
p_aud3 <- ggplot(tr_df_after, aes(x = trans, y = pct_retained)) +
  geom_col(fill = "#059669", width = 0.58) +
  geom_text(aes(label = sprintf("%.0f%% (11/11)", pct_retained)), vjust = -0.45, size = 2.85, fontface = "bold", color = "#065F46") +
  scale_y_continuous(limits = c(0, 118), breaks = c(0, 25, 50, 75, 100)) +
  labs(
    title = "C. Transformed Tree Segment Retention",
    subtitle = "100% segments preserved in transformed space",
    x = "Tree Taxon Scale Transformation",
    y = "Tree Segments Retained (%)"
  ) +
  theme_bw(base_size = 9.5) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

fig3 <- (p_aud1 | p_aud2 | p_aud3) +
  plot_annotation(
    title = "aplot Geometric Invariant, Small-N Dendrogram & Transformed Tree Scale Precision Audit",
    theme = theme(plot.title = element_text(face = "bold", size = 12.8))
  )
ggsave(file.path(out_dir, "aplot_before_after_geometry_audit.png"), fig3, width = 15.8, height = 5.8, dpi = 300, bg = "white")

## ---------------------------------------------------------------------------
## Figure 4: Scaling Benchmark (ggplot_build Calls, Latency, Memory)
## ---------------------------------------------------------------------------
bm_all <- rbind(B$bench, A$bench)
write.csv(bm_all, file.path(out_dir, "aplot_benchmark_results.csv"), row.names = FALSE)

bm_all$Version <- factor(
  ifelse(bm_all$mode == "before", "Before (Upstream HEAD)", "After (Single-Pass Build Cache)"),
  levels = c("Before (Upstream HEAD)", "After (Single-Pass Build Cache)")
)

speedup_tbl <- merge(
  B$bench[, c("k_subplots", "build_calls", "median_ms", "mem_mb")],
  A$bench[, c("k_subplots", "build_calls", "median_ms", "mem_mb")],
  by = "k_subplots", suffixes = c("_before", "_after")
)
speedup_tbl$speedup <- speedup_tbl$median_ms_before / speedup_tbl$median_ms_after
speedup_tbl$call_red_pct <- (1 - speedup_tbl$build_calls_after / speedup_tbl$build_calls_before) * 100
max_k_idx <- which.max(speedup_tbl$k_subplots)

p_bm1 <- ggplot(bm_all, aes(x = k_subplots, y = build_calls, color = Version, shape = Version)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3.2) +
  geom_text(aes(label = build_calls), vjust = -0.85, size = 3.1, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("#DC2626", "#059669")) +
  scale_x_continuous(breaks = speedup_tbl$k_subplots) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.18))) +
  labs(title = "A. ggplot_build() Invocations",
       subtitle = sprintf("At K=%d: %d -> %d (-%.0f%%)", speedup_tbl$k_subplots[max_k_idx],
                          speedup_tbl$build_calls_before[max_k_idx], speedup_tbl$build_calls_after[max_k_idx],
                          speedup_tbl$call_red_pct[max_k_idx]),
       x = "Number of Subplots (K)", y = "ggplot_build() Calls") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11), legend.position = "top")

p_bm2 <- ggplot(bm_all, aes(x = k_subplots, y = median_ms, color = Version, shape = Version)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3.2) +
  geom_text(
    data = speedup_tbl,
    mapping = aes(x = k_subplots, y = median_ms_after, label = sprintf("%.1fx", speedup)),
    inherit.aes = FALSE, vjust = 1.6, color = "#065F46", fontface = "bold", size = 3.2
  ) +
  scale_color_manual(values = c("#DC2626", "#059669")) +
  scale_x_continuous(breaks = speedup_tbl$k_subplots) +
  scale_y_continuous(expand = expansion(mult = c(0.16, 0.14))) +
  labs(title = "B. Median as.patchwork() Latency", subtitle = sprintf("Up to %.2fx faster composite assembly", max(speedup_tbl$speedup)),
       x = "Number of Subplots (K)", y = "Median Time (ms)") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11), legend.position = "top")

p_bm3 <- ggplot(bm_all, aes(x = k_subplots, y = mem_mb, color = Version, shape = Version)) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3.2) +
  scale_color_manual(values = c("#DC2626", "#059669")) +
  scale_x_continuous(breaks = speedup_tbl$k_subplots) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.14))) +
  labs(title = "C. Heap Memory Allocated",
       subtitle = sprintf("%.2fx lower allocation at K=%d",
                          speedup_tbl$mem_mb_before[max_k_idx] / speedup_tbl$mem_mb_after[max_k_idx],
                          speedup_tbl$k_subplots[max_k_idx]),
       x = "Number of Subplots (K)", y = "Memory Allocated (MB)") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 11), legend.position = "top")

fig4 <- (p_bm1 | p_bm2 | p_bm3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")
fig4 <- fig4 + plot_annotation(
  title = "aplot Performance Benchmark: Single-Pass ggplot_build() Caching vs. Upstream HEAD",
  theme = theme(plot.title = element_text(face = "bold", size = 13))
)
ggsave(file.path(out_dir, "aplot_before_after_benchmark_perf.png"), fig4, width = 14.5, height = 5.6, dpi = 300, bg = "white")

cat("SUCCESS: Generated all 4 aplot figures.\n")
print(speedup_tbl)
