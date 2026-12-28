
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
p_tree <- ggtree(tr) + geom_tiplab(size = 2.8, align = TRUE) + xlim(0, 3.6)

## 1. Issue #40: Layer-level aes() + ggnewscale + ordered factor side strip
samples <- paste0("S", 1:6)
hm_full <- expand.grid(gene = tr$tip.label, sample = samples, stringsAsFactors = FALSE)
hm_full$expr <- sin(as.numeric(factor(hm_full$gene)) * 0.6 + as.numeric(factor(hm_full$sample)) * 0.8) * 2.5
strip_df <- data.frame(
  gene = tr$tip.label,
  module = ordered(rep(c("M1", "M2", "M3"), each = 4), levels = c("M1", "M2", "M3")),
  score = 1
)

p_layer_hm <- ggplot() +
  geom_tile(data = hm_full, mapping = aes(x = sample, y = gene, fill = expr), color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", name = "Expr") +
  ggnewscale::new_scale_fill() +
  geom_tile(data = strip_df, mapping = aes(x = "Mod", y = gene, fill = module), color = "white", linewidth = 0.25) +
  scale_fill_manual(values = c(M1 = "#1B9E77", M2 = "#D95F02", M3 = "#7570B3"), name = "Mod") +
  theme_minimal(base_size = 9) +
  labs(x = NULL, y = NULL)

res_40 <- tryCatch({
  ap40 <- p_layer_hm %>% insert_left(p_tree, width = 0.45)
  pw40 <- as.patchwork(ap40)
  g40 <- patchwork::patchworkGrob(pw40)
  list(ok = TRUE, pw = pw40, err = NULL)
}, error = function(e) {
  list(ok = FALSE, pw = NULL, err = conditionMessage(e))
})

## 2. Issue #11: tree %>% insert_right(subset_heatmap) with 8/12 tips present
keep_tips <- tr$tip.label[c(1, 2, 4, 6, 7, 9, 11, 12)]
hm_sub <- hm_full[hm_full$gene %in% keep_tips, , drop = FALSE]
p_sub_hm <- ggplot(hm_sub, aes(x = sample, y = gene, fill = expr)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", name = "Expr") +
  theme_minimal(base_size = 9) +
  labs(x = NULL, y = NULL)

res_11 <- tryCatch({
  ap11 <- p_tree %>% insert_right(p_sub_hm, width = 1.4)
  pw11 <- as.patchwork(ap11)
  ## Extract actual panel y-coordinates of tree tips & heatmap tiles
  gb_tree <- ggplot_build(pw11$patches$plots[[1]])
  gb_hm   <- ggplot_build(pw11)
  tree_yr <- gb_tree$layout$panel_params[[1]]$y.range
  hm_yr   <- gb_hm$layout$panel_params[[1]]$y.range
  hm_dat  <- gb_hm$data[[1]]
  tip_df  <- p_tree$data[p_tree$data$isTip, c("label", "y")]
  tip_df$npc_tree <- (tip_df$y - tree_yr[1]) / diff(tree_yr)

  ## Map each present tip in heatmap to its built y position -> NPC
  hm_limits <- gb_hm$layout$panel_scales_y[[1]]$get_limits()
  tip_df$hm_y <- match(tip_df$label, hm_limits)
  tip_df$npc_hm <- ifelse(
    !is.na(tip_df$hm_y) & tip_df$hm_y %in% round(hm_dat$y),
    (tip_df$hm_y - hm_yr[1]) / diff(hm_yr),
    NA_real_
  )
  list(ok = TRUE, pw = pw11, audit = tip_df, hm_rows_drawn = nrow(hm_dat), err = NULL)
}, error = function(e) {
  list(ok = FALSE, pw = NULL, audit = NULL, hm_rows_drawn = 0L, err = conditionMessage(e))
})

## 3. ProjectYulab#9: Multi-panel free_x facet alignment
facet_df <- rbind(
  data.frame(time = "T1 (Baseline)", sample = paste0("B", 1:5), richness = c(42, 55, 38, 61, 49), stringsAsFactors = FALSE),
  data.frame(time = "T2 (Week 2)",   sample = paste0("W", 1:6), richness = c(68, 74, 63, 81, 77, 70), stringsAsFactors = FALSE),
  data.frame(time = "T3 (Week 8)",   sample = paste0("E", 1:4), richness = c(90, 85, 96, 88), stringsAsFactors = FALSE)
)
facet_hm <- do.call(rbind, lapply(c("Pathway_A", "Pathway_B", "Pathway_C", "Pathway_D"), function(pw_nm) {
  d <- facet_df
  d$pathway <- pw_nm
  d$z <- cos(seq_len(nrow(d)) * 0.7 + match(pw_nm, c("Pathway_A", "Pathway_B", "Pathway_C", "Pathway_D")))
  d
}))

p_f_main <- ggplot(facet_hm, aes(x = sample, y = pathway, fill = z)) +
  geom_tile(color = "white", linewidth = 0.3) +
  facet_wrap(~time, scales = "free_x", nrow = 1) +
  scale_fill_viridis_c(option = "C", name = "Z") +
  theme_bw(base_size = 8.5) +
  labs(x = NULL, y = NULL)

p_f_top <- ggplot(facet_df, aes(x = sample, y = richness, fill = time)) +
  geom_col(width = 0.72, show.legend = FALSE) +
  facet_wrap(~time, scales = "free_x", nrow = 1) +
  scale_fill_manual(values = c("#3B4992", "#EE0000", "#008B45")) +
  theme_bw(base_size = 8.5) +
  theme(strip.text = element_text(face = "bold", size = 8)) +
  labs(x = NULL, y = "Richness")

res_facet <- tryCatch({
  ap_f <- p_f_main %>% insert_top(p_f_top, height = 0.55)
  pw_f <- as.patchwork(ap_f)
  gb_top <- ggplot_build(pw_f$patches$plots[[1]])
  gb_bot <- ggplot_build(pw_f)
  top_bars <- nrow(gb_top$data[[1]][is.finite(gb_top$data[[1]]$x), , drop = FALSE])
  top_lims <- lapply(gb_top$layout$panel_scales_x, function(s) s$get_limits())
  bot_lims <- lapply(gb_bot$layout$panel_scales_x, function(s) s$get_limits())
  list(ok = TRUE, pw = pw_f, top_bars = top_bars, top_lims = top_lims, bot_lims = bot_lims, err = NULL)
}, error = function(e) {
  list(ok = FALSE, pw = NULL, top_bars = 0L, top_lims = NULL, bot_lims = NULL, err = conditionMessage(e))
})

## 4. Generalization: Date axis + CoordFlip xlab2 + integer index [[2L]] (#21)
dates_df <- data.frame(
  dt = as.Date("2025-01-01") + c(0, 5, 14, 30, 60, 100, 150, 210),
  temp = c(12, 14, 15, 19, 24, 27, 22, 16),
  rain = c(40, 22, 55, 18, 10, 5, 32, 48)
)
res_gen <- tryCatch({
  p_d1 <- ggplot(dates_df, aes(x = dt, y = temp)) +
    geom_line(color = "#D95F02", linewidth = 0.9) +
    geom_point(color = "#D95F02", size = 2) +
    theme_bw(base_size = 8.5) + labs(x = NULL, y = "Temp (C)")
  p_d2 <- ggplot(dates_df, aes(x = dt, y = rain)) +
    geom_col(fill = "#386CB0", width = 6) +
    theme_bw(base_size = 8.5) + labs(x = "Collection Date", y = "Rain (mm)")
  ap_d <- p_d1 %>% insert_bottom(p_d2, height = 0.65)
  ## Test integer index [[2L]] (#21) — in Before, ap_d[[2L]] overwrote ap_d$width!
  ap_d[[2L]] <- ap_d[[2L]] + theme(panel.background = element_rect(fill = "#F8FAFC", color = NA))
  pw_d <- as.patchwork(ap_d)
  g_d  <- patchwork::patchworkGrob(pw_d)
  list(ok = TRUE, pw = pw_d, width_intact = is.numeric(ap_d$width), err = NULL)
}, error = function(e) {
  list(ok = FALSE, pw = NULL, width_intact = FALSE, err = conditionMessage(e))
})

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

k_grid <- c(2L, 4L, 8L, 12L, 16L)
bench_rows <- lapply(k_grid, function(k) {
  ap_k <- make_composite(k)
  gc(FALSE)
  bm <- tryCatch(
    bench::mark(
      as.patchwork(ap_k),
      min_iterations = 5L,
      max_iterations = 10L,
      check = FALSE
    ),
    error = function(e) {
      gc(FALSE)
      bm_t <- bench::mark(
        as.patchwork(ap_k),
        min_iterations = 5L,
        max_iterations = 10L,
        check = FALSE,
        memory = FALSE
      )
      mem_b <- tryCatch(as.numeric(bench::bench_memory(as.patchwork(ap_k))$mem_alloc), error = function(e2) NA_real_)
      bm_t$mem_alloc <- mem_b
      bm_t
    }
  )
  ## Count exact ggplot_build invocations in a separate call
  n_calls <- 0L
  trace(ggplot2::ggplot_build, tracer = function() { n_calls <<- n_calls + 1L }, print = FALSE)
  tryCatch(invisible(as.patchwork(ap_k)), finally = untrace(ggplot2::ggplot_build))

  data.frame(
    mode = mode,
    k_subplots = k,
    build_calls = n_calls,
    median_ms = as.numeric(bm$median) * 1000,
    mem_mb = as.numeric(bm$mem_alloc) / (1024^2),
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
  bench = bench_df
), out_rds)
