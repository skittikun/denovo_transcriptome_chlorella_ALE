## ================================
## GO dotplot (DOWN left | UP right)
## Top 10 by GeneRatio within each Ontology (BP/CC/MF) and Direction (UP/DOWN)
## Improvements:
##   - wrap long GO term names (no truncation)
##   - keep term order within each facet: GeneRatio DESC (largest on top)
##   - fix legend order: Gene Count on top, FDR colorbar below
##   - auto-report n selected per facet (e.g., BP-DOWN n=8/10) in subtitle
##   - write a counts table for each contrast into GO_paper
## Save figures to: /Applications/Document/denovo_blast_trinity_own/GO_paper
## ================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(tidytext)   # reorder_within / scale_y_reordered
  library(stringr)    # str_wrap
})

## -------- paths --------
go_dir  <- "/Applications/Document/denovo_blast_trinity_own/GO_topGO"
out_dir <- "/Applications/Document/denovo_blast_trinity_own/GO_paper"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

## -------- robust helpers (auto-detect column names) --------
pick_col <- function(df, candidates, label = "column") {
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0) {
    stop(
      "Cannot find ", label, ". Tried: ", paste(candidates, collapse = ", "),
      "\nAvailable columns: ", paste(names(df), collapse = ", ")
    )
  }
  hit[1]
}

read_topgo_file <- function(path, dir_label) {
  df <- readr::read_tsv(path, show_col_types = FALSE)
  
  term_col <- pick_col(df, c("Term", "GO_term", "GO.Term", "name", "Description"), "Term")
  onto_col <- pick_col(df, c("Ontology", "ONTOLOGY", "onto"), "Ontology (BP/CC/MF)")
  gr_col   <- pick_col(df, c("GeneRatio", "gene_ratio", "Gene.Ratio", "Ratio"), "GeneRatio")
  gc_col   <- pick_col(df, c("Significant", "GeneCount", "gene_count", "Count", "Sig"), "GeneCount/Significant")
  fdr_col  <- pick_col(df, c("elimFDR", "FDR", "adj.P.Val", "p.adjust", "pvalue", "P.Value", "p"), "FDR/p-value")
  
  out <- df %>%
    transmute(
      Term      = as.character(.data[[term_col]]),
      Ontology  = as.character(.data[[onto_col]]),
      Direction = dir_label,
      GeneRatio = suppressWarnings(as.numeric(.data[[gr_col]])),
      GeneCount = suppressWarnings(as.numeric(.data[[gc_col]])),
      FDR       = suppressWarnings(as.numeric(.data[[fdr_col]]))
    ) %>%
    filter(is.finite(GeneRatio), is.finite(GeneCount), is.finite(FDR)) %>%
    mutate(
      # prevent 0 -> Inf when taking -log10
      FDR = pmax(FDR, 1e-300),
      neglog10FDR = -log10(FDR),
      Ontology  = factor(Ontology, levels = c("BP","CC","MF")),
      Direction = factor(Direction, levels = c("DOWN","UP"))  # DOWN left, UP right
    )
  
  out
}

## -------- main plotting function (single contrast) --------
## -------- main plotting function (single contrast) --------
plot_GO_down_up_top10_sorted <- function(file_down, file_up, title = NULL,
                                         top_n = 10, wrap_width = 35,
                                         out_dir = NULL, tag = NULL) {
  
  # all terms (for availability counts)
  dat_all <- bind_rows(
    read_topgo_file(file_down, "DOWN"),
    read_topgo_file(file_up,   "UP")
  )
  
  # selected terms for plotting
  dat <- dat_all %>%
    group_by(Direction, Ontology) %>%
    slice_max(order_by = GeneRatio, n = top_n, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(
      Term_wrapped = str_wrap(Term, width = wrap_width),
      Term2 = reorder_within(Term_wrapped, GeneRatio, interaction(Direction, Ontology))
    )
  
  # counts table: available vs selected per facet
  n_available <- dat_all %>% count(Ontology, Direction, name = "available")
  n_selected  <- dat     %>% count(Ontology, Direction, name = "selected")
  
  n_tab <- n_available %>%
    full_join(n_selected, by = c("Ontology","Direction")) %>%
    mutate(
      available = replace_na(available, 0L),
      selected  = replace_na(selected, 0L),
      label = paste0(Ontology, "-", Direction, ": n=", selected, "/", top_n)
    ) %>%
    arrange(Ontology, Direction)
  
  subtitle_txt <- paste(n_tab$label, collapse = "   |   ")
  
  # write counts table (optional but enabled in loop)
  if (!is.null(out_dir) && !is.null(tag)) {
    out_counts <- file.path(out_dir, paste0("GO_", tag, "_top", top_n, "_counts.tsv"))
    readr::write_tsv(n_tab, out_counts)
  }
  
  # for autosizing height later
  n_terms <- nrow(dat)
  
  p <- ggplot(dat, aes(x = GeneRatio, y = Term2)) +
    geom_point(aes(size = GeneCount, color = neglog10FDR), alpha = 0.9) +
    scale_color_gradient(low = "blue", high = "red") +
    facet_grid(Ontology ~ Direction, scales = "free_y", space = "free_y") +
    scale_y_reordered() +
    labs(
      x = "Gene Ratio",
      y = NULL,
      size = "Gene Count",
      color = "-log10(FDR)",
      title = title,
      subtitle = subtitle_txt
    ) +
    guides(
      size  = guide_legend(order = 1),
      color = guide_colorbar(order = 2)
    ) +
    theme_bw() +
    theme(
      strip.text   = element_text(face = "bold"),
      plot.title   = element_text(face = "bold"),
      plot.subtitle = element_text(size = 9),
      
      # ✅ 给y轴足够宽度
      plot.margin  = margin(t = 5, r = 5, b = 5, l = 90, unit = "pt"),
      
      # ✅ y轴标签不挤（行距+左对齐）
      axis.text.y = element_text(size = 7, lineheight = 1.15, hjust = 1),
      axis.ticks.y = element_blank(),
      
      # ✅ facet之间拉开一点
      panel.spacing.y = unit(10, "pt"),
      panel.spacing.x = unit(8,  "pt")
    )
  
  attr(p, "n_terms") <- n_terms
  return(p)
}

## -------- loop: make & save 4 figures --------
for (i in seq_len(nrow(contrast_table))) {
  
  cname  <- contrast_table$name[i]
  ctitle <- contrast_table$title[i]
  
  file_down <- file.path(go_dir, paste0("DEG_", cname, "_annot_down_topGO_adj_sig.tsv"))
  file_up   <- file.path(go_dir, paste0("DEG_", cname, "_annot_up_topGO_adj_sig.tsv"))
  
  message("---- Processing: ", cname)
  
  if (!file.exists(file_down)) { warning("Missing DOWN file: ", file_down, " (skipped)"); next }
  if (!file.exists(file_up))   { warning("Missing UP file: ", file_up, " (skipped)"); next }
  
  p <- plot_GO_down_up_top10_sorted(
    file_down  = file_down,
    file_up    = file_up,
    title      = ctitle,
    top_n      = 10,
    wrap_width = 35,
    out_dir    = out_dir,
    tag        = cname
  )
  
  out_file <- file.path(out_dir, paste0("GO_", cname, "_DOWNleft_UPright_top10.png"))
  
  # ✅ 自动高度：按实际term数量增长，限制在10~50英寸
  n_terms <- attr(p, "n_terms")
  h <- max(10, min(50, 6 + n_terms * 0.27))
  
  ggsave(
    filename = out_file,
    plot     = p,
    width    = 10,
    height   = h,
    dpi      = 600
  )
  
  message("Saved: ", out_file, " | height=", round(h, 2), " inches | terms=", n_terms)
}

message("Done. Output files in: ", out_dir)
print(list.files(out_dir, pattern = "^GO_.*\\.(png|tsv)$", full.names = TRUE))