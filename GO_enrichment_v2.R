suppressPackageStartupMessages({
  library(topGO)
  library(dplyr)
})

# ===================== 路径 =====================
workdir <- "/Applications/Document/denovo_blast_trinity_own/DEG_plot"
setwd(workdir)

bg_file <- "genelist.csv"

all_files <- list.files(
  workdir,
  pattern = "^DEG_.*_(up|down)\\.txt$",
  full.names = TRUE
)

g2go_files <- list(
  BP = "gene2go_BP.txt",
  MF = "gene2go_MF.txt",
  CC = "gene2go_CC.txt"
)

outdir <- "/Applications/Document/denovo_blast_trinity_own/GO_topGO"
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

# ===================== Step 1: 背景基因 =====================
bg_genes <- read.csv(bg_file, header = FALSE, stringsAsFactors = FALSE)[, 1]

# ===================== Step 2: topGO（导出全量 GO term） =====================
run_topgo <- function(target_genes, prefix, ontology, g2go_file) {
  
  geneList <- factor(as.integer(bg_genes %in% target_genes))
  names(geneList) <- bg_genes
  
  gene2GO <- readMappings(file = g2go_file)
  
  GOdata <- new(
    "topGOdata",
    ontology = ontology,
    allGenes = geneList,
    annot = annFUN.gene2GO,
    gene2GO = gene2GO
  )
  
  resultClassic <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
  resultElim    <- runTest(GOdata, algorithm = "elim",    statistic = "fisher")
  
  allRes <- GenTable(
    GOdata,
    classicFisher = resultClassic,
    elimFisher    = resultElim,
    topNodes = length(usedGO(GOdata)),
    numChar = 1000
  )
  
  outfile <- file.path(outdir, paste0(prefix, "_", ontology, "_topGO.txt"))
  write.table(allRes, outfile, sep = "\t", quote = FALSE, row.names = FALSE)
  
  invisible(NULL)
}

# ===================== Step 3 (NEW): up/down 分开跑 topGO =====================

conditions <- unique(gsub("_(up|down)\\.txt$", "", basename(all_files)))

for (cond in conditions) {
  
  for (dir in c("up", "down")) {
    
    deg_file <- file.path(workdir, paste0(cond, "_", dir, ".txt"))
    if (!file.exists(deg_file)) {
      message("⚠️ Missing: ", basename(deg_file), " (skipped)")
      next
    }
    
    target_genes <- read.csv(deg_file, header = FALSE, stringsAsFactors = FALSE)[, 1]
    target_genes <- unique(target_genes)
    
    message(cond, " | ", dir, " | target genes: ", length(target_genes))
    
    for (ont in names(g2go_files)) {
      message("  -> ontology: ", ont)
      
      run_topgo(
        target_genes = target_genes,
        prefix = paste0(cond, "_", dir),   # ✅ 文件名前缀包含 up/down
        ontology = ont,
        g2go_file = g2go_files[[ont]]
      )
    }
  }
}


# ===================== Step 4 (NEW): 每个条件分别输出 up/down 的“最终显著 adj”文件 =====================

root_terms <- c("GO:0008150", "GO:0003674", "GO:0005575")

# 把 elimFisher 里类似 "< 1e-30" 的值转换成数值
parse_p <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("^<\\s*", "", x)   # 去掉开头的 "< "
  suppressWarnings(as.numeric(x))
}

make_cond_adj_sig <- function(cond, dir, fdr_cutoff = 0.05) {
  
  dfs <- list()
  
  for (ont in c("BP", "MF", "CC")) {
    
    f <- file.path(outdir, paste0(cond, "_", dir, "_", ont, "_topGO.txt"))
    if (!file.exists(f)) {
      message("⚠️ Missing: ", basename(f), " (skipped)")
      next
    }
    
    df <- read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")
    
    # ---- 先加标签（关键：避免 0 行时赋值报错）----
    df$Condition <- cond
    df$Ontology  <- ont
    df$Direction <- dir
    
    # ---- p-value 清洗 ----
    df$elimFisher <- parse_p(df$elimFisher)
    df$elimFisher[is.na(df$elimFisher)] <- 1   # 解析失败的设为 1（最不显著）
    
    # ---- FDR（该条件+方向+本体内校正）----
    df$elimFDR <- p.adjust(df$elimFisher, method = "BH")
    
    # ---- GeneRatio ----
    df$GeneRatio <- as.numeric(df$Significant) / as.numeric(df$Annotated)
    
    # ---- 去 root terms ----
    df <- df %>% dplyr::filter(!(GO.ID %in% root_terms))
    
    # ---- 筛显著 ----
    df <- df %>% dplyr::filter(elimFDR < fdr_cutoff) %>% dplyr::arrange(elimFDR)
    
    # 如果这一类一个都没显著，跳过（不加入 dfs）
    if (nrow(df) == 0) next
    
    dfs[[ont]] <- df
  }
  
  out_df <- dplyr::bind_rows(dfs)
  
  out_file <- file.path(outdir, paste0(cond, "_", dir, "_topGO_adj_sig.tsv"))
  write.table(out_df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  
  message("✅ Saved: ", basename(out_file), " | rows: ", nrow(out_df))
  invisible(out_df)
}

for (cond in conditions) {
  make_cond_adj_sig(cond, dir = "up",   fdr_cutoff = 0.05)
  make_cond_adj_sig(cond, dir = "down", fdr_cutoff = 0.05)
}

message("✅ All done. Final outputs: *_up_topGO_adj_sig.tsv and *_down_topGO_adj_sig.tsv")
