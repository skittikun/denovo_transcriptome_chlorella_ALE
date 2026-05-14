suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(GSEABase)
  library(GO.db)
  library(AnnotationDbi)
})

## =====================
## 路径设置
## =====================
input_dir <- "/Applications/Document/denovo_blast_trinity_own/GO_topGO"
outdir    <- "/Applications/Document/denovo_blast_trinity_own/GOslim"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

goslim_obo <- "/Users/zhao/Downloads/goslim_generic.obo"

## =====================
## 读入 8 个 up/down 文件
## =====================
files <- list.files(
  input_dir,
  pattern = "_(up|down)_topGO_adj_sig\\.tsv$",
  full.names = TRUE
)

stopifnot(length(files) > 0)

df <- bind_rows(lapply(files, function(f) {
  x <- read.delim(f, stringsAsFactors = FALSE)
  x$SourceFile <- basename(f)
  x
}))

## 只看 BP
df_bp <- df %>% filter(Ontology == "BP")

## 如果没有 BP 显著项，直接停止
if (nrow(df_bp) == 0) stop("No BP rows found in input files.")

## =====================
## GOslim 读取 + Slim name 映射
## =====================
slim <- getOBOCollection(goslim_obo)
SLIM_ID <- ids(slim)

slim_lookup <- AnnotationDbi::select(
  GO.db,
  keys    = SLIM_ID,
  columns = "TERM",
  keytype = "GOID"
) %>%
  distinct(GOID, .keep_all = TRUE) %>%
  rename(Slim_ID = GOID, Slim_Name = TERM)

## =====================
## GO -> GOslim 映射（BP ancestor）
## =====================
get_ancestors_bp <- function(go_id) {
  anc <- GOBPANCESTOR[[go_id]]
  if (is.null(anc)) anc <- character(0)
  unique(c(go_id, anc))
}

map_go_to_slim_bp <- function(go_ids, SLIM_ID) {
  hits <- lapply(go_ids, function(g) intersect(get_ancestors_bp(g), SLIM_ID))
  tibble(
    GO.ID = go_ids,
    Slim_IDs = vapply(hits, function(x) paste(x, collapse = ";"), character(1))
  ) %>% filter(Slim_IDs != "")
}

## =====================
## 生成 GOslim detail（每行：1 slim × 1 term × 1 condition × direction）
## =====================
mapped <- map_go_to_slim_bp(unique(df_bp$GO.ID), SLIM_ID = SLIM_ID)

goslim_detail <- df_bp %>%
  select(Condition, Direction, GO.ID, Term, elimFDR) %>%
  distinct() %>%
  left_join(mapped, by = "GO.ID") %>%
  separate_rows(Slim_IDs, sep = ";") %>%
  rename(Slim_ID = Slim_IDs) %>%
  left_join(slim_lookup, by = "Slim_ID") %>%
  transmute(
    Condition,
    Direction,
    Slim_ID,
    Slim_Name,
    GO.ID,
    Term_Name = Term,
    Term_FDR = elimFDR
  ) %>%
  arrange(Slim_Name, Term_FDR)

write.table(
  goslim_detail,
  file = file.path(outdir, "BP_goslim_generic.detail.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

## =====================
## 为热图准备：每个 condition×term 只保留最显著的一个方向
## （理论上 up/down 不会同一个 term 都显著，但这里做个保险）
## =====================
heat_df <- goslim_detail %>%
  group_by(Condition, Slim_Name, GO.ID, Term_Name) %>%
  arrange(Term_FDR) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(
    signed_score = ifelse(tolower(Direction) == "up", 1, -1) * (-log10(pmax(Term_FDR, 1e-300)))
  )

heat_df <- heat_df %>%
  filter(
    !is.na(Slim_Name),
    !is.na(Term_Name),
    !is.na(Term_FDR),
    !is.na(signed_score)
  )
## 可选：每个 Slim 只展示最显著的前 N 个 term（不然可能太长）
top_n_per_slim <- 12
heat_df <- heat_df %>%
  group_by(Slim_Name) %>%
  arrange(min(Term_FDR), .by_group = TRUE) %>%
  slice_head(n = top_n_per_slim) %>%
  ungroup()

## 让每个 slim 分块有序（按“该 slim 下最显著 term 的 FDR”排序）
slim_order <- heat_df %>%
  group_by(Slim_Name) %>%
  summarise(bestFDR = min(Term_FDR), .groups = "drop") %>%
  arrange(bestFDR) %>%
  pull(Slim_Name)

heat_df <- heat_df %>%
  mutate(
    Slim_Name = factor(Slim_Name, levels = slim_order)
  )

## =====================
## 画你截图那种“GOslim 分块热图”
## - x: Condition（4 个 comparisons）
## - y: Term_Name（每个 slim 内多个 terms）
## - facet: Slim_Name（左侧灰条分块）
## - fill: signed -log10(FDR)（up红 / down蓝）
## =====================
## --- 去掉 NA（很重要）---
heat_df <- heat_df %>%
  filter(
    !is.na(Slim_Name),
    !is.na(Term_Name),
    !is.na(Term_FDR),
    !is.na(signed_score)
  )

## --- 画图：左边 slim name（facet strip），右边 term name，中间 tiles ---
p <- ggplot(heat_df, aes(x = Condition, y = Term_Name, fill = signed_score)) +
  geom_tile(color = "white", linewidth = 0.3) +
  
  ## Slim 分块；switch="y" 让 strip 跑到左侧；strip.position="left" 让它真正贴左边
  facet_grid(Slim_Name ~ ., scales = "free_y", space = "free_y", switch = "y") +
  
  ## term 名字放到最右边
  scale_y_discrete(position = "right") +
  
  ## 颜色：up 红，down 蓝；深浅 = -log10(FDR)
  scale_fill_gradient2(
    low = "blue", mid = "white", high = "red", midpoint = 0,
    name = expression(paste("signed ", -log[10], "(FDR)"))
  ) +
  
  labs(
    title = "GOslim (BP) grouped heatmap",
    subtitle = "Left = GOslim category; Right = GO term; Red = UP, Blue = DOWN; intensity = -log10(elimFDR)",
    x = NULL, y = NULL
  ) +
  
  theme_minimal(base_size = 10) +
  theme(
    panel.grid = element_blank(),
    
    ## 让 GOslim strip 出现在最左且在 panel 外侧（视觉上就是“最左边目录”）
    strip.placement = "outside",
    strip.position  = "left",
    strip.background = element_rect(fill = "grey90", color = NA),
    strip.text.y.left = element_text(face = "bold", angle = 0),
    
    ## x 轴条件名倾斜
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    
    ## term 名在右侧可读性更强
    axis.text.y = element_text(size = 8),
    
    plot.title = element_text(face = "bold")
  )

print(p)

## 保存：建议固定高度，避免超过 50 inches
pdf_file <- file.path(outdir, "GOslim_BP_grouped_heatmap.pdf")
ggsave(pdf_file, plot = p, width = 10, height = 14)

message("✅ Saved detail: ", file.path(outdir, "BP_goslim_generic.detail.tsv"))
message("✅ Saved plot  : ", pdf_file)
