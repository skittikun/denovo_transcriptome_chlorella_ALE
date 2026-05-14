suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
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
input_dir <- "/Applications/Document/denovo_blast_trinity_own/GOslim"
detail_file <- file.path(input_dir, "BP_goslim_generic.detail.tsv")

## =====================
## 读入 detail
## =====================
goslim_detail <- readr::read_tsv(detail_file, show_col_types = FALSE)

## =====================
## 过滤 slim + 重命名 condition
## =====================
drop_slim <- c(
  "tRNA metabolic process",
  "cell wall organization or biogenesis",
  "generation of precursor metabolites and energy"
)

cond_map <- c(
  "DEG_ALE35_saline_annot"   = "WT (35 vs 100 ppt)",
  "DEG_ALE100_saline_annot" = "ALE100 (35 vs 100 ppt)",
  "DEG_strain_35ppt_annot"  = "WT vs ALE100 (35 ppt)",
  "DEG_strain_100ppt_annot" = "WT vs ALE100 (100 ppt)"
)

goslim_detail <- goslim_detail %>%
  filter(!Slim_Name %in% drop_slim) %>%
  mutate(
    Condition = recode(Condition, !!!cond_map)
  )

## =====================
## 写出 filtered detail
## =====================
filtered_file <- file.path(input_dir, "BP_goslim_generic.detail.filtered.tsv")
write_tsv(goslim_detail, filtered_file)