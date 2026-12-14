# =============================================================================
# 共用的小工具：讀 PD1 的 OTU 表，把 OTU 彙總到某一個分類階層
# 給 analysis/taxonomy_levels.R 和 analysis/diversity_abundance.R 使用
# =============================================================================

LEVELS <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
MIN_PREV <- 0.10

# 讀資料：ML 表（屬相對豐度、分組）、OTU 計數、分類表；樣品順序和 ML 表一致
load_pd1 <- function() {
  ml <- read.csv("data/PD1_ml_table.csv", check.names = FALSE, stringsAsFactors = FALSE)
  otu <- read.delim("data/PD1_otu/otu_table.tsv", check.names = FALSE, stringsAsFactors = FALSE)
  tax <- read.delim("data/PD1_otu/taxonomy.tsv", check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = character(0))
  stopifnot(identical(otu$OTU_ID, tax$OTU_ID))
  counts <- as.matrix(otu[, ml$SampleID])
  counts[is.na(counts)] <- 0
  rownames(counts) <- otu$OTU_ID
  list(ml = ml, counts = counts, tax = tax, y = ifelse(ml$Group == "PD", 1, 0))
}

is_named <- function(x) {
  lx <- tolower(trimws(x))
  lx != "" & !grepl("unidentified|uncultured|metagenome", lx)
}

# 每個 OTU 在某一層的名稱；沒有名稱就往上找，寫成 unclassified_<上一層名稱>
label_at <- function(tax, level) {
  ranks <- LEVELS[1:match(level, LEVELS)]
  lab <- ifelse(is_named(tax[[level]]), tax[[level]], NA_character_)
  for (up in rev(ranks[-length(ranks)])) {
    fill <- is.na(lab) & is_named(tax[[up]])
    lab[fill] <- paste0("unclassified_", tax[[up]][fill])
  }
  lab[is.na(lab)] <- "unclassified"
  gsub("\\s+", "_", lab)
}

# 回傳樣品 × 分類的相對豐度矩陣（已過濾 10% 門檻）
# 屬層級直接用 PD1_ml_table.csv（和主分析同一份），欄名去掉 g__
level_table <- function(d, level) {
  if (level == "Genus") {
    g <- grep("^g__", names(d$ml), value = TRUE)
    X <- as.matrix(d$ml[, g])
    colnames(X) <- sub("^g__", "", g)
    return(X)
  }
  agg <- rowsum(d$counts, label_at(d$tax, level))   # 同名稱的 OTU 加總
  rel <- sweep(agg, 2, colSums(agg), "/")
  keep <- rowMeans(rel > 0) >= MIN_PREV
  t(rel[keep, , drop = FALSE])
}
