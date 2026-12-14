#!/usr/bin/env Rscript
# =============================================================================
# 六個分類階層的比較：門 → 綱 → 目 → 科 → 屬 → 種，哪一層的菌相最能分出 PD？
#
# 資料：課程 repo 的 PD1 OTU 計數表與分類表（data/PD1_otu/otu_table.tsv、taxonomy.tsv）
#       彙總的程式在 analysis/taxa_utils.R
#   屬層級直接用 data/PD1_ml_table.csv（和主分析同一份）。
#   其他階層用和課程 repo 相同的做法自己彙總：
#     1. 同一個分類名稱的 OTU 計數加總
#        沒有名稱的（空白、unidentified、uncultured、metagenome）歸到
#        unclassified_<往上最近一個有名稱的階層>
#     2. 每個樣品除以總計數，變成相對豐度
#     3. 只留至少 10% 樣品看得到的分類（和 PD1_ml_table.csv 一樣的門檻）
#
# 模型：每一層都用全部特徵的隨機森林（500 棵樹）
# 評估：重複 3 次的 5-fold 分層交叉驗證，六層用同一組 15 折，才能公平比較
#   這組折和 train_models.R 的折不同，所以屬層級的數字和主分析的 RF-all 會差一點。
#
# 用法（在 microbiome-ml-final 資料夾裡，先跑完 train_models.R）：
#   Rscript analysis/taxonomy_levels.R
# 輸出：output/taxonomy_levels.json（給網頁用）、output/taxonomy_levels_cv.csv
# JSON 裡只放英文階層名稱，中文名稱由網頁加上，避免不同電腦的編碼設定弄亂中文
# =============================================================================

suppressPackageStartupMessages({
  library(randomForest)
  library(jsonlite)
})

source("analysis/taxa_utils.R")   # LEVELS、MIN_PREV、load_pd1()、level_table()

SEED <- 20261022
N_TREE <- 500

d <- load_pd1()
y <- d$y

auc <- function(score, y) {
  r <- rank(score)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
metrics <- function(prob, y) {
  pred <- ifelse(prob >= 0.5, 1, 0)
  sens <- mean(pred[y == 1] == 1); spec <- mean(pred[y == 0] == 0)
  c(accuracy = mean(pred == y), sensitivity = sens, specificity = spec, auc = auc(prob, y))
}

# 先排好 3 × 5 = 15 折，六層共用
set.seed(SEED)
folds <- lapply(1:3, function(rep_i) {
  fold <- integer(length(y))
  for (g in c(0, 1)) {
    idx <- sample(which(y == g))
    fold[idx] <- rep_len(1:5, length(idx))
  }
  fold
})

rows <- list(); n_feat <- c()
for (lv in LEVELS) {
  X <- level_table(d, lv)
  colnames(X) <- make.names(colnames(X), unique = TRUE)   # randomForest 需要合法欄名
  n_feat[lv] <- ncol(X)
  for (rep_i in 1:3) for (k in 1:5) {
    te <- folds[[rep_i]] == k
    set.seed(SEED + 100 * rep_i + k)                       # 每一折固定種子，各層可單獨重現
    rf <- randomForest(x = X[!te, , drop = FALSE], y = factor(y[!te]), ntree = N_TREE)
    p <- predict(rf, X[te, , drop = FALSE], type = "prob")[, "1"]
    rows[[length(rows) + 1]] <- data.frame(level = lv, repeat_id = rep_i, fold = k,
                                           t(metrics(p, y[te])))
  }
  cat(sprintf("%-8s %4d 個特徵 完成\n", lv, ncol(X)))
}
cv <- do.call(rbind, rows)
dir.create("output", showWarnings = FALSE)
write.csv(cv, "output/taxonomy_levels_cv.csv", row.names = FALSE)

summ <- lapply(LEVELS, function(lv) {
  d <- cv[cv$level == lv, ]
  list(level = lv, n_features = unname(n_feat[lv]),
       accuracy = mean(d$accuracy), accuracy_sd = sd(d$accuracy),
       auc = mean(d$auc), auc_sd = sd(d$auc),
       sensitivity = mean(d$sensitivity), specificity = mean(d$specificity))
})
for (s in summ) cat(sprintf("%-8s acc %.3f ± %.3f  AUC %.3f ± %.3f\n",
                            s$level, s$accuracy, s$accuracy_sd, s$auc, s$auc_sd))

# 每一層用全部 307 人訓練一次隨機森林，取 Gini 重要性前 10 名（網頁上「各階層的重要菌」）
importance_by_level <- lapply(LEVELS, function(lv) {
  X <- level_table(d, lv)
  nm <- colnames(X)
  colnames(X) <- make.names(nm, unique = TRUE)
  set.seed(SEED)
  rf <- randomForest(x = X, y = factor(y), ntree = N_TREE)
  imp <- importance(rf)[, "MeanDecreaseGini"]
  o <- order(imp, decreasing = TRUE)[1:10]
  list(level = lv, name = nm[o], value = unname(imp[o]),
       mean_pd = unname(colMeans(X[y == 1, o, drop = FALSE])),
       mean_control = unname(colMeans(X[y == 0, o, drop = FALSE])))
})

# 種層級的說明數字：多少 OTU 真的有種名、留下的特徵有幾個是真的種名、平均佔多少序列
sp <- level_table(d, "Species")
sp_named <- !grepl("^unclassified", colnames(sp))
species_info <- list(otu_named_share = mean(is_named(d$tax$Species)),
                     features = ncol(sp), named_features = sum(sp_named),
                     named_read_share = mean(rowSums(sp[, sp_named, drop = FALSE])))
write(toJSON(list(levels = summ, folds = nrow(cv) / length(LEVELS), ntree = N_TREE,
                  min_prevalence = MIN_PREV, species = species_info,
                  importance = importance_by_level),
             auto_unbox = TRUE, digits = I(17)),
      "output/taxonomy_levels.json")
cat("已輸出 output/taxonomy_levels.json\n")
