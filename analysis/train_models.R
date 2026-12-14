#!/usr/bin/env Rscript
# =============================================================================
# 菌相機器學習期末報告：用腸道菌相預測帕金森氏症（PD1 資料集）
#
# 資料：陳宏霖老師 16s-microbiome-ml-practice repo 的 PD1_ml_table.csv
#       （Nishiwaki et al. 2020，PD 191 人 / Control 116 人，每人一個樣品）
# 特徵：只用 g__ 開頭的屬相對豐度（microbiota only）
#       Sim_ 開頭的欄位是模擬的血液數值，不是真實病歷，完全不使用。
#
# 比較的模型：
#   1. Baseline     ：永遠猜訓練集裡人數最多的那組
#   2. LR-teacher   ：老師範例的做法，變異最大的 8 個屬 + 羅吉斯迴歸（原始豐度）
#   3. LR-top10     ：隨機森林選出的 10 個屬，log10 轉換後做羅吉斯迴歸
#   4. RF-all       ：所有屬（206 個）的隨機森林
#   5. RF-top10     ：同樣 10 個屬的隨機森林（這個和 LR-top10 匯出到網頁）
#
# 評估：
#   A. 70/30 切分（依 SubjectID），種子 20261022 與 30% 比例同課程範例，另改為分層抽樣
#   B. 重複 3 次的 5-fold 分層交叉驗證（共 15 次），挑特徵也在每一折裡面做，
#      避免資料洩漏（data leakage）
#
# 用法（在 microbiome-ml-final 資料夾裡）：
#   Rscript analysis/train_models.R
# 輸出：output/results.json（給網頁用）、output/metrics_holdout.csv、output/metrics_cv_all_folds.csv、
#       output/oof_predictions.csv
# 之後再跑 analysis/taxonomy_levels.R（六個分類階層比較）、analysis/diversity_abundance.R（多樣性與豐度），
# 最後 analysis/build_page.R 產生網頁
# =============================================================================

suppressPackageStartupMessages({
  library(randomForest)
  library(jsonlite)
})

SEED <- 20261022
N_TOP <- 10            # 網頁上拉桿的數量 = 精簡模型用的屬數
N_TREE_FULL <- 500     # RF-all 的樹數
N_TREE_WEB <- 300      # 匯出到網頁的 RF-top10 樹數
PSEUDO <- 1e-5         # log10 轉換前加的偽計數，避免 log(0)

dat <- read.csv("data/PD1_ml_table.csv", check.names = FALSE, stringsAsFactors = FALSE)
genus_cols <- grep("^g__", names(dat), value = TRUE)
dat$y <- ifelse(dat$Group == "PD", 1, 0)
cat("樣品數:", nrow(dat), " 屬數:", length(genus_cols), "\n")
print(table(dat$Group))

# ---------------------------------------------------------------------------
# 小工具
# ---------------------------------------------------------------------------
log_abund <- function(x) log10(x + PSEUDO)

# AUC 用 Mann-Whitney 公式算：隨機挑一個 PD 和一個 Control，PD 分數較高的機率
auc <- function(score, y) {
  r <- rank(score)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

metrics <- function(prob, y) {
  pred <- ifelse(prob >= 0.5, 1, 0)
  sens <- mean(pred[y == 1] == 1)          # PD 抓到的比例
  spec <- mean(pred[y == 0] == 0)          # Control 判對的比例
  c(accuracy = mean(pred == y),
    balanced_accuracy = (sens + spec) / 2,
    sensitivity = sens,
    specificity = spec,
    auc = if (length(unique(prob)) > 1) auc(prob, y) else 0.5)
}

# 分層切分：PD 和 Control 各自抽 30% 當測試集，以 SubjectID 為單位
stratified_test_ids <- function(d, frac) {
  ids <- c()
  for (g in unique(d$Group)) {
    people <- unique(d$SubjectID[d$Group == g])
    ids <- c(ids, sample(people, round(frac * length(people))))
  }
  ids
}

# 在「訓練資料」上算 RF 重要性，挑前 N_TOP 個屬
select_top_genera <- function(train, n_top) {
  rf <- randomForest(x = train[, genus_cols], y = factor(train$y),
                     ntree = N_TREE_FULL, importance = FALSE)
  imp <- importance(rf)[, "MeanDecreaseGini"]
  list(top = names(sort(imp, decreasing = TRUE))[1:n_top], rf_all = rf, importance = imp)
}

# 一次完整流程：輸入 train / test，回傳 5 個模型在 test 上的機率
fit_all_models <- function(train, test) {
  out <- list()

  # 1. Baseline：猜多數組
  majority <- as.numeric(mean(train$y) >= 0.5)
  out$Baseline <- rep(majority, nrow(test))

  # 2. 老師範例：變異最大的 8 個屬，原始豐度
  v <- apply(train[, genus_cols], 2, var)
  teacher_cols <- names(sort(v, decreasing = TRUE))[1:8]
  f <- as.formula(paste("y ~", paste(sprintf("`%s`", teacher_cols), collapse = " + ")))
  lr_t <- suppressWarnings(glm(f, data = train, family = binomial()))
  out$`LR-teacher` <- as.numeric(predict(lr_t, newdata = test, type = "response"))

  # 3~5. 用 RF 重要性挑屬（只看訓練資料）
  sel <- select_top_genera(train, N_TOP)
  out$`RF-all` <- predict(sel$rf_all, test[, genus_cols], type = "prob")[, "1"]

  tr_log <- as.data.frame(lapply(train[, sel$top], log_abund), check.names = FALSE)
  te_log <- as.data.frame(lapply(test[, sel$top], log_abund), check.names = FALSE)
  tr_log$y <- train$y
  f10 <- as.formula(paste("y ~", paste(sprintf("`%s`", sel$top), collapse = " + ")))
  lr10 <- suppressWarnings(glm(f10, data = tr_log, family = binomial()))
  out$`LR-top10` <- as.numeric(predict(lr10, newdata = te_log, type = "response"))

  rf10 <- randomForest(x = train[, sel$top], y = factor(train$y), ntree = N_TREE_WEB)
  out$`RF-top10` <- predict(rf10, test[, sel$top], type = "prob")[, "1"]

  list(prob = out, top = sel$top, teacher_cols = teacher_cols,
       lr10 = lr10, rf10 = rf10, rf_all = sel$rf_all, importance = sel$importance)
}

model_names <- c("Baseline", "LR-teacher", "LR-top10", "RF-all", "RF-top10")

# ---------------------------------------------------------------------------
# A. 70/30 切分
# ---------------------------------------------------------------------------
set.seed(SEED)
test_ids <- stratified_test_ids(dat, 0.30)
is_test <- dat$SubjectID %in% test_ids
train <- dat[!is_test, ]
test <- dat[is_test, ]
cat("訓練:", nrow(train), "人  測試:", nrow(test), "人\n")

set.seed(SEED)
holdout <- fit_all_models(train, test)
holdout_metrics <- t(sapply(model_names, function(m) metrics(holdout$prob[[m]], test$y)))
cat("\n== 70/30 測試集結果 ==\n")
print(round(holdout_metrics, 3))
cat("挑出的 10 個屬:", paste(holdout$top, collapse = ", "), "\n")

# ---------------------------------------------------------------------------
# B. 重複 5-fold 交叉驗證
# ---------------------------------------------------------------------------
N_REPEAT <- 3; K <- 5
cv_rows <- list()
# 第 1 輪交叉驗證時，每個人都剛好當過一次測試資料：存下他的 out-of-fold 預測（網頁表格用）
oof <- data.frame(id = dat$SampleID, group = dat$Group, fold = NA_integer_,
                  rf_all = NA_real_, lr_top10 = NA_real_)
set.seed(SEED)
for (rep_i in 1:N_REPEAT) {
  # 分層指派 fold：每組各自洗牌後輪流分到 1..K
  fold <- integer(nrow(dat))
  for (g in unique(dat$Group)) {
    idx <- sample(which(dat$Group == g))
    fold[idx] <- rep_len(1:K, length(idx))
  }
  for (k in 1:K) {
    res <- fit_all_models(dat[fold != k, ], dat[fold == k, ])
    if (rep_i == 1) {
      oof$fold[fold == k] <- k
      oof$rf_all[fold == k] <- res$prob$`RF-all`
      oof$lr_top10[fold == k] <- res$prob$`LR-top10`
    }
    for (m in model_names) {
      cv_rows[[length(cv_rows) + 1]] <- c(repeat_id = rep_i, fold = k, model = m,
                                          metrics(res$prob[[m]], dat$y[fold == k]))
    }
    cat(sprintf("CV repeat %d fold %d done\n", rep_i, k))
  }
}
cv <- as.data.frame(do.call(rbind, cv_rows), stringsAsFactors = FALSE)
metric_names <- c("accuracy", "balanced_accuracy", "sensitivity", "specificity", "auc")
for (mn in metric_names) cv[[mn]] <- as.numeric(cv[[mn]])
cv_mean <- aggregate(cv[, metric_names], by = list(model = cv$model), FUN = mean)
cv_sd <- aggregate(cv[, metric_names], by = list(model = cv$model), FUN = sd)
cv_mean <- cv_mean[match(model_names, cv_mean$model), ]
cv_sd <- cv_sd[match(model_names, cv_sd$model), ]
cat("\n== 交叉驗證平均 ==\n")
print(cbind(cv_mean[1], round(cv_mean[-1], 3)))

dir.create("output", showWarnings = FALSE)
write.csv(data.frame(model = model_names, round(holdout_metrics, 4), row.names = NULL),
          "output/metrics_holdout.csv", row.names = FALSE)
write.csv(cv, "output/metrics_cv_all_folds.csv", row.names = FALSE)
write.csv(oof, "output/oof_predictions.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# C. 匯出給網頁：70/30 訓練出的 LR-top10 和 RF-top10
# ---------------------------------------------------------------------------
top <- holdout$top

# RF：每棵樹存成 5 個陣列。randomForest 的規則是 x[變數] <= 切點 走左邊。
export_tree <- function(rf, k) {
  t <- getTree(rf, k, labelVar = FALSE)
  list(l = as.integer(t[, "left daughter"]),
       r = as.integer(t[, "right daughter"]),
       v = as.integer(t[, "split var"]),          # 1 起算，對應 top 的順序
       s = as.numeric(t[, "split point"]),
       p = as.integer(t[, "prediction"]))         # 葉節點的類別：1 = "0"(Control), 2 = "1"(PD)
}
rf_trees <- lapply(seq_len(holdout$rf10$ntree), function(k) export_tree(holdout$rf10, k))

# LR：截距 + 10 個係數。名稱有 "-" 的屬，R 會在係數名稱加反引號，先拿掉再對應。
lr_coef <- coef(holdout$lr10)
names(lr_coef) <- gsub("`", "", names(lr_coef))
lr_export <- list(intercept = unname(lr_coef["(Intercept)"]),
                  coef = unname(lr_coef[top]),
                  pseudo = PSEUDO)
stopifnot(!any(is.na(lr_export$coef)))

# 公式檢查用：測試集每個人的 10 個屬豐度 + R 算出的機率
check <- lapply(seq_len(nrow(test)), function(i) list(
  id = test$SampleID[i],
  group = test$Group[i],
  x = unname(as.numeric(test[i, top])),
  p_lr = holdout$prob$`LR-top10`[i],
  p_rf = holdout$prob$`RF-top10`[i]))

# 拉桿範圍：0 到全資料 99 百分位；預設值 = 全體中位數
slider <- lapply(top, function(g) {
  x <- dat[[g]]
  list(name = sub("^g__", "", g),
       max = unname(quantile(x, 0.99)),
       median_all = median(x),
       median_pd = median(x[dat$y == 1]),
       median_control = median(x[dat$y == 0]),
       mean_pd = mean(x[dat$y == 1]),
       mean_control = mean(x[dat$y == 0]),
       prevalence = mean(x > 0),
       wilcox_p = suppressWarnings(wilcox.test(x[dat$y == 1], x[dat$y == 0])$p.value))
})

imp_sorted <- sort(holdout$importance, decreasing = TRUE)[1:15]

table_rows <- function(m) lapply(model_names, function(nm)
  c(list(model = nm), as.list(m[m$model == nm, metric_names])))

results <- list(
  dataset = list(name = "PD1", n = nrow(dat), n_pd = sum(dat$y == 1),
                 n_control = sum(dat$y == 0), n_genus = length(genus_cols),
                 n_train = nrow(train), n_test = nrow(test),
                 train_pd = sum(train$y), test_pd = sum(test$y),
                 mean_total_abundance = mean(rowSums(dat[, genus_cols]))),
  holdout = lapply(model_names, function(nm) c(list(model = nm), as.list(holdout_metrics[nm, ]))),
  cv_mean = table_rows(cv_mean),
  cv_sd = table_rows(cv_sd),
  cv_folds = N_REPEAT * K,
  teacher_cols = sub("^g__", "", holdout$teacher_cols),
  top = sub("^g__", "", top),
  importance = lapply(names(imp_sorted), function(g)
    list(name = sub("^g__", "", g), value = unname(imp_sorted[g]))),
  slider = slider,
  lr = lr_export,
  rf = list(ntree = length(rf_trees), trees = rf_trees),
  check = check,
  # 圖表用：測試集每個人的真實分組與 5 個模型的機率（ROC 曲線、混淆矩陣）
  holdout_pred = list(y = test$y,
                      prob = lapply(setNames(model_names, model_names), function(m) unname(holdout$prob[[m]]))),
  # 圖表用：交叉驗證每一折的成績（看分數分布有多散）
  cv_each = lapply(seq_len(nrow(cv)), function(i) list(
    model = cv$model[i], repeat_id = as.integer(cv$repeat_id[i]), fold = as.integer(cv$fold[i]),
    accuracy = cv$accuracy[i], auc = cv$auc[i],
    sensitivity = cv$sensitivity[i], specificity = cv$specificity[i])),
  oof = list(id = oof$id, group = oof$group, fold = oof$fold,
             rf_all = oof$rf_all, lr_top10 = oof$lr_top10),
  versions = list(R = R.version.string,
                  randomForest = as.character(packageVersion("randomForest")),
                  jsonlite = as.character(packageVersion("jsonlite")),
                  seed = SEED)
)
# digits = I(17)：17 位有效數字，讓 JavaScript 讀回來的切點和 R 完全相同
write(toJSON(results, auto_unbox = TRUE, digits = I(17)), "output/results.json")
cat("\n已輸出 output/results.json\n")
