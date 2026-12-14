#!/usr/bin/env Rscript
# =============================================================================
# 菌相描述統計：alpha 多樣性、beta 多樣性（PCoA + PERMANOVA）、各階層豐度比較
#
# 資料：課程 repo 的 PD1 OTU 計數表（data/PD1_otu/），分組來自 PD1_ml_table.csv
#
# 1. Alpha 多樣性（一個樣品裡有多豐富）
#    每個樣品的定序深度不同，先 rarefy（隨機抽到同樣的讀數，等於最少的那個樣品），
#    再算 Observed（看到幾種 OTU）和 Shannon 指數，PD 和 Control 用 Wilcoxon 檢定比較。
# 2. Beta 多樣性（樣品之間差多少）
#    同一份 rarefy 後的表，算 Bray-Curtis（看豐度）和 Jaccard（只看有沒有）距離，
#    用 PCoA 畫成二維散佈圖；PERMANOVA（adonis2，999 次置換）檢定兩組中心有沒有差別，
#    betadisper 檢定兩組的分散程度有沒有差別。
# 3. 各階層豐度比較
#    門到種每一層（同 taxonomy_levels.R 的彙總與 10% 門檻），每個分類做 Wilcoxon 檢定，
#    同一層內用 Benjamini-Hochberg（BH）校正成 q 值。
#
# 用法（在 microbiome-ml-final 資料夾裡）：Rscript analysis/diversity_abundance.R
# 輸出：output/diversity.json（給網頁用）、output/alpha_diversity.csv、output/abundance_tests.csv
# =============================================================================

suppressPackageStartupMessages({
  library(vegan)
  library(jsonlite)
})
source("analysis/taxa_utils.R")

SEED <- 20261022
d <- load_pd1()
y <- d$y
grp <- d$ml$Group

# ---------------------------------------------------------------------------
# 1. Rarefy + alpha 多樣性
# ---------------------------------------------------------------------------
depth <- colSums(d$counts)
rare_depth <- min(depth)
set.seed(SEED)
rare <- rrarefy(t(d$counts), rare_depth)          # 樣品 × OTU
rare <- rare[, colSums(rare) > 0, drop = FALSE]

alpha <- data.frame(SampleID = d$ml$SampleID, Group = grp,
                    depth = unname(depth),
                    observed = rowSums(rare > 0),
                    shannon = diversity(rare, index = "shannon"))
write.csv(alpha, "output/alpha_diversity.csv", row.names = FALSE)

alpha_stats <- lapply(c("observed", "shannon"), function(k) {
  x <- alpha[[k]]
  list(index = k,
       p = wilcox.test(x[y == 1], x[y == 0])$p.value,
       median_pd = median(x[y == 1]), median_control = median(x[y == 0]),
       q_pd = unname(quantile(x[y == 1], c(.25, .75))),
       q_control = unname(quantile(x[y == 0], c(.25, .75))))
})
cat("rarefy 深度:", rare_depth, "\n")
for (a in alpha_stats) cat(sprintf("%-9s PD 中位數 %.2f  Control %.2f  p = %.3g\n",
                                   a$index, a$median_pd, a$median_control, a$p))

# ---------------------------------------------------------------------------
# 2. Beta 多樣性：PCoA + PERMANOVA + betadisper
# ---------------------------------------------------------------------------
beta_one <- function(method, binary) {
  dist <- vegdist(rare, method = method, binary = binary)
  pc <- cmdscale(dist, k = 2, eig = TRUE)
  pos <- pc$eig[pc$eig > 0]
  set.seed(SEED)
  perm <- adonis2(dist ~ Group, data = data.frame(Group = grp), permutations = 999)
  set.seed(SEED)
  disp <- permutest(betadisper(dist, grp), permutations = 999)
  list(method = if (binary) "Jaccard" else "Bray-Curtis",
       pc1 = unname(pc$points[, 1]), pc2 = unname(pc$points[, 2]),
       var1 = pc$eig[1] / sum(pos), var2 = pc$eig[2] / sum(pos),
       permanova_r2 = perm$R2[1], permanova_f = perm$F[1], permanova_p = perm$`Pr(>F)`[1],
       betadisper_p = disp$tab$`Pr(>F)`[1])
}
beta <- list(beta_one("bray", FALSE), beta_one("jaccard", TRUE))
for (b in beta) cat(sprintf("%-11s PCoA1 %.1f%% PCoA2 %.1f%%  PERMANOVA R2 %.4f p %.3f  betadisper p %.3f\n",
                            b$method, 100 * b$var1, 100 * b$var2, b$permanova_r2, b$permanova_p, b$betadisper_p))

# ---------------------------------------------------------------------------
# 3. 各階層豐度比較：Wilcoxon + BH
# ---------------------------------------------------------------------------
all_tests <- list()
abundance <- lapply(LEVELS, function(lv) {
  X <- level_table(d, lv)
  p <- apply(X, 2, function(x) suppressWarnings(wilcox.test(x[y == 1], x[y == 0])$p.value))
  q <- p.adjust(p, method = "BH")
  tab <- data.frame(level = lv, taxon = colnames(X),
                    mean_pd = colMeans(X[y == 1, , drop = FALSE]),
                    mean_control = colMeans(X[y == 0, , drop = FALSE]),
                    p = unname(p), q = unname(q), row.names = NULL)
  all_tests[[lv]] <<- tab
  overall <- colMeans(X)
  top <- order(overall, decreasing = TRUE)[1:min(10, ncol(X))]
  sig <- tab[tab$q < 0.05, ]
  sig <- sig[order(sig$q), ]
  pick <- function(t) list(name = t$taxon, mean_pd = t$mean_pd, mean_control = t$mean_control, p = t$p, q = t$q)
  list(level = lv, n_taxa = ncol(X), n_sig = nrow(sig),
       n_sig_pd_higher = sum(sig$mean_pd > sig$mean_control),
       top = pick(tab[top, ]),
       sig = pick(head(sig, 10)))
})
tests <- do.call(rbind, all_tests)
write.csv(tests, "output/abundance_tests.csv", row.names = FALSE)
for (a in abundance) cat(sprintf("%-8s %4d 個分類，q < 0.05：%d 個（PD 較高 %d）\n",
                                 a$level, a$n_taxa, a$n_sig, a$n_sig_pd_higher))

out <- list(
  rare_depth = rare_depth,
  depth = list(median_pd = median(depth[y == 1]), median_control = median(depth[y == 0]),
               min = min(depth), max = max(depth),
               p = wilcox.test(depth[y == 1], depth[y == 0])$p.value),
  y = y,
  alpha = list(observed = alpha$observed, shannon = alpha$shannon, stats = alpha_stats),
  beta = beta,
  abundance = abundance,
  versions = list(vegan = as.character(packageVersion("vegan")))
)
write(toJSON(out, auto_unbox = TRUE, digits = I(17)), "output/diversity.json")
cat("已輸出 output/diversity.json\n")
