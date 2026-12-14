# 腸道菌相預測帕金森氏症（PD1）

機器學習在微生物群落分析的應用｜期末報告

只用糞便 16S 的屬層級相對豐度，比較 baseline、羅吉斯迴歸和隨機森林分辨帕金森氏症（PD）與健康對照的能力，並把模型匯出成 JavaScript，做成可在瀏覽器即時預測的單一網頁 `index.html`。

## 資料夾

| 路徑 | 內容 |
| --- | --- |
| `index.html` | 成品網頁（單一檔案，資料、模型、圖表都在裡面） |
| `analysis/train_models.R` | 讀資料、訓練 5 個模型、70/30 測試、重複 5-fold 交叉驗證、匯出模型 |
| `analysis/taxa_utils.R` | 讀 OTU 表、彙總到各分類階層的共用函式 |
| `analysis/taxonomy_levels.R` | 門、綱、目、科、屬、種六個分類階層的隨機森林比較，以及各階層最重要的 10 個菌 |
| `analysis/diversity_abundance.R` | alpha 多樣性、beta 多樣性（PCoA、PERMANOVA）、各階層豐度的 Wilcoxon 檢定 |
| `analysis/build_page.R` | 把 `output/results.json`、`output/taxonomy_levels.json`、`output/diversity.json` 嵌進模板，產生 `index.html` |
| `template/page_template.html` | 網頁模板（HTML/CSS/JavaScript） |
| `data/PD1_ml_table.csv` | 課程 repo `16s-microbiome-ml-practice` 的 PD1 屬相對豐度表（未修改） |
| `data/PD1_otu/` | 課程 repo 的 PD1 OTU 計數表與分類表（`otu_table.tsv`、`taxonomy.tsv`，未修改），分類階層比較用 |
| `output/` | 結果：`results.json`、`metrics_holdout.csv`、`metrics_cv_all_folds.csv`、`taxonomy_levels.json`、`taxonomy_levels_cv.csv`、`oof_predictions.csv`（每人的交叉驗證預測）、`diversity.json`、`alpha_diversity.csv`、`abundance_tests.csv`、`train_log.txt` |
| `網頁簡介.txt` | 登錄網址時要填的簡介（300 字內） |

## 重現

需要 R 與套件 `randomForest`、`jsonlite`、`vegan`：

```r
install.packages(c("randomForest", "jsonlite", "vegan"))
```

在這個資料夾裡執行：

```bash
Rscript analysis/train_models.R
Rscript analysis/taxonomy_levels.R
Rscript analysis/diversity_abundance.R
Rscript analysis/build_page.R
```

亂數種子 20261022，重跑會得到相同結果（R 4.3.3、randomForest 4.7-1.1、vegan 2.6-4）。

## 注意

- 只用 `g__` 開頭的菌相欄位。`Sim_` 開頭的血液數值、年齡與性別是 repo 模擬的，不使用。
- PD2 和 PD1 是同一批人，沒有合併。
- PD1 的年齡和性別是 repo 依論文分布模擬的，所以沒有做年齡、性別的平衡檢查或校正。
- 種層級只有約 10% 的 OTU 有種名，分類階層比較中種的結果只能參考。
- 網頁上的模型是課堂練習，不能用於診斷。

## 資料來源

- 課程 repo：https://github.com/hunglinchen2003/16s-microbiome-ml-practice（版本 086cfba）
- 原始研究：Nishiwaki et al. 2020, Mov Disord. PMID 32557853
- 定序資料：BioProject PRJDB8639
