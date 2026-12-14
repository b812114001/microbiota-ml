#!/usr/bin/env Rscript
# 把 output/results.json（數據 + 匯出的模型）、output/taxonomy_levels.json、output/diversity.json 嵌進網頁模板，產生單一檔案 index.html。
# 用法（在 microbiome-ml-final 資料夾裡）：Rscript analysis/build_page.R

template <- paste(readLines("template/page_template.html", encoding = "UTF-8"), collapse = "\n")
results <- paste(readLines("output/results.json", encoding = "UTF-8", warn = FALSE), collapse = "")
levels_json <- paste(readLines("output/taxonomy_levels.json", encoding = "UTF-8", warn = FALSE), collapse = "")
diversity_json <- paste(readLines("output/diversity.json", encoding = "UTF-8", warn = FALSE), collapse = "")

placeholder <- "/*__RESULTS_JSON__*/null"
stopifnot(grepl(placeholder, template, fixed = TRUE))
html <- sub(placeholder, results, template, fixed = TRUE)
placeholder2 <- "/*__LEVELS_JSON__*/null"
stopifnot(grepl(placeholder2, html, fixed = TRUE))
html <- sub(placeholder2, levels_json, html, fixed = TRUE)
placeholder3 <- "/*__DIVERSITY_JSON__*/null"
stopifnot(grepl(placeholder3, html, fixed = TRUE))
html <- sub(placeholder3, diversity_json, html, fixed = TRUE)

writeLines(enc2utf8(html), "index.html", useBytes = TRUE)
cat("已產生 index.html，大小", round(file.size("index.html") / 1024), "KB\n")
