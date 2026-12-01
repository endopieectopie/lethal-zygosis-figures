.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
setwd(here::here())
chapters <- c("index","session",
              paste0("fig", 1:5), paste0("figS", 1:11))
for (f in chapters) {
  qmd <- sprintf("figures/%s.qmd", f)
  if (!file.exists(qmd)) qmd <- sprintf("%s.qmd", f)
  if (!file.exists(qmd)) { cat(f, "SKIP (no file)\n"); next }
  r <- tryCatch({
    knitr::knit(qmd, output = sprintf("assets/_%s.md", f), envir = new.env())
    "OK"
  }, error = function(e) paste("ERR:", conditionMessage(e)))
  cat(f, "->", r, "\n", file = stderr())
}
