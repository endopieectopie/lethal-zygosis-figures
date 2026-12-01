.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
setwd(here::here())
for (f in c("figS1","figS2","figS3")) {
  r <- tryCatch({
    knitr::knit(sprintf("figures/%s.qmd", f), output=sprintf("assets/_%s.md", f), envir=new.env())
    "OK"
  }, error=function(e) paste("ERR:", conditionMessage(e)))
  cat(f, "->", r, "\n")
}
