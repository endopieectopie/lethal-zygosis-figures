# Session information {.unnumbered}




``` r
sessionInfo()
```

```
## R version 4.6.2 (2026-10-29 ucrt)
## Platform: x86_64-w64-mingw32/x64
## Running under: Windows 11 x64 (build 26200)
## 
## Matrix products: default
##   LAPACK version 3.12.1
## 
## locale:
## [1] LC_COLLATE=English_United Kingdom.utf8 
## [2] LC_CTYPE=English_United Kingdom.utf8   
## [3] LC_MONETARY=English_United Kingdom.utf8
## [4] LC_NUMERIC=C                           
## [5] LC_TIME=English_United Kingdom.utf8    
## 
## time zone: Europe/London
## tzcode source: internal
## 
## attached base packages:
## [1] stats     graphics  grDevices utils     datasets  methods   base     
## 
## other attached packages:
##  [1] magick_2.9.1    here_1.0.2      emmeans_2.0.5   cowplot_1.2.0  
##  [5] lubridate_1.9.5 forcats_1.0.1   stringr_1.6.0   dplyr_1.2.1    
##  [9] purrr_1.2.2     readr_2.2.0     tidyr_1.3.2     tibble_3.3.1   
## [13] ggplot2_4.0.3   tidyverse_2.0.0
## 
## loaded via a namespace (and not attached):
##  [1] sandwich_3.1-3     generics_0.1.4     stringi_1.8.9      lattice_0.23-1    
##  [5] hms_1.1.4          magrittr_2.0.5     evaluate_1.0.5     grid_4.6.2        
##  [9] timechange_0.4.0   estimability_2.0.0 RColorBrewer_1.1-3 mvtnorm_1.5-0     
## [13] rprojroot_2.1.1    Matrix_1.7-6       survival_3.8-12    multcomp_1.4-32   
## [17] scales_1.4.0       TH.data_1.1-5      codetools_0.2-20   cli_3.6.6         
## [21] rlang_1.3.0        splines_4.6.2      withr_3.0.3        yaml_2.3.12       
## [25] otel_0.2.0         tools_4.6.2        tzdb_0.5.0         vctrs_0.7.3       
## [29] R6_2.6.1           zoo_1.9-1          lifecycle_1.0.5    MASS_7.3-66       
## [33] pkgconfig_2.0.3    pillar_1.11.1      gtable_0.3.6       Rcpp_1.1.2        
## [37] wesanderson_0.3.7  glue_1.8.1         xfun_0.62          tidyselect_1.2.1  
## [41] knitr_1.52         xtable_1.8-8       farver_2.1.2       compiler_4.6.2    
## [45] S7_0.2.2
```


``` r
# Package inventory for dependency documentation
ip <- installed.packages() |>
  as.data.frame() |>
  dplyr::select(Package, Version)
knitr::kable(ip[order(ip$Package), ], row.names = FALSE)
```



|Package              |Version    |
|:--------------------|:----------|
|abind                |1.4-8      |
|ade4                 |1.7-24     |
|ALL                  |1.54.0     |
|ape                  |5.8-1      |
|askpass              |1.2.1      |
|backports            |1.5.1      |
|base                 |4.6.2      |
|base64enc            |0.1-6      |
|bayesm               |3.1-7      |
|BH                   |1.90.0-1   |
|Biobase              |2.72.0     |
|BiocGenerics         |0.58.1     |
|biocmake             |1.4.0      |
|BiocManager          |1.30.27    |
|BiocParallel         |1.46.0     |
|BiocVersion          |3.23.1     |
|biomformat           |1.40.0     |
|Biostrings           |2.80.2     |
|bit                  |4.6.0      |
|bit64                |4.8.6      |
|bitops               |1.1-0      |
|blob                 |1.3.0      |
|boot                 |1.3-32     |
|broom                |1.0.13     |
|bslib                |0.12.0     |
|cachem               |1.1.0      |
|callr                |3.8.0      |
|car                  |3.1-5      |
|carData              |3.0-6      |
|cellranger           |1.1.0      |
|class                |7.3-24     |
|cli                  |3.6.6      |
|clipr                |0.8.1      |
|cluster              |2.1.8.3    |
|codetools            |0.2-20     |
|colorRamps           |2.3.4      |
|colorspace           |2.1-4      |
|commonmark           |2.0.0      |
|compiler             |4.6.2      |
|compositions         |2.0-9      |
|conflicted           |1.2.0      |
|ConsensusClusterPlus |1.76.0     |
|corrplot             |0.95       |
|cowplot              |1.2.0      |
|cpp11                |0.5.5      |
|crayon               |1.5.3      |
|crosstalk            |1.2.2      |
|curl                 |8.1.0      |
|cytolib              |2.24.0     |
|data.table           |1.18.6.1   |
|datasets             |4.6.2      |
|DBI                  |1.3.0      |
|dbplyr               |2.6.0      |
|decontam             |1.32.0     |
|DelayedArray         |0.38.2     |
|DEoptimR             |1.2-2      |
|Deriv                |4.3.6      |
|DescTools            |0.99.60    |
|DESeq2               |1.52.0     |
|deSolve              |1.42       |
|digest               |0.6.39     |
|dir.expiry           |1.20.0     |
|doBy                 |4.7.2      |
|dplyr                |1.2.1      |
|dqrng                |0.4.1      |
|DT                   |0.34.0     |
|dtplyr               |1.3.3      |
|e1071                |1.7-17     |
|EBImage              |4.54.0     |
|emmeans              |2.0.5      |
|estimability         |2.0.0      |
|evaluate             |1.0.5      |
|Exact                |3.3        |
|expm                 |1.0-1      |
|farver               |2.1.2      |
|fastmap              |1.2.0      |
|FEAST                |0.1.0      |
|fftwtools            |0.9-11     |
|filelock             |1.0.3      |
|flowCore             |2.24.0     |
|FlowSOM              |2.20.0     |
|FNN                  |1.1.4.1    |
|fontawesome          |0.5.3      |
|forcats              |1.0.1      |
|foreach              |1.5.2      |
|forecast             |9.0.2      |
|foreign              |0.8-92     |
|formatR              |1.14       |
|Formula              |1.2-6      |
|fracdiff             |1.5-4      |
|fs                   |2.1.0      |
|futile.logger        |1.4.9      |
|futile.options       |1.0.1      |
|gargle               |1.7.0      |
|generics             |0.1.4      |
|GenomicRanges        |1.64.0     |
|ggfittext            |0.10.4     |
|ggforce              |0.5.0      |
|gggenes              |0.7.0      |
|ggh4x                |0.3.1      |
|ggnewscale           |0.5.2      |
|ggplot2              |4.0.3      |
|ggpubr               |1.0.0      |
|ggrepel              |0.9.8      |
|ggsci                |5.2.0      |
|ggsignif             |0.6.4      |
|ggtext               |0.2.0      |
|ggthemes             |7.0.0      |
|gld                  |2.6.8      |
|glue                 |1.8.1      |
|googledrive          |2.2.0      |
|googlesheets4        |1.1.3      |
|graphics             |4.6.2      |
|grDevices            |4.6.2      |
|grid                 |4.6.2      |
|gridExtra            |2.3.1      |
|gridtext             |0.1.6      |
|gtable               |0.3.6      |
|haven                |2.5.5      |
|here                 |1.0.2      |
|highr                |0.12       |
|hms                  |1.1.4      |
|htmltools            |0.5.9      |
|htmlwidgets          |1.6.4      |
|httpuv               |1.6.17     |
|httr                 |1.4.9      |
|httr2                |1.3.0      |
|ids                  |1.0.1      |
|igraph               |2.3.4      |
|IRanges              |2.46.0     |
|irlba                |2.4.1      |
|isoband              |0.3.0      |
|iterators            |1.0.14     |
|jpeg                 |0.1-11     |
|jquerylib            |0.1.4      |
|jsonlite             |2.0.0      |
|KernSmooth           |2.23-27    |
|knitr                |1.52       |
|labeling             |0.4.3      |
|lambda.r             |1.2.6      |
|later                |1.4.8      |
|lattice              |0.23-1     |
|lazyeval             |0.2.3      |
|lifecycle            |1.0.5      |
|litedown             |1.0        |
|lme4                 |2.1-0      |
|lmom                 |3.3        |
|lmtest               |0.9-40     |
|locfit               |1.5-9.12   |
|lubridate            |1.9.5      |
|magick               |2.9.1      |
|magrittr             |2.0.5      |
|markdown             |2.1        |
|MASS                 |7.3-66     |
|Matrix               |1.7-6      |
|MatrixGenerics       |1.24.0     |
|MatrixModels         |0.5-4      |
|matrixStats          |1.5.0      |
|memoise              |2.0.1      |
|MetBrewer            |0.2.0      |
|methods              |4.6.2      |
|mgcv                 |1.9-4      |
|microbiome           |1.34.0     |
|mime                 |0.13       |
|minqa                |1.2.8      |
|modelr               |0.1.11     |
|multcomp             |1.4-32     |
|multtest             |2.68.0     |
|mvtnorm              |1.5-0      |
|nlme                 |3.1-171    |
|nloptr               |2.2.1      |
|nnet                 |7.3-21     |
|numDeriv             |2016.8-1.1 |
|openssl              |2.6.0      |
|otel                 |0.2.0      |
|parallel             |4.6.2      |
|patchwork            |1.3.2      |
|pbkrtest             |0.5.5      |
|pdftools             |3.9.1      |
|permute              |0.9-10     |
|pheatmap             |1.0.13     |
|phyloseq             |1.56.0     |
|pillar               |1.11.1     |
|pixmap               |0.4-14     |
|pkgconfig            |2.0.3      |
|plyr                 |1.8.9      |
|png                  |0.1-9      |
|polyclip             |1.10-7     |
|polynom              |1.4-1      |
|prettyunits          |1.2.0      |
|pROC                 |1.19.1     |
|processx             |3.10.0     |
|progress             |1.2.3      |
|promises             |1.5.0      |
|proxy                |0.4-29     |
|ps                   |1.9.3      |
|purrr                |1.2.2      |
|qpdf                 |1.4.1      |
|quantreg             |6.1        |
|quarto               |1.5.1      |
|R6                   |2.6.1      |
|ragg                 |1.5.2      |
|ranger               |0.18.0     |
|rappdirs             |0.3.4      |
|rbibutils            |2.4.1      |
|RColorBrewer         |1.1-3      |
|Rcpp                 |1.1.2      |
|RcppAnnoy            |0.0.23     |
|RcppArmadillo        |15.6.2-1   |
|RcppEigen            |0.3.4.0.2  |
|RcppProgress         |0.4.2      |
|RCurl                |1.98-1.20  |
|Rdpack               |2.6.6      |
|readr                |2.2.0      |
|readxl               |1.6.0      |
|reformulas           |0.4.4      |
|rematch              |2.0.0      |
|rematch2             |2.1.2      |
|remotes              |2.5.0      |
|renv                 |1.3.1      |
|reprex               |2.1.1      |
|reshape2             |1.4.5      |
|Rhdf5lib             |2.0.0      |
|rlang                |1.3.0      |
|rmarkdown            |2.32       |
|robustbase           |0.99-7     |
|rootSolve            |1.8.2.4    |
|rpart                |4.1.27     |
|rprojroot            |2.1.1      |
|RProtoBufLib         |2.24.0     |
|RSpectra             |0.16-2     |
|rstatix              |1.1.0      |
|rstudioapi           |0.19.0     |
|Rtsne                |0.17       |
|rvest                |1.0.5      |
|S4Arrays             |1.12.1     |
|S4Vectors            |0.50.3     |
|S7                   |0.2.2      |
|sandwich             |3.1-3      |
|sass                 |0.4.10     |
|scales               |1.4.0      |
|selectr              |0.8-0      |
|Seqinfo              |1.2.0      |
|shades               |1.5.0      |
|shiny                |1.14.0     |
|sitmo                |2.0.2      |
|snow                 |0.4-4      |
|sourcetools          |0.1.7-2    |
|sp                   |2.2-4      |
|SparseArray          |1.12.3     |
|SparseM              |1.84-2     |
|spatial              |7.3-19     |
|splines              |4.6.2      |
|stats                |4.6.2      |
|stats4               |4.6.2      |
|stringi              |1.8.9      |
|stringr              |1.6.0      |
|SummarizedExperiment |1.42.0     |
|survival             |3.8-12     |
|svglite              |2.2.2      |
|sys                  |3.4.3      |
|systemfonts          |1.3.4      |
|tcltk                |4.6.2      |
|tensorA              |0.36.2.1   |
|textshaping          |1.1.0      |
|TH.data              |1.1-5      |
|tibble               |3.3.1      |
|tidyr                |1.3.2      |
|tidyselect           |1.2.1      |
|tidyverse            |2.0.0      |
|tiff                 |0.1-12     |
|timechange           |0.4.0      |
|timeDate             |4052.112   |
|tinytex              |0.61       |
|tools                |4.6.2      |
|translations         |4.6.2      |
|tweenr               |2.0.3      |
|tzdb                 |0.5.0      |
|urca                 |1.3-4      |
|utf8                 |1.2.6      |
|utils                |4.6.2      |
|uuid                 |1.2-2      |
|uwot                 |0.2.5      |
|vctrs                |0.7.3      |
|vegan                |2.7-6      |
|viridis              |0.6.5      |
|viridisLite          |0.4.3      |
|vroom                |1.7.1      |
|wesanderson          |0.3.7      |
|withr                |3.0.3      |
|xfun                 |0.62       |
|XML                  |3.99-0.25  |
|xml2                 |1.6.0      |
|xtable               |1.8-8      |
|XVector              |0.52.0     |
|yaml                 |2.3.12     |
|zoo                  |1.9-1      |
