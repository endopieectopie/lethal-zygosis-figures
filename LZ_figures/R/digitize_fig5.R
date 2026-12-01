suppressPackageStartupMessages({library(jpeg); library(png)})

cluster_centers <- function(v) {
  if (length(v) == 0) return(numeric(0))
  br <- c(0, which(diff(v) > 3), length(v))
  sapply(seq_len(length(br) - 1), function(i) mean(v[(br[i] + 1):br[i + 1]]))
}

cc_label <- function(mask) {
  h <- nrow(mask); w <- ncol(mask)
  lab <- matrix(0L, h, w); next_id <- 0L
  sr <- integer(0); sc <- integer(0)
  for (r in 1:h) for (c in 1:w) {
    if (!mask[r, c] || lab[r, c] != 0L) next
    next_id <- next_id + 1L
    sr <- r; sc <- c; lab[r, c] <- next_id
    while (length(sr)) {
      cr <- sr[length(sr)]; cc <- sc[length(sc)]
      sr <- sr[-length(sr)]; sc <- sc[-length(sc)]
      nb <- rbind(c(cr-1,cc), c(cr+1,cc), c(cr,cc-1), c(cr,cc+1))
      for (k in 1:4) {
        nr <- nb[k,1]; nc <- nb[k,2]
        if (nr >= 1 && nr <= h && nc >= 1 && nc <= w && mask[nr,nc] && lab[nr,nc] == 0L) {
          lab[nr,nc] <- next_id; sr <- c(sr,nr); sc <- c(sc,nc)
        }
      }
    }
  }
  lab
}

digitize <- function(path, xticks, yticks, out_csv) {
  img <- readJPEG(path)
  R <- img[,,1]*255; G <- img[,,2]*255; B <- img[,,3]*255
  h <- nrow(R); w <- ncol(R)
  blue  <- (B > 100) & (B - R > 30) & (B - G > 20)
  black <- (R < 90) & (G < 90) & (B < 90)

  # --- locate spines: longest contiguous black run per row / column ---
  rowrun <- sapply(1:h, function(r) { v <- black[r,]; max(rle(v)$lengths[rle(v)$values]) })
  colrun <- sapply(1:w, function(c) { v <- black[,c]; max(rle(v)$lengths[rle(v)$values]) })
  y_sp <- which(rowrun > w * 0.5)
  x_sp <- which(colrun > h * 0.5)
  y_bot <- max(y_sp); y_top <- min(y_sp)
  x_lef <- min(x_sp); x_rig <- max(x_sp)
  cat(path, '\n  spines x:', x_lef, x_rig, ' y:', y_top, y_bot, '\n')

  # --- x ticks: black px just below bottom spine ---
  band <- black[min(h, y_bot + 2):min(h, y_bot + 9), x_lef:x_rig, drop = FALSE]
  xt_px <- cluster_centers(which(colSums(band) >= 2)) + x_lef - 1
  # --- y ticks: black px just left of left spine ---
  band <- black[y_top:y_bot, max(1, x_lef - 9):max(1, x_lef - 2), drop = FALSE]
  yt_px <- cluster_centers(which(rowSums(band) >= 2)) + y_top - 1
  cat('  xticks px:', round(xt_px, 1), 'n=', length(xt_px), '\n')
  cat('  yticks px:', round(yt_px, 1), 'n=', length(yt_px), '\n')
  stopifnot(length(xt_px) == length(xticks), length(yt_px) == length(yticks))
  xfun <- approxfun(xt_px, xticks); yfun <- approxfun(yt_px, yticks)

  # --- points from blue blobs inside box ---
  m <- matrix(FALSE, h, w)
  m[(y_top+1):(y_bot-1), (x_lef+1):(x_rig-1)] <- blue[(y_top+1):(y_bot-1), (x_lef+1):(x_rig-1)]
  lab <- cc_label(m)
  n <- max(lab); cat('  blobs:', n, '\n')
  areas <- tabulate(lab[lab > 0L], n)
  dot_area <- median(areas[areas <= 40])
  cat('  dot_area est:', dot_area, '\n')
  pts <- matrix(NA_real_, 0, 2)
  for (id in seq_len(n)) {
    idx <- which(lab == id); k <- max(1L, round(length(idx) / (dot_area * 0.9)))
    rr <- row(lab)[idx]; cc <- col(lab)[idx]
    if (k == 1L || length(idx) < 4L) {
      pts <- rbind(pts, c(mean(cc), mean(rr)))
    } else {
      km <- kmeans(cbind(cc, rr), centers = min(k, length(idx)), iter.max = 25)
      pts <- rbind(pts, km$centers)
    }
  }
  d <- data.frame(x = xfun(pts[,1]), y = yfun(pts[,2]))
  write.csv(d, out_csv, row.names = FALSE)
  cat('  ->', out_csv, nrow(d), 'points\n')
  invisible(d)
}

dir.create('data_derived/5_model', showWarnings = FALSE, recursive = TRUE)
dB <- digitize('assets/fig5B_src.jpg', seq(0, .4, .1), seq(0, 1, .2),
               'data_derived/5_model/digitized_B.csv')
dC <- digitize('assets/fig5C_src.jpg', seq(0, .5, .1), 1:8,
               'data_derived/5_model/digitized_C.csv')
