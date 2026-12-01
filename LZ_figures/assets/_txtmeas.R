.libPaths(c("~/AppData/Local/R/win-library/4.6", .libPaths()))
library(magick)
meas <- function(file, xr, yr, tag, thr=160) {
  i <- image_read(file.path("assets", file))
  d <- image_data(i, "rgb")
  to_i <- function(m) { v <- strtoi(m,16L); dim(v) <- dim(m); v }
  r <- to_i(d[1,,]); g <- to_i(d[2,,]); b <- to_i(d[3,,])
  dk <- (r < thr & g < thr & b < thr)
  sub <- dk[xr[1]:xr[2], yr[1]:yr[2]]
  ys <- which(colSums(sub) > 0) + yr[1] - 1
  xs <- which(rowSums(sub) > 0) + xr[1] - 1
  cat(tag, "-> y:", min(ys), "-", max(ys), " h=", max(ys)-min(ys),
      "  x:", min(xs), "-", max(xs), "\n", sep="")
}
meas("schematic_A_trimmed.png", c(10,400),   c(300,447), "A 'donor'")
meas("schematic_A_trimmed.png", c(400,760),  c(80,200),  "A '50%'")
meas("schematic fig210B.png",   c(0,300),    c(120,314), "B 'donor'")
meas("schematic fig210B.png",   c(140,400),  c(0,130),   "B '10%'")
# B image content bbox overall
i <- image_read("assets/schematic fig210B.png"); d <- image_data(i,"rgb")
to_i <- function(m) { v <- strtoi(m,16L); dim(v) <- dim(m); v }
nw <- to_i(d[1,,]) < 245 | to_i(d[2,,]) < 245 | to_i(d[3,,]) < 245
cat("B content x:", range(which(rowSums(nw)>0)), " y:", range(which(colSums(nw)>0)), "\n")
i <- image_read("assets/schematic_A_trimmed.png"); d <- image_data(i,"rgb")
nw <- to_i(d[1,,]) < 245 | to_i(d[2,,]) < 245 | to_i(d[3,,]) < 245
cat("A content x:", range(which(rowSums(nw)>0)), " y:", range(which(colSums(nw)>0)), "\n")
