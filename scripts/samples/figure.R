#!/usr/bin/env Rscript
# Two still pictures of the page of several genomes, drawn from the page's own data by code the page does not use.
#
#   Rscript scripts/samples/figure.R docs/genomes
#
# Reads meta.json and the columns build.py wrote to that folder, counts again what the page counts
# (bases in arrays by square of the map, and how often the array at a place has another length, family by family),
# and writes into the same folder:
#
#   genomes_map.png        the map of T2T-CHM13 once for each genome: grey where the genome has as much as T2T-CHM13,
#                          blue where it has less, red where it has more
#   genomes_families.png   families down, genomes across: the share of T2T-CHM13's arrays whose array in that genome
#                          has another length
#
# Both carry their key inside the picture. Needs R with jsonlite and ragg.

suppressPackageStartupMessages({
  library(jsonlite)
  library(ragg)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript figure.R docs/genomes")
folder <- args[1]
meta <- fromJSON(file.path(folder, "meta.json"), simplifyVector = FALSE)
column <- function(name) {
  kind <- meta$columns[[name]]
  con <- gzfile(file.path(folder, paste0(name, ".bin")), "rb")
  on.exit(close(con))
  n <- 5e7
  switch(kind,
         u8 = readBin(con, "integer", n, size = 1, signed = FALSE),
         u16 = readBin(con, "integer", n, size = 2, signed = FALSE),
         i16 = readBin(con, "integer", n, size = 2, signed = TRUE),
         u32 = readBin(con, "numeric", 0),      # see below
         i32 = readBin(con, "integer", n, size = 4),
         f32 = readBin(con, "numeric", n, size = 4))
}
u32 <- function(name) {                         # R has no unsigned 32-bit whole number: read the bytes and put them together
  con <- gzfile(file.path(folder, paste0(name, ".bin")), "rb")
  on.exit(close(con))
  raw <- readBin(con, "raw", 4e8)
  m <- matrix(as.numeric(raw), nrow = 4)
  m[1, ] + 256 * m[2, ] + 65536 * m[3, ] + 16777216 * m[4, ]
}

genomes <- meta$genomes
G <- length(genomes)
cx <- meta$cellsX
cy <- meta$cellsY
ncell <- cx * cy
t_unit <- u32("t_unit") + 1
t_bp <- u32("t_bp")
t_period <- column("t_period")
ucell <- u32("ucell") + 1
ufam <- column("ufam")
tcell <- ucell[t_unit]
tfam <- ufam[t_unit]
n <- length(t_bp)
label <- vapply(genomes, function(g) g$label, "")
role <- vapply(genomes, function(g) g$role, "")
from <- vapply(genomes, function(g) g$population, "")

sum_by <- function(key, weight, size) {
  out <- numeric(size)
  s <- rowsum(weight, key)
  out[as.integer(rownames(s))] <- s[, 1]
  out
}
cell_t <- sum_by(tcell, t_bp, ncell)
per <- vector("list", G)
for (g in seq_len(G)[-1]) {
  d <- column(paste0("d", g - 1))
  k <- bitwAnd(column(paste0("k", g - 1)), 7L)      # the kind; one more bit says the partner lies in a stretch turned round
  far <- column(paste0("far", g - 1))
  delta <- as.numeric(d)
  if (length(far)) {
    h <- length(far) / 2
    delta[far[seq_len(h)] + 1] <- far[h + seq_len(h)]
  }
  paired <- k >= 2
  xu <- u32(paste0("x", g - 1, "u")) + 1
  xb <- u32(paste0("x", g - 1, "b"))
  per[[g]] <- list(
    cell = sum_by(tcell[paired], t_bp[paired] + delta[paired], ncell) + (if (length(xu)) sum_by(ucell[xu], xb, ncell) else 0),
    pairs = sum_by(tfam[paired] + 1, rep(1, sum(paired)), length(meta$families)),
    differ = sum_by(tfam[paired & delta != 0] + 1, rep(1, sum(paired & delta != 0)), length(meta$families)))
}

# what was counted here, for check.py to set beside the other counts
recount <- data.frame(genome = label[-1],
                      pairs = vapply(per[-1], function(p) sum(p$pairs), 0),
                      differ = vapply(per[-1], function(p) sum(p$differ), 0))
write.table(recount, file.path(folder, "genomes_recount.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- colours: the page's own, light look
less <- c("#efefef", "#b6d5f8", "#6aabf1", "#257de0", "#0f4a96")
more <- c("#efefef", "#f6c3be", "#ea8780", "#d04947", "#892223")
seqr <- c("#e4effc", "#9dc8f7", "#519ced", "#2370cd", "#0e3d7e")
same <- "#d9d9d9"
ink <- "#191919"
ink2 <- "#666666"
ramp <- function(stops) { f <- colorRamp(stops); function(t) { m <- f(pmin(1, pmax(0, t))); rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255) } }
c_less <- ramp(less); c_more <- ramp(more); c_seq <- ramp(seqr)
floor_at <- meta$shown$amountFloor$cell
reach <- meta$shown$smooth
# a square with the squares within reach of it, added up: what the page colours a square by
around <- function(v) {
  m <- matrix(v, nrow = cy, ncol = cx, byrow = TRUE)
  out <- matrix(0, nrow = cy, ncol = cx)
  for (dy in -reach:reach) for (dx in -reach:reach) {
    ys <- max(1, 1 + dy):min(cy, cy + dy); xs <- max(1, 1 + dx):min(cx, cx + dx)
    out[ys - dy, xs - dx] <- out[ys - dy, xs - dx] + m[ys, xs]
  }
  as.vector(t(out))
}
two_sided <- function(v) ifelse(abs(v) <= floor_at, same, ifelse(v < 0, c_less(-v), c_more(v)))
strength <- function(w) pmax(0.16, pmin(1, 0.16 + 0.84 * (log10(w + 1) - 2) / 3.5))

panel <- function(colour, alpha, title, sub) {
  show <- !is.na(colour)
  img <- matrix(NA_character_, nrow = cy, ncol = cx)
  rgba <- col2rgb(colour[show])
  img[t(matrix(show, nrow = cx, ncol = cy))] <- NA
  filled <- rgb(rgba[1, ], rgba[2, ], rgba[3, ], alpha[show] * 255, maxColorValue = 255)
  full <- rep("#FFFFFF00", ncell)
  full[show] <- filled
  img <- matrix(full, nrow = cy, ncol = cx, byrow = TRUE)
  plot.new()
  plot.window(c(0, cx), c(0, cy), asp = 1, xaxs = "i", yaxs = "i")
  rasterImage(as.raster(img), 0, 0, cx, cy, interpolate = FALSE)
  box(col = "#e7e7e7")
  mtext(title, side = 3, line = 1.15, adj = 0, cex = 0.82, font = 2, col = ink)
  mtext(sub, side = 3, line = 0.2, adj = 0, cex = 0.62, col = ink2)
}

# ---------------------------------------------------------------- the map, once for each genome
cols <- min(4, G)
rows <- ceiling((G + 1) / cols)
agg_png(file.path(folder, "genomes_map.png"), width = 2400, height = round(2400 / cols * (cy / cx + 0.2) * rows), res = 200, background = "white")
par(mfrow = c(rows, cols), mar = c(0.4, 0.5, 2.6, 0.5), oma = c(0, 0.4, 2.6, 0.4), family = "sans")
show0 <- cell_t > 0
colour <- rep(NA_character_, ncell); colour[show0] <- c_seq(log10(cell_t[show0] + 1) / 6.5)
panel(colour, strength(cell_t), label[1], sprintf("%s: the darker, the more bases in arrays", from[1]))
for (g in seq_len(G)[-1]) {
  s <- per[[g]]$cell
  shown <- (cell_t + s) > 0
  v <- log2((around(s) + 1) / (around(cell_t) + 1))
  colour <- rep(NA_character_, ncell); colour[shown] <- two_sided(v[shown])
  panel(colour, strength(pmax(cell_t, s)), label[g], paste0(if (role[g] == "control") "control: " else "", from[g]))
}
# the key, in a panel of its own
plot.new(); plot.window(c(0, 1), c(0, 1))
xs <- seq(0.06, 0.94, length.out = 200)
rect(xs[-200], 0.62, xs[-1] + 0.002, 0.72, col = two_sided(seq(-1, 1, length.out = 199)), border = NA)
text(c(0.06, 0.5, 0.94), 0.55, c("half as much", "the same", "twice as much"), adj = c(0.5, 1), cex = 0.78, col = ink2)
text(0.06, 0.86, "Bases in arrays, beside T2T-CHM13's", adj = 0, cex = 0.9, font = 2, col = ink)
rect(0.06, 0.26, 0.10, 0.34, col = same, border = NA)
text(0.12, 0.30, sub("^grey: ", "", meta$shown$floorNote$amount), adj = 0, cex = 0.7, col = ink2)
text(0.06, 0.16, "One square holds the units that lie there on the map and is coloured by", adj = 0, cex = 0.7, col = ink2)
text(0.06, 0.08, "itself and its neighbours; the fainter it is, the fewer bases it holds.", adj = 0, cex = 0.7, col = ink2)
mtext("The tandem repeats of each genome on the map of T2T-CHM13", outer = TRUE, side = 3, line = 0.9, adj = 0, cex = 1.05, font = 2, col = ink)
invisible(dev.off())

# ---------------------------------------------------------------- families down, genomes across
people <- which(role != "stage")
pairs <- sapply(people, function(g) per[[g]]$pairs)
differ <- sapply(people, function(g) per[[g]]$differ)
if (is.null(dim(pairs))) { pairs <- matrix(pairs, ncol = length(people)); differ <- matrix(differ, ncol = length(people)) }
arrays_t <- tabulate(tfam + 1, length(meta$families))
keep <- which(arrays_t >= 300 & seq_along(arrays_t) > 1)
keep <- keep[rowSums(pairs[keep, role[people] == "genome", drop = FALSE]) >= 200]
share <- differ[keep, , drop = FALSE] / pmax(1, pairs[keep, , drop = FALSE])
order_by <- order(-rowMeans(share[, role[people] == "genome", drop = FALSE]))
keep <- keep[order_by]; share <- share[order_by, , drop = FALSE]
names_f <- vapply(keep, function(f) { l <- meta$familyLabels[[f]]; if (is.null(l) || l == "") meta$families[[f]] else l }, "")
names_f <- ifelse(nchar(names_f) > 34, paste0(substr(names_f, 1, 33), "\u2026"), names_f)
nf <- length(keep); ng <- length(people)
top_px <- 560
agg_png(file.path(folder, "genomes_families.png"), width = 1500 + 90 * ng, height = top_px + 46 * nf + 40, res = 200, background = "white")
par(mai = c(0.2, 2.5, top_px / 200, 0.75), family = "sans", xpd = NA)
plot.new(); plot.window(c(0, ng), c(nf, 0), xaxs = "i", yaxs = "i")
for (j in seq_len(ng)) {
  rect(j - 1 + 0.06, seq_len(nf) - 1 + 0.08, j - 0.06, seq_len(nf) - 0.08, col = c_seq(share[, j]), border = NA)
}
text(-0.15, seq_len(nf) - 0.5, names_f, adj = 1, cex = 0.72, col = ink)
text(seq_len(ng) - 0.6, -0.3, paste0(label[people], ifelse(role[people] == "control", " (control)", "")), srt = 50, adj = 0, cex = 0.72, col = ink)
text(ng + 0.15, seq_len(nf) - 0.5, sprintf("%.0f%%", 100 * rowMeans(share[, role[people] == "genome", drop = FALSE])), adj = 0, cex = 0.66, col = ink2)
ux <- function(v) grconvertX(v, "ndc", "user")
uy <- function(v) grconvertY(v, "ndc", "user")
text(ux(0.02), uy(1 - 60 / (top_px + 46 * nf + 40)), "How often the array at a place has another length than in T2T-CHM13", adj = 0, cex = 0.95, font = 2, col = ink)
ks <- seq(0, 1, length.out = 120)
kx <- ux(0.02) + (ux(0.34) - ux(0.02)) * ks
ky <- uy(1 - c(150, 118) / (top_px + 46 * nf + 40))
rect(kx[-120], ky[1], kx[-1] + (kx[2] - kx[1]) * 0.3, ky[2], col = c_seq(ks[-120]), border = NA)
text(c(kx[1], kx[120]), uy(1 - 190 / (top_px + 46 * nf + 40)), c("none of them", "all of them"), adj = c(0, 0.5), cex = 0.7, col = ink2, pos = c(4, 2), offset = 0)
text(ux(0.02), uy(1 - 250 / (top_px + 46 * nf + 40)), "One row is a family of the map, one column a genome. At the right: all haplotypes of people together.", adj = 0, cex = 0.7, col = ink2)
invisible(dev.off())
cat("written:", file.path(folder, "genomes_map.png"), "and", file.path(folder, "genomes_families.png"), "\n")
