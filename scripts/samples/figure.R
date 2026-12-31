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
# the chromosome of each array of T2T-CHM13, to leave out those a genome has none of (a maternal haplotype has no chrY)
tchr <- integer(n)
for (k in seq_along(meta$chroms)) {
  c0 <- meta$chroms[[k]]
  if (c0$count > 0) tchr[c0$first + seq_len(c0$count)] <- k
}
chrom_names <- vapply(meta$chroms, function(c0) c0$name, "")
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
  there <- !(chrom_names[tchr] %in% unlist(genomes[[g]]$lacks))
  per[[g]] <- list(
    cell = sum_by(tcell[paired], t_bp[paired] + delta[paired], ncell) + (if (length(xu)) sum_by(ucell[xu], xb, ncell) else 0),
    beside = sum_by(tcell[there], t_bp[there], ncell),          # what this genome is set beside: T2T-CHM13 on the chromosomes it has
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
seqr <- c("#f2eaf9", "#d4b6eb", "#b37ed9", "#8e51b7", "#53286e")          # a share has no direction: purple, as on the page
stage <- c("#f1f1f1", "#b9b9b9", "#666666")
same <- "#d9d9d9"
ink <- "#191919"
ink2 <- "#666666"
ramp <- function(stops) { f <- colorRamp(stops); function(t) { m <- f(pmin(1, pmax(0, t))); rgb(m[, 1], m[, 2], m[, 3], maxColorValue = 255) } }
c_less <- ramp(less); c_more <- ramp(more); c_seq <- ramp(seqr); c_stage <- ramp(stage)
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
hot <- 0.7                          # a square that differs is drawn at least this strongly, as on the page

panel <- function(colour, alpha, title, sub) {
  show <- !is.na(colour)
  rgba <- col2rgb(colour[show])
  full <- rep("#FFFFFF00", ncell)
  full[show] <- rgb(rgba[1, ], rgba[2, ], rgba[3, ], alpha[show] * 255, maxColorValue = 255)
  img <- matrix(full, nrow = cy, ncol = cx, byrow = TRUE)
  plot.new()
  plot.window(c(0, cx), c(0, cy), asp = 1, xaxs = "i", yaxs = "i")
  rasterImage(as.raster(img), 0, 0, cx, cy, interpolate = FALSE)
  box(col = "#e7e7e7")
  mtext(title, side = 3, line = 1.0, adj = 0, cex = 0.74, font = 2, col = ink)
  mtext(sub, side = 3, line = 0.15, adj = 0, cex = 0.56, col = ink2)
}
short <- function(text, most) ifelse(nchar(text) > most, paste0(substr(text, 1, most - 1), "\u2026"), text)

# ---------------------------------------------------------------- the map, once for each genome
# two rows as on the page: T2T-CHM13 with the control that sets the grey under it, then a column for each person with the
# maternal haplotype above the paternal one, then the other controls. A genome of the table that is not on the page keeps its place.
entries <- lapply(seq_len(G), function(g) list(g = g, role = role[g], person = genomes[[g]]$person, hap = genomes[[g]]$haplotype,
                                              floor = identical(genomes[[g]]$floor, "yes"), row = genomes[[g]]$row, label = label[g]))
for (x in meta$notThere) entries[[length(entries) + 1]] <- list(g = NA, role = x$role, person = x$person, hap = x$haplotype, floor = identical(x$floor, "yes"), row = x$row, label = x$label)
entries <- entries[order(vapply(entries, function(e) e$row, 0))]
slot <- matrix(0L, nrow = 2, ncol = length(entries) + 1)
columns <- character(0)
column_of <- function(key) { if (!(key %in% columns)) columns <<- c(columns, key); match(key, columns) }
placed <- rep(FALSE, length(entries))
for (k in seq_along(entries)) if (entries[[k]]$role == "stage") { slot[1, column_of("stage")] <- k; placed[k] <- TRUE }
for (k in seq_along(entries)) if (entries[[k]]$role == "control" && entries[[k]]$floor && slot[2, 1] == 0) { slot[2, 1] <- k; placed[k] <- TRUE }
for (k in seq_along(entries)) if (entries[[k]]$role == "genome") {
  cc <- column_of(paste("person", entries[[k]]$person)); want <- if (grepl("^pat", entries[[k]]$hap)) 2 else 1
  if (slot[want, cc] != 0) want <- 3 - want
  slot[want, cc] <- k; placed[k] <- TRUE
}
cc <- length(columns) + 1; rr <- 1
for (k in seq_along(entries)) if (!placed[k]) { slot[rr, cc] <- k; if (rr == 2) { cc <- cc + 1; rr <- 1 } else rr <- 2 }
slot <- slot[, colSums(slot) > 0, drop = FALSE]
cols <- ncol(slot)
shown_order <- slot[slot > 0]                       # the order the panels are drawn in: down each column
panel_no <- slot; panel_no[slot > 0] <- seq_along(shown_order)
wide <- 400 * cols + 60
agg_png(file.path(folder, "genomes_map.png"), width = wide, height = 2 * 300 + 250, res = 150, background = "white")
layout(rbind(panel_no, rep(length(shown_order) + 1, cols)), heights = c(300, 300, 170))
par(mar = c(0.3, 0.4, 2.4, 0.4), oma = c(0, 0.3, 2.4, 0.3), family = "sans")
for (k in shown_order) {
  g <- entries[[k]]$g
  if (is.na(g)) {                                   # in the table, not on the page: its place is kept and says so
    plot.new(); plot.window(c(0, cx), c(0, cy), asp = 1, xaxs = "i", yaxs = "i")
    box(col = "#e7e7e7", lty = 2)
    mtext(entries[[k]]$label, side = 3, line = 1.0, adj = 0, cex = 0.74, font = 2, col = ink)
    text(cx / 2, cy / 2, "not on the page:\nits arrays could not be read to the end", cex = 0.9, col = ink2)
    next
  }
  if (g == 1) {
    show0 <- cell_t > 0
    colour <- rep(NA_character_, ncell); colour[show0] <- c_stage(log10(cell_t[show0] + 1) / 6.5)
    panel(colour, 0.35 + 0.65 * pmin(1, log10(cell_t + 1) / 6.5), label[1], "the map itself: the darker, the more bases in arrays")
    next
  }
  s <- per[[g]]$cell
  base <- per[[g]]$beside
  # as on the page: where nearly all T2T-CHM13 has is on a chromosome this genome has none of, the rest is not set beside it
  shown <- pmax(base, s) > 0 & (cell_t - base) <= 0.9 * cell_t
  v <- log2((around(s) + 1) / (around(base) + 1))
  colour <- rep(NA_character_, ncell); colour[shown] <- two_sided(v[shown])
  alpha <- strength(pmax(base, s))
  alpha[shown & colour != same & !is.na(colour)] <- pmax(hot, alpha[shown & colour != same & !is.na(colour)])
  panel(colour, alpha, label[g], short(paste0(if (role[g] == "control") "control: " else "", from[g]), 58))
}
# the key, under the maps
par(mar = c(0, 0.4, 0, 0.4))
plot.new(); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
xs <- seq(0.0, 0.22, length.out = 200)
rect(xs[-200], 0.52, xs[-1] + 0.0006, 0.72, col = two_sided(seq(-1, 1, length.out = 199)), border = NA)
text(0.0, 0.40, "half as much", adj = c(0, 1), cex = 0.95, col = ink2)
text(0.11, 0.40, "the same", adj = c(0.5, 1), cex = 0.95, col = ink2)
text(0.22, 0.40, "twice as much", adj = c(1, 1), cex = 0.95, col = ink2)
text(0.0, 0.88, "The lengths of a genome's arrays, added up, beside T2T-CHM13's", adj = 0, cex = 1.05, font = 2, col = ink)
rect(0.27, 0.56, 0.282, 0.70, col = same, border = NA)
text(0.288, 0.63, sub("^grey: ", "", meta$shown$floorNote$amount), adj = 0, cex = 0.9, col = ink2)
text(0.27, 0.36, "One square holds the units that lie there on the map of T2T-CHM13 and is coloured by itself and its neighbours;", adj = 0, cex = 0.9, col = ink2)
text(0.27, 0.18, "a grey square is the fainter the fewer bases it holds. A haplotype is set beside the chromosomes it has: none has both chrX and chrY.", adj = 0, cex = 0.9, col = ink2)
mtext("The tandem repeats of each genome on the map of T2T-CHM13", outer = TRUE, side = 3, line = 0.8, adj = 0, cex = 1.0, font = 2, col = ink)
invisible(dev.off())

# ---------------------------------------------------------------- families down, genomes across
# the people first, then the controls, a little apart
made_here <- vapply(genomes, function(g) identical(g$terms, "made here"), TRUE)
people <- c(which(role == "genome"), which(role == "control" & !made_here), which(role == "control" & made_here))      # the controls as on the page: another assembly first
is_person <- role[people] == "genome"
pairs <- sapply(people, function(g) per[[g]]$pairs)
differ <- sapply(people, function(g) per[[g]]$differ)
if (is.null(dim(pairs))) { pairs <- matrix(pairs, ncol = length(people)); differ <- matrix(differ, ncol = length(people)) }
arrays_t <- tabulate(tfam + 1, length(meta$families))
keep <- which(arrays_t >= 300 & seq_along(arrays_t) > 1)
keep <- keep[rowSums(pairs[keep, is_person, drop = FALSE]) >= 200 * sum(is_person)]
share <- differ[keep, , drop = FALSE] / pmax(1, pairs[keep, , drop = FALSE])
share[pairs[keep, , drop = FALSE] < 50] <- NA          # a genome with under 50 pairs in a family is left blank there: too few to say
# all haplotypes of people together: of all their pairs in the family, the share that differ
together <- rowSums(differ[keep, is_person, drop = FALSE]) / pmax(1, rowSums(pairs[keep, is_person, drop = FALSE]))
order_by <- order(-together)
keep <- keep[order_by]; share <- share[order_by, , drop = FALSE]; together <- together[order_by]
names_f <- vapply(keep, function(f) { l <- meta$familyLabels[[f]]; if (is.null(l) || l == "") meta$families[[f]] else l }, "")
names_f <- short(names_f, 34)
nf <- length(keep); ng <- length(people)
at <- seq_len(ng) + ifelse(is_person, 0, 0.5)          # where each column stands: the controls half a column further on
top_px <- 520
high <- top_px + 40 * nf + 40
agg_png(file.path(folder, "genomes_families.png"), width = 1250 + 78 * ng + 150, height = high, res = 200, background = "white")
par(mai = c(0.2, 2.75, top_px / 200, 1.45), family = "sans", xpd = NA)
plot.new(); plot.window(c(0, max(at)), c(nf, 0), xaxs = "i", yaxs = "i")
for (j in seq_len(ng)) {
  has <- !is.na(share[, j])
  rect(at[j] - 1 + 0.06, (seq_len(nf) - 1 + 0.08)[has], at[j] - 0.06, (seq_len(nf) - 0.08)[has], col = c_seq(share[has, j]), border = NA)
}
text(-0.15, seq_len(nf) - 0.5, names_f, adj = 1, cex = 0.7, col = ink)
# a control is T2T-CHM13 again: its column says "control" and what was done to it
text(at - 0.6, -0.3, ifelse(is_person, label[people], paste0("control: ", sub("^CHM13,? ", "", label[people]))), srt = 50, adj = 0, cex = 0.7, col = ink)
text(max(at) + 0.15, seq_len(nf) - 0.5, sprintf("%.0f%%", 100 * together), adj = 0, cex = 0.64, col = ink2)
ux <- function(v) grconvertX(v, "ndc", "user")
uy <- function(v) grconvertY(v, "ndc", "user")
text(ux(0.02), uy(1 - 56 / high), "How often the array at a place has another length than in T2T-CHM13", adj = 0, cex = 0.92, font = 2, col = ink)
ks <- seq(0, 1, length.out = 120)
kx <- ux(0.02) + (ux(0.34) - ux(0.02)) * ks
ky <- uy(1 - c(140, 110) / high)
rect(kx[-120], ky[1], kx[-1] + (kx[2] - kx[1]) * 0.3, ky[2], col = c_seq(ks[-120]), border = NA)
text(c(kx[1], kx[120]), uy(1 - 176 / high), c("none of them", "all of them"), adj = c(0, 0.5), cex = 0.68, col = ink2, pos = c(4, 2), offset = 0)
text(ux(0.02), uy(1 - 228 / high), "One row is a family of the map, one column a genome; a control is the same genome as T2T-CHM13, read or assembled again.", adj = 0, cex = 0.66, col = ink2)
text(ux(0.02), uy(1 - 266 / high), "At the right: all haplotypes of people together. Blank: under 50 pairs, as for a family of chrY in a haplotype that has none.", adj = 0, cex = 0.66, col = ink2)
invisible(dev.off())
cat("written:", file.path(folder, "genomes_map.png"), "and", file.path(folder, "genomes_families.png"), "\n")
