#!/usr/bin/env Rscript
# Five still pictures of the map of repeats, for reading without the page.
#
#   Rscript scripts/map/figure.R WORK OUT_FOLDER hs1.chrom.sizes.txt
#
# Reads WORK/map.arrays.tsv and WORK/map.labels.tsv, which page.py writes, WORK/long.tsv (long.py) and
# WORK/elements.json (elements.py), and the colours of a unit's length from map.css beside this script. Writes to OUT_FOLDER:
#   map_units.png     every distinct unit, one mark each, units that read alike together, coloured by unit length, families named
#   map_tracks.png    the same map eight times, each with the units of the arrays one RepeatMasker kind covers picked out
#   map_views.png     three families picked out in three views: which units are alike, array build, place in the genome
#   map_long.png      every array by unit length and copies, with the repeats whose unit is over 2,000 bases as rings
#   map_elements.png  where arrays lie along the transposable elements that most often hold one
# The colours: a unit's length runs over five stops from blue to crimson, as on the page; one blue from light to dark
# is for a count; and at most three hues with grey are for what is picked out.
# Needs R with data.table, jsonlite and ragg.

suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript figure.R WORK OUT_FOLDER CHROM_SIZES")
work <- args[1]; out <- args[2]
sizes <- fread(args[3], header = FALSE, col.names = c("name", "size"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)

d <- fread(file.path(work, "map.arrays.tsv"), sep = "\t", quote = "")
lab <- fread(file.path(work, "map.labels.tsv"), sep = "\t", quote = "")
ink <- "#191919"; ink2 <- "#666666"; grid <- "#e7e7e7"; mute <- "#cfcfcf"
hue <- c("#257de0", "#f47230", "#00b894")
blues <- colorRampPalette(c("#9dc8f7", "#0e3d7e"))(100)   # for a count: the more, the darker
# a unit's length, as the page colours it on a light screen: the five stops are read from the page's own stylesheet, beside this script
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
css <- grep("--ramp-1:", readLines(file.path(here, "map.css")), value = TRUE)[1]      # the first such line is the light screen's
stops <- sub(".*: ", "", regmatches(css, gregexpr("--ramp-[1-5]: #[0-9a-fA-F]{6}", css))[[1]])
if (length(stops) != 5) stop("map.css does not give five stops of the ramp")
ramp <- colorRampPalette(stops, space = "rgb")(101)       # straight lines between the stops, which stand at equal steps
place <- function(v) pmin(1, pmax(0, log10(v) / 4))        # where a length stands on that scale, 0 to 1: a stop for every tenfold step from 1 base, so the fifth would be 10,000 bases
written <- c(1, 10, 100, 1000, 2000)                       # the lengths the key writes: four stops, and the longest unit, a third of a step past the fourth
num <- function(v) format(v, big.mark = ",", trim = TRUE)

# the first map has one mark for each distinct unit, a little larger the more arrays have that unit
units <- d[, .(x = map_x[1], y = map_y[1], n = .N, period = period[1]), by = unit]
mark <- function(n) 0.16 + 0.26 * log10(n)                # the size of a mark; a unit of one array is a single pixel
marks <- function(x, y, n, col, alpha = 0.8) {            # col: one colour, or one for each unit
  col <- rep_len(col, length(n))
  lone <- n == 1
  points(x[lone], y[lone], pch = ".", col = adjustcolor(col[lone], 0.55))
  many <- which(!lone); many <- many[order(n[many])]
  points(x[many], y[many], pch = 16, cex = mark(n[many]), col = adjustcolor(col[many], alpha))
}
in_units <- function(rows) d[rows, .(x = map_x[1], y = map_y[1], n = .N), by = unit]      # some arrays, as marks: one for each of their units

box <- c(range(d$map_x), range(d$map_y))
pad <- 0.02 * (box[2] - box[1])
xlim <- c(box[1] - pad, box[2] + pad); ylim <- c(box[4] + pad, box[3] - pad)      # the page counts y downwards
aspect <- (xlim[2] - xlim[1]) / (ylim[1] - ylim[2])

halo <- function(x, y, text, cex = 0.66, font = 1, adj = c(0.5, 0.5)) {      # plain weight: in bold at this size the dot of an i runs into its stem
  for (a in seq(0, 2 * pi, length.out = 13)[-1])
    text(x + 0.0022 * cos(a) * (xlim[2] - xlim[1]), y + 0.0022 * sin(a) * (ylim[1] - ylim[2]) * aspect, text, cex = cex, font = font, col = "white", adj = adj)
  text(x, y, text, cex = cex, font = font, col = ink, adj = adj)
}
frame <- function(main = NULL) {
  plot(NA, xlim = xlim, ylim = ylim, xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "", asp = NA)
  if (!is.null(main)) title(main = main, adj = 0, cex.main = 0.95, font.main = 2, col.main = ink, line = 0.5)
}

# ---------------------------------------------------------------- 1: the map of units
ragg::agg_png(file.path(out, "map_units.png"), width = 2400, height = round(2400 / aspect) + 230, res = 200)
par(mar = c(2.6, 0.4, 2.6, 0.4), bg = "white")
frame()
shade <- ramp[1 + round(100 * place(units$period))]
marks(units$x, units$y, units$n, shade)
title(main = sprintf("Every distinct unit of the tandem repeat arrays of T2T-CHM13, units that read alike together (%s units of %s arrays)", num(nrow(units)), num(nrow(d))),
      adj = 0, cex.main = 0.95, col.main = ink, line = 1.4)
mtext("One mark per distinct unit, a little larger the more arrays have that unit. The twelve units with most arrays are outlined and named with their count; a name without a count is a family, tied to its place by a short line. Units that read alike lie together; distances between islands mean nothing.",
      side = 3, adj = 0, line = 0.35, cex = 0.53, col = ink2)
placed <- list()
fits <- function(b) !any(vapply(placed, function(p) b[1] < p[3] && b[3] > p[1] && b[2] < p[4] && b[4] > p[2], TRUE))
h <- abs(strheight("A", cex = 0.66)) * 2.4
named <- lab[kind == "unit"]
ring <- 0.0042 * (xlim[2] - xlim[1])                        # no label goes over the mark of a named unit
for (i in seq_len(nrow(named))) placed[[length(placed) + 1]] <- c(named$map_x[i] - ring, named$map_y[i] - ring * aspect, named$map_x[i] + ring, named$map_y[i] + ring * aspect)
fam <- lab[kind == "family" & !(label %in% named$label) & arrays >= 50]    # a family called after a unit that is named here is not named a second time, and one of a few arrays is not named
spot <- 0.003 * (xlim[2] - xlim[1])                         # nor over the place of a family: the line from a family's name has to end where it can be seen
for (i in seq_len(nrow(fam))) placed[[length(placed) + 1]] <- c(fam$map_x[i] - spot, fam$map_y[i] - spot, fam$map_x[i] + spot, fam$map_y[i] + spot)
for (i in seq_len(nrow(named))) {                          # the units with most arrays, each beside its mark where there is room, and tied to it by a line
  text_i <- sprintf("%s · %s", named$label[i], num(named$arrays[i]))
  w <- abs(strwidth(text_i, cex = 0.6)) * 1.1; gap <- 0.0045 * (xlim[2] - xlim[1]) * (1 + mark(named$arrays[i]))
  ways <- list(c(gap + w / 2, 0), c(-gap - w / 2, 0), c(0, -gap * aspect - h / 2), c(0, gap * aspect + h / 2))
  for (far in c(2.5, 4)) for (sx in c(1, -1)) for (sy in c(-1, 1)) ways[[length(ways) + 1]] <- c(sx * (far * gap + w / 2), sy * far * gap * aspect)
  for (to in ways) {
    x <- named$map_x[i] + to[1]; y <- named$map_y[i] + to[2]
    b <- c(x - w / 2, y - h / 2, x + w / 2, y + h / 2)
    if (b[1] < xlim[1] || b[3] > xlim[2] || !fits(b)) next
    placed[[length(placed) + 1]] <- b
    segments(named$map_x[i], named$map_y[i], x - sign(to[1]) * w / 2.2, y - (to[1] == 0) * sign(to[2]) * h / 2.6, lwd = 0.7, col = ink)
    points(named$map_x[i], named$map_y[i], pch = 1, cex = mark(named$arrays[i]) + 0.14, lwd = 1.1, col = ink)
    halo(x, y, text_i, cex = 0.6)
    break
  }
}
up <- 0.022 * (ylim[1] - ylim[2])
for (i in seq_len(nrow(fam))) {                            # in the order of the page: the families that a connection names, then the others by their arrays
  w <- abs(strwidth(fam$label[i], cex = 0.66, font = 1)) * 1.1
  beside <- 0.006 * (xlim[2] - xlim[1]) + w / 2
  for (to in list(c(0, -up), c(beside, 0), c(-beside, 0), c(0, up))) {      # above, right, left, below, as on the page
    x <- min(max(fam$map_x[i] + to[1], xlim[1] + w / 2), xlim[2] - w / 2); y <- fam$map_y[i] + to[2]
    b <- c(x - w / 2, y - h / 2, x + w / 2, y + h / 2)
    if (!fits(b)) next
    placed[[length(placed) + 1]] <- b
    if (to[1] == 0) segments(fam$map_x[i], fam$map_y[i], min(max(fam$map_x[i], x - w / 2.4), x + w / 2.4), y - sign(to[2]) * h / 2.8, lwd = 0.7, col = ink)      # from its place to its name
    else segments(fam$map_x[i], fam$map_y[i], x - sign(to[1]) * w / 2.2, y, lwd = 0.7, col = ink)
    halo(x, y, fam$label[i])
    break
  }
}
u <- par("usr"); tall <- u[3] - u[4]                      # y runs downwards: u[3] is the bottom edge
bx <- u[1] + 0.012 * (u[2] - u[1]); by <- u[3] - 0.035 * tall
# the key, as the page writes it: a stretch of the colours for every tenfold step with its ends written, and a short one from 1,000 bases to the longest unit
kx <- bx; pad <- 0.004 * (u[2] - u[1]); step <- 0.04 * (u[2] - u[1])
write <- function(s) { text(kx, by - 0.006 * tall, s, adj = 0, cex = 0.6, col = ink2); kx <<- kx + abs(strwidth(s, cex = 0.6)) + pad }
write("colour: unit length ")
for (k in 1:4) {
  write(num(written[k]))
  a <- place(written[k]); b <- place(written[k + 1]); w <- step * (b - a) / 0.25; n <- 24
  rect(kx + w * (0:(n - 1)) / n, by, kx + w * (1:n) / n, by - 0.012 * tall, col = ramp[1 + round(100 * (a + (b - a) * (0:(n - 1) + 0.5) / n))], border = NA)
  kx <- kx + w + pad
}
write(paste(num(written[5]), "bases"))
kx <- bx; ky <- by + 0.02 * tall                           # below the ramp: what a mark is, and how its size goes
text(kx, ky, "one mark, one unit · arrays that have it:", adj = 0, cex = 0.6, col = ink2)
kx <- kx + abs(strwidth("one mark, one unit · arrays that have it:", cex = 0.6)) + 0.012 * (u[2] - u[1])
for (n in c(1, 100, 10000)) {
  if (n == 1) points(kx, ky, pch = 15, cex = 0.12, col = ink) else points(kx, ky, pch = 16, cex = mark(n), col = ink)
  text(kx + 0.008 * (u[2] - u[1]), ky, num(n), adj = 0, cex = 0.6, col = ink2)
  kx <- kx + 0.008 * (u[2] - u[1]) + abs(strwidth(num(n), cex = 0.6)) + 0.016 * (u[2] - u[1])
}
text(kx, ky, "· outlined: the twelve units that are named", adj = 0, cex = 0.6, col = ink2)
invisible(dev.off())

# ---------------------------------------------------------------- 2: the same map, one kind of RepeatMasker annotation at a time
kinds <- d[, .N, by = repeatmasker_kind][order(-N)]
show <- head(kinds$repeatmasker_kind, 8)
ragg::agg_png(file.path(out, "map_tracks.png"), width = 2400, height = round(2 * (600 / aspect + 95)) + 150, res = 200)
par(mfrow = c(2, 4), mar = c(0.3, 0.3, 1.5, 0.3), oma = c(0, 0, 3.2, 0), bg = "white")
set.seed(7)                                                   # the same arrays in grey on every run
rest <- sample(nrow(d), 250000)
for (k in show) {
  frame()
  marks(units$x, units$y, units$n, mute, 1)
  m <- which(d$repeatmasker_kind == k)
  mine <- in_units(m)
  marks(mine$x, mine$y, mine$n, hue[1], 0.7)
  title(main = sprintf("%s: %s arrays", if (k == "none") "nothing RepeatMasker names" else k, num(length(m))), adj = 0, cex.main = 0.85, col.main = ink, line = 0.4)
}
mtext("The tracks were not used to make the map: where RepeatMasker has each array", outer = TRUE, side = 3, adj = 0, line = 1.7, cex = 0.72, font = 2, col = ink)
mtext("Each panel is the whole map in grey with, in blue, the units of the arrays that RepeatMasker covers at least half of with one kind of repeat; a mark is as large as that many arrays make it. The eight commonest kinds.",
      outer = TRUE, side = 3, adj = 0, line = 0.5, cex = 0.5, col = ink2)
invisible(dev.off())

# ---------------------------------------------------------------- 3: three families in three views
once <- function(dd) {                                    # bases that a set of arrays covers, each base counted once
  dd <- dd[order(name, start), .(name, start, end)]
  dd[, reach := shift(cummax(end), fill = 0), by = name]
  sum(pmax(0, dd$end - pmax(dd$start - 1, dd$reach)))
}
pick <- c("alpha satellite", "HSat2 and HSat3 (units built from AATGG)", "Alu: a whole element as the unit")
pick <- pick[pick %in% d$family_name]
slot <- match(d$family_name, pick)
chrom_order <- c(paste0("chr", 1:22), "chrX", "chrY")
chrom_order <- chrom_order[chrom_order %in% d$name]
ragg::agg_png(file.path(out, "map_views.png"), width = 2400, height = 1900, res = 200)
layout(matrix(c(1, 1, 2, 4, 3, 4), 3, 2, byrow = TRUE), heights = c(0.155, 0.5, 0.5), widths = c(1, 1))
par(bg = "white", mar = c(0, 0.5, 0, 0.5))
plot.new(); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
text(0, 0.86, "Three families in three views: which units are alike, how the array is built, where it is", adj = 0, cex = 1.05, font = 2, col = ink)
for (i in seq_along(pick)) {
  m <- slot %in% i
  points(0.008 + (i - 1) * 0.335, 0.47, pch = 16, cex = 1.3, col = hue[i])
  text(0.02 + (i - 1) * 0.335, 0.47, sprintf("%s\n%s arrays, %s Mb (each base once)", pick[i], num(sum(m)), format(round(once(d[m]) / 1e6, 1), nsmall = 1)), adj = 0, cex = 0.72, col = ink)
}
text(0, 0.07, "Grey: every other array. On the right each array is drawn at its place and at least a hair wide, so short arrays look longer than they are.", adj = 0, cex = 0.66, col = ink2)
heading <- function(text) title(main = text, adj = 0, cex.main = 0.9, font.main = 2, col.main = ink, line = 0.5)

par(mar = c(0.4, 0.5, 1.6, 0.8))
plot(NA, xlim = xlim, ylim = ylim, xaxs = "i", yaxs = "i", axes = FALSE, xlab = "", ylab = "")
heading("Which units are alike: one mark per unit, like units together")
marks(units$x, units$y, units$n, mute, 1)
for (i in seq_along(pick)) { mine <- in_units(which(slot == i)); points(mine$x, mine$y, pch = 16, cex = pmax(0.28, mark(mine$n)), col = adjustcolor(hue[i], 0.7)) }

par(mar = c(3.2, 4.4, 1.6, 0.8), mgp = c(3.1, 0.5, 0), tcl = -0.25)
jit <- function(v, w) v + runif(length(v), -w, w)
set.seed(7)
px <- log10(pmax(0.55, jit(d$period, 0.45))); py <- log10(pmax(1.8, jit(d$copies, 0.05)))
plot(NA, xlim = c(-0.3, log10(2200)), ylim = c(log10(1.7), 5.6), axes = FALSE, xlab = "", ylab = "copies", col.lab = ink2, cex.lab = 0.8)
title(xlab = "unit length, bases", col.lab = ink2, cex.lab = 0.8, line = 1.9)
heading("How the array is built: unit length across, copies up, each step ×10")
at <- c(1, 3, 10, 30, 100, 300, 1000); ay <- c(2, 10, 100, 1000, 10000, 100000)
abline(v = log10(at), h = log10(ay), col = grid, lwd = 0.6)
axis(1, at = log10(at), labels = formatC(at, format = "d", big.mark = ","), col = NA, col.ticks = "#c2c2c2", col.axis = ink2, cex.axis = 0.72)
axis(2, at = log10(ay), labels = formatC(ay, format = "d", big.mark = ","), col = NA, col.ticks = "#c2c2c2", col.axis = ink2, cex.axis = 0.72, las = 1)
points(px[rest], py[rest], pch = ".", col = mute)
for (i in seq_along(pick)) { m <- which(slot == i); points(px[m], py[m], pch = 16, cex = 0.28, col = adjustcolor(hue[i], 0.7)) }

par(mar = c(3.2, 2.4, 1.6, 0.6), mgp = c(1.9, 0.5, 0))
rows <- length(chrom_order); longest <- max(sizes$size)
by_count <- order(-vapply(seq_along(pick), function(i) sum(slot %in% i), 0))       # the family with fewest arrays is drawn last, on top
plot(NA, xlim = c(0, longest), ylim = c(rows + 0.6, 0.4), axes = FALSE, xlab = "place on the chromosome, million bases", ylab = "", col.lab = ink2, cex.lab = 0.8, xaxs = "i")
axis(1, at = seq(0, 250e6, 50e6), labels = seq(0, 250, 50), col = NA, col.ticks = "#c2c2c2", col.axis = ink2, cex.axis = 0.72)
heading("Where the array is: the chromosomes of T2T-CHM13")
for (r in seq_len(rows)) {
  ch <- chrom_order[r]
  rect(0, r - 0.3, sizes$size[sizes$name == ch], r + 0.3, col = "#f1f1f1", border = NA)
  mtext(sub("chr", "", ch), side = 2, at = r, las = 1, line = 0.3, cex = 0.5, col = ink2)
  for (i in by_count) {
    m <- which(slot == i & d$name == ch)
    if (length(m)) rect(d$start[m], r - 0.3, pmax(d$end[m], d$start[m] + longest / 4000), r + 0.3, col = hue[i], border = NA)
  }
}
invisible(dev.off())

# ---------------------------------------------------------------- 4: unit length and copies, with the longer units
long <- fread(file.path(work, "long.tsv"), sep = "\t", quote = "")
ragg::agg_png(file.path(out, "map_long.png"), width = 2400, height = 1560, res = 200)
par(mar = c(3.4, 4.6, 3.6, 1), mgp = c(3.1, 0.5, 0), tcl = -0.25, bg = "white")
xl <- c(-0.3, log10(2.6e6)); yl <- c(log10(1.7), 5.6)
plot(NA, xlim = xl, ylim = yl, axes = FALSE, xlab = "", ylab = "copies", col.lab = ink2, cex.lab = 0.8, xaxs = "i", yaxs = "i")
title(xlab = "unit length, bases (each step is ×10)", col.lab = ink2, cex.lab = 0.8, line = 1.9)
title(main = sprintf("Every array by unit length and copies, and %s repeats whose unit is too long for tandem.py", num(nrow(long))),
      adj = 0, cex.main = 0.95, col.main = ink, line = 2.2)
mtext("A dot is an array of tandem.py. A ring is a repeat with a unit over 2,000 bases, read off the track of segmental duplications and checked on the sequence. Dashed lines join repeats of equal length.",
      side = 3, adj = 0, line = 0.8, cex = 0.6, col = ink2)
at <- 10^(0:6); ay <- c(2, 10, 100, 1000, 10000, 100000)
abline(v = log10(at), h = log10(ay), col = grid, lwd = 0.6)
axis(1, at = log10(at), labels = formatC(at, format = "d", big.mark = ","), col = NA, col.ticks = "#c2c2c2", col.axis = ink2, cex.axis = 0.72)
axis(2, at = log10(ay), labels = formatC(ay, format = "d", big.mark = ","), col = NA, col.ticks = "#c2c2c2", col.axis = ink2, cex.axis = 0.72, las = 1)
points(px, py, pch = ".", col = adjustcolor(blues[55], 0.5))
usr <- par("usr"); pin <- par("pin")
slant <- atan2(-pin[2] / (usr[4] - usr[3]), pin[1] / (usr[2] - usr[1])) * 180 / pi      # the angle on paper of a line of equal length
for (len in c(100, 1e4, 1e6)) {
  lines(c(log10(len) - yl[2], log10(len) - yl[1]), c(yl[2], yl[1]), lty = 2, col = ink2, lwd = 0.8)
  x0 <- max(xl[1], log10(len) - yl[2]) + 0.12                                             # near the upper end of the line, where there are no dots
  text(x0, log10(len) - x0, sprintf("%s bases", format(len, big.mark = ",", scientific = FALSE)), cex = 0.6, col = ink2, srt = slant, adj = c(0, -0.5))
}
abline(v = log10(2000), col = ink2, lwd = 1)
text(log10(2000) + 0.04, yl[2] - 0.12, "longest unit tandem.py looks for", adj = 0, cex = 0.62, col = ink)
rx <- log10(long$unit); ry <- log10(long$copies)
points(rx, ry, pch = 21, cex = 0.95, lwd = 1.1, col = ink, bg = NA)
said <- ifelse(long$genes != "", sub(",.*", "", long$genes), ifelse(grepl("rDNA", long$censat), paste("ribosomal DNA,", long$chrom), ""))
said <- ifelse(long$genes != "" & long$genes_count > 1, sprintf("%s and %d more", said, long$genes_count - 1), said)
said[grepl("^LOC", said)] <- ""
hits <- function(b, boxes) any(vapply(boxes, function(p) b[1] < p[3] && b[3] > p[1] && b[2] < p[4] && b[4] > p[2], TRUE))
rings <- lapply(seq_along(rx), function(i) c(rx[i] - 0.03, ry[i] - 0.045, rx[i] + 0.03, ry[i] + 0.045))
placed <- list(); named <- 0
for (i in order(-long$bp)) {                              # the longest repeats are named, where a name fits clear of rings and of other names
  if (said[i] == "" || named >= 16) next
  w <- strwidth(said[i], cex = 0.58) * 1.06; h <- strheight("A", cex = 0.58) * 1.9
  for (side in list(c(0.055, 0), c(-0.055 - w, 0), c(-w / 2, 0.1), c(-w / 2, -0.1))) {
    x <- rx[i] + side[1]; y <- ry[i] + side[2]
    b <- c(x, y - h / 2, x + w, y + h / 2)
    if (b[1] < xl[1] || b[3] > xl[2] || b[2] < yl[1] || hits(b, placed) || hits(b, rings[-i])) next
    placed[[length(placed) + 1]] <- b; named <- named + 1
    text(x, y, said[i], adj = c(0, 0.5), cex = 0.58, col = ink)
    break
  }
}
invisible(dev.off())

# ---------------------------------------------------------------- 5: where arrays lie along transposable elements
el <- jsonlite::fromJSON(file.path(work, "elements.json"), simplifyVector = FALSE)$elements
share <- vapply(el, function(r) r$pieces_with / r$pieces, 0); pieces <- vapply(el, function(r) r$pieces, 0)
most <- order(-share * (pieces >= 100))[1:16]
alu <- match(c("AluJb", "AluSx", "AluY", "AluYb8", "AluYa5"), vapply(el, function(r) r$name, ""))
shown <- c(most, alu[!is.na(alu)]); rows <- length(shown); gap <- if (any(!is.na(alu))) 1.2 else 0
ragg::agg_png(file.path(out, "map_elements.png"), width = 2400, height = 1500, res = 200)
par(mar = c(3.2, 8.2, 4.2, 14), mgp = c(1.9, 0.5, 0), tcl = -0.25, bg = "white")
plot(NA, xlim = c(0, 100), ylim = c(rows + gap + 0.6, 0.4), axes = FALSE, xlab = "place along the element, from its first base (0) to its last (100)", ylab = "",
     col.lab = ink2, cex.lab = 0.8, xaxs = "i", yaxs = "i")
axis(1, at = seq(0, 100, 20), col = NA, col.ticks = "#c2c2c2", col.axis = ink2, cex.axis = 0.72)
title(main = "Where tandem arrays lie along transposable elements", adj = 0, cex.main = 0.95, col.main = ink, line = 2.9)
mtext("Each row is one kind of element, by RepeatMasker's own coordinates within it. The darker a step, the more of the arrays inside that kind lie there. Top: the 16 kinds",
      side = 3, adj = 0, line = 1.5, cex = 0.6, col = ink2)
mtext("(of those with 100 pieces or more) in which the largest share of pieces holds an array. Below: five kinds of Alu, oldest first, where the arrays are the tail of A.",
      side = 3, adj = 0, line = 0.6, cex = 0.6, col = ink2)
for (k in seq_len(rows)) {
  r <- el[[shown[k]]]; y <- k + (k > length(most)) * gap
  v <- unlist(r$profile); steps <- length(v)
  shade <- blues[pmax(1, ceiling(100 * v / max(v)))]
  shade[v == 0] <- "#f1f1f1"
  rect(100 * (seq_len(steps) - 1) / steps, y - 0.36, 100 * seq_len(steps) / steps, y + 0.36, col = shade, border = NA)
  mtext(r$name, side = 2, at = y, las = 1, line = 0.4, cex = 0.62, col = ink)
  mtext(sprintf("%s of %s pieces hold an array (%s%%); unit %s base%s", num(r$pieces_with), num(r$pieces),
                formatC(100 * r$pieces_with / r$pieces, format = "f", digits = if (r$pieces_with / r$pieces < 0.1) 1 else 0), num(round(r$unit)),
                if (round(r$unit) == 1) "" else "s"),
        side = 4, at = y, las = 1, line = 0.4, cex = 0.55, col = ink2)
}
invisible(dev.off())
message("written: map_units.png, map_tracks.png, map_views.png, map_long.png, map_elements.png in ", out)
