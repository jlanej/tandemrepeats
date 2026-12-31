#!/usr/bin/env Rscript
# The figures of the report, drawn from the small tables figdata.py wrote.
#
#   Rscript scripts/eval/figures.R WORK/fig OUT
#
# Every figure carries its own key. Needs the packages ragg and jsonlite.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript figures.R WORK/fig OUT")
src <- args[1]
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages(library(jsonlite))

ink <- "#191919"; ink2 <- "#666666"; grid <- "#e7e7e7"; axis_col <- "#c2c2c2"; surface <- "#ffffff"
blue <- "#257de0"; orange <- "#f47230"; aqua <- "#00b894"; grey <- "#c2c2c2"
px <- 2                                  # device pixels to one design pixel
num <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
mb <- function(x, d = 2) paste0(formatC(x / 1e6, format = "f", digits = d, big.mark = ","), " Mb")

open_png <- function(name, w, h) {
  ragg::agg_png(file.path(out, name), width = w * px, height = h * px, res = 96 * px, background = surface)
  par(fg = axis_col)                     # sets col as well, so col comes after it
  par(family = "Helvetica", col = ink, col.axis = ink2, col.lab = ink2, col.main = ink, lend = 1, ljoin = 1,
      xaxs = "i", yaxs = "i", mgp = c(2.2, 0.6, 0), tcl = 0, cex.axis = 0.8, cex.lab = 0.85)
}
ux <- function(p) abs(p * diff(par("usr")[1:2]) / (par("pin")[1] * 96))          # design pixels as x units
uy <- function(p) abs(p * diff(par("usr")[3:4]) / (par("pin")[2] * 96))
# the heading of a figure and the lines under it, in the outer margin at the top
WRAP <- 150
top_lines <- function(text) 2.9 + 0.95 * length(strwrap(text, WRAP))
heading <- function(title, text) {
  lines <- par("oma")[3]
  mtext(title, side = 3, outer = TRUE, line = lines - 1.5, adj = 0, at = 0.012, cex = 1.0, font = 2, col = ink)
  mtext(wrap(text, WRAP), side = 3, outer = TRUE, line = lines - 2.1, adj = 0, at = 0.012, cex = 0.76, col = ink2, padj = 1)
}
# a horizontal bar from x0 to x1, square at x0 and rounded at x1
hbar <- function(x0, x1, y, h, col, round = TRUE) {
  if (x1 <= x0) return(invisible())
  h <- abs(h)
  rx <- min(ux(4), (x1 - x0)); ry <- min(uy(4), h / 2)
  if (!round) { rect(x0, y - h / 2, x1, y + h / 2, col = col, border = NA); return(invisible()) }
  t <- seq(-pi / 2, 0, length.out = 8)
  xs <- c(x0, x1 - rx + rx * cos(t), x1 - rx + rx * cos(rev(-t)), x0)
  ys <- c(y - h / 2, y - h / 2 + ry + ry * sin(t), y + h / 2 - ry + ry * sin(rev(-t)), y + h / 2)
  polygon(xs, ys, col = col, border = NA)
}
key <- function(x, y, labels, cols, kind = "square", dy = uy(18), cex = 0.8) {
  for (i in seq_along(labels)) {
    yy <- y - (i - 1) * dy
    if (kind == "square") rect(x, yy - uy(5), x + ux(10), yy + uy(5), col = cols[i], border = NA)
    if (kind == "line") segments(x, yy, x + ux(16), yy, col = cols[i], lwd = 2 * px / 2)
    text(x + ux(if (kind == "line") 22 else 16), yy, labels[i], adj = c(0, 0.5), cex = cex, col = ink2)
  }
}
wrap <- function(s, width) paste(strwrap(s, width = width), collapse = "\n")

# ---------------------------------------------------------------- figure 1
strict <- read.delim(file.path(src, "strict.tsv"), check.names = FALSE)
n <- fromJSON(file.path(src, "numbers.json"), simplifyVector = FALSE)
w <- n$strict
txt1 <- paste0("A stretch counts when the sequence is the same L bases further on for 2.9 copies of L or more, and 25 bases at the least, with 97% of the ",
               "bases equal: at that one L, with no alignment and no annotation. Each base is given the shortest such L. Inside means inside any array, ",
               "whatever its unit: below the dotted line that is always an array with a shorter unit than L. Up to L = 2,000 the arrays hold all but ",
               num(w$within_outside), " of the ", mb(w$within, 1), "; beyond it, ", mb(w$beyond_outside, 1), " is in no array.")
open_png("fig1_strict.png", 900, 500)
par(mar = c(3.2, 9.5, 1.2, 1.5), oma = c(0, 0, top_lines(txt1), 0))
rows <- nrow(strict)
plot(NA, xlim = c(0, 54), ylim = c(rows + 0.6, 0.4), axes = FALSE, xlab = "million bases", ylab = "")
for (v in seq(0, 50, 10)) segments(v, 0.4, v, rows + 0.6, col = grid, lwd = 1)
axis(1, at = seq(0, 50, 10), col = NA, col.ticks = NA)
h <- uy(20)
for (i in seq_len(rows)) {
  inside <- strict$in_arrays[i] / 1e6; total <- strict$bases[i] / 1e6
  shown <- (total - inside) > ux(3)
  hbar(0, inside - (if (shown) ux(1) else 0), i, h, blue, round = !shown)
  if (shown) hbar(inside + ux(1), total, i, h, orange)
  outside <- strict$bases[i] - strict$in_arrays[i]
  text(total + ux(8), i, if (outside >= 1e5) mb(outside) else paste(num(outside), "bases"), adj = c(0, 0.5), cex = 0.8, col = ink)
  mtext(strict$lag[i], side = 2, at = i, las = 1, line = 0.6, cex = 0.8, col = ink)
}
mtext("L, bases", side = 2, at = 0.3, las = 1, line = 0.6, cex = 0.75, col = ink2)
text(30, 2.6, "at each bar's end: the bases of it that are in no array", adj = c(0, 0.5), cex = 0.76, col = ink2)
segments(0, 6.5, 54, 6.5, col = ink2, lwd = 1.5, lty = "24")
text(53.6, 6.5 - uy(9), "the longest unit tandem.py looks for: 2,000", adj = c(1, 0.5), cex = 0.75, col = ink2)
key(30, 1.1, c("inside an array of tandem.py, whatever its unit", "in no array"), c(blue, orange))
heading("What the strict reading of the sequence finds, and how much of it the arrays hold", txt1)
invisible(dev.off())

# ---------------------------------------------------------------- figure 2
top <- read.delim(file.path(src, "long_top.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
pl <- read.delim(file.path(src, "planted_long.tsv"), check.names = FALSE)
txt2 <- paste0("Left: the twelve largest repeats with a unit over 2,000 that the strict reading of figure 1 finds and of which no array holds half; ",
               "the unit named is the L that more of its bases were given than any other. ",
               "Right: made-up arrays of 3 or 6 copies of a unit of random bases, each copy changed in a share of its bases, a tenth of the changes a base ",
               "gained or lost. The strict reading keeps to one exact length, so a single base gained or lost breaks it: it is a floor, not a finder. ",
               "tandem.py, allowed a longer unit, aligns the copies and is not broken.")
open_png("fig2_long.png", 900, 580)
layout(matrix(c(1, 1, 2, 3), 2, 2), widths = c(1.35, 1))
par(oma = c(0, 0, top_lines(txt2), 0))
par(mar = c(3.4, 17.5, 1.2, 3.2))
top <- top[seq_len(min(12, nrow(top))), ]
rows <- nrow(top)
plot(NA, xlim = c(0, 3.2), ylim = c(rows + 0.6, 0.4), axes = FALSE, xlab = "million bases in no array", ylab = "")
for (v in 0:3) segments(v, 0.4, v, rows + 0.6, col = grid, lwd = 1)
axis(1, at = 0:3, col = NA, col.ticks = NA)
for (i in seq_len(rows)) {
  v <- top$bases_in_no_array[i] / 1e6
  hbar(0, max(v, ux(2)), i, uy(16), blue)
  text(max(v, ux(2)) + ux(6), i, formatC(v, format = "f", digits = 2), adj = c(0, 0.5), cex = 0.78, col = ink)
  what <- if (!is.na(top$kind[i]) && top$kind[i] == "rDNA") ", ribosomal DNA" else ""
  mtext(paste0(top$name[i], " at ", formatC(top$start[i] / 1e6, format = "f", digits = 2), " Mb, unit ", num(top$unit[i]), what),
        side = 2, at = i, las = 1, line = 0.5, cex = 0.7, col = ink)
}
rates <- sort(unique(pl$rate))
for (unit in c(2500, 5000)) {
  d <- pl[pl$unit == unit, ]
  par(mar = c(if (unit == 5000) 3.4 else 2.4, 4.2, if (unit == 2500) 1.2 else 0.6, 9.2))
  plot(NA, xlim = c(0.7, length(rates) + 0.3), ylim = c(-0.06, 1.2), axes = FALSE,
       xlab = if (unit == 5000) "each copy's distance from the unit, % of bases" else "", ylab = "planted bases found")
  for (v in c(0, 0.5, 1)) segments(0.7, v, length(rates) + 0.3, v, col = grid, lwd = 1)
  axis(2, at = c(0, 0.5, 1), labels = c("0", "50%", "100%"), las = 1, col = NA)
  axis(1, at = seq_along(rates), labels = rates * 100, col = NA)
  x <- match(d$rate, rates)
  lines(x, d$scan, col = orange, lwd = 2); points(x, d$scan, pch = 21, bg = orange, col = surface, cex = 1.1, lwd = 2)
  lines(x, d$raised, col = blue, lwd = 2); points(x, d$raised, pch = 21, bg = blue, col = surface, cex = 1.1, lwd = 2)
  text(length(rates) + 0.42, 1, "tandem.py with its\nlongest unit raised", adj = c(0, 0.5), cex = 0.74, col = ink2, xpd = NA)
  text(length(rates) + 0.42, 0, "the strict reading,\nat one exact length", adj = c(0, 0.5), cex = 0.74, col = ink2, xpd = NA)
  text(0.75, 1.19, paste0("unit of ", num(unit), " bases"), adj = c(0, 1), cex = 0.8, col = ink, font = 2)
}
heading("Units over 2,000 bases: what no array holds, and what finds it", txt2)
invisible(dev.off())

# ---------------------------------------------------------------- figure 3
sp <- read.delim(file.path(src, "spectra.tsv"), check.names = FALSE)
ex <- fromJSON(file.path(src, "examples.json"), simplifyVector = FALSE)
p <- n$periods
txt3 <- paste0("Four windows of about 30,000 bases, each inside one array. For every L, the share of the window's bases that are the same as the base L further on. ",
               "A repeat shows at its unit and at every multiple of it, so the highest point names no unit; what is read off is the steps going up from L = 1. ",
               "L is drawn up to 4,000; the reading goes on to a third of the window.")
# what the bars count, said right above them
note3 <- paste0("A step is a length that beats every shorter one by 3 points (by up to 6 in the shortest arrays) and stands 10 points above what two bases of the ",
                "window share by chance; the last step is the longest of them. The unit is given three things: a last step within 3% of it counts as the unit; ",
                "a longer or shorter length is compared with the best share at the unit's length or one base either side of it; and in ", mb(p$off_bases, 1),
                " a length within 5% of the unit that has 10 points more stands in for it.")
open_png("fig3_periods.png", 900, 900)
layout(matrix(c(1, 2, 3, 4, 5, 5, 6, 6), 4, 2, byrow = TRUE), heights = c(1, 1, 0.3, 0.84))
par(oma = c(0, 0, top_lines(txt3), 0))
for (e in ex) {
  d <- sp[sp$panel == e$panel, ]
  par(mar = c(3.4, 4.8, 3.4, 1.4), mgp = c(2.9, 0.6, 0))
  plot(NA, xlim = c(1, 4000), ylim = c(0, 1.14), log = "x", axes = FALSE, xlab = "", ylab = "bases equal to the base L further on")
  mtext("L, bases", side = 1, line = 2.0, cex = 0.6, col = ink2)
  for (v in c(0, 0.25, 0.5, 0.75, 1)) segments(1, v, 4000, v, col = grid, lwd = 1)
  axis(2, at = c(0, 0.5, 1), labels = c("0", "50%", "100%"), las = 1, col = NA)
  axis(1, at = c(1, 10, 100, 1000, 4000), labels = c("1", "10", "100", "1,000", "4,000"), col = NA)
  segments(e$unit, 0, e$unit, 1.0, col = ink2, lwd = 1.5, lty = "24")
  lines(d$length, d$share, col = "#84b9f3", lwd = 0.9)
  for (s in e$steps) {
    points(s[[1]], s[[2]], pch = 21, bg = blue, col = surface, cex = 1.5, lwd = 2)
    onto <- abs(s[[1]] - e$unit) <= 0.03 * e$unit
    text(s[[1]] * (if (onto) 0.86 else 1), s[[2]] + (if (onto) 0 else 0.05), num(s[[1]]), cex = 0.8, col = ink,
         adj = c(if (onto) 1 else if (s[[1]] > 1500) 0.85 else 0.5, if (onto) 0.5 else 0))
  }
  last <- e$steps[[length(e$steps)]][[1]]
  times <- round(e$unit / last)
  whole <- times >= 2 && abs(e$unit - times * last) <= max(2, 0.03 * e$unit)
  said <- if (last == e$unit) "the unit is the last step" else if (abs(last - e$unit) <= max(2, 0.03 * e$unit))
    paste0("the last step, ", num(last), ", is within 3% of it") else if (last > e$unit)
    paste0("the window repeats better at ", num(last)) else paste0("the window repeats better at ", num(last), if (whole) ", a part of the unit" else "")
  title(main = paste0(e$name, ":", num(e$start), "-", num(e$end), ", ", e$label), adj = 0, cex.main = 0.86, font.main = 2, line = 1.7)
  mtext(paste0("tandem.py reports a unit of ", num(e$unit), "; ", said), side = 3, line = 0.5, adj = 0, cex = 0.66, col = ink2)
  if (e$panel == 1) {
    points(1.5, 1.08, pch = 21, bg = blue, col = surface, cex = 1.5, lwd = 2)
    text(1.9, 1.08, "a step: a length that beats every shorter one by 3 points", adj = c(0, 0.5), cex = 0.74, col = ink2)
    segments(1.5, 0.9, 1.5, 0.99, col = ink2, lwd = 1.5, lty = "24")
    text(1.9, 0.945, "the unit tandem.py reported", adj = c(0, 0.5), cex = 0.74, col = ink2)
  }
}
gl <- p$gain$longer
get <- function(k, r) { v <- gl[[k]][[r]]; if (is.null(v)) 0 else v }
small <- get("0.03 to 0.05", "last step of 2,000 or under") + get("0.03 to 0.05", "last step over 2,000") +
  get("0.05 to 0.10", "last step of 2,000 or under") + get("0.05 to 0.10", "last step over 2,000")
big_in <- get("0.10 to 0.20", "last step of 2,000 or under") + get("0.20 and over", "last step of 2,000 or under")
big_out <- get("0.10 to 0.20", "last step over 2,000") + get("0.20 and over", "last step over 2,000")
classes <- data.frame(
  label = c("the last step is the unit, within 3%", "a longer length is better by 10 points or more: over 2,000 bases",
            "a longer length is better by 10 points or more: 2,000 bases or under", "a longer length is better by 3 to 10 points",
            "a shorter last step, a whole part of the unit",
            "a shorter last step, no whole part of the unit, or no step at all"),
  bases = c(p$classes$same, big_out, big_in, small, p$classes$part, p$classes$apart + p$classes[["no step"]]))
par(mar = c(0, 0, 0, 0))
plot.new(); plot.window(xlim = c(0, 1), ylim = c(0, 1))
text(0.012, 0.9, paste0("All ", num(p$arrays), " arrays of 1,000 bases or more, ", mb(p$bases, 1), ": where the last step of each window lies"),
     adj = c(0, 1), cex = 0.86, font = 2, col = ink)                 # the size of the panels' own titles
text(0.012, 0.68, wrap(note3, 172), adj = c(0, 1), cex = 0.66 / par("cex"), col = ink2)
par(mar = c(3.4, 28, 0.4, 4), mgp = c(2.2, 0.6, 0))
rows <- nrow(classes)
plot(NA, xlim = c(0, 120), ylim = c(rows + 0.6, 0.4), axes = FALSE, xlab = "million bases", ylab = "")
for (v in seq(0, 100, 25)) segments(v, 0.4, v, rows + 0.6, col = grid, lwd = 1)
axis(1, at = seq(0, 100, 25), col = NA)
for (i in seq_len(rows)) {
  hbar(0, classes$bases[i] / 1e6, i, uy(16), blue)
  text(classes$bases[i] / 1e6 + ux(6), i, formatC(classes$bases[i] / 1e6, format = "f", digits = 1), adj = c(0, 0.5), cex = 0.8, col = ink)
  mtext(classes$label[i], side = 2, at = i, las = 1, line = 0.5, cex = 0.7, col = ink)
}
heading("At which lengths an array repeats", txt3)
invisible(dev.off())

# ---------------------------------------------------------------- figure 4
rd <- read.delim(file.path(src, "readers.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
names_of <- c(tandem = "the unit tandem.py reports", sets = "tandem.py's note \"units come in sets\"", last_step = "last step of the shares (periods.py)",
              last_step_pooled = "last step, neighbouring lengths pooled", top = "highest share",
              word = "commonest distance between equal words\n(NTRprism's way, counted here, not run)")
made <- n$planted_sets$groups
titles <- c("Sets of 4, 8 or 12 different units", "The same with the units made two by two,\nwhere the set is the better length")
of <- c(made[["sets of 4 to 12"]]$arrays, made[["sets of 4 to 12, made two by two"]]$arrays)
txt4 <- paste0("Each made-up array is a set of 4, 8 or 12 different units written again and again, as in a satellite with a higher-order repeat. The units are ",
               "5, 42, 68 or 171 bases long, each a copy of one starting unit with 10, 20 or 30% of its bases changed, and each copy of the whole set is changed ",
               "in a further 0.5, 2 or 5%. A way of reading is right when it names the length of the set. Left: the arrays of which tandem.py reports one array ",
               "over half. Right: the units are made two by two (A B A' B' ...), as the pairs of alpha satellite are, and only the arrays are counted in which ",
               "the copies of the set are closer to one another than the two units of a pair. A length within 3% of the planted one counts as naming it. ",
               "A number in a bar is a number of arrays; a segment under 7% of the arrays carries none.")
open_png("fig4_readers.png", 900, 480)
layout(matrix(1:2, 1, 2), widths = c(1.5, 1))
par(oma = c(0, 0, top_lines(txt4), 0))
groups <- unique(rd$group)
for (gi in seq_along(groups)) {
  d <- rd[rd$group == groups[gi], ]
  d <- d[match(names(names_of), d$reader), ]
  par(mar = c(3.4, if (gi == 1) 17.5 else 1.2, 4.6, 1.8))
  plot(NA, xlim = c(0, 1), ylim = c(nrow(d) + 0.6, 0.4), axes = FALSE, xlab = "made-up arrays", ylab = "")
  for (v in c(0, 0.5, 1)) segments(v, 0.4, v, nrow(d) + 0.6, col = grid, lwd = 1)
  axis(1, at = c(0, 0.5, 1), labels = c("0", "half", "all"), col = NA)
  for (i in seq_len(nrow(d))) {
    tot <- d$arrays[i]
    parts <- c(d$set[i], d$pair[i], tot - d$set[i] - d$pair[i]) / tot
    cols <- c(blue, orange, grey)
    x0 <- 0
    for (k in 1:3) {
      if (parts[k] > 0) {
        x1 <- x0 + parts[k]
        last <- all(parts[seq_len(3) > k] == 0)
        hbar(x0 + (if (k > 1) ux(1) else 0), x1 - (if (!last) ux(1) else 0), i, uy(20), cols[k], round = last)
        if (parts[k] >= 0.07) text((x0 + x1) / 2, i, c(d$set[i], d$pair[i], tot - d$set[i] - d$pair[i])[k], cex = 0.74, col = if (k < 3) "#ffffff" else ink)
        x0 <- x1
      }
    }
    if (gi == 1) mtext(names_of[d$reader[i]], side = 2, at = i, las = 1, line = 0.5, cex = 0.72, col = ink)
  }
  title(main = paste0(titles[gi], "\n(", d$arrays[1], " of ", of[gi], " arrays)"), adj = 0, cex.main = 0.82, font.main = 2, line = 0.7)
  if (gi == 1) {
    par(xpd = NA)
    key(-1.88, 0.02, c("names the set", "names the pair of units", "names another length, or none"), c(blue, orange, grey), dy = uy(15), cex = 0.74)
    par(xpd = FALSE)
  }
}
heading("Made-up arrays whose units come in sets: which length each way of reading names", txt4)
invisible(dev.off())

# ---------------------------------------------------------------- figure 5
dr <- read.delim(file.path(src, "drift.tsv"), check.names = FALSE)
beta <- read.delim(file.path(src, "beta.tsv"), check.names = FALSE)
txt5 <- paste0("Made-up arrays of 60 copies of a 68-base unit or 30 of a 171-base unit, each copy changed independently, so two copies differ in about twice as much. ",
               "tandem.py lays the sequence against itself; a search that is given the unit lays it against the unit. The squares are the real genome as another ",
               "program reads it, and are not a measure of the same thing: they show that the real satellite falls off where the made-up arrays do. ",
               "Each square stands for the pieces between the two ends of its line. Where lines run together, their dots are set side by side.")
open_png("fig5_drift.png", 900, 470)
par(mar = c(3.6, 4.4, 1.2, 15), oma = c(0, 0, top_lines(txt5), 0))
plot(NA, xlim = c(3, 37), ylim = c(-0.05, 1.08), axes = FALSE, xlab = "each copy's distance from the unit, % of bases", ylab = "bases found")
for (v in c(0, 0.25, 0.5, 0.75, 1)) segments(3, v, 37, v, col = grid, lwd = 1)
axis(2, at = c(0, 0.5, 1), labels = c("0", "50%", "100%"), las = 1, col = NA)
axis(1, at = seq(5, 35, 5), col = NA)
beta <- beta[beta$bases >= 10000, ]
bx <- (beta$from + beta$to) / 2; by <- beta$in_arrays / beta$bases
segments(beta$from + 0.3, by, beta$to - 0.3, by, col = grey, lwd = 2)                 # what each square stands for: the pieces between these two distances
points(bx, by, pch = 22, bg = grey, col = surface, cex = 1.7, lwd = 2)
known <- aggregate(known ~ rate, dr, mean)
side <- 0.38                                                                            # dots are set side by side where lines run together
lines(known$rate * 100 - side, known$known, col = aqua, lwd = 2)
points(known$rate * 100 - side, known$known, pch = 21, bg = aqua, col = surface, cex = 1.2, lwd = 2)
for (u in c(68, 171)) {
  d <- dr[dr$unit == u, ]; col <- if (u == 68) blue else orange; x <- d$rate * 100 + (if (u == 68) 0 else side)
  lines(x, d$tandem, col = col, lwd = 2); points(x, d$tandem, pch = 21, bg = col, col = surface, cex = 1.2, lwd = 2)
}
par(xpd = NA)
labs <- c("a search that is given the unit\n(made-up arrays, both units)", "tandem.py, made-up arrays,\nunit of 68 bases", "tandem.py, made-up arrays,\nunit of 171 bases",
          "beta satellite of the genome:\nshare of its bases inside arrays,\nby how far RepeatMasker reads\neach piece from its consensus")
cols <- c(aqua, blue, orange, grey)
for (i in 1:4) {
  y <- 1.0 - (i - 1) * 0.23
  if (i < 4) { segments(38, y, 40, y, col = cols[i], lwd = 2); points(39, y, pch = 21, bg = cols[i], col = surface, cex = 1.2, lwd = 2) }
  else points(39, y, pch = 22, bg = grey, col = surface, cex = 1.7, lwd = 2)
  text(41, y + 0.035, labs[i], adj = c(0, 1), cex = 0.76, col = ink2)
}
par(xpd = FALSE)
heading("How far copies may be from their unit before tandem.py stops seeing the array", txt5)
invisible(dev.off())

# ---------------------------------------------------------------- figure 6
st <- read.delim(file.path(src, "strand.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
s <- n$strand
txt6 <- paste0("tandem.py was run on ", s$name, " and on its reverse complement. ", num(s$both), " of the ", num(s$forward_bases),
               " bases in arrays are in arrays of both runs. Of the ", num(s$forward_arrays), " arrays, ", num(s$same_ends_and_unit),
               " come out with the same two ends and the same unit length. By the length of the array:")
open_png("fig6_strand.png", 900, 330)
par(mar = c(3.4, 15, 1.2, 6), oma = c(0, 0, top_lines(txt6), 0))
rows <- nrow(st)
plot(NA, xlim = c(0, 1), ylim = c(rows + 0.6, 0.4), axes = FALSE, xlab = "arrays with the same two ends and the same unit length on the other strand", ylab = "")
for (v in c(0, 0.25, 0.5, 0.75, 1)) segments(v, 0.4, v, rows + 0.6, col = grid, lwd = 1)
axis(1, at = c(0, 0.5, 1), labels = c("0", "50%", "100%"), col = NA)
for (i in seq_len(rows)) {
  v <- st$same[i] / st$arrays[i]
  hbar(0, v, i, uy(20), blue)
  text(v + ux(6), i, paste0(formatC(100 * v, format = "f", digits = 1), "%"), adj = c(0, 0.5), cex = 0.8, col = ink)
  mtext(paste0(st$length[i], " (", num(st$arrays[i]), " arrays)"), side = 2, at = i, las = 1, line = 0.5, cex = 0.76, col = ink)
}
heading("The same sequence read on its other strand", txt6)
invisible(dev.off())
cat("written:", paste(list.files(out, pattern = "png$"), collapse = ", "), "\n")
