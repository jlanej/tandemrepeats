#!/usr/bin/env Rscript
# Lay the distinct units out in two and in three dimensions, and sort them into families.
#
#   Rscript scripts/map/layout.R WORK [neighbours] [alike] [min_dist]
#
# Reads what neighbours.py and links.py wrote to WORK. Both steps below rest on one number for a pair of units:
# how alike they are when read base against base, from 0 to 1 (alike.py says exactly what that number is).
#
# The layout. Of each unit's 30 nearest units by word make-up, the 15 most alike are its neighbours, and UMAP
# (package uwot) lays the units out so that neighbours lie together. It starts from the first principal
# components of the word counts, so the large-scale arrangement is the same from run to run.
#
# The families. Two units are linked when they are at least 0.8 alike: four bases in five of each match the
# other. The links make a graph. A family is a community of that graph (Leiden, package igraph, plain
# modularity): a set of units with more links among themselves than to the rest. It is not everything that is
# linked: some links join two families, and units.layout.json says how many. A unit with no link is in no
# family. A family is therefore a statement about bases that match, made before anything is laid out, and not
# about where the layout put a unit. A second, broader cut of the same graph (resolution 0.2) is written beside it.
#
# Writes WORK/units.layout.tsv: one row per unit with x, y, the three coordinates of the 3-D layout, its family
# and its broad family (0: alone; 1 is the family with most arrays). Needs R with uwot, igraph, data.table.

suppressPackageStartupMessages({
  library(uwot)
  library(igraph)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript layout.R WORK [neighbours] [alike] [min_dist]")
work <- args[1]
k <- if (length(args) > 1) as.integer(args[2]) else 15L
linked <- if (length(args) > 2) as.numeric(args[3]) else 0.8
min_dist <- if (length(args) > 3) as.numeric(args[4]) else 0.15
threads <- max(1L, parallel::detectCores() - 2L)
started <- Sys.time()
say <- function(...) message(sprintf("[%6.1f s] ", as.numeric(difftime(Sys.time(), started, units = "secs"))), ...)

meta <- jsonlite::fromJSON(file.path(work, "units.nn.json"))
n <- meta$units
cols <- meta$columns
read_table <- function(name, what) matrix(readBin(file.path(work, name), what, n * cols, size = 4), nrow = n, byrow = TRUE)
idx <- read_table("units.nn.idx.i32", "integer")[, -1] + 1L
alike <- read_table("units.nn.alike.f32", "numeric")[, -1]

# the k most alike of each unit's candidates, most alike first, the unit itself in front
rank <- order(rep(seq_len(n), ncol(alike)), -as.vector(alike))
pick <- matrix(rank, nrow = n, byrow = TRUE)[, seq_len(k)]
nn_idx <- cbind(seq_len(n), matrix(idx[pick], nrow = n))
nn_dist <- cbind(0, matrix(1 - alike[pick], nrow = n))
rm(rank, pick)
say(n, " units; each one's ", k, " most alike of its ", ncol(alike), " nearest by word make-up")

feat <- jsonlite::fromJSON(file.path(work, "features.json"))
pcs <- matrix(readBin(file.path(work, "units.pcs.f32"), "numeric", n * feat$pcs, size = 4), nrow = n, byrow = TRUE)
start_at <- function(d) {
  s <- pcs[, seq_len(d), drop = FALSE]
  10 * s / sd(s[, 1])
}
lay <- function(d) {
  set.seed(20261225)
  umap(X = NULL, nn_method = list(idx = nn_idx, dist = nn_dist), n_components = d, min_dist = min_dist,
       init = start_at(d), n_epochs = 500, n_threads = threads, n_sgd_threads = threads, batch = TRUE, verbose = FALSE)
}
two <- lay(2)
say("two dimensions laid out")
three <- lay(3)
say("three dimensions laid out")

pairs <- jsonlite::fromJSON(file.path(work, "units.links.json"))$pairs
uv <- readBin(file.path(work, "units.links.uv.i32"), "integer", 2 * pairs, size = 4)
al <- readBin(file.path(work, "units.links.alike.f32"), "numeric", pairs, size = 4)
keep <- al >= linked
graph <- make_empty_graph(n, directed = FALSE)
graph <- add_edges(graph, rbind(uv[seq_len(pairs)][keep] + 1L, uv[pairs + seq_len(pairs)][keep] + 1L))
E(graph)$weight <- al[keep]
alone <- degree(graph) == 0
say(sum(keep), " links of ", linked, " or more among ", pairs, " pairs; ", sum(alone), " units have none")

arrays <- fread(file.path(work, "units.tsv"), select = "arrays")$arrays
families <- function(resolution) {
  set.seed(20261225)
  found <- cluster_leiden(graph, objective_function = "modularity", weights = E(graph)$weight,
                          resolution = resolution, n_iterations = 20)
  member <- as.integer(membership(found))
  q <- modularity(graph, member, weights = E(graph)$weight)
  member[alone] <- 0L
  size <- tapply(arrays, member, sum)
  size <- size[names(size) != "0"]
  by_arrays <- as.integer(names(size)[order(-size)])
  out <- match(member, by_arrays)
  out[alone] <- 0L
  say("resolution ", resolution, ": ", length(by_arrays), " families, modularity ", round(q, 3), "; of 10 or more units: ",
      sum(tabulate(out) >= 10))
  out
}
family <- families(1)
broad <- families(0.2)

out <- data.table(unit = seq_len(n) - 1L,
                  x = round(two[, 1], 4), y = round(two[, 2], 4),
                  x3 = round(three[, 1], 4), y3 = round(three[, 2], 4), z3 = round(three[, 3], 4),
                  family = family, broad = broad)
fwrite(out, file.path(work, "units.layout.tsv"), sep = "\t")
from <- family[uv[seq_len(pairs)][keep] + 1L]
to <- family[uv[pairs + seq_len(pairs)][keep] + 1L]
between <- data.table(a = pmin(from, to), b = pmax(from, to))[a != b, .N, by = .(a, b)][order(-N)]
fwrite(between, file.path(work, "families.links.tsv"), sep = "\t")            # links that join two families, counted per pair of families
say(sum(between$N), " of the links join two different families")
jsonlite::write_json(list(units = n, neighbours = k, candidates = ncol(alike), min_dist = min_dist, linked = linked,
                          links = sum(keep), links_between_families = sum(between$N), alone = sum(alone),
                          families = max(family), broad = max(broad)),
                     file.path(work, "units.layout.json"), auto_unbox = TRUE, pretty = TRUE)
say("written")
