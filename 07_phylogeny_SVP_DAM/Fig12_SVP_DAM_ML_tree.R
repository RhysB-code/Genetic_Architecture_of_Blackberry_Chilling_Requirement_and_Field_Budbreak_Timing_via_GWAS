## =====================================================================================================
## CH2_Fig6_SVP_DAM_two_panel.R
## Thesis Fig. 6, drawn at its printed size (6.0 x 7.3 in) so the text stays legible when it goes into Word:
##   A  maximum-likelihood tree of the SVP/DAM-like MADS-box proteins (now with R. ulmifolius)
##   B  the SVP/DAM-like genes at the Ra05 cluster and the matching regions of R. ulmifolius (Ru05) and R. occidentalis (Ro05),
##      drawn to a common scale in kb (the coordinates in Mb differ between species); grey lines join the closest relatives in the tree.
## Needs the two files written by CH2_SVP_DAM_Phylogeny_v2.R (SVP_DAM_ML.tree and SVP_DAM_cluster_by_species.csv). Takes seconds.
## Run:  source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Phylogeny_Genes/CH2_Fig6_SVP_DAM_two_panel.R")
## =====================================================================================================
dir0 <- "/mnt/user-data/uploads/Desktop/CH2 GWAS/Phylogeny_Genes"
if (!exists("OUT_DIR")) OUT_DIR <- file.path(dir0, "Phylogeny_Output_v2")
TREE    <- file.path(OUT_DIR, "SVP_DAM_ML.tree")
CLUSTER <- file.path(OUT_DIR, "SVP_DAM_cluster_by_species.csv")
CAND    <- c("Ruarg.5G341900", "Ruarg.5G342000", "Ruarg.5G342100", "Ruarg.5G342200")
KNOWN   <- "Prupe.1G531700"                                  # PpDAM6
MIN_BS  <- 50
W <- 6.0; H <- 5.6                                           # inches
C_CAND <- "#D55E00"; C_CLU <- "#CC79A7"; C_KNOWN <- "#009E73"; C_REF <- "#0072B2"; C_PART <- "grey70"

suppressPackageStartupMessages(library(ape))
tr <- read.tree(TREE); cl <- read.csv(CLUSTER, stringsAsFactors = FALSE)
cl$tip <- paste0(cl$species, "|", cl$gene)

## ---- relatives for the grey lines in panel B (closest tip in the tree among the cluster genes of another species) ----
D0 <- cophenetic(tr)
nearest <- function(tip, among) { among <- among[among %in% rownames(D0) & among != tip]; if (!length(among) || !(tip %in% rownames(D0))) return(NA_character_)
  among[which.min(D0[tip, among])] }
ra <- cl$tip[cl$species == "Hillquist"]; ru <- cl$tip[cl$species == "ulmifolius"]; ro <- cl$tip[cl$species == "black_raspberry" & cl$in_tree]
links_ra_ru <- data.frame(from = ra, to = vapply(ra, nearest, "", among = ru), stringsAsFactors = FALSE)
links_ru_ro <- data.frame(from = vapply(ro, nearest, "", among = ru), to = ro, stringsAsFactors = FALSE)

## ---- tree labels ----
nl <- suppressWarnings(as.numeric(tr$node.label)); nl[is.na(nl)] <- 0; if (max(nl) <= 1) nl <- nl * 100
tr$node.label <- ifelse(nl >= MIN_BS, as.character(round(nl)), "")
sp_name <- c(Hillquist = "R. argutus", ulmifolius = "R. ulmifolius", black_raspberry = "R. occidentalis", strawberry_vesca = "F. vesca",
             apple_GDDH13 = "M. domestica", peach = "P. persica", pear = "P. communis")
nice <- function(x) { sp <- sub("\\|.*$", "", x); id <- sub("^[^|]*\\|", "", x)
  out <- ifelse(sp == "REF", gsub("_", " ", id), paste0(sp_name[sp], " ", gsub("_", " ", id)))
  out <- sub("^REF\\|", "", out); sub("drPyrComm.bdh.v2.1a1.", "", out, fixed = TRUE) }
if (!is.rooted(tr)) { og <- grep("SOC1|AP1", tr$tip.label, value = TRUE); if (length(og)) tr <- tryCatch(root(tr, og, resolve.root = TRUE), error = function(e) tr) }
tr <- ladderize(tr)
col <- ifelse(grepl(paste(CAND, collapse = "|"), tr$tip.label), C_CAND, ifelse(tr$tip.label %in% cl$tip, C_CLU,
       ifelse(grepl(KNOWN, tr$tip.label), C_KNOWN, ifelse(grepl("^REF", tr$tip.label), C_REF, "grey20"))))
fnt <- ifelse(col != "grey20", 2, 1); tr$tip.label <- nice(tr$tip.label)

draw <- function() {
    ## ---------------- panel A ----------------
  par(mar = c(1.9, 0.2, 0.2, 0.2), ps = 10)
  plot(tr, tip.color = col, font = fnt, cex = 0.64, label.offset = 0.008, no.margin = FALSE, x.lim = c(0, max(node.depth.edgelength(tr)) * 2.3))
  pp <- get("last_plot.phylo", envir = ape:::.PlotPhyloEnv); nn <- Ntip(tr) + seq_len(tr$Nnode)
  lab <- tr$node.label; cexn <- 0.52; placed <- list()
  hit <- function(a, b) a[1] < b[2] && b[1] < a[2] && a[3] < b[4] && b[3] < a[4]
  for (i in order(pp$xx[nn])) { if (lab[i] == "") next
    w <- strwidth(lab[i], cex = cexn); h <- strheight(lab[i], cex = cexn); x <- pp$xx[nn[i]]; y <- pp$yy[nn[i]]
    for (try_ in list(c(0, 0.45), c(0, -1.45), c(-1.1, 0.45), c(-1.1, -1.45), c(-2.2, 0.45))) {
      bx <- c(x - w - 0.15 * w + try_[1] * w, x - 0.15 * w + try_[1] * w, y + try_[2] * h, y + try_[2] * h + h)
      if (!any(vapply(placed, hit, logical(1), b = bx))) break }
    placed[[length(placed) + 1]] <- bx
    rect(bx[1] - 0.05 * w, bx[3], bx[2] + 0.05 * w, bx[4] + 0.15 * h, col = "white", border = NA)
    text(bx[1], bx[3], lab[i], adj = c(0, 0), cex = cexn, col = "grey35") }
  add.scale.bar(length = 0.2, cex = 0.55, lwd = 0.8)
  legend("bottomleft", inset = c(0, 0.03), bty = "n", cex = 0.6, y.intersp = 1.15, text.col = c(C_CAND, C_CLU, C_KNOWN, C_REF),
         legend = c("SVP/DAM-like genes of the Ra05 cluster", "relatives in the matching regions\nof R. ulmifolius and R. occidentalis", "peach PpDAM6", "reference proteins"))
}
png("/tmp/t3/tree/Fig12_fourorange.png", width = W, height = H, units = "in", res = 600); draw(); invisible(dev.off())
