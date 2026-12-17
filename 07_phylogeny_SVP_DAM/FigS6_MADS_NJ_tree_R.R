## =====================================================================================================
## CH2_MADS_Tree_Replot_v2.R   (v2: R. ulmifolius added; reads Phylogeny_Output_v2)
## Clean redraw of the supplementary MADS-box tree (160 proteins: 155 MADS-domain hits from six proteomes + 5 references) from the saved Newick file.
## No alignment, no bootstrapping; takes a few seconds. Companion to CH2_SVP_DAM_Tree_Replot.R.
##   - fan layout so all 160 labels are readable on one page; coloured dot at each tip = species
##   - SVP/DAM-like clade shaded (the clade that holds the two Ra05 candidates, SVP, AGL24 and PpDAM6)
##   - candidates, the other Ra05 SVP/DAM-like genes, PpDAM6 and the reference proteins marked
##   - bootstrap support shown as dots on the nodes (filled >= 90 %, open 70-89 %)
## Run:  source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Phylogeny_Genes/CH2_MADS_Tree_Replot.R")
## =====================================================================================================
dir0 <- "/tmp/t3/tree"
if (!exists("OUT_DIR")) OUT_DIR <- dir0
TREE    <- file.path(OUT_DIR, "MADS_all_NJ.tree")
CAND    <- c("Ruarg.5G342100", "Ruarg.5G342200")                          # GWAS candidates
CL      <- read.csv(file.path(OUT_DIR, "SVP_DAM_cluster_by_species.csv"), stringsAsFactors = FALSE)
RA05    <- unique(c("Ruarg.5G341900", "Ruarg.5G342000", CAND, CL$gene))     # SVP/DAM-like genes of the Ra05 cluster and its matching regions (Ru05, Ro05)
KNOWN   <- c("Prupe.1G531700")                                            # PpDAM6
SVP_PATTERN <- "AT2G22540|SVP"                                            # same anchor as the pipeline when it cut the clade

suppressPackageStartupMessages(library(ape))
tr <- read.tree(TREE)
if (!is.rooted(tr)) { og <- grep("AP1", tr$tip.label, value = TRUE); if (length(og)) tr <- root(tr, og[1], resolve.root = TRUE) }
nl <- suppressWarnings(as.numeric(tr$node.label)); if (max(nl, na.rm = TRUE) <= 1) nl <- nl * 100   # file stores proportions
tr$node.label <- nl

## ---- SVP/DAM clade, found the same way as in CH2_SVP_DAM_Phylogeny.R (MRCA of candidates + SVP-like references) ----
tips0 <- tr$tip.label
anch  <- c(grep(paste(CAND, collapse = "|"), tips0, value = TRUE), grep(SVP_PATTERN, tips0[grepl("^REF", tips0)], value = TRUE))
cnode <- getMRCA(tr, anch); clade <- extract.clade(tr, cnode)$tip.label
cat("SVP/DAM clade:", length(clade), "proteins; node support", round(nl[cnode - Ntip(tr)]), "%\n")

## ---- readable labels (gene IDs already identify the species; the dot colour repeats it) ----
sp    <- sub("\\|.*$", "", tips0); id <- sub("^[^|]*\\|", "", tips0)
lab   <- id
lab[sp == "pear"] <- sub("^drPyrComm\\.bdh\\.v2\\.1a1\\.", "Pcom.", id[sp == "pear"])
lab[sp == "REF"]  <- c(AT2G22540_SVP = "AtSVP (AT2G22540)", "CAB79364.1_MADS-box_protein_AGL24_Arabidopsis_thaliana" = "AtAGL24 (CAB79364.1)",
                       "OAP14244.1_AP1_Arabidopsis_thaliana" = "AtAP1 (OAP14244.1)", "OAP11267.1_SOC1_Arabidopsis_thaliana" = "AtSOC1 (OAP11267.1)",
                       "AKM27770.1_SVP-like_protein_Prunus_pseudocerasus" = "PpsSVP-like (AKM27770.1)")[id[sp == "REF"]]
if (anyNA(lab)) { cat("Unlabelled reference IDs, kept as is:", id[is.na(lab)], "\n"); lab[is.na(lab)] <- id[is.na(lab)] }

spcol <- c(Hillquist = "#D55E00", ulmifolius = "#0072B2", black_raspberry = "#E69F00", strawberry_vesca = "#CC79A7", apple_GDDH13 = "#009E73", pear = "#56B4E9", peach = "#6A3D9A", REF = "black")   # colour-blind-safe set (checked with the validator; shapes repeat the genus as a second cue)
spshp <- c(Hillquist = 21, ulmifolius = 21, black_raspberry = 21, strawberry_vesca = 23, apple_GDDH13 = 24, pear = 25, peach = 22, REF = 8)   # Rubus = circle, Fragaria = diamond, Malus = triangle, Pyrus = inverted triangle, Prunus = square, reference = star
spnm  <- c(Hillquist = "R. argutus 'Hillquist'", ulmifolius = "R. ulmifolius", black_raspberry = "R. occidentalis", strawberry_vesca = "F. vesca",
           apple_GDDH13 = "M. domestica", pear = "P. communis", peach = "P. persica", REF = "reference protein")
isCand <- id %in% CAND; isRa05 <- id %in% RA05; isKnown <- id %in% KNOWN; isRef <- sp == "REF"
bold   <- isCand | isRa05 | isKnown | isRef

tr <- ladderize(tr)                                                       # re-order tips; carry the per-tip info along by name
ix <- match(tr$tip.label, tips0)
lab <- lab[ix]; sp <- sp[ix]; isCand <- isCand[ix]; isRa05 <- isRa05[ix]; isKnown <- isKnown[ix]; isRef <- isRef[ix]; bold <- bold[ix]
inClade <- tr$tip.label %in% clade
cnode2  <- getMRCA(tr, clade)
txtcol  <- ifelse(isCand, "#B03A00", ifelse(bold, "black", "grey25"))
lab <- gsub("_", " ", lab); lab[!(inClade | bold)] <- ""                                              # label only the SVP/DAM-like clade and the marked genes (Rhys: too crowded)
raw <- tr$tip.label; tr$tip.label <- lab

DOT <- 1.35                                                               # tip dot size: 3 x the previous 0.45 (supervisor request, more visible colour coding)
LIM <- 1.95                                                               # half-width of the plot area (tree radius is about 1.55)
plot(tr, type = "fan", show.tip.label = FALSE, plot = FALSE)
lp0 <- get("last_plot.phylo", envir = get(".PlotPhyloEnv", envir = asNamespace("ape")))
RMAX <- max(sqrt(lp0$xx[seq_len(Ntip(tr))]^2 + lp0$yy[seq_len(Ntip(tr))]^2)); RL <- RMAX + 0.05   # label ring
CEX <- 0.78
LIM <- RL + 0.62
draw <- function() {
  par(mar = c(1, 1, 4.2, 1), xpd = NA)
  plot(tr, type = "fan", show.tip.label = FALSE, edge.color = "grey30", edge.width = 0.7, no.margin = FALSE, x.lim = c(-LIM, LIM), y.lim = c(-LIM, LIM))
  lim <- LIM
  lp <- get("last_plot.phylo", envir = get(".PlotPhyloEnv", envir = asNamespace("ape"))); n <- Ntip(tr)
  ## shaded wedge behind the SVP/DAM clade (from the clade's root node out past the labels)
  th <- atan2(lp$yy[seq_len(n)][inClade], lp$xx[seq_len(n)][inClade]); th <- sort(th)
  gaps <- diff(c(th, th[1] + 2 * pi)); k <- which.max(gaps); a0 <- th[(k %% length(th)) + 1]; a1 <- th[k]; if (a1 < a0) a1 <- a1 + 2 * pi
  half <- (2 * pi / n) / 2; a0 <- a0 - half; a1 <- a1 + half
  r_in  <- sqrt(lp$xx[cnode2]^2 + lp$yy[cnode2]^2) * 0.985
  r_out <- RL + max(strwidth(lab[inClade], cex = CEX, font = 2)) + 0.03
  aa <- seq(a0, a1, length.out = 80)
  polygon(c(r_in * cos(aa), rev(r_out * cos(aa))), c(r_in * sin(aa), rev(r_out * sin(aa))), col = adjustcolor("#0072B2", 0.09), border = NA)
  am <- (a0 + a1) / 2
  lines((r_out * 1.012) * cos(aa), (r_out * 1.012) * sin(aa), col = "#0072B2", lwd = 1.4)
  text((r_out * 1.045) * cos(am), (r_out * 1.045) * sin(am), "SVP/DAM-like clade", srt = (am * 180 / pi) %% 360 - ifelse(cos(am) < 0, 180, 0) + 90 * 0,
       cex = 0.75, font = 2, col = "#0072B2", adj = c(0.5, 0.5))
  ## labels of the clade and the marked genes, on one ring
  for (i in which(lab != "")) { th <- atan2(lp$yy[i], lp$xx[i]); left <- cos(th) < 0
    segments(lp$xx[i], lp$yy[i], RL * cos(th), RL * sin(th), lty = 3, col = "grey45", lwd = 0.6)
    text((RL + 0.012) * cos(th), (RL + 0.012) * sin(th), lab[i], srt = th * 180 / pi + ifelse(left, 180, 0), adj = c(ifelse(left, 1, 0), 0.5), cex = CEX, font = ifelse(bold[i], 2, 1), col = txtcol[i]) }
  ## tip symbols
  tiplabels(pch = spshp[sp], bg = spcol[sp], col = ifelse(isRef, "black", "grey20"), cex = ifelse(isRef, DOT * 0.9, DOT), lwd = ifelse(isRef, 1.4, 0.5), adj = c(0.5, 0.5))
  tiplabels(pch = 21, bg = NA, col = "black", cex = ifelse(isCand, DOT * 1.55, ifelse(isKnown, DOT * 1.55, 0)), lwd = 1.8, adj = c(0.5, 0.5))
  ## node support
  nn <- Ntip(tr) + seq_len(tr$Nnode); s <- tr$node.label
  nodelabels(node = nn[!is.na(s) & s >= 90], pch = 16, cex = 0.32, col = "grey10")
  nodelabels(node = nn[!is.na(s) & s >= 70 & s < 90], pch = 1, cex = 0.32, col = "grey10", lwd = 0.6)
  ## legend and titles
  legend("topleft", inset = c(0.0, 0.0), bty = "n", cex = 0.62, title = "Species", title.font = 2, pch = unname(spshp[c("Hillquist", "ulmifolius", "black_raspberry", "strawberry_vesca", "apple_GDDH13", "pear", "peach", "REF")]),
         pt.bg = spcol[c("Hillquist", "ulmifolius", "black_raspberry", "strawberry_vesca", "apple_GDDH13", "pear", "peach", "REF")], col = c(rep("grey20", 7), "black"), pt.cex = 1.6,
         legend = spnm[c("Hillquist", "ulmifolius", "black_raspberry", "strawberry_vesca", "apple_GDDH13", "pear", "peach", "REF")])
  legend("bottomleft", inset = c(0.0, 0.0), bty = "n", cex = 0.62, title = "Marked genes and support", title.font = 2,
         pch = c(21, 21, NA, 16, 1), pt.cex = c(1.9, 1.9, NA, 0.7, 0.7), y.intersp = 1.5, x.intersp = 1.8, pt.bg = NA, col = "black", pt.lwd = 1.4,
         text.col = c("#B03A00", "black", "black", "black", "black"),
         legend = c("Ra05 candidates (ringed, orange text)", "PpDAM6, Prupe.1G531700 (ringed)", "bold = other cluster genes (Ra05, Ru05, Ro05), references",
                    "node bootstrap >= 90 %", "node bootstrap 70-89 %"))
  mtext(paste0("Supplementary figure: MADS-domain proteins similar to the Ra05 candidates (", Ntip(tr) - 5, " proteins from seven Rosaceae proteomes + 5 references)"), side = 3, line = 2.7, cex = 0.8, font = 2)
  mtext("Neighbour-joining tree (WAG distances, 100 bootstrap replicates), rooted on Arabidopsis AP1. Proteins >= 100 aa with >= 50 % MADS-domain identity to the candidates.", side = 3, line = 1.3, cex = 0.55)
  mtext("Labels are shown for the SVP/DAM-like clade and the marked genes only. Scale bar = substitutions per site", side = 3, line = 0.5, cex = 0.55)
  add.scale.bar(x = lim * 0.45, y = -lim * 0.97, length = 0.2, cex = 0.6, lwd = 1)
}
for (dev in c("pdf", "png")) {
  f <- file.path(OUT_DIR, paste0("Fig_MADS_all_tree_clean_v4.", dev))
  if (dev == "pdf") pdf(f, width = 11, height = 11) else png(f, width = 11, height = 11, units = "in", res = 300)
  draw(); invisible(dev.off()) }
cat("Saved:", file.path(OUT_DIR, "Fig_MADS_all_tree_clean_v4.pdf"), "and .png\n")

## ---- where the Ra05 array and the candidates sit (printed so you can paste it back) ----
D <- cophenetic(tr)
cat("\nHillquist genes inside the SVP/DAM-like clade (", sum(sp == "Hillquist" & inClade), "of", sum(sp == "Hillquist"), "Hillquist MADS proteins ):\n")
print(sort(lab[sp == "Hillquist" & inClade]))
cat("\nNearest tips to each candidate (patristic distance):\n")
for (cn in CAND) { d <- sort(D[cn, ]); cat(cn, ":", paste(names(d)[2:6], round(d[2:6], 3), collapse = "; "), "\n") }
