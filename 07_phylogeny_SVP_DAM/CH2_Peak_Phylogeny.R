## =====================================================================================================
## CH2_Peak_Phylogeny.R        (R-only; same tools as CH2_SVP_DAM_Phylogeny.R: ape, phangorn, msa)
## Gene tree for the gene under a GWAS peak, built the same way as the SVP/DAM tree:
##   1. lists every Hillquist gene within +-WINDOW_KB of the lead marker (and inside the locus) from the GFF3,
##   2. takes the gene that contains / is closest to the lead marker as the seed (or the genes you name in SEED_GENES),
##   3. finds its homologs in the Hillquist, black raspberry, strawberry, apple, peach and pear proteomes (local alignment score),
##   4. aligns them, builds a distance tree of all homologs (supplementary tree, with bootstrap) and a maximum-likelihood tree
##      of the clade around the seed (JTT/LG/WAG + G, bootstrap),
##   5. draws both trees (fan layout for the broad tree, rectangular for the clade) and writes the tables.
## Default peak = top low-chill peak of the K2 run: Ra05:34,864,163 (BB90_2025_2026 additive 12.8; BB10_2025_2026 11.2).
## Everything goes to its own output folder, so nothing from the SVP/DAM run is overwritten.
## Run:  source("C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Phylogeny_Genes/CH2_Peak_Phylogeny.R")
## Paste the console output back (it prints the gene table around the peak and what the seed is).
## =====================================================================================================

## ================= SETTINGS =================
dir0 <- Sys.getenv("CH2_PHYLO_DIR", "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Phylogeny_Genes")
HILL_FA  <- file.path(dir0, "Rargutus_840_v1.2.protein.edited.fa")
HILL_GFF <- file.path(dir0, "Rargutus_840_v1.2.gene_exon.edited.gff3")
OTHER <- c(                                           # species label = proteome FASTA; files that do not exist are skipped
  black_raspberry  = file.path(dir0, "Rubus_occ_V3.proteins.fasta"),
  strawberry_vesca = file.path(dir0, "Fragaria_vesca_v4.0.a2.proteins.fa"),
  apple_GDDH13     = file.path(dir0, "GDDH13_1-1_prot.fasta"),
  peach            = file.path(dir0, "Prunus_persica_v2.0.a1.primaryTrs.pep.fa"),
  pear             = file.path(dir0, "proteins.fa"),
  arabidopsis      = file.path(dir0, "TAIR10_pep.fa"))  # optional (skipped if absent): gives the tree an Arabidopsis ortholog / outgroup
REFS_FA <- file.path(dir0, "reference_seeds.fa")       # optional: reference proteins; only those similar to the seed are used

PEAK_CHR   <- "Ra05"                                   # lead marker of the top low-chill peak (K2: Ra05:34864163_C/T)
PEAK_POS   <- 34864163
LOCUS      <- c(34864116, 35060045)                    # start / end of the K2 locus for BB90_2025_2026 (set NULL if unknown)
WINDOW_KB  <- 100                                      # genes within this distance of the lead marker are listed
SEED_GENES <- NULL                                     # NULL = gene containing / closest to the lead marker; or e.g. c("Ruarg.5G343000")
MAX_SEED_KB <- 50                                      # warn if the closest gene is further than this from the lead marker

MIN_RATIO <- 0.30                                      # keep proteins scoring >= this fraction of the seed's self-score (relaxed to 0.15 if too few)
MIN_SEQS <- 20; MAX_PER_SPECIES <- 10; MIN_LEN <- 100  # homolog set: at least ~20 proteins, at most 10 per species, >= 100 aa
PREFILTER <- 300                                       # per proteome, the 300 proteins sharing most 3-mers with the seed get the full alignment score
CLADE_MIN <- 12; CLADE_MAX <- 45                       # size limits of the clade used for the ML tree
BOOT <- 100                                            # bootstrap replicates (use 20 for a quick test)
OUT_DIR <- file.path(dir0, paste0("Phylogeny_Output_Peak_", PEAK_CHR, "_", PEAK_POS))
## ============================================

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
for (pk in c("ape", "phangorn")) if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
suppressPackageStartupMessages({ library(ape); library(phangorn) })

## ---- helpers (base R) ----
resolve_path <- function(f) { if (!file.exists(f) || !dir.exists(f)) return(f)
  ff <- list.files(f, full.names = TRUE, recursive = TRUE); ff <- ff[!dir.exists(ff)]
  if (!length(ff)) stop("Folder is empty: ", f); ff[which.max(file.size(ff))] }
read_fa <- function(f) { x <- readLines(f, warn = FALSE); h <- which(startsWith(x, ">")); nm <- sub("^>", "", x[h]); end <- c(h[-1] - 1, length(x))
  s <- mapply(function(a, b) gsub("[^A-Za-z]", "", paste(x[(a + 1):b], collapse = "")), h, end); names(s) <- nm; s }
id_of   <- function(h) sub("\\s.*$", "", h)
gene_of <- function(id) sub("(\\.t?\\d+|-R[A-Z]|\\.mRNA\\.?\\d*)$", "", id)
load_proteome <- function(f) { f <- resolve_path(f); s <- read_fa(f); names(s) <- id_of(names(s)); s <- s[order(-nchar(s))]
  g <- gene_of(names(s)); s <- s[!duplicated(g)]; names(s) <- gene_of(names(s)); toupper(sub("\\*$", "", s)) }
k3 <- function(p) { n <- nchar(p); if (n < 3) character(0) else unique(substring(p, 1:(n - 2), 3:n)) }
safe_root <- function(tr, og) { if (!length(og)) return(midpoint(tr))
  tryCatch(root(tr, og, resolve.root = TRUE), error = function(e) tryCatch(root(tr, og[1], resolve.root = TRUE), error = function(e2) midpoint(tr))) }
if (!exists("align_fun")) align_fun <- function(sel) {  # multiple alignment; can be overridden before sourcing (used for testing)
  if (!requireNamespace("msa", quietly = TRUE)) { if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager"); BiocManager::install("msa", update = FALSE, ask = FALSE) }
  aa <- Biostrings::AAStringSet(sel); aln <- tryCatch(msa::msaClustalOmega(aa), error = function(e) msa::msaMuscle(aa)); as.matrix(aln) }

## ---- 1. Hillquist genes around the peak ----
cat("\n== 1. Hillquist genes around", paste0(PEAK_CHR, ":", format(PEAK_POS, big.mark = ",")), "==\n")
hill <- load_proteome(HILL_FA); cat("Hillquist proteins (longest per gene):", length(hill), "\n")
g <- read.delim(resolve_path(HILL_GFF), header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE)
g <- g[g$V3 == "gene", ]; g$gene <- gene_of(sub(".*ID=([^;]+).*", "\\1", g$V9)); g <- g[order(g$V1, g$V4), ]
g$order <- ave(g$V4, g$V1, FUN = seq_along)
g$note <- vapply(g$V9, function(a) { m <- regmatches(a, regexpr("(Note|product|description)=[^;]+", a)); if (length(m)) substr(m, 1, 70) else "" }, "")
gc <- g[g$V1 == PEAK_CHR, ]
if (!nrow(gc)) stop("No genes on chromosome ", PEAK_CHR, ". Chromosome names in the GFF3: ", paste(head(unique(g$V1), 12), collapse = ", "))
gc$gap_bp <- pmax(0, pmax(gc$V4 - PEAK_POS, PEAK_POS - gc$V5)); gc$dist_kb <- round(gc$gap_bp / 1000, 1)
gc$in_locus <- if (is.null(LOCUS)) NA else gc$V5 >= LOCUS[1] & gc$V4 <= LOCUS[2]
gc$protein_aa <- ifelse(gc$gene %in% names(hill), nchar(hill[match(gc$gene, names(hill))]), NA)
win <- gc[gc$gap_bp <= WINDOW_KB * 1000 | gc$in_locus %in% TRUE, c("gene", "V4", "V5", "V7", "order", "dist_kb", "in_locus", "protein_aa", "note")]
names(win)[2:5] <- c("start", "end", "strand", "gene_order")
cat("Genes within", WINDOW_KB, "kb of the lead marker or inside the locus (dist_kb = 0 means the marker is inside the gene):\n"); print(win, row.names = FALSE)
write.csv(win, file.path(OUT_DIR, "Peak_genes_in_window.csv"), row.names = FALSE)

## ---- 2. Seed gene(s) ----
if (is.null(SEED_GENES)) { cand <- gc[!is.na(gc$protein_aa), ]; cand <- cand[order(cand$gap_bp), ]
  if (!nrow(cand)) stop("No gene with a protein near the peak. Check HILL_FA / HILL_GFF.")
  seed_ids <- cand$gene[1]
  cat("\nSeed = the closest gene with a protein:", seed_ids, "(", cand$dist_kb[1], "kb from the lead marker,", cand$protein_aa[1], "aa )\n")
  if (cand$dist_kb[1] > MAX_SEED_KB) cat("WARNING: the closest gene is further than", MAX_SEED_KB, "kb away; choose the seed yourself from the table above (SEED_GENES) if you have a better candidate.\n")
} else { seed_ids <- SEED_GENES; if (!all(seed_ids %in% names(hill))) stop("Seed(s) not in the Hillquist proteome: ", paste(setdiff(seed_ids, names(hill)), collapse = ", ")); cat("\nSeed(s) set by you:", seed_ids, "\n") }
seeds <- hill[seed_ids]; print(data.frame(seed = names(seeds), length_aa = nchar(seeds), N_terminus = substr(seeds, 1, 30)), row.names = FALSE)
cat("\nSeed protein(s) in FASTA form (paste into NCBI BLASTP, organism Arabidopsis thaliana, to find the Arabidopsis ortholog for reference_seeds.fa):\n"); cat(paste0(">", names(seeds), "\n", seeds, "\n"), sep = "")

## ---- 3. Homolog search in every proteome ----
cat("\n== 3. Homolog search ==\n")
props <- list(Hillquist = hill)
for (sp in names(OTHER)) if (file.exists(OTHER[[sp]])) { props[[sp]] <- load_proteome(OTHER[[sp]]); cat(sprintf("%-18s %6d genes | first IDs: %s\n", sp, length(props[[sp]]), paste(head(names(props[[sp]]), 2), collapse = ", "))) } else cat("skipped (file not found):", sp, "\n")
if (file.exists(REFS_FA)) { rf <- read_fa(REFS_FA); names(rf) <- gsub("_+$", "", gsub("[^A-Za-z0-9.|-]+", "_", names(rf))); props[["REF"]] <- toupper(sub("\\*$", "", rf)); cat("reference proteins:", length(rf), "\n") }
have_bs <- requireNamespace("Biostrings", quietly = TRUE)
if (!have_bs) cat("NOTE: Biostrings not found; ranking by shared 3-mers only (install msa/Biostrings for alignment scores).\n")
align_score <- function(pv, seed) {
  if (have_bs) { r <- tryCatch(as.numeric(Biostrings::pairwiseAlignment(Biostrings::AAStringSet(pv), Biostrings::AAString(seed), type = "local", substitutionMatrix = "BLOSUM62", gapOpening = 10, gapExtension = 1, scoreOnly = TRUE)), error = function(e) NULL)
    if (!is.null(r) && length(r) == length(pv)) return(r) }
  sk <- k3(seed); vapply(pv, function(p) sum(k3(p) %in% sk), 0) }
self <- vapply(seeds, function(s) align_score(s, s), 0)
seedK <- unique(unlist(lapply(seeds, k3)))
allhits <- do.call(rbind, lapply(names(props), function(sp) { pr <- props[[sp]]; pr <- pr[nchar(pr) >= MIN_LEN]
  ks <- vapply(pr, function(p) sum(k3(p) %in% seedK), 0L); top <- names(sort(ks, decreasing = TRUE))[seq_len(min(PREFILTER, length(ks)))]
  sc <- sapply(seeds, function(s) align_score(pr[top], s)); if (is.null(dim(sc))) sc <- matrix(sc, ncol = length(seeds))
  ratio <- apply(sweep(sc, 2, self, "/"), 1, max)
  cat(sprintf("%-18s scored %d of %d proteins | best ratio %.2f\n", sp, length(top), length(pr), max(ratio)))
  data.frame(species = sp, gene = top, ratio = round(ratio, 3), length_aa = nchar(pr[top]), stringsAsFactors = FALSE) }))
thr <- if (have_bs) MIN_RATIO else 0.10
pick <- function(t) { s <- allhits[allhits$ratio >= t & allhits$length_aa >= MIN_LEN, ]
  s <- do.call(rbind, lapply(split(s, s$species), function(d) head(d[order(-d$ratio), ], MAX_PER_SPECIES)))
  s <- rbind(s, allhits[allhits$species == "Hillquist" & allhits$gene %in% seed_ids, ]); s[!duplicated(s[, c("species", "gene")]), ] }
hits <- pick(thr); while (nrow(hits) < MIN_SEQS && thr > 0.15) { thr <- thr - 0.05; hits <- pick(thr) }
hits <- hits[order(hits$species, -hits$ratio), ]; rownames(hits) <- NULL
cat("\nratio threshold used:", thr, "| homologs kept:", nrow(hits), "\n"); print(table(hits$species))
write.csv(hits, file.path(OUT_DIR, "Peak_homologs.csv"), row.names = FALSE)
cat("\nHillquist homologs:\n"); print(hits[hits$species == "Hillquist", ], row.names = FALSE)

## ---- 4. Where the Hillquist homologs sit (tandem copies, same chromosome as the peak) ----
hh <- merge(hits[hits$species == "Hillquist", ], g[, c("gene", "V1", "V4", "V5", "V7", "order")], by = "gene", all.x = TRUE)
names(hh)[names(hh) %in% c("V1", "V4", "V5", "V7")] <- c("chr", "start", "end", "strand")
hh$dist_to_peak_kb <- ifelse(hh$chr == PEAK_CHR, round(pmax(0, pmax(hh$start - PEAK_POS, PEAK_POS - hh$end)) / 1000, 1), NA)
hh$is_seed <- hh$gene %in% seed_ids; hh$near_peak <- !is.na(hh$dist_to_peak_kb) & hh$dist_to_peak_kb <= WINDOW_KB; hh <- hh[order(hh$chr, hh$start), ]
cat("\n== 4. Hillquist homologs, genome positions ==\n"); print(hh[, c("gene", "ratio", "length_aa", "chr", "start", "end", "strand", "dist_to_peak_kb", "is_seed", "near_peak")], row.names = FALSE)
write.csv(hh, file.path(OUT_DIR, "Peak_Hillquist_homolog_positions.csv"), row.names = FALSE)

## ---- 5. Sequences and alignment ----
sel <- unlist(lapply(seq_len(nrow(hits)), function(i) { p <- props[[hits$species[i]]][hits$gene[i]]; names(p) <- paste0(hits$species[i], "|", hits$gene[i]); p }))
names(sel) <- substr(names(sel), 1, 60)
writeLines(as.vector(rbind(paste0(">", names(sel)), sel)), file.path(OUT_DIR, "Peak_sequences_for_tree.fa"))
cat("\n== 5. aligning", length(sel), "proteins (can take several minutes)...\n")
m <- align_fun(sel); m <- m[names(sel), , drop = FALSE]; ncol0 <- ncol(m); m <- m[, colMeans(m == "-") <= 0.5, drop = FALSE]
cat("alignment length:", ncol0, "| after removing columns with >50% gaps:", ncol(m), "\n")
write.csv(data.frame(label = rownames(m), aligned = apply(m, 1, paste, collapse = "")), file.path(OUT_DIR, "Peak_alignment_trimmed.csv"), row.names = FALSE)
phy <- phyDat(m, type = "AA")

## ---- 6. Distance tree of all homologs (supplementary tree) ----
cat("\n== 6. Distance tree of all homologs (WAG, ", BOOT, " bootstrap replicates) ==\n", sep = "")
nj <- midpoint(NJ(dist.ml(phy, model = "WAG")))
bsnj <- bootstrap.phyDat(phy, function(x) NJ(dist.ml(x, model = "WAG")), bs = BOOT)
nj$node.label <- plotBS(nj, bsnj, type = "none")$node.label
write.tree(nj, file.path(OUT_DIR, "Peak_all_homologs_NJ.tree"))

## ---- 7. Clade around the seed and ML tree ----
cat("\n== 7. Clade around the seed(s) and ML tree ==\n")
sd_tips <- paste0("Hillquist|", seed_ids); sd_tips <- substr(sd_tips, 1, 60)
parent <- function(tr, n) tr$edge[tr$edge[, 2] == n, 1]
node <- if (length(sd_tips) > 1) getMRCA(nj, sd_tips) else parent(nj, match(sd_tips, nj$tip.label))
clade <- extract.clade(nj, node)$tip.label
while (length(clade) < min(CLADE_MIN, Ntip(nj)) && node != Ntip(nj) + 1) { node <- parent(nj, node); clade <- extract.clade(nj, node)$tip.label }
D <- cophenetic(nj)
if (length(clade) > CLADE_MAX) clade <- names(sort(apply(D[clade, sd_tips, drop = FALSE], 1, min)))[1:CLADE_MAX]
rest <- setdiff(nj$tip.label, clade); og <- if (length(rest)) names(sort(apply(D[rest, sd_tips, drop = FALSE], 1, min)))[seq_len(min(3, length(rest)))] else character(0)
cat("tips in the clade:", length(clade), "| outgroup tips (closest outside the clade):", paste(og, collapse = ", "), "\n"); print(table(sub("\\|.*", "", clade)))
sub_m <- m[c(clade, og), , drop = FALSE]; sub_m <- sub_m[, colMeans(sub_m == "-") <= 0.5, drop = FALSE]; sphy <- phyDat(sub_m, type = "AA")
cat("model selection...\n"); mt <- modelTest(sphy, model = c("LG", "WAG", "JTT"), G = TRUE, I = FALSE, multicore = FALSE)
best <- mt$Model[which.min(mt$BIC)]; cat("best model (BIC):", best, "\n"); print(mt[, c("Model", "logLik", "BIC")])
bm <- sub("\\+.*", "", best); fit0 <- pml(NJ(dist.ml(sphy, model = "WAG")), sphy, model = bm, k = 4)
fit <- optim.pml(fit0, model = bm, optGamma = TRUE, optNni = TRUE, rearrangement = "NNI", control = pml.control(trace = 0))
cat("bootstrapping (", BOOT, "replicates; slow)...\n")
bs <- bootstrap.pml(fit, bs = BOOT, optNni = TRUE, multicore = FALSE, control = pml.control(trace = 0))
ml <- safe_root(fit$tree, og); ml$node.label <- plotBS(ml, bs, type = "none")$node.label
write.tree(ml, file.path(OUT_DIR, "Peak_clade_ML.tree"))
cat("\nClosest tips to the seed(s) in the ML tree (patristic distance):\n"); Dm <- cophenetic(ml)
for (s in sd_tips) { d <- sort(Dm[s, ]); cat(s, "->", paste(names(d)[2:6], round(d[2:6], 3), collapse = "; "), "\n") }

## ---- 8. Clean figures ----
spcol <- c(Hillquist = "#D55E00", black_raspberry = "#E69F00", strawberry_vesca = "#CC79A7", apple_GDDH13 = "#009E73", pear = "#56B4E9", peach = "#0072B2", arabidopsis = "#7A7A00", REF = "black")
spnm  <- c(Hillquist = "R. argutus 'Hillquist'", black_raspberry = "R. occidentalis", strawberry_vesca = "F. vesca", apple_GDDH13 = "M. domestica", pear = "P. communis", peach = "P. persica", arabidopsis = "A. thaliana", REF = "reference protein")
near_ids <- paste0("Hillquist|", hh$gene[hh$near_peak]); near_ids <- substr(near_ids, 1, 60)
pct <- function(tr) { nl <- suppressWarnings(as.numeric(tr$node.label)); if (all(is.na(nl))) nl[] <- 0; if (max(nl, na.rm = TRUE) <= 1) nl <- nl * 100; nl }
nice <- function(x) { sp <- sub("\\|.*$", "", x); id <- sub("^[^|]*\\|", "", x); id <- sub("^drPyrComm\\.bdh\\.v2\\.1a1\\.", "Pcom.", id); id <- gsub("_", " ", id); ifelse(sp == "REF", substr(id, 1, 34), id) }
peak_txt <- paste0(PEAK_CHR, ":", format(PEAK_POS, big.mark = ","))

fan_fig <- function(tr, clade, file, dev) {
  tr <- ladderize(tr); nl <- pct(tr); n <- Ntip(tr); sp <- sub("\\|.*$", "", tr$tip.label)
  isSeed <- tr$tip.label %in% sd_tips; isNear <- tr$tip.label %in% near_ids; inCl <- tr$tip.label %in% clade
  lab <- nice(tr$tip.label); txtcol <- ifelse(isSeed, "#B03A00", ifelse(isNear, "black", "grey25")); bold <- isSeed | isNear | sp == "REF"
  tr$node.label <- nl; cn <- getMRCA(tr, clade)
  if (dev == "pdf") pdf(file, width = 11, height = 11) else png(file, width = 11, height = 11, units = "in", res = 300)
  par(mar = c(1, 1, 3, 1), xpd = NA); plot.new()
  Win <- max(strwidth(lab, units = "inches", cex = 0.6, font = 2)); LIM <- 5.3 * max(node.depth.edgelength(tr)) / max(2, 5.3 - Win - 0.4); tr$tip.label <- lab
  ok <- tryCatch({ plot(tr, type = "fan", tip.color = txtcol, font = ifelse(bold, 2, 1), cex = 0.6, label.offset = 0.015 * LIM, align.tip.label = TRUE,
                        edge.color = "grey30", edge.width = 0.7, x.lim = c(-LIM, LIM), y.lim = c(-LIM, LIM)); TRUE }, error = function(e) FALSE)
  if (!ok) plot(tr, type = "fan", tip.color = txtcol, font = ifelse(bold, 2, 1), cex = 0.6, edge.color = "grey30", edge.width = 0.7, x.lim = c(-LIM, LIM), y.lim = c(-LIM, LIM))
  lp <- get("last_plot.phylo", envir = get(".PlotPhyloEnv", envir = asNamespace("ape")))
  th <- sort(atan2(lp$yy[seq_len(n)][inCl], lp$xx[seq_len(n)][inCl])); gp <- diff(c(th, th[1] + 2 * pi)); k <- which.max(gp)
  a0 <- th[(k %% length(th)) + 1]; a1 <- th[k]; if (a1 < a0) a1 <- a1 + 2 * pi; hf <- pi / n; a0 <- a0 - hf; a1 <- a1 + hf
  r_in <- sqrt(lp$xx[cn]^2 + lp$yy[cn]^2) * 0.985; r_out <- max(sqrt(lp$xx[seq_len(n)]^2 + lp$yy[seq_len(n)]^2)) + 0.025 * LIM + max(strwidth(lab[inCl], cex = 0.6, font = 2))
  aa <- seq(a0, a1, length.out = 80); polygon(c(r_in * cos(aa), rev(r_out * cos(aa))), c(r_in * sin(aa), rev(r_out * sin(aa))), col = adjustcolor("#0072B2", 0.09), border = NA)
  lines(1.012 * r_out * cos(aa), 1.012 * r_out * sin(aa), col = "#0072B2", lwd = 1.4)
  am <- (a0 + a1) / 2; text(1.05 * r_out * cos(am), 1.05 * r_out * sin(am), "clade used for the ML tree", srt = (am * 180 / pi) %% 360, cex = 0.7, font = 2, col = "#0072B2")
  tiplabels(pch = ifelse(sp == "REF", 22, 21), bg = spcol[sp], col = "grey20", cex = 0.55, lwd = 0.4)
  tiplabels(pch = 21, bg = NA, col = "black", cex = ifelse(isSeed, 1.7, 0), lwd = 1.6)
  nn <- n + seq_len(tr$Nnode); nodelabels(node = nn[!is.na(nl) & nl >= 90], pch = 16, cex = 0.32, col = "grey10"); nodelabels(node = nn[!is.na(nl) & nl >= 70 & nl < 90], pch = 1, cex = 0.32, col = "grey10", lwd = 0.6)
  su <- intersect(names(spcol), unique(sp))
  legend("topleft", bty = "n", cex = 0.62, title = "Species", title.font = 2, pch = ifelse(su == "REF", 22, 21), pt.bg = spcol[su], col = "grey20", pt.cex = 0.9, legend = spnm[su])
  legend("bottomleft", bty = "n", cex = 0.62, title = "Marked genes and support", title.font = 2, pch = c(21, NA, 16, 1), pt.cex = c(1.7, NA, 0.7, 0.7), pt.bg = NA, col = "black", pt.lwd = 1.4,
         text.col = c("#B03A00", "black", "black", "black"), legend = c(paste0("seed gene(s) at the peak (ringed, orange text)"), paste0("bold = Hillquist genes within ", WINDOW_KB, " kb of the peak"), "node bootstrap >= 90 %", "node bootstrap 70-89 %"))
  mtext(paste0("Supplementary figure: homologs of ", paste(seed_ids, collapse = ", "), " (low-chill peak ", peak_txt, ")"), side = 3, line = 1.5, cex = 0.85, font = 2)
  mtext(paste0(Ntip(tr), " proteins from the proteomes in the legend. Neighbour-joining tree (WAG distances, ", BOOT, " bootstrap replicates), midpoint-rooted. Scale bar = substitutions per site"), side = 3, line = 0.2, cex = 0.6)
  add.scale.bar(x = LIM * 0.55, y = -LIM * 0.97, length = 0.2, cex = 0.6, lwd = 1); invisible(dev.off()) }

clade_fig <- function(tr, file, dev) {
  tr <- ladderize(tr); nl <- pct(tr); nl[is.na(nl)] <- 0; tr$node.label <- ifelse(nl >= 50, as.character(round(nl)), "")
  sp <- sub("\\|.*$", "", tr$tip.label); isSeed <- tr$tip.label %in% sd_tips; isNear <- tr$tip.label %in% near_ids; isOg <- tr$tip.label %in% og
  txtcol <- ifelse(isSeed, "#B03A00", ifelse(isNear, "black", ifelse(isOg, "grey55", "grey20"))); fnt <- ifelse(isSeed | isNear, 2, ifelse(isOg, 3, 1))
  lab <- nice(tr$tip.label); lab[isOg] <- paste0(lab[isOg], " (outgroup)"); tr$tip.label <- lab
  if (dev == "pdf") pdf(file, width = 9, height = 9) else png(file, width = 9, height = 9, units = "in", res = 300)
  par(mar = c(3, 1, 3, 1)); plot(tr, tip.color = txtcol, font = fnt, cex = 0.7, label.offset = 0.02 * max(node.depth.edgelength(tr)), x.lim = c(0, max(node.depth.edgelength(tr)) * 1.6))
  nodelabels(tr$node.label, frame = "none", cex = 0.5, adj = c(1.15, -0.35), col = "grey35")
  tiplabels(pch = 21, bg = spcol[sp], col = "grey20", cex = 0.7, lwd = 0.4, adj = c(0.5, 0.5))
  tiplabels(pch = 21, bg = NA, col = "black", cex = ifelse(isSeed, 1.7, 0), lwd = 1.6)
  add.scale.bar(length = 0.2, cex = 0.7); mtext("substitutions per site", side = 1, line = 2, cex = 0.7)
  su <- intersect(names(spcol), unique(sp)); legend("bottomleft", inset = c(0, 0.09), bty = "n", cex = 0.65, pch = ifelse(su == "REF", 22, 21), pt.bg = spcol[su], col = "grey20", pt.cex = 0.9, legend = spnm[su])
  mtext(paste0("Clade around ", paste(seed_ids, collapse = ", "), " (low-chill peak ", peak_txt, "): maximum likelihood (", best, ")"), side = 3, line = 1.5, cex = 0.8, font = 2)
  mtext(paste0("node labels = bootstrap % (", BOOT, " replicates, shown if >= 50); orange = seed gene(s); bold = Hillquist genes within ", WINDOW_KB, " kb of the peak"), side = 3, line = 0.3, cex = 0.62)
  invisible(dev.off()) }
for (dv in c("pdf", "png")) { fan_fig(nj, clade, file.path(OUT_DIR, paste0("Fig_Peak_all_homologs_tree.", dv)), dv); clade_fig(ml, file.path(OUT_DIR, paste0("Fig_Peak_clade_ML_tree.", dv)), dv) }
cat("\nDone. Files in:", OUT_DIR, "\n  Peak_genes_in_window.csv, Peak_homologs.csv, Peak_Hillquist_homolog_positions.csv, Peak_sequences_for_tree.fa, Peak_alignment_trimmed.csv,\n  Peak_all_homologs_NJ.tree, Peak_clade_ML.tree, Fig_Peak_all_homologs_tree.pdf/.png, Fig_Peak_clade_ML_tree.pdf/.png\n")
