## =====================================================================================================
## CH2_SVP_DAM_Phylogeny_v2.R  (R-only version; no BLAST, HMMER, MAFFT or IQ-TREE needed)
## v2 (Nov 2026): adds R. ulmifolius (Burbank Thornless, Phytozome 841 v1.1) to the tree and counts the SVP/DAM-like genes in the region
##   that matches the Ra05 candidate cluster in R. argutus, R. ulmifolius and R. occidentalis (Margaret's request).
## Gene tree of the two Ra05 candidates (Ruarg.5G342100, Ruarg.5G342200) with SVP/DAM-like MADS-box proteins.
## Margaret's tasks: (1) put the two Rubus proteins with all SVP-like Hillquist proteins and SVP/DAM proteins of other species,
## (2) check domains and positions / tandem duplicates, (3) one SVP/DAM tree + one broader MADS-box tree.
##
## HOW IT WORKS (everything prints to the console; paste the console output back):
##   1. reads each proteome (longest protein per gene), 2. finds MIKC-type MADS-box proteins by similarity of the N-terminal MADS
##   domain to the two candidates (seed), 3. lists their genome positions and tandem neighbours (needs the GFF3),
##   4. aligns them (R package msa), 5. builds a distance tree of all MADS proteins (supplementary tree), cuts out the clade that
##   holds the candidates and SVP, and 6. builds a maximum-likelihood tree of that clade with bootstrap support (phangorn).
## It runs with whatever files exist; add the other species and the Arabidopsis seeds later and run it again.
## Needs: ape, phangorn (CRAN) and msa (Bioconductor: BiocManager::install("msa")). Installed automatically if missing.
## =====================================================================================================

## ================= SETTINGS =================
if (!exists("dir0")) dir0 <- "C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS/Phylogeny_Genes"   # (set dir0 before sourcing to override)
HILL_FA  <- file.path(dir0, "Rargutus_840_v1.2.protein.edited.fa")
HILL_GFF <- file.path(dir0, "Rargutus_840_v1.2.gene_exon.edited.gff3")
ULM_FA  <- file.path(dir0, "Rulmifolius_841_v1.1.protein.edited.fa")
ULM_GFF <- file.path(dir0, "Rulmifolius_841_v1.1.gene_exon.edited.gff3")     # a folder; the script uses the file inside
OCC_GFF <- file.path(dir0, "Rubus_occ_V3.genes.gff3")                          # a folder; the script uses the file inside
OTHER <- c(                                           # species label = proteome FASTA; files that do not exist are skipped
  ulmifolius      = ULM_FA,
  black_raspberry = file.path(dir0, "Rubus_occ_V3.proteins.fasta"),
  strawberry_vesca = file.path(dir0, "Fragaria_vesca_v4.0.a2.proteins.fa"),
  apple_GDDH13    = file.path(dir0, "GDDH13_1-1_prot.fasta"),
  peach           = file.path(dir0, "Prunus_persica_v2.0.a1.primaryTrs.pep.fa"),
  pear            = file.path(dir0, "proteins.fa"))   # pear (PyrComm_BartlettDH_v2.1.a1); it is a folder, the script uses the file inside
SEEDS_FA <- file.path(dir0, "reference_seeds.fa")     # optional: Arabidopsis SVP/AGL24/SOC1/AP1, AKM27770.1, peach DAM1-6, apple SVP-like...
CAND     <- c("Ruarg.5G342100", "Ruarg.5G342200")
KNOWN <- c(PpDAM6 = "Prupe.1G531700")                  # known genes to colour green (PpDAM6 ID is from Zhao et al. 2023)
SVP_PATTERN <- "AT2G22540|SVP"                         # reference sequences whose header matches are used to cut the SVP/DAM clade
OUT_PATTERN <- "AT2G45660|AT1G69120|SOC1|AP1"          # outgroups (used for rooting if present)
MADS_MIN <- 0.50                                       # minimum identity of the 57-aa MADS domain to the candidates
if (!exists("BOOT")) BOOT <- 100                                            # bootstrap replicates for the ML tree (use 20 for a quick test)
if (!exists("OUT_DIR")) OUT_DIR <- file.path(dir0, "Phylogeny_Output_v2")
## ============================================

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
for (pk in c("ape", "phangorn")) if (!requireNamespace(pk, quietly = TRUE)) install.packages(pk)
suppressPackageStartupMessages({ library(ape); library(phangorn) })

## ---- helpers (base R) ----
resolve_path <- function(f) {                                                  # if f is a folder (extracted archive), use the biggest file inside it
  if (!file.exists(f) || !dir.exists(f)) return(f)
  ff <- list.files(f, full.names = TRUE, recursive = TRUE); ff <- ff[!dir.exists(ff)]
  if (!length(ff)) stop("Folder is empty: ", f); r <- ff[which.max(file.size(ff))]
  cat("  (", basename(f), "is a folder; using", basename(r), ",", file.size(r), "bytes )\n"); r }
read_fa <- function(f) { x <- readLines(f, warn = FALSE); h <- which(startsWith(x, ">"))
  nm <- sub("^>", "", x[h]); end <- c(h[-1] - 1, length(x))
  s <- mapply(function(a, b) gsub("[^A-Za-z]", "", paste(x[(a + 1):b], collapse = "")), h, end)
  names(s) <- nm; s }
id_of   <- function(h) sub("\\s.*$", "", h)                                    # first word of header
gene_of <- function(id) sub("(\\.t?\\d+|-R[A-Z]|\\.mRNA\\.?\\d*)$", "", id)       # strip isoform / transcript suffix
load_proteome <- function(f) { f <- resolve_path(f); s <- read_fa(f); names(s) <- id_of(names(s)); g <- gene_of(names(s))
  s <- s[order(-nchar(s))]; g <- gene_of(names(s)); s <- s[!duplicated(g)]; names(s) <- gene_of(names(s)); toupper(sub("\\*$", "", s)) }
win_ident <- function(p, seed) {                                                # best ungapped identity of seed to any window in first 200 aa
  p <- substr(p, 1, 200); n <- nchar(seed); if (nchar(p) < n) return(0)
  a <- strsplit(seed, "")[[1]]; b <- strsplit(p, "")[[1]]
  max(vapply(seq_len(length(b) - n + 1), function(i) mean(b[i:(i + n - 1)] == a), 0)) }
motif <- function(p) { q <- substr(p, 1, 150); grepl("FS[KR]RR|LCDAE|KR[RK].GL|ELKRI", q) }

safe_root <- function(tr, og) { if (!length(og)) return(midpoint(tr))
  tryCatch(root(tr, og, resolve.root = TRUE), error = function(e) root(tr, og[1], resolve.root = TRUE)) }   # falls back to one outgroup tip if they are not monophyletic

## ---- 1. Hillquist proteome and candidates ----
cat("\n== 1. Hillquist proteome ==\n"); hill <- load_proteome(HILL_FA)
cat("genes (longest protein per gene):", length(hill), "\n"); cat("example gene IDs:", head(names(hill), 3), "\n")
cand <- hill[names(hill) %in% CAND]
if (length(cand) < 2) { cat("Candidates found:", names(cand), "\nGene IDs containing 5G3421/5G3422:\n"); print(grep("5G3421|5G3422", names(hill), value = TRUE)); stop("Check the CAND IDs above.") }
cat("candidates:\n"); print(data.frame(gene = names(cand), length_aa = nchar(cand), N_terminus = substr(cand, 1, 30)), row.names = FALSE)
seeds <- substr(cand, 1, 57)
cat("MADS-domain identity between the two candidates:", round(mean(strsplit(seeds[1], "")[[1]] == strsplit(seeds[2], "")[[1]]), 2), "\n")

## ---- 2. MADS-box screen in every proteome ----
screen <- function(prot, sp) { keep <- vapply(prot, motif, TRUE); pp <- prot[keep]
  sc <- vapply(pp, function(p) max(vapply(seeds, function(s) win_ident(p, s), 0)), 0)
  d <- data.frame(species = sp, gene = names(pp), score = round(sc, 2), length_aa = nchar(pp), stringsAsFactors = FALSE)
  d[d$score >= MADS_MIN, ] }
cat("\n== 2. MADS-box screen (identity of the MADS domain to the candidates >=", MADS_MIN, ") ==\n")
props <- list(Hillquist = hill)
for (sp in names(OTHER)) if (file.exists(OTHER[[sp]])) { props[[sp]] <- load_proteome(OTHER[[sp]])
  cat(sprintf("%-18s %6d genes | first IDs: %s\n", sp, length(props[[sp]]), paste(head(names(props[[sp]]), 2), collapse = ", "))) } else cat("skipped (file not found):", sp, "\n")
hits <- do.call(rbind, lapply(names(props), function(sp) screen(props[[sp]], sp)))
print(table(hits$species)); for (k in names(KNOWN)) cat(k, "(", KNOWN[[k]], ") in MADS hits:", KNOWN[[k]] %in% hits$gene, "\n"); write.csv(hits, file.path(OUT_DIR, "MADS_hits.csv"), row.names = FALSE)

## ---- 3. Genome positions and tandem neighbours (Hillquist) ----
cat("\n== 3. Hillquist MADS-box genes: position and tandem neighbours ==\n")
if (file.exists(HILL_GFF)) {
  g <- read.delim(resolve_path(HILL_GFF), header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE)
  g <- g[g$V3 == "gene", ]; g$gene <- gene_of(sub(".*ID=([^;]+).*", "\\1", g$V9)); g <- g[order(g$V1, g$V4), ]
  g$order <- ave(g$V4, g$V1, FUN = seq_along)
  hh <- merge(hits[hits$species == "Hillquist", ], g[, c("gene", "V1", "V4", "V5", "V7", "order")], by = "gene")
  names(hh)[names(hh) %in% c("V1", "V4", "V5", "V7")] <- c("chr", "start", "end", "strand"); hh <- hh[order(hh$chr, hh$start), ]
  hh$candidate <- hh$gene %in% CAND
  cd <- hh[hh$gene %in% CAND, ]                                                # gap (bp) between each gene and the nearest candidate on the same chromosome (0 = the candidate itself)
  hh$dist_to_candidate_kb <- vapply(seq_len(nrow(hh)), function(i) { cc <- cd[cd$chr == hh$chr[i], ]
    if (!nrow(cc)) return(NA_real_); round(min(pmax(0, pmax(hh$start[i], cc$start) - pmin(hh$end[i], cc$end))) / 1000, 1) }, 0)
  hh$near_candidate_100kb <- !is.na(hh$dist_to_candidate_kb) & hh$dist_to_candidate_kb <= 100
  print(hh[, c("gene", "score", "length_aa", "chr", "start", "end", "strand", "candidate", "dist_to_candidate_kb", "near_candidate_100kb")], row.names = FALSE)
  write.csv(hh, file.path(OUT_DIR, "Hillquist_MADS_positions.csv"), row.names = FALSE)
  cc <- g[g$gene %in% CAND, ]; if (nrow(cc)) { cat("\nGenes within 100 kb of the candidates (order = gene order on the chromosome):\n")
    w <- unique(do.call(rbind, lapply(seq_len(nrow(cc)), function(i) g[g$V1 == cc$V1[i] & abs(g$V4 - cc$V4[i]) <= 1e5, c("gene", "V1", "V4", "V5", "V7", "order")])))
    w <- w[order(w$V1, w$V4), ]; w$MADS <- w$gene %in% hits$gene; print(w, row.names = FALSE) }
} else cat("GFF3 not found; skipping.\n")

## ---- 3b. Other Rubus species: positions of the MADS-box genes and the SVP/DAM-like genes at the Ra05 cluster ----
## The cluster is Ra05:34.65-34.75 Mb in R. argutus. The matching region has other coordinates in each species (Ru05 in R. ulmifolius, Ro05 in
## R. occidentalis), so the genes are counted on the homologous chromosome: MADS-box genes whose MADS domain is >= STRONG identical to the candidates
## (the four Ra05 cluster genes score 0.82-1.0; all other Rubus MADS genes score < 0.75). Collinearity of the region was checked separately (BLASTp reciprocal best hits).
cat("\n== 3b. SVP/DAM-like genes at the Ra05 cluster and the matching region in R. ulmifolius and R. occidentalis ==\n")
STRONG <- 0.80; FULL_AA <- 150
gff_pos <- function(f, feat) { if (!file.exists(f)) return(NULL)
  x <- read.delim(resolve_path(f), header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE); x <- x[x$V3 == feat, ]
  data.frame(gene = gene_of(sub(".*ID=([^;]+).*", "\\1", x$V9)), chr = x$V1, start = x$V4, end = x$V5, strand = x$V7, stringsAsFactors = FALSE) }
POS <- list(Hillquist = gff_pos(HILL_GFF, "gene"), ulmifolius = gff_pos(ULM_GFF, "gene"), black_raspberry = gff_pos(OCC_GFF, "mRNA"))
CLUSTER_CHR <- c(Hillquist = "Ra05", ulmifolius = "Ru05", black_raspberry = "Ro05")
cl <- do.call(rbind, lapply(names(POS), function(sp) { if (is.null(POS[[sp]]) || !(sp %in% hits$species)) return(NULL)
  h <- merge(hits[hits$species == sp & hits$score >= STRONG, ], POS[[sp]], by = "gene"); h <- h[h$chr == CLUSTER_CHR[[sp]], ]
  if (!nrow(h)) return(NULL); h$full_length <- h$length_aa >= FULL_AA; h[order(h$start), c("species", "gene", "chr", "start", "end", "strand", "score", "length_aa", "full_length")] }))
if (!is.null(cl)) { cl$in_tree <- FALSE; write.csv(cl, file.path(OUT_DIR, "SVP_DAM_cluster_by_species.csv"), row.names = FALSE)
  print(cl, row.names = FALSE)
  cat("\nSummary (SVP/DAM-like MADS genes on the cluster chromosome; full-length = >=", FULL_AA, "aa):\n")
  print(do.call(rbind, lapply(split(cl, cl$species), function(d) data.frame(species = d$species[1], chr = d$chr[1], n_genes = nrow(d), n_full_length = sum(d$full_length),
        first_Mb = round(min(d$start) / 1e6, 3), last_Mb = round(max(d$end) / 1e6, 3), span_kb = round((max(d$end) - min(d$start)) / 1e3)))), row.names = FALSE) }

## ---- 4. Sequences for the tree ----
sel <- do.call(c, lapply(names(props), function(sp) { p <- props[[sp]][hits$gene[hits$species == sp]]; names(p) <- paste0(sp, "|", names(p)); p }))
if (file.exists(SEEDS_FA)) { sd <- read_fa(SEEDS_FA); names(sd) <- paste0("REF|", gsub("_+$", "", gsub("[^A-Za-z0-9.|-]+", "_", names(sd)))); sd <- toupper(sub("\\*$", "", sd)); sel <- c(sel, sd); cat("\nreference seeds added:", length(sd), "\n") }
sel <- sel[nchar(sel) >= 100]; names(sel) <- substr(names(sel), 1, 60)
writeLines(as.vector(rbind(paste0(">", names(sel)), sel)), file.path(OUT_DIR, "MADS_sequences_for_tree.fa"))
cat("\n== 4. sequences for the trees:", length(sel), "==\n")

## ---- 5. Alignment (msa = Clustal Omega; if the msa package is not installed, the Clustal Omega command line is used) ----
read_aln <- function(f) { x <- readLines(f); h <- which(startsWith(x, ">")); end <- c(h[-1] - 1, length(x))
  s <- mapply(function(a, b) paste(x[(a + 1):b], collapse = ""), h, end); names(s) <- sub("^>", "", x[h]); do.call(rbind, strsplit(s, "")) }
cat("aligning (this can take several minutes)...\n")
if (!requireNamespace("msa", quietly = TRUE) && nzchar(Sys.which("clustalo"))) {
  fin <- file.path(OUT_DIR, "MADS_sequences_for_tree.fa"); fout <- file.path(OUT_DIR, "MADS_alignment_clustalo.fa")
  system2("clustalo", c("-i", shQuote(fin), "-o", shQuote(fout), "--outfmt=fa", "--force", "--threads=2")); m_all <- read_aln(fout)
} else {
  if (!requireNamespace("msa", quietly = TRUE)) { if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager"); BiocManager::install("msa", update = FALSE, ask = FALSE) }
  suppressPackageStartupMessages(library(msa))      # attach msa/Biostrings so that as.matrix() works on the alignment object
  aa <- Biostrings::AAStringSet(sel); aln <- tryCatch(msa::msaClustalOmega(aa), error = function(e) msa::msaMuscle(aa)); m_all <- as.matrix(aln)
}
m <- m_all; keepcol <- colMeans(m == "-") <= 0.5; m <- m[, keepcol, drop = FALSE]
cat("alignment length:", ncol(m_all), "| after removing columns with >50% gaps:", ncol(m), "\n")
write.csv(data.frame(label = rownames(m), aligned = apply(m, 1, paste, collapse = "")), file.path(OUT_DIR, "alignment_trimmed.csv"), row.names = FALSE)
phy <- phyDat(m, type = "AA")

## ---- 6. Supplementary tree: all MADS-box proteins (distance tree, bootstrap) ----
cat("\n== 6. Distance tree of all MADS-box proteins ==\n")
dm <- dist.ml(phy, model = "WAG"); nj <- NJ(dm)
ogs <- grep(OUT_PATTERN, nj$tip.label, value = TRUE)
nj <- safe_root(nj, ogs)
bsnj <- bootstrap.phyDat(phy, function(x) NJ(dist.ml(x, model = "WAG")), bs = BOOT)
nj$node.label <- plotBS(nj, bsnj, type = "none")$node.label
write.tree(nj, file.path(OUT_DIR, "MADS_all_NJ.tree"))
plot_tree <- function(tr, file, main) { cols <- ifelse(grepl(paste(CAND, collapse = "|"), tr$tip.label), "#D55E00", ifelse(grepl(paste(KNOWN, collapse = "|"), tr$tip.label), "#009E73", ifelse(grepl("^REF", tr$tip.label), "#0072B2", "grey25")))
  pdf(file, width = 8, height = max(6, 0.14 * length(tr$tip.label) + 2)); plot(tr, tip.color = cols, cex = 0.5, no.margin = FALSE, main = main)
  nodelabels(tr$node.label, cex = 0.4, frame = "none", adj = c(1.1, -0.3)); invisible(dev.off()) }
plot_tree(nj, file.path(OUT_DIR, "Fig_MADS_all_tree.pdf"), "All MADS-box proteins (NJ, WAG distances; node = bootstrap %)")

## ---- 7. SVP/DAM clade and ML tree ----
cat("\n== 7. SVP/DAM clade ==\n")
tips <- nj$tip.label; ct <- grep(paste(CAND, collapse = "|"), tips, value = TRUE); sv <- grep(SVP_PATTERN, tips[grepl("^REF", tips)], value = TRUE)
anchor <- c(ct, sv); cat("clade anchored on:", anchor, "\n")
node <- getMRCA(nj, anchor); clade <- extract.clade(nj, node)$tip.label
while (length(clade) < 12 && node != Ntip(nj) + 1) { node <- nj$edge[nj$edge[, 2] == node, 1]; clade <- extract.clade(nj, node)$tip.label }
cat("tips in the clade:", length(clade), "\n"); print(table(sub("\\|.*", "", clade)))
sub_m <- m[c(clade, ogs[ogs %in% rownames(m)]) [!duplicated(c(clade, ogs))], , drop = FALSE]
sub_m <- sub_m[, colMeans(sub_m == "-") <= 0.5, drop = FALSE]; sphy <- phyDat(sub_m, type = "AA")
cat("model selection...\n"); mt <- modelTest(sphy, model = c("LG", "WAG", "JTT"), G = TRUE, I = FALSE, multicore = FALSE)
best <- mt$Model[which.min(mt$BIC)]; cat("best model (BIC):", best, "\n"); print(mt[, c("Model", "logLik", "BIC")])
bm <- sub("\\+.*", "", best); fit0 <- pml(NJ(dist.ml(sphy, model = "WAG")), sphy, model = bm, k = 4)
fit <- optim.pml(fit0, model = bm, optGamma = TRUE, optNni = TRUE, rearrangement = "NNI", control = pml.control(trace = 0))
cat("bootstrapping (", BOOT, "replicates; slow)...\n")
bs <- bootstrap.pml(fit, bs = BOOT, optNni = TRUE, multicore = FALSE, control = pml.control(trace = 0))
tr <- safe_root(fit$tree, grep(OUT_PATTERN, fit$tree$tip.label, value = TRUE))
tr$node.label <- plotBS(tr, bs, type = "none")$node.label
write.tree(tr, file.path(OUT_DIR, "SVP_DAM_ML.tree"));
if (exists("cl") && !is.null(cl)) { cl$in_tree <- paste0(cl$species, "|", cl$gene) %in% tr$tip.label; write.csv(cl, file.path(OUT_DIR, "SVP_DAM_cluster_by_species.csv"), row.names = FALSE) }
 plot_tree(tr, file.path(OUT_DIR, "Fig_SVP_DAM_tree.pdf"), paste0("SVP/DAM clade (ML, ", best, "; node = bootstrap %)"))
cat("\nSister relationships of the candidates (closest tips by patristic distance):\n")
D <- cophenetic(tr); for (cn in grep(paste(CAND, collapse = "|"), tr$tip.label, value = TRUE)) { d <- sort(D[cn, ]); cat(cn, "->", paste(names(d)[2:6], round(d[2:6], 3), collapse = "; "), "\n") }
cat("\nDone. Files in:", OUT_DIR, "\n  MADS_hits.csv, Hillquist_MADS_positions.csv, MADS_sequences_for_tree.fa, alignment_trimmed.csv,\n  MADS_all_NJ.tree, SVP_DAM_ML.tree, Fig_MADS_all_tree.pdf, Fig_SVP_DAM_tree.pdf\n")
