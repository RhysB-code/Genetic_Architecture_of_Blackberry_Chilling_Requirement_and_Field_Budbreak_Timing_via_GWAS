## CH2_Prepare_13381_inputs.R -- inputs for re-running the final GWAS on the separate-UpDog merged marker set (Margaret, Dec 2026)
## 1. Merged_postmean_shared_all.csv (07_merge_platforms.R) -> keep the 13,381 shared SNPs where >= 90% of the 28 paired genotypes agree
##    within one dosage (recomputed from Shared_SNPs_paired_genotypes_dosages.csv), rename merged sample names back to the GWAS names.
## 2. DAPC K = 2 redone on these markers with the thesis settings (MAF >= 0.05, <= 10% missing, rounded dosage / 4, 60 PCs, seed 2026,
##    clusters ordered by size, Q = Cluster_2), replacing Q in CH2_Final_state.rds. Phenotypes are unchanged.
## 3. No Ra03 masking: in 28.25-38.17 Mb FlexSeq-only and CaptureSeq-only samples are called dosage 1 at the same rate (checked below).
## Outputs: Shared_markers_GWASready_13381.csv, CH2_Final_state_13381.rds, DAPC_K2_13381_membership.csv
## Usage: Rscript CH2_Prepare_13381_inputs.R <merged_all.csv> <paired_dosages.csv> <CH2_Final_state.rds> <sample_rename_map.csv> <TableS1.csv> <out_dir>
suppressMessages({ library(data.table); library(adegenet) })
a <- commandArgs(TRUE); out <- a[6]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
norm <- function(x) tolower(gsub("[-_ ]", "", x)); rnd <- function(m) pmin(pmax(round(m), 0), 4)

## markers passing the pair-agreement filter
pd <- fread(a[2]); cc <- grep("_CaptureSeq$", names(pd), value = TRUE); fc <- sub("_CaptureSeq$", "_FlexSeq", cc)
w1 <- abs(round(as.matrix(pd[, ..cc])) - round(as.matrix(pd[, ..fc]))) <= 1
keep <- pd$marker[rowSums(w1, na.rm = TRUE) / rowSums(!is.na(w1)) >= 0.9]
M <- fread(a[1]); M <- M[Marker %in% keep]
cat(sprintf("Shared SNPs passing >= 90%% agreement: %d (%d on Ra01-Ra07)\n", nrow(M), sum(grepl("^Ra0[1-7]$", M$Chrom))))

## sample names: GWAS names (state file) -> merged names
ST <- readRDS(a[3]); s <- ST$samples; mp <- fread(a[4]); ms <- names(M)[-(1:3)]
nm <- setNames(ifelse(s %in% ms, s, NA_character_), s)
for (x in s[is.na(nm)]) { f <- unique(mp[norm(original_name) == norm(x) & final_name %in% ms, final_name]); if (length(f) == 1) nm[x] <- f }
if (anyNA(nm)) stop("GWAS genotypes not in the merged file: ", paste(names(nm)[is.na(nm)], collapse = ", "))
cat(sprintf("GWAS genotypes: %d, all found (%d under another name in the merged file)\n", length(s), sum(nm != names(nm))))
G <- M[, c("Marker", "Chrom", "Position", unname(nm)), with = FALSE]; setnames(G, c("Marker", "Chrom", "Position", names(nm)))
fwrite(G, file.path(out, "Shared_markers_GWASready_13381.csv"))

## Ra03 collapse check (FlexSeq-only vs CaptureSeq-only samples)
t1 <- fread(a[5]); fo <- t1[!is.na(mean_depth_per_snp_final_markers_flexseq) & is.na(mean_depth_per_snp_final_markers_captureseq), Genotype]
co <- t1[is.na(mean_depth_per_snp_final_markers_flexseq) & !is.na(mean_depth_per_snp_final_markers_captureseq), Genotype]
win <- M$Chrom == "Ra03" & M$Position >= 28.25e6 & M$Position <= 38.17e6
d1 <- function(cols) mean(rnd(as.matrix(M[win, intersect(cols, names(M)), with = FALSE])) == 1, na.rm = TRUE)
cat(sprintf("Ra03 28.25-38.17 Mb (%d SNPs): calls at dosage 1, FlexSeq-only %.3f vs CaptureSeq-only %.3f -> no masking\n", sum(win), d1(fo), d1(co)))

## DAPC K = 2, thesis settings
Mg <- rnd(as.matrix(G[grepl("^Ra0[1-7]$", Chrom), ..s]))
frq <- rowMeans(Mg, na.rm = TRUE) / 4; miss <- rowMeans(is.na(Mg)); use <- which(is.finite(frq) & frq >= 0.05 & frq <= 0.95 & miss <= 0.10)
X <- t(Mg[use, , drop = FALSE]) / 4; cm <- colMeans(X, na.rm = TRUE); nas <- which(is.na(X), arr.ind = TRUE); if (nrow(nas)) X[nas] <- cm[nas[, 2]]
X <- X[, apply(X, 2, sd) > 0, drop = FALSE]; cat("Markers in the DAPC:", ncol(X), "\n")
pc <- prcomp(X, center = TRUE, scale. = FALSE); PCs <- pc$x[, 1:60]; set.seed(2026)
fcl <- find.clusters(PCs, n.clust = 2, n.pca = 60, scale = FALSE)
ord <- names(sort(table(fcl$grp), decreasing = TRUE)); grp <- factor(match(as.character(fcl$grp), ord), levels = 1:2)
dp <- dapc(PCs, grp = grp, n.pca = 60, n.da = 1, center = TRUE, scale = FALSE); P <- as.matrix(dp$posterior)[, c("1", "2")]; colnames(P) <- c("Cluster_1", "Cluster_2")
cat("DAPC cluster sizes (1 = largest):", paste(table(grp), collapse = " / "), "\n")
old <- ST$ph_q$Cluster_2[match(s, ST$ph_q$Genotype)]
cat(sprintf("Same cluster as the thesis DAPC: %d of %d genotypes | r(old Q, new Q) = %.3f\n",
            sum(as.integer(as.character(grp)) == as.integer(as.character(ST$grp))), length(s), cor(old, P[, 2])))
ST2 <- ST; ST2$ph_q$Cluster_2 <- P[match(ST2$ph_q$Genotype, s), "Cluster_2"]; ST2$P <- P; ST2$grp <- grp
ST2$note <- "Q from DAPC K = 2 on the 13,381-marker separate-UpDog merged set (Dec 2026); phenotypes unchanged"
saveRDS(ST2, file.path(out, "CH2_Final_state_13381.rds"))
fwrite(data.table(Genotype = s, Merged_name = unname(nm), Cluster = as.integer(as.character(grp)), round(P, 4), LD1 = round(dp$ind.coord[, 1], 3)),
       file.path(out, "DAPC_K2_13381_membership.csv"))
cat("Wrote", out, "\n")
