## 02_updog.R -- run UpDog (tetraploid, norm model) on ONE platform and save discrete AND probabilistic dosages.
## Same filters as the FlexSeq run: markers observed in >= 80% of samples, UpDog misclassification (prop_mis) <= 0.05.
## Usage (AHPCC):
##   Rscript 02_updog.R captureseq captureseq.AD.tsv sample_rename_map.csv captureseq_delete_samples.txt 32
##   Rscript 02_updog.R flexseq    flexseq.AD.tsv    sample_rename_map.csv flexseq_exclude_samples.txt   32
## Args: platform label, AD table from 01_extract_AD.sh, rename map, samples to drop (or NONE), cores.
## Outputs (prefix = platform): _geno.csv.gz, _postmean.csv.gz, _snp_stats.csv, _filter_counts.csv,
##   _depth_by_sample.csv, _multidog.rds
suppressPackageStartupMessages({ library(updog); library(data.table) })
a <- commandArgs(TRUE)
plat <- a[1]; adf <- a[2]; mapf <- a[3]; dropf <- a[4]; nc <- as.integer(ifelse(is.na(a[5]), 4, a[5]))
key <- function(x) toupper(gsub("[-_ .]", "", x))           # spelling-insensitive sample key
say <- function(...) cat(sprintf(...), "\n")

## ---- read AD table -------------------------------------------------------------------------
ad <- fread(adf, sep = "\t", header = TRUE, colClasses = "character")
nm <- sub("^#\\s*", "", sub("^\\[\\d+\\]", "", sub(":AD$", "", names(ad))))
nm <- sub("^\\[\\d+\\]", "", nm); setnames(ad, nm)
info <- ad[, .(chrom = CHROM, pos = as.integer(POS), ref = REF, alt = ALT)]
samp <- setdiff(names(ad), c("CHROM", "POS", "REF", "ALT"))
counts <- list(raw_biallelic_snps = nrow(ad), samples_in_vcf = length(samp))

## ---- rename (plate codes / old names -> sample names), then drop -----------------------
map <- fread(mapf)[tolower(platform) == tolower(plat)]
hit <- match(key(samp), key(map$original_name))
nm_all <- gsub("[- ]", "_", samp)                                  # A-2970T -> A_2970T, as in the GWAS files
nm_all[!is.na(hit)] <- map$final_name[hit[!is.na(hit)]]
say("%s: %d samples in VCF, %d renamed from the map", plat, length(samp), sum(!is.na(hit)))
drop <- if (dropf != "NONE" && file.exists(dropf)) readLines(dropf) else character(0)
drop <- drop[nzchar(drop)]
found <- key(drop) %in% key(nm_all)
if (length(drop) && mean(found) < 0.9)
  stop(sprintf("Only %d of %d samples on the drop list match sample names in the VCF -- the VCF probably uses plate codes that the rename map does not cover yet. Stopping before UpDog.", sum(found), length(drop)))
if (any(!found)) say("WARNING: %d drop-list samples not in the VCF: %s", sum(!found), paste(head(drop[!found], 8), collapse = ", "))
k_s <- !key(nm_all) %in% key(drop)
keep <- samp[k_s]; new <- nm_all[k_s]
dupn <- new[duplicated(new)]
if (length(dupn)) stop("Two VCF samples map to the same name: ", paste(unique(dupn), collapse = ", "))
say("%s: %d dropped, %d kept", plat, length(samp) - length(keep), length(keep))
counts$samples_kept <- length(keep)

## ---- parse AD into ref and total-depth matrices -----------------------------------------
num <- function(x) suppressWarnings(as.numeric(x))
refm <- matrix(NA_real_, nrow(ad), length(keep)); sizm <- refm
for (j in seq_along(keep)) {
  p <- tstrsplit(ad[[keep[j]]], ",", fixed = TRUE, keep = 1:2)
  r <- num(p[[1]]); al <- if (length(p) > 1) num(p[[2]]) else rep(NA_real_, length(r))
  bad <- is.na(r) | is.na(al)
  refm[, j] <- ifelse(bad, NA, r); sizm[, j] <- ifelse(bad, NA, r + al)
}
colnames(refm) <- colnames(sizm) <- new
mk <- paste0(info$chrom, ":", info$pos); rownames(refm) <- rownames(sizm) <- mk
rm(ad); invisible(gc())

## read depth per sample (all biallelic SNP sites, before marker filters)
dep <- data.table(sample = new, platform = plat,
                  total_allele_reads_at_snps = colSums(sizm, na.rm = TRUE),
                  mean_depth_per_snp_all_sites = colMeans(sizm, na.rm = TRUE))

## ---- marker filters ----------------------------------------------------------------------
dup <- mk %in% mk[duplicated(mk)]                                   # same position listed twice: ambiguous
counts$duplicated_position_rows_removed <- sum(dup)
obs <- rowMeans(!is.na(sizm)) >= 0.8
counts$unique_snps <- sum(!dup); counts$observed_in_80pct <- sum(!dup & obs)
k <- !dup & obs
refm <- refm[k, , drop = FALSE]; sizm <- sizm[k, , drop = FALSE]; info <- info[k]

say("[UPDOG] %s: multidog on %d markers x %d samples, %d cores", plat, nrow(refm), ncol(refm), nc)
## batched and resumable: each 5,000-marker batch is saved; a restart skips finished batches
bdir <- paste0(plat, "_updog_batches"); dir.create(bdir, showWarnings = FALSE)
bs <- 5000; nb <- ceiling(nrow(refm) / bs)
ord <- if (Sys.getenv("REVERSE") == "1") rev(seq_len(nb)) else seq_len(nb)   # REVERSE=1: work from the last batch back
for (b in ord) {
  f <- file.path(bdir, sprintf("batch_%04d.rds", b))
  if (file.exists(f)) next
  i <- ((b - 1) * bs + 1):min(b * bs, nrow(refm)); t0 <- Sys.time()
  r <- multidog(refmat = refm[i, , drop = FALSE], sizemat = sizm[i, , drop = FALSE], ploidy = 4, model = "norm", nc = nc)
  saveRDS(r, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f)   # atomic: no half-written batch files
  say("[%s] batch %d of %d done in %.1f min", format(Sys.time(), "%H:%M"), b, nb, as.numeric(difftime(Sys.time(), t0, units = "mins")))
}
fs <- file.path(bdir, sprintf("batch_%04d.rds", seq_len(nb)))
if (!all(file.exists(fs))) stop("Missing batches: ", paste(which(!file.exists(fs)), collapse = ", "), " -- rerun to finish them.")
res <- lapply(fs, readRDS)
st <- rbindlist(lapply(res, function(r) as.data.table(r$snpdf)))
fm <- function(v) do.call(rbind, lapply(res, function(r) format_multidog(r, varname = v)))
mout <- list(snpdf = st)

stopifnot("prop_mis" %in% names(st))
pass <- st$snp[!is.na(st$prop_mis) & st$prop_mis <= 0.05]
counts$passed_prop_mis_0.05 <- length(pass)
geno <- fm("geno")[pass, new, drop = FALSE]
pm   <- fm("postmean")[pass, new, drop = FALSE]
mi <- info[match(pass, paste0(info$chrom, ":", info$pos))]
o <- order(mi$chrom, mi$pos); mi <- mi[o]; geno <- geno[o, , drop = FALSE]; pm <- pm[o, , drop = FALSE]
lead <- data.table(marker = paste0(mi$chrom, ":", mi$pos), mi)
fwrite(cbind(lead, as.data.table(geno)), paste0(plat, "_geno.csv.gz"))
fwrite(cbind(lead, as.data.table(round(pm, 4))), paste0(plat, "_postmean.csv.gz"))
fwrite(st, paste0(plat, "_snp_stats.csv"))

## mean depth per SNP over the final markers (the figure Mason reports)
fin <- sizm[lead$marker, , drop = FALSE]
dep[, mean_depth_per_snp_final_markers := colMeans(fin, na.rm = TRUE)[sample]]
dep[, final_markers := nrow(fin)]
fwrite(dep, paste0(plat, "_depth_by_sample.csv"))
cn <- data.table(step = names(counts), value = unlist(counts)); fwrite(cn, paste0(plat, "_filter_counts.csv"))
print(cn)
say("[DONE] %s: %d markers x %d samples", plat, nrow(geno), ncol(geno))
