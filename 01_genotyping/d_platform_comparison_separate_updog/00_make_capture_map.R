## 00_make_capture_map.R -- CaptureSeq VCF columns are plate codes (ARK_1339xx_P00x_Wxx).
## Margaret's "all samples" list (743 names) is in VCF column order; pair them position by position,
## check against the ARK_133901 RAPiD plate layout, and add the CaptureSeq rows to sample_rename_map.csv.
## Usage: Rscript 00_make_capture_map.R ARK_133903_SNPs_Raw.vcf
suppressPackageStartupMessages(library(data.table))
vcf <- commandArgs(TRUE)[1]
h <- strsplit(readLines(pipe(paste("grep -m1 '^#CHROM'", shQuote(vcf))), 1), "\t")[[1]]
codes <- h[-(1:9)]
nm <- readLines("captureseq_names_in_vcf_order.txt"); nm <- nm[nzchar(nm)]
cat("VCF samples:", length(codes), "| names in Margaret's list:", length(nm), "\n")
if (length(codes) != length(nm)) stop("Counts differ -- the list is not in VCF order. Stopping.")
key <- data.table(code = codes, name = nm)
## checkpoints from 'Copy of ARK_133901_QC_Normal_Plate_Layout_09-22-2020' (Box)
chk <- data.table(code = c("ARK_133901_P001_WA01", "ARK_133901_P001_WA02", "ARK_133901_P001_WA05"),
                  expect = c("A_2500TN", "A_2525TN", "APF_236T"))
chk[, got := key$name[match(code, key$code)]]; print(chk)
if (any(is.na(chk$got) | chk$got != chk$expect)) stop("Checkpoint mismatch -- do not use positional matching. Stopping.")
cat("All checkpoints match: positional key confirmed.\n")
fwrite(key, "captureseq_platecode_key.csv")
map <- fread("sample_rename_map.csv")
old <- map[tolower(platform) == "captureseq"]          # name -> final name (pairs, ORUS)
k2 <- key[, .(platform = "CaptureSeq", original_name = code,
              final_name = ifelse(toupper(gsub("[-_ .]", "", name)) %in% toupper(gsub("[-_ .]", "", old$original_name)),
                                  old$final_name[match(toupper(gsub("[-_ .]", "", name)), toupper(gsub("[-_ .]", "", old$original_name)))],
                                  gsub("[- ]", "_", name)),
              note = "CaptureSeq plate code -> sample name (Margaret's list, VCF order)")]
map <- rbind(map[!(tolower(platform) == "captureseq" & grepl("^ARK_1339", original_name))], k2)
fwrite(map, "sample_rename_map.csv")
## drop list: Margaret's names -> plate codes, so 02_updog.R can match either way
del <- readLines("captureseq_delete_samples.txt"); del <- del[nzchar(del)]
cat("Delete-list names found in key:", sum(del %in% key$name), "of", length(del), "\n")
cat("Duplicate final names:", sum(duplicated(k2$final_name)), "\n")
