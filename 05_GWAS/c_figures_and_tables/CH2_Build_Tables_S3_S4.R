## Builds Table S3 (markers above permutation threshold) and Table S4 (DAPC membership). Needs data.table, readxl, writexl. Set CH2_BASE to the CH2 GWAS folder.
suppressMessages({library(data.table);library(readxl);library(writexl)})
B<-Sys.getenv("CH2_BASE","C:/Users/RhysB/OneDrive/Desktop/CH2 GWAS")
S3<-rbindlist(lapply(list.files(file.path(B,"Final_GWAS_permute/cache"),pattern="^perm_.*rds$",full.names=TRUE),function(f){x<-readRDS(f);d<-as.data.table(x$df);d[score>thr][,Run:=x$rid]}),fill=TRUE)
lab<-c(BB10_pooled="Field 10% budbreak (2025-26)",BB90_pooled="Field 90% budbreak (2025-26)",Exp1.1="Forced Exp. 1.1",Exp1.2="Forced Exp. 1.2",Exp2.1="Forced Exp. 2.1",Exp2.2="Forced Exp. 2.2",LC_Both="Forced, all four experiments")
ord<-names(lab); mo<-c("additive","1-dom-alt","1-dom-ref")
S3[,Trait:=lab[Run]]
S3[,Position_Mb:=round(Position/1e6,3)]
setorder(S3,Run)
S3<-S3[order(match(Run,ord),match(model,mo),Chrom,Position)]
out<-S3[,.(Run,Trait,Model=model,Marker,Chromosome=Chrom,Position_bp=Position,Position_Mb,`-log10(P)`=round(score,3),Threshold=round(thr,3))]
write_xlsx(list(Table_S3=as.data.frame(out)),file.path(B,"Table_S3_Markers_above_threshold.xlsx"))
d2<-file.path(B,"Final_GWAS_noLug/CH2_Final_GWAS_Results.xlsx")
M<-as.data.table(read_excel(d2,sheet="DAPC_membership"))
setnames(M,c("Genotype","Assigned_cluster","Cluster_1","Cluster_2"),c("Genotype","Assigned cluster","P(cluster 1)","P(cluster 2)"))
write_xlsx(list(Table_S4=as.data.frame(M)),file.path(B,"Table_S4_DAPC_membership.xlsx"))
cat(nrow(out),nrow(M),"\n"); print(table(M$`Assigned cluster`)); print(out[,.N,by=Run])
