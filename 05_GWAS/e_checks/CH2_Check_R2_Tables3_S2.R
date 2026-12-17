## =====================================================================
## CH2_Check_R2_Tables3_S2.R
## Independent recomputation of R2 (= 1 - exp(-deviance/n), ML mixed model with LOCO kinship and Q) for every lead and 1-Mb peak marker
## in Tables 3 and S2, from the permutation cache. Compare the printed values with the tables. Edit B to the CH2 GWAS folder.
## =====================================================================
suppressMessages(library(data.table))
B<-"/mnt/user-data/uploads/Desktop/CH2 GWAS"
GW<-fread(file.path(B,"Final_GWAS_permute/cache/geno_for_gwaspoly.csv")); setnames(GW,1:3,c("Marker","Chrom","Position"))
M<-t(as.matrix(GW[,-(1:3)])); storage.mode(M)<-"numeric"; colnames(M)<-GW$Marker
map<-GW[,.(Marker,Chrom,Position)]
MAF<-apply(M,2,function(x){af<-mean(x,na.rm=T)/4;ifelse(af>0.5,1-af,af)}); pol<-which(MAF>0); M<-M[,pol]; map<-map[pol]; cat("polymorphic:",ncol(M),"\n")
map<-map[order(Chrom,Position)]; M<-M[,map$Marker]
imp<-function(x){ix<-which(is.na(x)); if(length(ix)) x[ix]<-as.integer(names(which.max(table(x)))); x}
M<-apply(M,2,imp)
chroms<-sort(unique(map$Chrom)); Kl<-lapply(chroms,function(ch){Mm<-scale(M[,map$Chrom==ch],center=TRUE,scale=FALSE); K<-tcrossprod(Mm); K/mean(diag(K))}); names(Kl)<-chroms
st<-readRDS(file.path(B,"Final_GWAS_noLug/CH2_Final_state.rds")); ph<-as.data.table(st$ph_q); setkey(ph,Genotype)
stopifnot(all(rownames(M)%in%ph$Genotype))
design<-function(Mi,model){ if(model=="additive") return(Mi); Mi<-round(Mi); if(model=="1-dom-alt") return(ifelse(Mi>=1,1,0)); if(model=="1-dom-ref") return(ifelse(Mi<=3,0,1)); stop(model)}
mlfit<-function(y,X,Zk){ # Zk = kinship of the records (n x n); returns ML log-likelihood (constants dropped)
  n<-length(y); e<-eigen(Zk,symmetric=TRUE); U<-e$vectors; d<-pmax(e$values,0); ys<-crossprod(U,y); Xs<-crossprod(U,X)
  ll<-function(ld){dl<-exp(ld); w<-1/(d+dl); XtW<-t(Xs*w); b<-solve(XtW%*%Xs,XtW%*%ys); r<-ys-Xs%*%b; s2<-sum(w*r^2)/n; -0.5*(n*log(s2)+sum(log(d+dl))+n)}
  o<-optimize(ll,c(-12,12),maximum=TRUE,tol=1e-9); o$objective}
fitR2<-function(rid,marker,model,chr){
  y0<-ph[[rid]][match(rownames(M),ph$Genotype)]; ok<-which(is.finite(y0)); y<-y0[ok]; n<-length(y)
  q<-ph$Cluster_2[match(rownames(M),ph$Genotype)][ok]
  K<-Reduce("+",Kl[names(Kl)!=chr])/ (length(Kl)-1); Kz<-K[ok,ok]
  X0<-cbind(1,q); x<-design(M[ok,marker],model); X1<-cbind(X0,x)
  # drop collinear columns like make.full
  mf<-function(X){s<-svd(X);r<-max(which(s$d>1e-8));s$u[,1:r,drop=FALSE]}
  l1<-mlfit(y,mf(X1),Kz); l0<-mlfit(y,mf(X0),Kz); dev<-2*(l1-l0); c(R2=1-exp(-dev/n),dev=dev,n=n)}
fs<-list.files(file.path(B,"Final_GWAS_permute/cache"),pattern="^perm_.*rds$",full.names=TRUE); R<-lapply(fs,readRDS)
out<-list()
for(z in R){ for(tab in c("loci","peaks")){ L<-z[[tab]]; if(is.null(L)||!nrow(L)) next
  for(i in seq_len(nrow(L))){ f<-fitR2(z$rid,L$Lead_marker[i],L$Model[i],L$Chrom[i]); out[[length(out)+1]]<-data.table(Run=z$rid,tab=tab,Marker=L$Lead_marker[i],Model=L$Model[i],stored=L$R2[i],mine=f[["R2"]],n=f[["n"]])}}}
O<-rbindlist(out); O[,diff:=mine-stored]; print(O[order(Run,tab,Marker)],nrows=200); cat("max abs diff:",max(abs(O$diff)),"\n"); saveRDS(O,"/tmp/t2/r2_check.rds")
