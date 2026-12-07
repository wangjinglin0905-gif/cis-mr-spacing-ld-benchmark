suppressPackageStartupMessages({library(data.table)})
setwd("C:/mr_work"); 
eq <- fread("brain_eqtl_sig.tsv")[!is.na(b)&!is.na(SE)&SE>0][, fstat := (b/SE)^2][fstat>10]
esi <- rbindlist(lapply(list.files("BrainMeta_cis_eqtl_summary", full.names=TRUE, pattern="\\.esi$"),
  function(f) fread(f, header=FALSE, select=c(2,4), col.names=c("SNP","pos"))), use.names=TRUE)
esi <- unique(esi, by="SNP")
eq <- merge(eq, esi, by="SNP")
gw <- fread("g6_migraine.gz", showProgress=FALSE); setnames(gw,"#chrom","chrom",skip_absent=TRUE)
m <- merge(eq, gw[,.(SNP=rsids,beta_g=beta,se_g=sebeta,ref,alt)], by="SNP")
m[, aligned := fifelse(A1==alt & A2==ref,1L, fifelse(A1==ref & A2==alt,-1L,0L))]
m <- m[aligned!=0][, beta_g:=beta_g*aligned]
d <- m[ProbeID=="ENSG00000100197.23"]   # CYP2D6
cat("CYP2D6 候选SNP:", nrow(d), "\n\n")
cat("窗口(bp)\t工具变量数\tOR\tp\n")
for (win in c(0, 5e4, 2e5, 5e5, 1e6, 2e6, 5e6, 1e7)) {
  dd <- d[order(p)]
  if (win==0) { sel <- dd } else {
    keep<-logical(nrow(dd)); last<- -Inf
    for(i in seq_len(nrow(dd))) if (abs(dd$pos[i]-last)>win) {keep[i]<-TRUE; last<-dd$pos[i]}
    sel <- dd[keep]
  }
  k <- nrow(sel)
  bx<-sel$b; by<-sel$beta_g; sx<-sel$SE; sy<-sel$se_g
  wr<-by/bx; vr<-sy^2/bx^2+by^2*sx^2/bx^4; w<-1/vr
  b<-sum(w*wr)/sum(w); se<-sqrt(1/sum(w))
  Q<-sum(w*(wr-b)^2); df<-k-1
  seu <- if(k>1 && Q>df) se*sqrt(Q/df) else se
  cat(sprintf("%-10s\t%3d\t%.4f\t%.3e\n", ifelse(win==0,"无剪枝",format(win,scientific=FALSE)), k, exp(b), 2*pnorm(-abs(b/seu))))
}
