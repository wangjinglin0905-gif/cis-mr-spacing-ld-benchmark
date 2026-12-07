# ============================================================
# 路径1 S2 正式版：脑组织 eQTL MR
# 关键修正：基于物理位置的 LD 剪枝（±1Mb 保留一个信号）
# 上一版用"序位间隔"剪枝无效，导致同一 LD 区块被重复计入
# ============================================================
suppressPackageStartupMessages({ library(data.table) })
setwd("C:/mr_work"); set.seed(20261206)

# ---- 1. 读 SNP 位置 ----
esi_all <- rbindlist(lapply(list.files("BrainMeta_cis_eqtl_summary", full.names=TRUE,
                                       pattern="\\.esi$"), function(f) {
  fread(f, header = FALSE, select = c(2,4),
        col.names = c("SNP","pos"))
}), use.names = TRUE)
esi_all <- unique(esi_all, by = "SNP")

# ---- 2. eQTL ----
eq <- fread("brain_eqtl_sig.tsv")[!is.na(b) & !is.na(SE) & SE > 0]
eq[, fstat := (b/SE)^2][, keep := fstat > 10]
eq <- merge(eq, esi_all, by = "SNP")[keep == TRUE]

MAP <- data.table(
  ProbeID = c("ENSG00000184845.4","ENSG00000149295.14","ENSG00000169676.6",
              "ENSG00000178394.5","ENSG00000102468.11","ENSG00000087085.16",
              "ENSG00000114200.10","ENSG00000109320.13","ENSG00000137752.24",
              "ENSG00000161905.13","ENSG00000100644.17","ENSG00000100197.23",
              "ENSG00000112038.18","ENSG00000091831.24"),
  gene = c("DRD1","DRD2","DRD5","HTR1A","HTR2A","ACHE","BCHE","NFKB1",
           "CASP1","ALOX15","HIF1A","CYP2D6","OPRM1","ESR1"),
  cmp = c(rep("延胡索",5), rep("白芷",4), "白芷","白芷","白芷","白芷","白芷"))
eq <- merge(eq, MAP, by = "ProbeID")

# ---- 3. 基于位置的 LD 剪枝：按 p 升序，1Mb 内只保留一个 ----
prune_pos <- function(d, win = 1e6) {
  d <- d[order(p)]
  keep <- logical(nrow(d)); last <- -Inf
  for (i in seq_len(nrow(d))) {
    if (abs(d$pos[i] - last) > win) { keep[i] <- TRUE; last <- d$pos[i] }
  }
  d[keep]
}

run_mr <- function(gwas_path, label) {
  gw <- fread(gwas_path, showProgress = FALSE)
  setnames(gw, "#chrom", "chrom", skip_absent = TRUE)
  m <- merge(eq, gw[, .(SNP = rsids, beta_g = beta, se_g = sebeta, ref, alt)], by = "SNP")
  m[, aligned := fifelse(A1 == alt & A2 == ref, 1L,
                  fifelse(A1 == ref & A2 == alt, -1L, 0L))]
  m <- m[aligned != 0][, beta_g := beta_g * aligned]

  res <- list()
  for (g in unique(m$gene)) {
    d <- prune_pos(m[gene == g])
    bx <- d$b; by <- d$beta_g; sx <- d$SE; sy <- d$se_g
    if (nrow(d) == 1) {
      b <- by/bx; s <- sqrt(sy^2/bx^2 + by^2*sx^2/bx^4)
      res[[g]] <- data.table(outcome=label, gene=g, cmp=unique(d$cmp), k=1,
                             OR=exp(b), lo=exp(b-1.96*s), hi=exp(b+1.96*s),
                             pval=2*pnorm(-abs(b/s)), Qp=NA)
    } else {
      wr <- by/bx; vr <- sy^2/bx^2 + by^2*sx^2/bx^4; w <- 1/vr
      b <- sum(w*wr)/sum(w); se <- sqrt(1/sum(w))
      Q <- sum(w*(wr-b)^2); df <- nrow(d)-1
      Qp <- pchisq(Q, df, lower.tail = FALSE)
      se_use <- if (Q > df && df > 0) se*sqrt(Q/df) else se
      res[[g]] <- data.table(outcome=label, gene=g, cmp=unique(d$cmp), k=nrow(d),
                             OR=exp(b), lo=exp(b-1.96*se_use), hi=exp(b+1.96*se_use),
                             pval=2*pnorm(-abs(b/se_use)), Qp=Qp)
    }
  }
  rbindlist(res)
}

R <- rbindlist(list(
  run_mr("g6_migraine.gz",  "偏头痛"),
  run_mr("f5_depressio.gz", "抑郁"),
  run_mr("koa.gz",          "KOA"),
  run_mr("ra.gz",           "RA")
))
R[, fdr := p.adjust(pval, "BH"), by = outcome]
setorder(R, outcome, pval, na.last = TRUE)
fwrite(R, "results/brain_eqtl_MR_final.tsv", sep = "\t")

cat("\n======= 脑组织 eQTL MR（位置LD剪枝）=======\n")
for (o in c("偏头痛","抑郁","KOA","RA")) {
  cat(sprintf("\n---- %s ----\n", o))
  print(R[outcome == o, .(gene, cmp, k, OR=round(OR,3),
          CI=sprintf("%.2f-%.2f",lo,hi), pval=signif(pval,3),
          fdr=signif(fdr,3), Qp=signif(Qp,2))])
}

cat("\n\n======== 汇总 ========\n")
print(R[, .(FDRsig = sum(fdr<0.05,na.rm=TRUE), N=.N, minp=signif(min(pval,na.rm=TRUE),3)),
        by=outcome][order(match(outcome,c("偏头痛","抑郁","KOA","RA")))])
cat("\n--- 组分×结局（FDR<0.05）---\n")
print(dcast(R[fdr<0.05, .N, by=.(outcome,cmp)], outcome ~ cmp, value.var="N", fill=0))
