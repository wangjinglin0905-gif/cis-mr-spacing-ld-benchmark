args <- commandArgs(trailingOnly=TRUE)
root <- if (length(args)) args[1] else "supplement"
contr <- read.delim(file.path(root,"contrasts.tsv"))
est <- read.delim(file.path(root,"estimates.tsv"))
endpoints <- c("migraine","depression","gonarthrosis","rheumatoid_arthritis")
labs <- c("Migraine","Depression","Gonarthrosis","Rheumatoid arthritis")
cols <- c("#235D80","#BD5A32","#4A774F","#766395")
sh <- c(16,17,15,18)
draw <- function() {
  par(mfrow=c(1,2), mgp=c(2.25,.55,0), tcl=-.24, family="sans", xaxs="i",yaxs="i",
      mar=c(4.25,3.9,2.5,1.2), oma=c(1.55,0,.25,0), las=1, cex=.88)
  eligible <- subset(contr,cohort=="new" & ld_all_same==0)
  plot(0,0,type="n",xlim=c(0,3.18),ylim=c(0,1.02),xlab="",ylab="Cumulative fraction",
       axes=FALSE)
  axis(1,at=0:3);axis(2,at=seq(0,1,.25));box(bty="l")
  abline(h=c(.25,.5,.75,1),col="#E1E5E8",lwd=.55)
  for(i in seq_along(endpoints)){
    xx <- sort(eligible$abs_delta_lead_se[eligible$outcome==endpoints[i]])
    lines(c(0,xx,3.18),c(0,seq_along(xx)/length(xx),1),type="s",col=cols[i],lwd=1.65,lty=i)
  }
  title(main="a   Changes in effect estimates",adj=0,line=.75,cex.main=.98)
  mtext("Absolute change / lead-only SE",1,line=2.35)
  par(mar=c(4.25,5.9,2.5,.8))
  violation <- subset(est,cohort=="new" & strategy=="last" & pairs_le_1mb>0)
  genes <- c("CCDC125","AC139491.1","GPX1","NSFP1","HLA-DRB1")
  plot(1,1,xlim=c(.86,2.77),ylim=c(.45,5.55),type="n",axes=FALSE,xlab="",ylab="")
  axis(1,at=c(1,1.5,2,2.5));axis(2,at=seq_along(genes),labels=genes,tck=0,cex.axis=.83)
  box(bty="l");abline(v=1,col="#737C81",lty=3)
  for(i in seq_along(endpoints)){
    d <- subset(violation,outcome==endpoints[i])
    points(d$se_ratio,match(d$gene,genes)+(i-2.5)*.13,col=cols[i],pch=sh[i],cex=.78)
  }
  mtext("Reference-based SE / independence SE",1,line=2.35,cex=.91)
  title(main="b   Precision at five loci",adj=0,line=.75,cex.main=.98)
  par(fig=c(0,1,0,1),new=TRUE,mar=c(0,0,0,0),oma=c(0,0,0,0))
  plot.new();legend("bottom",legend=labs,col=cols,lty=1:4,pch=sh,horiz=TRUE,
                    bty="n",cex=.78,xpd=NA,inset=c(0,.013),seg.len=1.5)
}
pdf(file.path(root,"Figure1_selection.pdf"),width=7.6,height=3.9,useDingbats=FALSE)
draw();dev.off()
png(file.path(root,"Figure1_selection.png"),width=7.6,height=3.9,units="in",res=600,type="cairo")
draw();dev.off()
