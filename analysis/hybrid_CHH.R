# Full-depth F1-only sensitivity analysis. Always run python prepare_DSS.py --all first.
# No parental methylation measurements are used for eligibility or fitting.
# Separately refit each S outcome without chr04 and chr11, no restriction of a fitted result.
suppressPackageStartupMessages({library(DSS);library(bsseq)})
stopifnot(as.character(packageVersion("DSS"))=="2.54.0")
dir.create("results/hybrid_CHH",recursive=TRUE,showWarnings=FALSE)
meta=read.delim("DNA/matrix_columns.tsv",check.names=FALSE)
report=list()
for(side in c("S","G")){
  md=meta[meta$origin==side & meta$group%in%c("SG","SSGG"),]
  md=md[order(md$column_0based),]
  samples=as.character(md$barcode)
  stopifnot(identical(as.character(md$group),rep(c("SG","SSGG"),each=3)),length(unique(samples))==6)
  for(reg in c("promoter_2kb","gene_body","te_long","win10kb")){
    f=sprintf("results/DSS_input/%s_CHH_%s.tsv.gz",side,reg)
    co=read.delim(gzfile(sprintf("DNA/coordinates_%s_%s.tsv.gz",side,reg)),check.names=FALSE)
    x=read.delim(gzfile(f),check.names=FALSE)
    stopifnot(identical(x$region_id,co$region_id),!anyDuplicated(x$region_id))
    n=as.matrix(x[paste0("n_",samples)])
    m=as.matrix(x[paste0("m_",samples)])
    s=as.matrix(x[paste0("s_",samples)])
    stopifnot(ncol(n)==6,all(n>=m),all(n>=s),all(m>=0))
    ok=rowSums(n<10 | s<5)==0L
    sets=list(all12=ok)
    if(side=="S")sets[["refit10"]]=ok & !(co$chr %in% c("chr04","chr11"))
    for(k in names(sets)){
      use=sets[[k]]
      ids=x$region_id[use]
      stopifnot(length(ids)>0,length(unique(co$chr[use]))==if(k=="refit10")10 else 12)
      dat=lapply(seq_along(samples),function(i)data.frame(chr="R",pos=seq_along(ids),N=as.integer(n[use,i]),X=as.integer(m[use,i])))
      bs=makeBSseqData(dat,samples)
      stopifnot(all(as.matrix(getCoverage(bs,type="Cov"))==n[use,]),all(as.matrix(getCoverage(bs,type="M"))==m[use,]))
      fit=DMLtest(bs,group1=samples[4:6],group2=samples[1:3],smoothing=FALSE,ncores=1L)
      stopifnot(identical(as.integer(fit$pos),seq_along(ids)),all(abs(fit$diff-(fit$mu1-fit$mu2))<1e-12))
      last=seq_along(ids)
      for(pp in c(2,3,5)){
        sig=callDML(fit,delta=pp/100,p.threshold=.05)
        idx=as.integer(sig$pos)
        stopifnot(!anyDuplicated(idx), all(idx %in% last))
        last=idx
        y=100*fit$diff[idx]
        stopifnot(all(is.finite(y)),all(y!=0))
        called=data.frame(region_id=ids[idx],difference_pp=y)
        write.table(called,sprintf("results/hybrid_CHH/%s_%s_%s_%02d.tsv",side,reg,k,pp),row.names=FALSE,quote=FALSE,sep="\t")
        report[[length(report)+1]]=data.frame(origin=side,region=reg,scope=k,delta_pp=pp,eligible=length(ids),higher=sum(y>0),lower=sum(y<0))
      }
      message(side," ",reg," ",k," completed")
    }
  }
}
z=do.call(rbind,report)
stopifnot(nrow(z)==36)
write.table(z,"results/hybrid_CHH/summary.tsv",row.names=FALSE,quote=FALSE,sep="\t")
capture.output(sessionInfo(),file="results/hybrid_CHH/session.txt")
print(z)
