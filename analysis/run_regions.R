# Portable adaptation of the fixed-region analysis. R 4.4.2 / DSS 2.54.0 on the original workstation.
# Run prepare_DSS.py first. Results are oriented as target minus reference, always.
suppressPackageStartupMessages({library(DSS);library(bsseq)})
if(as.character(packageVersion("DSS"))!="2.54.0")warning("Study version of DSS: 2.54.0")
dir.create('results/DSS',recursive=TRUE,showWarnings=FALSE)
cols=read.delim('DNA/matrix_columns.tsv',check.names=FALSE)
summary=list()
files=list.files('results/DSS_input',pattern='tsv.gz$',full.names=TRUE)
if(!length(files))stop('Run python prepare_DSS.py first')
for(f in files){
  name=strsplit(sub('[.]tsv[.]gz$','',basename(f)), '_',fixed=TRUE)[[1]]
  side=name[1];ctx=name[2];reg=paste(name[-(1:2)],collapse='_')
  p=cols[cols$origin==side,];p=p[order(p$column_0based),]
  stopifnot(nrow(p)==12)
  data=read.delim(gzfile(f),check.names=FALSE)
  samples=p$barcode
  group=split(samples,p$group)
  g2=paste0(side,side);g4=paste0(g2,g2)
  n=as.matrix(data[paste0('n_',samples)])
  m=as.matrix(data[paste0('m_',samples)])
  s=as.matrix(data[paste0('s_',samples)])
  ok=rowSums(n<10 | s<5)==0L;ids=data$region_id[ok]
  stopifnot(length(ids)>0,!anyDuplicated(ids),all(m<=n))
  dat=lapply(seq_along(samples),function(i)data.frame(chr="R",pos=seq_along(ids),N=as.integer(n[ok,i]),X=as.integer(m[ok,i])))
  bs=makeBSseqData(dat,samples)
  cmps=list(H=c('SG',g2),H4=c('SSGG',g4),WP=c(g4,g2),WF=c('SSGG','SG'))
  for(lab in names(cmps)){
    v=cmps[[lab]]
    fit=DMLtest(bs,group1=group[[v[1]]],group2=group[[v[2]]],smoothing=FALSE)
    stopifnot(!anyDuplicated(fit$pos),all(fit$pos %in% seq_along(ids)))
    cuts=switch(ctx,CG=10,CHG=5,CHH=c(2,3,5))
    for(pp in cuts){
      dml=callDML(fit,delta=pp/100,p.threshold=.05)
      idx=as.integer(dml$pos)
      sig=fit[match(idx,fit$pos),]
      stopifnot(all(sig$pos==idx))
      ratio=100*(sig$mu1-sig$mu2)
      selected=data.frame(region_id=ids[idx],diff_target_minus_reference_pp=ratio)
      write.table(selected,sprintf('results/DSS/%s_%s_%s_%s_%02d.tsv',side,ctx,reg,lab,pp),sep='\t',quote=FALSE,row.names=FALSE)
      a=sum(ratio>0);b=sum(ratio<0)
      summary[[length(summary)+1]]=data.frame(origin=side,context=ctx,region=reg,contrast=lab,delta_pp=pp,n=length(ids),higher=a,lower=b)
    }
  }
}
q=do.call(rbind,summary)
write.table(q,'results/DSS/summary.tsv',quote=FALSE,row.names=FALSE,sep='\t')
capture.output(sessionInfo(),file='results/DSS/session.txt')
print(q)
