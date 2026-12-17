# Optional check of the package's internal position-sorting warning, after prepare_DSS.py --all.
# Compare every methylation and valid-call count, library name and position after makeBSseqData.
suppressPackageStartupMessages({library(DSS);library(bsseq)})
stopifnot(as.character(packageVersion("DSS"))=="2.54.0")
idx=read.delim('DNA/matrix_columns.tsv',check.names=FALSE)
files=list.files('results/DSS_input',pattern='tsv.gz$',full.names=TRUE)
stopifnot(length(files)==24)
audit=list()
for(f in files) {
  parts=strsplit(sub('[.]tsv[.]gz$','',basename(f)), '_',fixed=TRUE)[[1]]
  side=parts[1];ctx=parts[2];reg=paste(parts[-(1:2)],collapse='_')
  mm=idx[idx$origin==side,];mm=mm[order(mm$column_0based),]
  x=read.delim(gzfile(f),check.names=FALSE)
  co=read.delim(gzfile(sprintf("DNA/coordinates_%s_%s.tsv.gz",side,reg)),check.names=FALSE)
  stopifnot(identical(co$region_id,x$region_id),!anyDuplicated(co$region_id))
  specs=c("original",if(ctx=="CHH")"hybrids",if(ctx=="CHH" && side=="S")"hybrids_ten")
  for(k in specs) {
    libraries=if (k=='original')mm$barcode else mm$barcode[mm$group%in%c('SG','SSGG')]
    n=as.matrix(x[paste0('n_',libraries)])
    m=as.matrix(x[paste0('m_',libraries)])
    s=as.matrix(x[paste0('s_',libraries)])
    ok=rowSums(n<10 | s<5)==0L
    if(k=="hybrids_ten")ok=ok & !(co$chr%in%c('chr04','chr11'))
    pos=seq_len(sum(ok))
    dat=lapply(seq_along(libraries),function(i)data.frame(chr="R",pos=pos,N=as.integer(n[ok,i]),X=as.integer(m[ok,i])))
    tst=0L
    obj=withCallingHandlers(makeBSseqData(dat,libraries),warning=function(w) {
      if(grepl("positions in chromosome R is not ordered. Reorder CG sites.",conditionMessage(w),fixed=TRUE)){
        tst<<-tst+1L
        invokeRestart("muffleWarning")
      } else stop(conditionMessage(w))
    })
    stopifnot(identical(as.character(sampleNames(obj)),as.character(libraries)),
              identical(as.integer(start(obj)),pos),
              all(as.matrix(getCoverage(obj,type='Cov'))==n[ok,,drop=FALSE]),
              all(as.matrix(getCoverage(obj,type='M'))==m[ok,,drop=FALSE]))
    audit[[length(audit)+1]]=data.frame(origin=side,context=ctx,region=reg,models=k,n_regions=length(pos),
                     n_libraries=length(libraries),n_counts_checked=2*length(pos)*length(libraries),reorder_notifications=tst,
                     positions_match=TRUE,libraries_match=TRUE,valid_calls_match=TRUE,modified_calls_match=TRUE)
  }
}
q=do.call(rbind,audit)
stopifnot(nrow(q)==36)
write.table(q,'results/DSS_input_order.tsv',row.names=FALSE,quote=FALSE,sep='\t')
cat(nrow(q),"input sets and",sum(q$n_counts_checked),"counts verified. Position reordering notifications:",sum(q$reorder_notifications),"\n")
