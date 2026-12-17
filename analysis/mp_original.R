suppressPackageStartupMessages(library(emmeans))
source('midparent_helpers.R')
arg<-as.integer(commandArgs(TRUE))
stopifnot(length(arg)==3)
d<-file.path('results','RNA',paste0('omit',arg[1]))
z<-readRDS(file.path(d,'mp_inputs.rds'))
idx<-seq(arg[2],nrow(z$Y),by=arg[3])
runone<-function(i){
 res<-rep(NA_real_,6)
 if(z$bad[i])return(res)
 x<-tryCatch(suppressWarnings(midparent_one(z$Y[i,],z$NF[i,],z$alpha[i],z$meta,start=z$start[i,])),error=function(e)NULL)
 if(is.null(x))return(res)
 t<-x$tests
 stopifnot(all(t$contrast[c(1,3)]==c("H2_vs_MPV2","H4_vs_MPV2")))
 c(t$log2FoldChange[c(1,3)],t$lfcSE[c(1,3)],t$p.value[c(1,3)])
}
dir.create(file.path(d,'mp'),showWarnings=FALSE)
chunks<-split(idx,(seq_along(idx)-1)%/%500)
for (k in seq_along(chunks)){
 f<-file.path(d,'mp',sprintf('set%02d_%02d_%03d.rds',arg[2],arg[3],k))
 if(file.exists(f))next
 ids<-chunks[[k]]
 tt<-system.time(vals<-t(vapply(ids,runone,numeric(6))))
 saveRDS(list(ids=ids,vals=vals),paste0(f,'.part'))
 stopifnot(file.rename(paste0(f,'.part'),f))
 if(k%%5==1)message('part ',k,'/',length(chunks),' in ',round(tt[3],2))
}
