out<-list()
for(i in 0:3){
 d<-file.path('results','RNA',paste0('omit',i))
 z<-readRDS(file.path(d,'mp_inputs.rds'))
 chunks<-lapply(list.files(file.path(d,'mp'),pattern='^set.*_02_.*rds$',full.names=TRUE),readRDS)
 ind<-unlist(lapply(chunks,'[[','ids'))
 stopifnot(identical(sort(ind),seq_len(nrow(z$Y))))
 a<-do.call(rbind,lapply(chunks,'[[','vals'))[order(ind),]
 for(j in 1:2){
   v<-a[,j+4]; lf<-a[,j];se<-a[,j+2]
   ok<-is.finite(v)&is.finite(lf)&is.finite(se);q<-rep(NA_real_,length(v))
   q[ok]<-p.adjust(v[ok],'BH')
   res<-data.frame(omit=i,pair_id=rownames(z$Y),hybrid=c('SG','SSGG')[j],log2FC=lf,se=se,p=v,q=q)
   out[[length(out)+1]]<-res
 }
}
results<-do.call(rbind,out)
f<-gzfile('results/RNA/MPV_fits.tsv.gz','wt');write.table(results,f,sep='\t',quote=FALSE,row.names=FALSE);close(f)
stats<-do.call(rbind,lapply(split(results,list(results$omit,results$hybrid)),function(x)data.frame(omit=x$omit[1],hybrid=x$hybrid[1],tested=sum(is.finite(x$q)),called=sum(x$q<.05,na.rm=TRUE),up=sum(x$q<.05&x$log2FC>0,na.rm=TRUE),down=sum(x$q<.05&x$log2FC<0,na.rm=TRUE))))
print(stats)
write.table(stats,'results/MPV.tsv',sep='\t',quote=FALSE,row.names=FALSE)
