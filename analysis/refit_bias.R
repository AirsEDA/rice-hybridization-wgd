# Log-ratio models with paired hybrid samples. See pair_input.R for input columns.
# 'original' uses the archived misassignment screen. 'diploid' ignores all 4x controls for screening.
# Length offsets are reference exon-union lengths, not sample-specific isoform lengths.
options(stringsAsFactors=FALSE, digits=16)
args=commandArgs(trailingOnly=TRUE)
base=Sys.getenv("F1_RNA_ROOT",getwd())
.libPaths(c(file.path(base,".runtime/R-library"),.libPaths()))
suppressPackageStartupMessages(library(DESeq2))
stopifnot(as.character(packageVersion("DESeq2"))=="1.46.0",as.character(packageVersion("apeglm"))=="1.28.0")
path=Sys.getenv('F1_SBE_INPUT',file.path(base,'inputs/matrices'))
out=Sys.getenv('F1_SBE_OUTPUT','results/fits')
dir.create(out,showWarnings=FALSE,recursive=TRUE)
keepRoot=normalizePath(out)
mask=args[1];method=args[2]
stopifnot(mask %in% c("original","diploid","no1","no2","no3"),method%in%c("raw","length_fixed_factors","length_project"))
ref=paste0(mask,"_",method)
tab=function(z)read.delim(file.path(path,z),check.names=FALSE)
saveTab=function(df,tag){
 p=file.path(keepRoot,paste0(ref,'_',tag,'.tsv.gz'))
 con=gzfile(p,'wt');write.table(df,con,row.names=FALSE,quote=FALSE,sep='\t',na='NA');close(con)
}
pair=function(x)paste(x$WK21_geneid,x$NB_geneid,sep='||')
source('pair_input.R')
a=read_pairs(path)
a$Slen=a$len_S
a$Glen=a$len_G
ss=paste0('SS-',1:3);gg=paste0('GG-',1:3);sg=c('F1-16','F1-21','F1-3');tt=c('F1-19','F1-23','F1-26')
ss4=paste0('SSSS-',1:3);gg4=paste0('GGGG-',1:3)
d=screen_pairs(a,mask)
message('mask: ', mask,' ',nrow(d),' normalization ',method)
saveTab(d[,c('WK21_geneid','NB_geneid','Slen','Glen')],'input')
fit=function(m,L,cd,form){
 stopifnot(qr(model.matrix(form,cd))$rank==ncol(model.matrix(form,cd)),identical(rownames(cd),colnames(m)))
 dds=DESeqDataSetFromMatrix(round(m),cd,form)
 if(method=='raw')dds=estimateSizeFactors(dds,type="poscounts") else {
  len=L/exp(rowMeans(log(L)))
  sf=if(method=="length_fixed_factors")sizeFactors(estimateSizeFactors(dds,type='poscounts')) else estimateSizeFactorsForMatrix(m/len)
  normalizationFactors(dds)=sweep(len,2,sf,'*')
 }
 set.seed(20261128)
 dds=DESeq(dds,quiet=TRUE)
 if(any(!mcols(dds)$betaConv,na.rm=T))dds=nbinomWaldTest(dds,maxit=1000,quiet=TRUE)
 stopifnot(!any(!mcols(dds)$betaConv,na.rm=T))
 dds
}
for(ctx in c("parents","SG","SSGG")){
 sh=switch(ctx,parents=ss,SG=sg,SSGG=tt); gh=if(ctx=="parents")gg else sh
 cols=c(paste0(sh,'_Os'),paste0(gh,'_Og'))
 m=as.matrix(d[,cols]);rownames(m)=pair(d)
 L=cbind(matrix(d$Slen,nrow(d),3),matrix(d$Glen,nrow(d),3)); dimnames(L)=dimnames(m)
 take=complete.cases(m)&rowSums(m)>=10&apply(L,1,function(x)all(is.finite(x)&x>0))
 cd=data.frame(row.names=cols,origin=factor(rep(c('S','G'),each=3),levels=c('S','G')))
 form=~origin
 if(ctx!='parents'){cd$library=factor(rep(1:3,2));form=~library+origin}
 obj=fit(m[take,],L[take,],cd,form)
 a1=results(obj,name='origin_G_vs_S',alpha=.05)
 b1=lfcShrink(obj,coef='origin_G_vs_S',type='apeglm',res=a1,quiet=TRUE)
 f=data.frame(pair_id=rownames(m)[take],log2FC=b1$log2FoldChange,unshrunk_log2FC=a1$log2FoldChange,SE=a1$lfcSE,pvalue=a1$pvalue,padj=a1$padj)
 saveTab(f,paste0('single_',ctx))
 message(ctx,' single ',sum(is.finite(f$padj)),' calls ',sum(f$padj<.05&abs(f$log2FC)>=1,na.rm=T))
 if(ctx=='parents')next
 cols=c(paste0(ss,'_Os'),paste0(gg,'_Og'),cols)
 m=as.matrix(d[,cols]);rownames(m)=pair(d)
 L=cbind(L,L);dimnames(L)=dimnames(m)
 take=complete.cases(m)&rowSums(m[,1:6])>=10&rowSums(m[,7:12])>=10&apply(L,1,function(x)all(is.finite(x)&x>0))
 cd=data.frame(row.names=cols,origin=factor(rep(c('S','G','S','G'),each=3),levels=c('S','G')),
   context=factor(rep(c('parent','hybrid'),each=6),levels=c('parent','hybrid')),
   hybrid_lib2=c(rep(0,6),rep(c(0,1,0),2)),hybrid_lib3=c(rep(0,6),rep(c(0,0,1),2)))
 obj=fit(m[take,],L[take,],cd,~origin+context+hybrid_lib2+hybrid_lib3+origin:context)
 pn='origin_G_vs_S';tn=grep("originG.contexthybrid",resultsNames(obj),value=T);stopifnot(length(tn)==1)
 p=results(obj,name=pn,alpha=.05);u=results(obj,name=tn,alpha=.05);h=results(obj,contrast=list(c(pn,tn)),alpha=.05)
 f=data.frame(pair_id=rownames(m)[take],parent_lfc=p$log2FoldChange,parent_padj=p$padj,hybrid_lfc=h$log2FoldChange,hybrid_padj=h$padj,
    change_lfc=u$log2FoldChange,change_padj=u$padj,trans_lfc_P_minus_H=-u$log2FoldChange,
    se_parent=p$lfcSE,se_hybrid=h$lfcSE,se_change=u$lfcSE)
 saveTab(f,paste0('joint_',ctx));message(ctx,' joint ',sum(complete.cases(f)))
}
# F1-only change in sample-blocked G/S.
libs=c(sg,tt)
cols=as.vector(rbind(paste0(libs,'_Os'),paste0(libs,'_Og')))
m=as.matrix(d[,cols]);rownames(m)=pair(d)
L=matrix(rep(cbind(d$Slen,d$Glen),6),nrow=nrow(d));dimnames(L)=dimnames(m)
take=complete.cases(m)&rowSums(m[,1:6])>=10&rowSums(m[,7:12])>=10&apply(L,1,function(x)all(is.finite(x)&x>0))
cd=data.frame(row.names=cols,library=factor(rep(libs,each=2),levels=libs),origin=factor(rep(c('S','G'),6),levels=c('S','G')),G_in_4x=c(rep(0,6),rep(c(0,1),3)))
obj=fit(m[take,],L[take,],cd,~library+origin+G_in_4x)
dc=results(obj,name='G_in_4x',alpha=.05)
saveTab(data.frame(pair_id=rownames(m)[take],delta=dc$log2FoldChange,se=dc$lfcSE,padj=dc$padj,p=dc$pvalue),'delta')
message('DELTA testable ',sum(is.finite(dc$padj)),' passes ',sum(dc$padj<.05,na.rm=T))
capture.output(sessionInfo(),file=file.path(out,paste0(ref,'_session.txt')))
message('COMPLETE ',ref)
