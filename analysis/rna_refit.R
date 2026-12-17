# Run from analysis/ after prepare_matrices.py. See pair_input.R for additional input.
root <- getwd()
data <- root
suppressPackageStartupMessages({library(DESeq2);library(tximport)})
stopifnot(as.character(packageVersion("DESeq2"))=="1.46.0")
arg <- commandArgs(trailingOnly=TRUE)
omit<-as.integer(arg[1]);stopifnot(omit%in%0:3)
ten <- '-ten'%in%arg
out<-file.path('results',if(ten)'RNA10' else 'RNA',paste0('omit',omit))
dir.create(out,recursive=TRUE,showWarnings=FALSE)
options(stringsAsFactors=FALSE)
set.seed(20261215)
tsv<-function(path)read.delim(path,check.names=FALSE)
writeout<-function(obj,filename){
 con<-gzfile(file.path(out,paste0(filename,'.tsv.gz')),'wt')
 on.exit(close(con))
 write.table(obj,con,sep='\t',row.names=FALSE,quote=FALSE,na='NA')
}
inputs<-function(f) file.path(data,"inputs",f)
key<-function(z)paste(z$WK21_geneid,z$NB_geneid,sep='||')
s2<-paste0('SS-',1:3); s4<-setdiff(paste0('SSSS-',1:3),paste0('SSSS-',omit))
g2<-paste0('GG-',1:3);g4<-paste0('GGGG-',1:3)
h2<-c('F1-16','F1-21','F1-3'); h4<-c('F1-19','F1-23','F1-26')
samples<-c(s2,s4,h2,h4)
source('pair_input.R')
rawpair<-read_pairs()
m<-screen_pairs(rawpair)
if(ten){
 ann10<-tsv(inputs('gene_annotation.tsv'))
 ch<-ann10$chromosome[match(m$NB_geneid,ann10$gene)]
 stopifnot(!anyNA(ch))
 m<-m[ch%in%sprintf('chr%02d',setdiff(1:12,c(4,11))),]
}
fit<-function(X,cd,form,sf="ratio"){
 stopifnot(identical(colnames(X),rownames(cd)))
 X<-X[complete.cases(X)&rowSums(X)>=10,,drop=FALSE]
 d<-DESeqDataSetFromMatrix(round(X),cd,form)
 d<-estimateSizeFactors(d,type=sf)
 d<-DESeq(d,quiet=TRUE)
 message("fit ",nrow(d)," by ",ncol(d)," failures ",sum(!mcols(d)$betaConv,na.rm=T))
 d
}
collect<-function(dd,z,cmp){
 u<-data.frame(gene=rownames(z),contrast=cmp,as.data.frame(z),row.names=NULL)
 u$testable<-is.finite(u$padj)&is.finite(u$log2FoldChange)
 u$signif<-u$testable&u$padj<.05
 u$DEG<-u$signif&abs(u$log2FoldChange)>=1
 message(cmp,' ',sum(u$testable),' ',sum(u$signif),' ',sum(u$DEG))
 u
}
pairs<-function(dd,cs){
 do.call(rbind,lapply(names(cs),function(k)collect(dd,results(dd,contrast=c("group",cs[[k]]),alpha=.05),k)))
}
cd<-data.frame(row.names=samples,group=factor(rep(c('P2','P4','H2','H4'),c(3,length(s4),3,3)),levels=c('P2','P4','H2','H4')))
if(!'-factorial-only'%in%arg){
genes<-tsv(inputs('matrices/counts_gene_newUTR.tsv'))
ann<-tsv(inputs('gene_annotation.tsv'))
sel<-ann$source[match(genes$Geneid,ann$gene)]=='S'
if(ten)sel<-sel&ann$chromosome[match(genes$Geneid,ann$gene)]%in%sprintf('chr%02d',setdiff(1:12,c(4,11)))
g<-as.matrix(genes[sel,samples]);rownames(g)<-genes$Geneid[sel]
message('S-copy model ',omit)
dd<-fit(g,cd,~group)
writeout(pairs(dd,list(WP=c('P4','P2'),WF=c('H4','H2'),H=c('H2','P2'),H4=c('H4','P4'))),'gene')
writeout(data.frame(gene=rownames(dd),counts(dd,normalized=TRUE),check.names=FALSE),'norm')
rm(genes,g,dd)
}
message('Interaction model')
cx<-paste0(samples,'_Os')
fac<-data.frame(row.names=cx,hybrid=factor(ifelse(cd$group%in%c('P2','P4'),'no','yes'),levels=c('no','yes')),ploidy=factor(ifelse(cd$group%in%c('P2','H2'),'p2','p4'),levels=c('p2','p4')))
X<-as.matrix(m[,cx]);rownames(X)<-m$NB_geneid
ddi<-fit(X,fac,~hybrid*ploidy)
co<-grep('^hybridyes.ploidyp4$',resultsNames(ddi),value=TRUE)
stopifnot(length(co)==1)
writeout(collect(ddi,results(ddi,name=co,alpha=.05),'Ix'),'interaction')
writeout(data.frame(gene=rownames(ddi),counts(ddi,normalized=TRUE),check.names=FALSE),'intnorm')
assigns<-list(W=c(0,0,1,0),H=c(0,1,0,0),C=c(0,1,1,1),I=c(0,0,0,1),H_at_4x=c(0,1,0,1),W_in_F1=c(0,0,1,1))
stopifnot(identical(resultsNames(ddi),c('Intercept','hybrid_yes_vs_no','ploidy_p4_vs_p2','hybridyes.ploidyp4')))
facout<-lapply(names(assigns),function(cmp){
  vv<-assigns[[cmp]]
  tst<-if(sum(vv)==1)results(ddi,name=resultsNames(ddi)[which(vv==1)],alpha=.05)else results(ddi,contrast=vv,alpha=.05)
  collect(ddi,tst,cmp)
})
writeout(do.call(rbind,facout),'fac')
if('-factorial-only'%in%arg)quit(status=0)
rm(ddi)
message('Parent ratio model')
sn<-c(paste0(s2,'_Os'),paste0(g2,'_Og'),paste0(s4,'_Os'),paste0(g4,'_Og'))
y<-as.matrix(m[,sn]);rownames(y)<-key(m)
ok<-rowSums(y[,1:6])>=10&rowSums(y[,7:ncol(y)])>=10
cr<-data.frame(row.names=sn,origin=factor(rep(c('S','G','S','G'),c(3,3,length(s4),3)),levels=c('S','G')),ploidy=factor(rep(c("2x","4x"),c(6,length(s4)+3)),levels=c("2x","4x")))
ddr<-fit(y[ok,],cr,~origin+ploidy+origin:ploidy,'poscounts')
co<-grep('originG.ploidy4x',resultsNames(ddr),value=TRUE)
stopifnot(length(co)==1)
writeout(collect(ddr,results(ddr,name=co,alpha=.05),'parent_ratio'),'parent_ratio')
rm(ddr)
# Recreate abundance-weighted offsets for all genes, including those near the filtering boundary.
message('Total expression model')
tc<-rawpair[match(key(m),key(rawpair)),]
len<-tc[,c('WK21_geneid','NB_geneid','len_S','len_G')]
meta<-tsv(inputs("samples.tsv"))
meta<-meta[meta$sample!=paste0('SSSS-',omit),]
meta$group<-factor(c(SS='S2',GG='G2',F1_2X='H2',SSSS='S4',GGGG='G4',F1_4X='H4')[meta$group],levels=c('S2','G2','H2','S4','G4','H4'))
meta$lane<-factor(as.character(meta$lane),levels=c('1','0'));rownames(meta)<-meta$sample
stopifnot(qr(model.matrix(~group+lane,meta))$rank==7)
S<-as.matrix(tc[,paste0(meta$sample,'_Os')]);G<-as.matrix(tc[,paste0(meta$sample,'_Og')])
S[,meta$group%in%c('G2','G4')]<-0;G[,meta$group%in%c('S2','S4')]<-0
comp<-rbind(S,G);rownames(comp)<-c(paste0('S:',m$NB_geneid),paste0('G:',m$WK21_geneid))
colnames(comp)<-meta$sample;storage.mode(comp)<-'double'
span<-matrix(c(len$len_S,len$len_G),nrow=nrow(comp),ncol=ncol(comp),dimnames=dimnames(comp))
rate<-comp/span
txi<-list(counts=comp,abundance=sweep(rate,2,colSums(rate),'/')*1e6,length=span,countsFromAbundance='no')
txi<-summarizeToGene(txi,data.frame(component=rownames(comp),pair=rep(key(m),2)),countsFromAbundance='no')
ii<-match(rownames(txi$counts),key(m))
for(j in seq_len(nrow(meta))){
 if(meta$group[j]%in%c('S2','S4'))txi$length[,j]<-len$len_S[ii]
 if(meta$group[j]%in%c('G2','G4'))txi$length[,j]<-len$len_G[ii]
}
stopifnot(all(is.finite(txi$length)),all(txi$length>0))
tt<-DESeqDataSetFromTximport(txi,colData=meta,design=~group+lane)
tt<-tt[rowSums(counts(tt))>=10,]
tt<-DESeq(tt,sfType='poscounts',minReplicatesForReplace=Inf,quiet=TRUE)
if(any(!mcols(tt)$betaConv,na.rm=T))tt<-nbinomWaldTest(tt,maxit=1000,quiet=TRUE)
ts<-list(S4_vs_S2=c('S4','S2'),G4_vs_G2=c('G4','G2'),H4_vs_H2=c('H4','H2'),
 G2_vs_S2=c('G2','S2'),G4_vs_S4=c('G4','S4'),H2_vs_S2=c('H2','S2'),H2_vs_G2=c('H2','G2'),
 H4_vs_S4=c('H4','S4'),H4_vs_G4=c('H4','G4'),H4_vs_S2=c('H4','S2'),H4_vs_G2=c('H4','G2'))
tx<-pairs(tt,ts)
stopifnot(!any(!mcols(tt)$betaConv,na.rm=TRUE))
writeout(tx,'total')
writeout(data.frame(gene=rownames(tt),counts(tt,normalized=TRUE),check.names=FALSE),'total_norm')
qcut<-qf(.99,7,ncol(tt)-7)
mp<-list(Y=counts(tt),NF=normalizationFactors(tt),alpha=dispersions(tt),start=coef(tt)*log(2),meta=as.data.frame(colData(tt)),bad=!mcols(tt)$betaConv|(!is.na(mcols(tt)$maxCooks)&mcols(tt)$maxCooks>qcut))
saveRDS(mp,file.path(out,'mp_inputs.rds'))
capture.output(sessionInfo(),file=file.path(out,'session.txt'))
message('complete omit ',omit)
