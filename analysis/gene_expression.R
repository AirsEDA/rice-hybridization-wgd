#!/usr/bin/env Rscript
# Run from analysis/. Add --pairs to fit the gene-pair interaction models.
args <- commandArgs(trailingOnly=TRUE)
ROOT <- getwd()
OUT <- file.path(ROOT, 'results', 'gene_expression')
dir.create(file.path(OUT,'tables'),recursive=TRUE,showWarnings=FALSE)
suppressPackageStartupMessages({library(DESeq2);library(apeglm)})
set.seed(20260910)
A <- .05
readtab <- function(p) read.delim(p,check.names=FALSE,stringsAsFactors=FALSE)
writegz <- function(x,name) {
  con<-gzfile(file.path(OUT,'tables',name),'wt')
  on.exit(close(con))
  write.table(x,con,sep='\t',quote=FALSE,row.names=FALSE,na='NA')
}
writeplain <- function(x,name) write.table(x,file.path(OUT,name),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
GR <- list(SS=paste0('SS-',1:3),SSSS=paste0('SSSS-',1:3),GG=paste0('GG-',1:3),GGGG=paste0('GGGG-',1:3),
           F1_2X=c('F1-16','F1-21','F1-3'),F1_4X=c('F1-19','F1-23','F1-26'))
input <- file.path(ROOT,'inputs')
key <- function(x) paste(x$WK21_geneid,x$NB_geneid,sep='||')
diagnostics<-list();summaries<-list();allDE<-list();allInteraction<-list()

fit <- function(m,cd,form,tag,sf='ratio') {
  design<-model.matrix(form,cd)
  stopifnot(qr(design)$rank==ncol(design),nrow(design)>ncol(design))
  message('Fit ',tag,': genes=',nrow(m),', observations=',ncol(m),', design rank=',ncol(design))
  dds<-DESeqDataSetFromMatrix(round(m),cd,form)
  dds<-estimateSizeFactors(dds,type=sf)
  dds<-DESeq(dds,quiet=TRUE)
  dds
}

extract <- function(dds,coef=NULL,contrast=NULL,shrink=FALSE) {
  r<-if(is.null(contrast)) results(dds,name=coef,alpha=A) else results(dds,contrast=contrast,alpha=A)
  out<-data.frame(gene=rownames(r),baseMean=r$baseMean,log2FoldChange=r$log2FoldChange,lfcSE=r$lfcSE,
                   stat=r$stat,pvalue=r$pvalue,padj=r$padj,testable=!is.na(r$padj),significant=!is.na(r$padj)&r$padj<A)
  if(shrink) {
    s<-lfcShrink(dds,coef=coef,type='apeglm',res=r,quiet=TRUE)
    out$shrunken_LFC<-s$log2FoldChange;out$posterior_SD<-s$lfcSE
  }
  out
}

if ('--pairs' %in% args) {
  source('pair_input.R')
  d <- screen_pairs(read_pairs())
for(side in c('S','G')) {
  parents<-if(side=='S') c('SS','SSSS') else c('GG','GGGG')
  suf<-if(side=='S') '_Os' else '_Og'
  samples<-unlist(GR[c(parents,'F1_2X','F1_4X')],use.names=FALSE)
  columns<-paste0(samples,suf)
  cd<-data.frame(row.names=columns,hybrid=factor(rep(c('no','yes'),each=6),levels=c('no','yes')),
                 ploidy=factor(rep(rep(c('p2','p4'),each=3),2),levels=c('p2','p4')))
  m<-as.matrix(d[,columns]);storage.mode(m)<-'double'
  rownames(m)<-if(side=='S') d$NB_geneid else d$WK21_geneid
  m<-m[complete.cases(m)&rowSums(m)>=10,,drop=FALSE]
  dds<-fit(m,cd,~hybrid*ploidy,paste0('interaction_',side))
  nm<-grep('hybridyes\\.ploidy',resultsNames(dds),value=TRUE);stopifnot(length(nm)==1)
  r<-extract(dds,coef=nm,shrink=TRUE);r$side<-side;r$model<-'source_specific_interaction'
  allInteraction[[side]]<-r
  writegz(r,paste0('interaction_',side,'.tsv.gz'))
  writegz(data.frame(gene=rownames(dds),counts(dds,normalized=TRUE),check.names=FALSE),paste0('interaction_normalized_counts_',side,'.tsv.gz'))
  summaries[[paste0('interaction_',side)]]<-data.frame(analysis='interaction',side=side,comparison='hybrid_by_ploidy',
     modeled=nrow(r),testable=sum(r$testable),FDR05=sum(r$significant),FDR05_absLFC1=sum(r$significant&abs(r$log2FoldChange)>=1,na.rm=TRUE))
  diagnostics[[paste0('interaction_',side)]]<-data.frame(fit=paste0('interaction_',side),modeled=nrow(dds),
      beta_nonconverged=sum(!mcols(dds)$betaConv,na.rm=TRUE),design_rank=ncol(model.matrix(design(dds),as.data.frame(colData(dds)))))
}
writegz(do.call(rbind,allInteraction),'interaction_all.tsv.gz')

# Direct S-minus-G difference in hybrid-by-ploidy interaction.
# 12 parent measurements are independent; the 6 hybrid libraries contribute paired S/G measurements.
cells<-expand.grid(rep=1:3,origin=c('S','G'),ploidy=c('p2','p4'),hybrid=c('no','yes'),stringsAsFactors=FALSE)
cells$sample<-mapply(function(origin,ploidy,hybrid,rep) {
  group<-if(hybrid=='yes') if(ploidy=='p2') 'F1_2X' else 'F1_4X' else {
    if(origin=='S') if(ploidy=='p2') 'SS' else 'SSSS' else if(ploidy=='p2') 'GG' else 'GGGG'
  }
  GR[[group]][rep]
},cells$origin,cells$ploidy,cells$hybrid,cells$rep,USE.NAMES=FALSE)
cells$column<-paste0(cells$sample,ifelse(cells$origin=='S','_Os','_Og'))
cells$origin<-factor(cells$origin,levels=c('S','G'));cells$hybrid<-factor(cells$hybrid,levels=c('no','yes'))
cells$ploidy<-factor(cells$ploidy,levels=c('p2','p4'))
for(pl in c('p2','p4')) for(rep in 2:3) cells[[paste0('H',pl,'lib',rep)]]<-as.integer(cells$hybrid=='yes'&cells$ploidy==pl&cells$rep==rep)
rownames(cells)<-cells$column
m<-as.matrix(d[,cells$column]);storage.mode(m)<-'double';rownames(m)<-key(d)
m<-m[complete.cases(m)&rowSums(m)>=20,,drop=FALSE]
formula_direct<-~origin*hybrid*ploidy+Hp2lib2+Hp2lib3+Hp4lib2+Hp4lib3
writeplain(cbind(observation=rownames(cells),cells),'direct_model_sample_design.tsv')
writeplain(cbind(observation=rownames(cells),model.matrix(formula_direct,cells)),'direct_model_matrix.tsv')
dds<-fit(m,cells,formula_direct,'direct_copy_difference','poscounts')
nm<-grep('originG\\.hybridyes\\.ploidyp4',resultsNames(dds),value=TRUE);stopifnot(length(nm)==1)
r<-extract(dds,coef=nm,shrink=TRUE)
ids<-strsplit(r$gene,'||',fixed=TRUE);r$WK21_geneid<-vapply(ids,'[',character(1),1);r$NB_geneid<-vapply(ids,'[',character(1),2)
r$S_minus_G_interaction_LFC <- -r$log2FoldChange
r$S_minus_G_shrunken_LFC <- -r$shrunken_LFC
r$reported_direction <- 'S interaction minus G interaction; source-relative normalization'
writegz(r,'direct_copy_interaction_difference.tsv.gz')
summaries[['direct']]<-data.frame(analysis='direct_copy_difference',side='S_minus_G',comparison='origin_by_hybrid_by_ploidy',
    modeled=nrow(r),testable=sum(r$testable),FDR05=sum(r$significant),FDR05_absLFC1=sum(r$significant&abs(r$log2FoldChange)>=1,na.rm=TRUE))
diagnostics[['direct']]<-data.frame(fit='direct_copy_difference',modeled=nrow(dds),beta_nonconverged=sum(!mcols(dds)$betaConv,na.rm=TRUE),design_rank=ncol(model.matrix(formula_direct,cells)))
}
# Ordinary gene DE uses all corresponding nuclear features, not just 1:1 pairs.
gene<-readtab(file.path(input,'matrices/counts_gene_newUTR.tsv'))
annotation<-readtab(file.path(input,'gene_annotation.tsv'))
stopifnot(!anyDuplicated(gene$Geneid),!anyDuplicated(annotation$gene))
ai<-match(gene$Geneid,annotation$gene);stopifnot(!anyNA(ai))
for(side in c('S','G')) {
  parents<-if(side=='S') c('SS','SSSS') else c('GG','GGGG')
  samples<-unlist(GR[c(parents,'F1_2X','F1_4X')],use.names=FALSE)
  cd<-data.frame(row.names=samples,group=factor(rep(c('P2','P4','H2','H4'),each=3),levels=c('P2','P4','H2','H4')))
  m<-as.matrix(gene[annotation$source[ai]==side,samples,drop=FALSE]);storage.mode(m)<-'double'
  rownames(m)<-gene$Geneid[annotation$source[ai]==side]
  m<-m[complete.cases(m)&rowSums(m)>=10,,drop=FALSE]
  dds<-fit(m,cd,~group,paste0('whole_gene_',side))
  specs<-list(c('H4','H2','F1_4X_vs_F1_2X'),c('P4','P2',paste0(parents[2],'_vs_',parents[1])),
              c('H2','P2',paste0('F1_2X_vs_',parents[1])),c('H4','P4',paste0('F1_4X_vs_',parents[2])))
  for(spec in specs) {
    r<-extract(dds,contrast=c('group',spec[1],spec[2]))
    r$DEG_FDR05_absLFC1<-r$significant&abs(r$log2FoldChange)>=1
    r$side<-side;r$comparison<-spec[3]
    r$effect_direction<-paste0(spec[1],' minus ',spec[2],' on log2 scale')
    r$numerator_group<-c(P2=parents[1],P4=parents[2],H2='F1_2X',H4='F1_4X')[[spec[1]]]
    r$denominator_group<-c(P2=parents[1],P4=parents[2],H2='F1_2X',H4='F1_4X')[[spec[2]]]
    allDE[[paste(side,spec[3])]]<-r
    summaries[[paste(side,spec[3])]]<-data.frame(analysis='whole_gene_DE',side=side,comparison=spec[3],modeled=nrow(r),
      testable=sum(r$testable),FDR05=sum(r$significant),FDR05_absLFC1=sum(r$DEG_FDR05_absLFC1,na.rm=TRUE))
  }
  writegz(data.frame(gene=rownames(dds),counts(dds,normalized=TRUE),check.names=FALSE),paste0('whole_gene_normalized_counts_',side,'.tsv.gz'))
  vst<-varianceStabilizingTransformation(dds,blind=FALSE)
  writegz(data.frame(gene=rownames(vst),assay(vst),check.names=FALSE),paste0('whole_gene_VST_',side,'.tsv.gz'))
  pca<-plotPCA(vst,intgroup='group',returnData=TRUE,ntop=500)
  writeplain(data.frame(pca,PC1_percent=100*attr(pca,'percentVar')[1],PC2_percent=100*attr(pca,'percentVar')[2]),paste0('PCA_',side,'.tsv'))
  diagnostics[[paste0('whole_gene_',side)]]<-data.frame(fit=paste0('whole_gene_',side),modeled=nrow(dds),beta_nonconverged=sum(!mcols(dds)$betaConv,na.rm=TRUE),design_rank=4)
}
writegz(do.call(rbind,allDE),'whole_gene_DE_all.tsv.gz')
writeplain(do.call(rbind,summaries),'analysis_summary.tsv')
writeplain(do.call(rbind,diagnostics),'model_diagnostics.tsv')
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo.txt'))
message('RNA refit completed')
