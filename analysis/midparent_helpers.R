# Standard NB GLM + emmeans response-scale arithmetic averages and log-ratio Wald tests.
midparent_one <- function(y,nf,alpha,meta,start=NULL){
  dd<-data.frame(y=as.numeric(y),group=meta$group,lane=meta$lane,log_nf=log(as.numeric(nf)))
  fit<-glm(y~group+lane+offset(log_nf),data=dd,
    family=MASS::negative.binomial(theta=1/alpha),start=start,control=glm.control(maxit=100,epsilon=1e-8))
  if(!isTRUE(fit$converged)) fit<-glm(y~group+lane+offset(log_nf),data=dd,
    family=MASS::negative.binomial(theta=1/alpha),start=start,control=glm.control(maxit=1000,epsilon=1e-8))
  if(!isTRUE(fit$converged)) stop('glm did not converge')
  emm<-emmeans::emmeans(fit,~group,at=list(lane='1',log_nf=0),offset=0,
    vcov.=vcov(fit,dispersion=1),df=Inf)
  stopifnot(identical(as.character(as.data.frame(emm)$group),levels(meta$group)))
  response<-emmeans::regrid(emm,transform='response')
  arithmetic<-emmeans::contrast(response,method=list(
    H2=c(0,0,1,0,0,0),MPV2=c(.5,.5,0,0,0,0),
    H4=c(0,0,0,0,0,1),MPV4=c(0,0,0,.5,.5,0)),adjust='none')
  logged<-emmeans::regrid(arithmetic,transform='log')
  rr<-emmeans::contrast(logged,method=list(
    H2_vs_MPV2=c(1,-1,0,0),H4_vs_MPV4=c(0,0,1,-1),
    H4_vs_MPV2=c(0,-1,1,0),MPV4_vs_MPV2=c(0,-1,0,1),
    nonadditivity_by_ploidy=c(-1,1,1,-1)),adjust='none')
  result<-as.data.frame(summary(rr,type='link',adjust='none'))
  grid<-data.frame(group=factor(levels(meta$group),levels=levels(meta$group)),
    lane=factor(rep('1',6),levels=levels(meta$lane)),log_nf=0)
  means<-predict(fit,newdata=grid,type='response')
  names(means)<-levels(meta$group)
  expected<-log(means['H2']/mean(means[c('S2','G2')]))
  if(is.finite(result$estimate[1])) stopifnot(is.finite(expected),abs(result$estimate[1]-expected)<1e-6)
  result$log2FoldChange<-result$estimate/log(2)
  result$lfcSE<-result$SE/log(2)
  list(tests=result,means=means,glm_converged=fit$converged)
}
