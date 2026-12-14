library(edgeR)
for(a in c('GSE202229','GSE107490')) {
 m=read.csv(paste0(a,'_manifest.csv')); z=read.delim(Sys.glob(paste0(a,'*.gz')),check.names=FALSE); stopifnot(!anyDuplicated(z[[1]]),setequal(names(z)[-1],m$column)); x=as.matrix(z[,m$column]);rownames(x)=z[[1]];stopifnot(all(is.finite(x)),all(x>=0),all(x==round(x)))
 if(a=='GSE202229') {
 m$medium=factor(m$medium,c('RPMI','CM'));m$treatment=factor(m$treatment,c('Vehicle','Quiz')); d=model.matrix(~medium*treatment,m)
 cc=cbind(RPMI_drug=c(0,0,1,0),CM_drug=c(0,0,1,1),Vehicle_medium=c(0,1,0,0),Quiz_medium=c(0,1,0,1),Interaction=c(0,0,0,1))
 } else { d=model.matrix(~factor(group,levels=c('Healthy','AML','RCMD','RAEB')),m);cc=rbind(0,diag(3));colnames(cc)=c('AML','RCMD','RAEB') }
 y0=DGEList(x);keep=filterByExpr(y0,design=d);y0=y0[keep,,keep.lib.sizes=FALSE];
 fit=function(ix){y=calcNormFactors(y0[,ix,keep.lib.sizes=FALSE]); dd=d[ix,,drop=FALSE];v=voom(y,dd,plot=FALSE);list(y=y, q=glmQLFit(y,dd,robust=TRUE), v=eBayes(contrasts.fit(lmFit(v,dd),cc),robust=TRUE))}
 f=fit(seq_len(ncol(x))); norm=cpm(f$y,log=TRUE,prior.count=2); write.csv(norm,paste0(a,'_logCPM.csv')); write.csv(cbind(m,raw_library=colSums(x),filtered_library=f$y$samples$lib.size,TMM=f$y$samples$norm.factors),paste0(a,'_QC.csv'),row.names=FALSE)
 p=prcomp(t(norm));pdf(paste0(a,'_QC.pdf'),width=9,height=7);par(mar=c(8,4,3,1));barplot(colSums(x),names.arg=m$column,las=2,ylab='Raw library size');plot(p$x[,1:2],col=as.integer(factor(m$group)),pch=19,xlab=sprintf('PC1 %.1f%%',100*summary(p)$importance[2,1]),ylab=sprintf('PC2 %.1f%%',100*summary(p)$importance[2,2]));text(p$x[,1:2],labels=m$column,pos=3,cex=.7);heatmap(cor(norm),symm=TRUE);dev.off();
 loo=lapply(seq_len(ncol(x)),function(i) fit(setdiff(seq_len(ncol(x)),i))); tabs=list()
 for(j in seq_len(ncol(cc))){
  nm=colnames(cc)[j];q=glmQLFTest(f$q,contrast=cc[,j])$table; q$FDR=p.adjust(q$PValue,'BH');v=topTable(f$v,coef=j,number=Inf,sort.by='none',confint=TRUE);q$voom_logFC=v$logFC;q$voom_CI_low=v$CI.L;q$voom_CI_high=v$CI.R
  L=sapply(loo,function(h) glmQLFTest(h$q,contrast=cc[,j])$table$logFC); q$LOO_min=apply(L,1,min);q$LOO_max=apply(L,1,max);q$LOO_sign_agreement=rowSums(sign(L)==sign(q$logFC)); print(c(a,nm,nrow(q),sum(q$FDR<.05),min(sapply(seq_len(ncol(L)),function(i)cor(L[,i],q$logFC,method='spearman'))))); tabs[[nm]]=q
 }
 if(a=='GSE202229'){
  r=tabs$RPMI_drug$logFC;c=tabs$CM_drug$logFC; t=tabs$Interaction;t$RPMI_logFC=r;t$CM_logFC=c;t$pattern=ifelse(sign(r)!=sign(c)&pmin(abs(r),abs(c))>=.5,'reversal',ifelse(abs(r)-abs(c)>=.5,'attenuation',ifelse(abs(c)-abs(r)>=.5,'amplification','other'))); t$stable_signature=t$FDR<.05 & abs(t$logFC)>=.5 & t$LOO_sign_agreement==12;tabs$Interaction=t;write.csv(t[t$stable_signature,c('logFC','pattern')],paste0(a,'_frozen_signature.csv')); print(table(t$pattern,t$stable_signature));print(t[intersect(c('ABCA1','ALDH1B1'),rownames(t)),]);
 }
 sets=lapply(strsplit(readLines("hallmark.gmt"),"\t"),identity); idx=lapply(sets,function(s) which(rownames(y0) %in% s[-c(1,2)]));names(idx)=sapply(sets,`[`,1);idx=idx[lengths(idx)>=10]; vv=voom(f$y,d,plot=FALSE); for(j in seq_len(ncol(cc))) write.csv(camera(vv,idx,d,contrast=cc[,j],inter.gene.cor=.01),paste(a,colnames(cc)[j],"Hallmark.csv",sep="_"));
 pdf(paste0(a,"_markers.pdf"));par(mfrow=c(1,2),mar=c(8,4,3,1)); for(g in intersect(if(a=="GSE202229") c("ABCA1","ALDH1B1") else c("HOXB5","HOXB6"),rownames(norm))) stripchart(norm[g,]~m$group,vertical=TRUE,method="jitter",pch=19,las=2,ylab="TMM logCPM",main=g);dev.off()
 for(nm in names(tabs))write.csv(tabs[[nm]],paste(a,nm,'DE.csv',sep='_'))
}
writeLines(capture.output(sessionInfo()),'R_session.txt')
