arg<-commandArgs(FALSE);script<-sub('^--file=','',arg[grepl('^--file=',arg)])
source(file.path(dirname(normalizePath(script)),'common-05-07.R'))
fits<-list(UN=fitUN(y~group*visit),CS=gls(y~group*visit,data=d,correlation=corCompSymm(form=~1|id)),AR1=gls(y~group*visit,data=d,correlation=corAR1(form=~as.numeric(visit)|id)),EXP=gls(y~group*visit,data=d,correlation=corExp(form=~time|id)),EXPH=gls(y~group*visit,data=d,correlation=corExp(form=~time|id),weights=varIdent(form=~1|visit)))
p<-length(coef(fits[[1]]))
tab<-do.call(rbind,lapply(names(fits),function(n){f<-fits[[n]];q<-attr(logLik(f),'df')-p;data.frame(model=n,q=q,minus2REML=-2*as.numeric(logLik(f)),AICcov=-2*as.numeric(logLik(f))+2*q,convergence='returned')}))
print(tab);write.csv(tab,file.path(root,'data/chapter-07-teaching-comparison.csv'),row.names=FALSE)
# No mean-model reduction here: X is held identical for all covariance comparisons.
book<-data.frame(model=c('UN','AR1','EXP'),q=c(15,2,2),minus2REML=c(597.3,621.1,618.5));book$AICcov<-book$minus2REML+2*book$q
print(book);cat('Book AR1 vs UN: p=',pchisq(23.8,13,lower.tail=FALSE),'; EXP vs UN: p=',pchisq(21.2,13,lower.tail=FALSE),'\n')
cat('Simple one-component boundary LRT G=3: ordinary p=',pchisq(3,1,lower.tail=FALSE),'; 50:50 mixture p=',.5*pchisq(3,1,lower.tail=FALSE),'\n')
stopifnot(all(eigen(S,symmetric=TRUE)$values>0))
cat(R.version.string,'; nlme ',as.character(packageVersion('nlme')),'\n')
