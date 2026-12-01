# Run: Rscript code/chapter-05.R (from any directory)
arg<-commandArgs(FALSE);script<-sub('^--file=','',arg[grepl('^--file=',arg)])
source(file.path(dirname(normalizePath(script)),'common-05-07.R'))
# Original book Table 5.3 rounded pooled REML covariance; Table 5.5 coefficients.
Sigma<-matrix(c(25.2,19.1,19.7,22.2,19.1,44.3,35.5,29.7,19.7,35.5,47.4,30.6,22.2,29.7,30.6,58.7),4,4)
P<-c(26.272,26.272-1.612,26.272-2.202,26.272-2.626)
Smean<-P+c(.268,.268-11.406,.268-8.824,.268-3.152)
C<-cbind(-1,diag(3));delta<-drop(C%*%(Smean-P));V<-C%*%(Sigma/25)%*%t(C)
cat('Rounded-book omnibus Wald (not a raw-data refit):',drop(t(delta)%*%solve(V,delta)),'\n')
for(w in list(average=c(-1,1/3,1/3,1/3),AUC=c(-5.5,2,2.5,1))){e<-sum(w*(Smean-P));se<-sqrt(drop(w%*%(Sigma/25)%*%w));print(c(estimate=e,SE=se,Z=e/se))}
# True ANCOVA algebra: same X and covariance, response differs by baseline column.
post<-subset(d,time>0)
a<-lm(y~group*visit+baseline,data=post)
b<-lm(change~group*visit+baseline,data=post)
stopifnot(max(abs(coef(a)[names(coef(a))!='baseline']-coef(b)[names(coef(b))!='baseline']))<1e-10)
cat('ANCOVA y vs change: maximum non-baseline coefficient discrepancy=',max(abs(coef(a)[names(coef(a))!='baseline']-coef(b)[names(coef(b))!='baseline'])),'; baseline coefficient difference=',(coef(a)-coef(b))['baseline'],'\n')
# lm here verifies coefficients only; its independent-row SE are NOT used.
f<-fitUN(y~group*visit)
print(summary(f)$tTable)
write.csv(summary(f)$tTable,file.path(root,'data/chapter-05-teaching-coefficients.csv'))
stopifnot(abs(sum(c(-5.5,2,2.5,1)))<1e-12)
cat('CS variance ratio n=5 rho=.4:',(1+4*.4)/5,'\n')
cat(R.version.string,'; nlme ',as.character(packageVersion('nlme')),'\n')
