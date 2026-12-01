arg<-commandArgs(FALSE);script<-sub('^--file=','',arg[grepl('^--file=',arg)])
source(file.path(dirname(normalizePath(script)),'common-05-07.R'))
fL<-fitUN(y~group*time,'ML')
fQ<-fitUN(y~group*(ct+I(ct^2)),'ML')
fS<-fitUN(y~group*(time+hinge),'ML')
print(anova(fL,fQ));print(AIC(fL,fQ,fS))
fR<-fitUN(y~group*(time+hinge),'REML')
print(summary(fR)$tTable)
# treatment-minus-control late slope = group1:time + group1:hinge
cc<-setNames(rep(0,length(coef(fR))),names(coef(fR)));cc[c('group1:time','group1:hinge')]<-1
print(contrast(fR,cc))
write.csv(data.frame(model=c('linear','quadratic','spline'),minus2LL=-2*c(logLik(fL),logLik(fQ),logLik(fS)),AIC=c(AIC(fL),AIC(fQ),AIC(fS))),file.path(root,'data/chapter-06-teaching-comparison.csv'),row.names=FALSE)
# Original Table6.3: derive slopes; SE of sums cannot be recovered from diagonal SE.
b<-c(26.3422,-1.6296,1.4305,-11.2500,12.5822)
print(c(Pearly=b[2],Plate=sum(b[2:3]),Searly=b[2]+b[4],Slate=sum(b[2:5]),lateDifference=sum(b[4:5])))
x<-0:10;print(c(rawCor=cor(x,x^2),centeredCor=cor(x-5,(x-5)^2)))
cat('Original Table6.5 linear vs spline: LRT=',2558-2436.2,' df=2, p=',pchisq(121.8,2,lower.tail=FALSE),'\n')
cat('Original PDF discrepancy: quadratic -2LL 2551.7 in prose p159; 2511.7 in Table6.5 p160.\n')
cat(R.version.string,'; nlme ',as.character(packageVersion('nlme')),'\n')
