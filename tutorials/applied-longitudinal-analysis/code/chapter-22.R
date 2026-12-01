# Reproducible teaching simulation. Not original TVSFP or EG observations.
library(lme4)
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grep('^--file=',a)][1]))));out<-file.path(root,'data');set.seed(20261022)
sch <- data.frame(school=factor(1:40),CC=rep(c(0,1,0,1),10),TV=rep(c(0,0,1,1),10),us=rnorm(40,0,.4))
d<-expand.grid(pupil=1:12,class=1:4,school=factor(1:40));d<-merge(d,sch,by='school');d$classid<-interaction(d$school,d$class,drop=TRUE);uc<-rnorm(160,0,.5);d$pre<-rnorm(nrow(d),4,1);d$y<-1.5+.3*d$pre+.5*d$CC+.1*d$TV-.2*d$CC*d$TV+d$us+uc[d$classid]+rnorm(nrow(d),0,1.2)
m<-lmer(y~pre+CC*TV+(1|school)+(1|classid),data=d,REML=TRUE);q<-lm(y~pre+CC*TV,data=d)
cf<-function(f,type){b<-if(inherits(f,'merMod'))fixef(f) else coef(f);data.frame(model=type,term=names(b),estimate=unname(b),SE=sqrt(diag(vcov(f))))}
res<-rbind(cf(m,'three-level'),cf(q,'independent'));v<-as.data.frame(VarCorr(m));v<-v[,c('grp','vcov','sdcor')]
write.csv(d[,c('school','class','classid','pupil','CC','TV','pre','y')],file.path(out,'ch22-three-level-teaching.csv'),row.names=FALSE);write.csv(res,file.path(out,'ch22-three-level-fits.csv'),row.names=FALSE);write.csv(v,file.path(out,'ch22-variance-components.csv'),row.names=FALSE)
set.seed(20261023);z<-expand.grid(fetus=1:10,litter=factor(1:80));dose<-rep(c(0,1,2,4),each=20);u<-rnorm(80);z$dose<-dose[z$litter];z$y<-rbinom(nrow(z),1,plogis(-3+z$dose+u[z$litter]))
g1<-glmer(y~dose+(1|litter),binomial,data=z,nAGQ=1);g15<-glmer(y~dose+(1|litter),binomial,data=z,nAGQ=15)
gres<-rbind(cf(g1,'Laplace'),cf(g15,'AGQ15'));write.csv(z,file.path(out,'ch22-logistic-teaching.csv'),row.names=FALSE);write.csv(gres,file.path(out,'ch22-logistic-fits.csv'),row.names=FALSE)
# Integrate the book's reported EG GLMM, NOT re-fit to unavailable original data.
curve<-do.call(rbind,lapply(seq(0,4,.05),function(d){mu<-function(u)plogis(-4.36+1.336*d+u);f<-function(u)dnorm(u,0,sqrt(2.517));p<-integrate(function(u)mu(u)*f(u),-Inf,Inf,rel.tol=1e-10)$value;p2<-integrate(function(u)mu(u)^2*f(u),-Inf,Inf,rel.tol=1e-10)$value;data.frame(dose=d,conditional=mu(0),integrated=p,marginalGEE=plogis(-3.19+.960*d),binaryICC=(p2-p^2)/(p*(1-p)),latentICC=2.517/(2.517+pi^2/3))}))
write.csv(curve,file.path(out,'ch22-book-logistic-integration.csv'),row.names=FALSE)
print(res);print(v);print(gres);cat('Binary random-effect SDs:',attr(VarCorr(g1)$litter,'stddev'),attr(VarCorr(g15)$litter,'stddev'),'\n');print(curve[curve$dose%in%c(0,1,2,4),])
