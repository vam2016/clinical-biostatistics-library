# Teaching simulation; not the DMPA, epilepsy or arthritis individual data.
# Run: Rscript chapter-14.R . Uses lme4; all paths relative to this script.
a <- commandArgs(FALSE); self <- sub('^--file=', '', a[grepl('^--file=',a)])
root <- normalizePath(file.path(dirname(self),'..')); library(lme4)
set.seed(141516); N <- 240; n <- 6
D <- expand.grid(time=0:5,id=1:N); D <- D[order(D$id,D$time),]
D$group <- rep(rbinom(N,1,.5),each=n); b <- rnorm(N,0,1.4)
D$p <- plogis(-1+.35*D$time-.6*D$group+.15*D$time*D$group+b[D$id])
D$y <- rbinom(nrow(D),1,D$p); D <- D[c('id','time','group','y')]; D$id <- factor(D$id)
write.csv(D,file.path(root,'data/ch14-binary-teaching.csv'),row.names=FALSE)
Ks <- c(1,5,10,20,40); fits <- lapply(Ks,function(k) glmer(y~time*group+(1|id),data=D,family=binomial,nAGQ=k,control=glmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000))))
T <- do.call(rbind,lapply(seq_along(Ks),function(i){m<-fits[[i]]; c(K=Ks[i],fixef(m),tau2=as.numeric(VarCorr(m)$id),SEinteraction=sqrt(diag(vcov(m)))[4])}))
write.csv(T,file.path(root,'data/ch14-agq-results.csv'),row.names=FALSE)
m <- fits[[5]]; beta <- fixef(m); tau <- sqrt(as.numeric(VarCorr(m)$id))
# Posterior mean and prediction by independent scalar numerical integration.
di <- D[D$id==levels(D$id)[1],]; X <- model.matrix(~time*group,di); eta <- drop(X%*%beta)
lp <- function(z) sum(dbinom(di$y,1,plogis(eta+z),log=TRUE))+dnorm(z,0,tau,log=TRUE)
modeb <- optimize(function(z)-lp(z),c(-12*tau,12*tau))$minimum; shift<-lp(modeb)
w<-function(z) vapply(z,function(s)exp(lp(s)-shift),numeric(1))
Z<-integrate(w,-Inf,Inf,rel.tol=1e-10)$value
meanb<-integrate(function(z)z*w(z),-Inf,Inf,rel.tol=1e-10)$value/Z
neweta<-sum(beta*c(1,6,di$group[1],6*di$group[1]))
pred<-integrate(function(z)plogis(neweta+z)*w(z),-Inf,Inf,rel.tol=1e-10)$value/Z
P<-data.frame(id=1,sequence=paste(di$y,collapse=''),posteriorMean=meanb,posteriorMode=modeb,softwareMode=ranef(m)$id[1,1],prediction=pred,plugMean=plogis(neweta+meanb),plugMode=plogis(neweta+modeb))
write.csv(P,file.path(root,'data/ch14-posterior.csv'),row.names=FALSE)
print(T); print(P); cat('Versions: R',as.character(getRversion()),'lme4',as.character(packageVersion('lme4')),'\n')
# Independent book illustration: normal logistic integral.
prob <- function(eta,tau) integrate(function(z)plogis(eta+tau*z)*dnorm(z),-Inf,Inf,rel.tol=1e-11)$value
cat('Book illustration marginal probabilities:',prob(1.5,1),prob(-1.5,1),'\n')
cat('Correct p for chi-square .08, df=1:',pchisq(.08,1,lower.tail=FALSE),'\n')
