# Teaching examples: exact truncated-linear ridge, and a correlated GAM using mgcv.
a<-commandArgs(FALSE);self<-sub('^--file=','',a[grepl('^--file=',a)]);root<-normalizePath(file.path(dirname(self),'..'));library(mgcv);set.seed(192022)
x<-sort(runif(90,0,6));truth<-function(x)1+.3*x+.8*sin(1.2*x);y<-truth(x)+rnorm(90,0,.3);knots<-seq(.5,5.5,.5)
Bfun<-function(x)cbind(1,x,sapply(knots,function(k)pmax(x-k,0)));B<-Bfun(x);P<-diag(c(0,0,rep(1,length(knots))));grid<-seq(0,6,length.out=121);Bg<-Bfun(grid);T<-NULL
for(lam in c(.001,.01,.1,1,10,100,1000)){
 inv<-solve(crossprod(B)+lam*P);coef<-inv%*%crossprod(B,y);edf<-sum(diag(inv%*%crossprod(B)));T<-rbind(T,data.frame(lambda=lam,x=grid,fit=drop(Bg%*%coef),true=truth(grid),edf=edf))
}
write.csv(data.frame(x,y),file.path(root,'data/ch19-cross-sectional-teaching.csv'),row.names=FALSE);write.csv(T,file.path(root,'data/ch19-penalty-curves.csv'),row.names=FALSE)
N<-60;n<-8;d<-data.frame(id=factor(rep(1:N,each=n)),time=unlist(lapply(1:N,function(i)sort(runif(n,0,6)))));A<-rbinom(N,1,.5);bi<-rnorm(N,0,.7);d$group<-A[as.integer(d$id)];d$y<-truth(d$time)+d$group*(.4+.12*d$time)+bi[as.integer(d$id)]+rnorm(N*n,0,.25)
m<-gam(y~group+group:time+s(time,k=12,bs='ps')+s(id,bs='re'),data=d,method='REML')
write.csv(d,file.path(root,'data/ch19-longitudinal-teaching.csv'),row.names=FALSE)
curves<-NULL
for(id in 1:4){g<-A[id];nd<-data.frame(time=grid,group=g,id=factor(id,levels=levels(d$id)));pop<-predict(m,nd,exclude='s(id)',se.fit=TRUE,unconditional=TRUE);ind<-predict(m,nd,se.fit=TRUE,unconditional=TRUE);curves<-rbind(curves,data.frame(id,group=g,time=grid,pop=drop(pop$fit),SEpop=drop(pop$se.fit),individual=drop(ind$fit),SEindividual=drop(ind$se.fit)))}
write.csv(curves,file.path(root,'data/ch19-gam-curves.csv'),row.names=FALSE);S<-summary(m);write.csv(data.frame(term=rownames(S$p.table),S$p.table,check.names=FALSE),file.path(root,'data/ch19-gam-parametric.csv'),row.names=FALSE);write.csv(data.frame(term=rownames(S$s.table),S$s.table,check.names=FALSE),file.path(root,'data/ch19-gam-smooth.csv'),row.names=FALSE)
print(S$p.table);print(S$s.table);cat('Penalty edf\n');print(unique(T[c('lambda','edf')]));cat('Book age8 predicted',.5246+8*.0269-3*.007728-2*.008201-.006290,'lambda',.3069/.0104,'\n')
