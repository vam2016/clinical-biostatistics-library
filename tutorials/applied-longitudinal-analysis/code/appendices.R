# Deterministic base-R companion for Appendices A-C.
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grep('^--file=',a)][1]))));out<-file.path(root,'data')
time<-c(0,1,4,6);X<-cbind(1,0,time);beta<-c(30,-5,-1);print(X%*%beta);cat('Rank of single placebo subject design:',qr(X)$rank,'\n')
V<-matrix(c(4,3,3,9),2,2);C<-rbind(mean=c(.5,.5),difference=c(-1,1));print(C%*%V%*%t(C));cat('det(V):',det(V),'\n');stopifnot(max(abs(V%*%solve(V)-diag(2)))<1e-12)
S<-matrix(c(2,3,7,11,3,9,1,2,7,1,5,8,11,2,8,4),4,4);cat('Symmetric example eigenvalues:',eigen(S,symmetric=TRUE)$values,'\n')
tailmix<-function(x,q){if(q==0) .5*pchisq(x,1,lower.tail=FALSE) else .5*pchisq(x,q,lower.tail=FALSE)+.5*pchisq(x,q+1,lower.tail=FALSE)}
g<-expand.grid(q=0:10,alpha=c(.3,.2,.1,.05,.025,.01,.005,.0025,.001,.0005))
g$critical<-mapply(function(q,alpha)uniroot(function(x)tailmix(x,q)-alpha,c(1e-12,100),tol=1e-12)$root,g$q,g$alpha)
write.csv(g,file.path(out,'appendix-C-critical-values.csv'),row.names=FALSE)
curves<-expand.grid(q=0:10,statistic=seq(0,40,.05));curves$tail<-mapply(tailmix,curves$statistic,curves$q)
# At q=0,x=0 this is the strict positive-tail limit .5; the distribution has mass .5 at zero.
write.csv(curves,file.path(out,'appendix-C-tail-curves.csv'),row.names=FALSE)
print(g[g$alpha==.05,]);cat('q0 LRT3 p=',tailmix(3,0),'\n');cat('package-less deterministic calculations complete\n')
