# Exact probability checks; teaching constructions, no fitted trial data.
args<-commandArgs(FALSE);f<-sub("^--file=","",args[grepl("^--file=",args)]);root<-normalizePath(file.path(dirname(f),".."))
p1<-.2;p2<-.8;q<-min(p1,p2);den<-sqrt(p1*(1-p1)*p2*(1-p2))
biv<-data.frame(p1=p1,p2=p2,q_lower=max(0,p1+p2-1),q_upper=q,rho_lower=(max(0,p1+p2-1)-p1*p2)/den,rho_upper=(q-p1*p2)/den)
g<-expand.grid(y3=0:1,y2=0:1,y1=0:1);g<-g[,c("y1","y2","y3")];sgn<-apply(2*g-1,1,prod)
a<-do.call(rbind,lapply(c(-.8,0,.8),function(delta){pr<-(1+delta*sgn)/8;mu<-as.vector(crossprod(as.matrix(g),pr));E2<-t(as.matrix(g))%*%(pr*as.matrix(g));cv<-E2-outer(mu,mu);stopifnot(abs(sum(pr)-1)<1e-12,all(pr>=0),max(abs(mu-.5))<1e-12,max(abs(cv-diag(.25,3)))<1e-12);cbind(delta=delta,g,probability=pr)}))
d<-expand.grid(time=0:3,group=0:1);d$eta<-with(d,-1+.4*group+.2*time-.3*group*time);d$probability<-plogis(d$eta)
write.csv(biv,file.path(root,"data/chapter-12-bivariate.csv"),row.names=FALSE);write.csv(a,file.path(root,"data/chapter-12-joint.csv"),row.names=FALSE);write.csv(d,file.path(root,"data/chapter-12-probabilities.csv"),row.names=FALSE)
print(biv);print(d);cat("Exact joint moment checks passed.\n")
