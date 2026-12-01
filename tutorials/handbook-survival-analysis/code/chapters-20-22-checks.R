# 独立R数值核对交互图；教学解析量，不使用原书患者资料。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));rows<-list()
put<-function(fun,args,component,value){rows[[length(rows)+1]]<<-data.frame(fun=fun,args=paste(args,collapse=';'),component=component,value=value)}
for(cc in c(0,.17,.18,.5))for(t in c(0,1,5,20)){p0<-exp(-.17*t);p1<-if(t==0)0 else integrate(function(u).12*exp(-.17*u-cc*(t-u)),0,t,rel.tol=1e-12)$value;for(j in 1:3)put('occupation',c(t,.12,.05,cc),j,c(p0,p1,1-p0-p1)[j])}
# 积分分段风险以核对HD历史。
H<-function(d){if(d==0)return(0);br<-sort(unique(c(0,min(d,1/6),d)));sum(sapply(seq_len(length(br)-1),function(j)integrate(function(x)ifelse(x<=1/6,.8,.15),br[j],br[j+1],rel.tol=1e-12)$value))}
for(d in c(0,.1,1/6,.5))for(w in c(1/12,1,2))put('hdSurvival',c(d,w),'scalar',exp(-(H(d+w)-H(d))))
for(k in c(.1,1,3))for(t in c(0,.5,1,1.5,2))for(rev in c(FALSE,TRUE)){
 # 逐阶段精确转移矩阵，行向量从0出发；与JS分段闭式独立。
 A<-function(dt){q<-diag(3);q[1,]<-c(exp(-k*dt),1-exp(-k*dt),0);q};B<-function(dt){q<-diag(3);q[2,]<-c(0,exp(-k*dt),1-exp(-k*dt));q}
 M<-if(rev)B(min(t,1))%*%A(max(t-1,0))else A(min(t,1))%*%B(max(t-1,0));for(j in 1:3)put('ordered',c(t,k,as.integer(rev)),j,M[1,j])}
for(w in c(.5,3,10)){pd<-exp(-.17*w)+integrate(function(u).12*exp(-.17*u-.18*(w-u)),0,w)$value;for(name in c('PD','HD','frozen'))put('dynamic',w,name,switch(name,PD=pd,HD=exp(-.18*w),frozen=exp(-.05*w)))}
for(s in c(75,82.5,90)){v<-c(1,(s-75)/15,((s-75)/15)^2);for(nm in c('past','current','theta'))put('ahead',s,nm,sum(v*switch(nm,past=c(.389,-1.020,.739),current=c(1.024,-1.460,.538),theta=c(0,.971,.021))))}
# Gamma概率用直接积分，不用拉普拉斯闭式；方差0单独作退化分布。
L<-function(M,ph){if(ph==0)return(exp(-M));if(M==0)return(1);integrate(function(y)exp(-M*y)*dgamma(y,1/ph,rate=1/ph),0,Inf,rel.tol=1e-10)$value}
meanS<-function(M,ph){if(ph==0)return(1);integrate(function(y)y*exp(-M*y)*dgamma(y,1/ph,rate=1/ph),0,Inf,rel.tol=1e-10)$value/L(M,ph)}
for(ph in c(0,.05,.8,2))for(M in c(0,2,5)){put('gammaS',c(M,ph),'scalar',L(M,ph));put('survivorMean',c(M,ph),'scalar',meanS(M,ph))}
for(D in c(0,2,8))for(Hv in c(0,3,10)){aa<-1/.8;norm<-integrate(function(y)y^D*exp(-Hv*y)*dgamma(y,aa,rate=aa),0,Inf,rel.tol=1e-12,subdivisions=1000)$value;num<-integrate(function(y)y^(D+1)*exp(-Hv*y)*dgamma(y,aa,rate=aa),0,Inf,rel.tol=1e-12,subdivisions=1000)$value;put('posterior',c(D,Hv,.8),'scalar',num/norm)}
for(ph in c(0,.8,2))for(r in c(.4,2,3))for(M in c(0,2,5))put('marginalHR',c(M,r,ph),'scalar',r*meanS(M*r,ph)/meanS(M,ph))
# 同边际：先求所需条件累积暴露，再用拉普拉斯变换联合。
for(tau in c(0,.4,.8))for(q in c(.05,.2,.95))for(fam in c('gamma','stable')){if(tau==0)ans<-q*q else if(fam=='gamma'){ph<-2*tau/(1-tau);M<-(q^(-ph)-1)/ph;ans<-(1+ph*(2*M))^(-1/ph)}else{al<-1-tau;M<-(-log(q))^(1/al);ans<-exp(-(2*M)^al)};put('copula',c(q,tau,fam),'scalar',ans)}
out<-do.call(rbind,rows);write.csv(out,file.path(root,'data','ch20-22-plot-checks.csv'),row.names=FALSE);cat(nrow(out),'independent R reference values written\n')
