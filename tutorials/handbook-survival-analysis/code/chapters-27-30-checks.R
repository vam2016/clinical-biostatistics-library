# 浏览器解析函数的独立R参照；不改写患者/家族数据。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));rows<-list()
add<-function(ch,fun,a,b=0,c=0,value){rows[[length(rows)+1]]<<-data.frame(chapter=ch,fun=fun,a=a,b=b,c=c,expected=value)}
C<-function(u,v,a)(u^(-a)+v^(-a)-1)^(-1/a)
for(a in c(.2,1.44,3))for(t in c(2,5,10)){u<-exp(-.1*t);v<-exp(-.4);cc<-C(u,v,a);cu<-cc^(1+a)*u^(-a-1);add(27,'historyHR',t,a,value=((1-cu)/(u-cc))/(cu/cc));add(27,'cumulativeRR',t,a,value=(1-u-v+cc)/((1-u)*(1-v)))}
for(q in c(.04,.12,.8))for(t in c(0,5,15)){u<-exp(-.1*t);v<-exp(-.4);J<-1-u-v+C(u,v,1.44);p<-1-u;pi<-1-v;add(27,'selectedRisk',t,q,value=(.8*J+q*(p-J))/(.8*pi+q*(1-pi)))}
for(tau in c(.1,.4,.7))for(v in c(.05,.5,.95)){add(27,'gammaTheta',v,tau,value=(1+tau)/(1-tau));add(27,'stableTheta',v,tau,value=1+tau/((1-tau)*(-log(v))))}
for(d in c(0,.06,.25))for(t in c(0,10,20)){pp<-.08*c(.5,1.5)/(.08*c(.5,1.5)+d)*(-expm1(-(.08*c(.5,1.5)+d)*t));add(27,'deathF',t,d,value=mean(pp));add(27,'deathJ',t,d,value=mean(pp^2))}
Q<-(qnorm(.975)+qnorm(.9))^2
psi<-function(lI,lC=0,loss=0,A=1.5,F=2.5){r<-lI+lC+loss;lI/r*if(A==0)-expm1(-r*F)else 1-exp(-r*F)*(-expm1(-r*A))/(r*A)}
for(hr in c(.5,.73,.93))for(p in c(.2,.5,.8)){add(28,'D',hr,p,value=Q/(p*(1-p)*log(hr)^2));add(28,'DF',hr,p,value=Q/(p*(1-p))*((p+(1-p)*hr)/(1-hr))^2)}
for(A in c(0,1.5,4))for(F in c(.5,2.5,5)){add(28,'psi',A,F,value=psi(.26,.14,.02,A,F));add(28,'N',A,F,value=Q/(.25*log(.19/.26)^2)/mean(c(psi(.26,.14,.02,A,F),psi(.19,.14,.02,A,F))))}
for(M in c(1.1,1.3,1.6))for(hr in c(.8,1,1.05))add(28,'dni',M,hr,value=Q/(.25*log(M/hr)^2))
design<-read.csv(file.path(root,'data','ch29-designs.csv'));bb<-subset(design,rho==2&binding);di<-diff(c(0,bb$I));for(theta in c(-.5,.5,1)){z<-cumsum(theta*di+sqrt(di)*c(.4,-.8,1.2,.1,-.5))/sqrt(bb$I);for(i in 1:5)add(29,'canonical',theta,i,value=z[i])}
for(v in c(0,.8,2))for(t in c(0,5,15))add(30,'marginalHR',t,v,value=exp(-.45)*(1+v*.12*t)/(1+v*.12*t*exp(-.45)))
for(n in c(50,150,500))for(a in c(0,.5,1)){s0<-.72;s1<-.59;cv<-a*(min(s0,s1)-s0*s1);add(30,'binarySE',a,n,value=sqrt((s0*(1-s0)+s1*(1-s1)-2*cv)/n))}
write.csv(do.call(rbind,rows),file.path(root,'data','ch27-30-plot-checks.csv'),row.names=FALSE)
cat('独立R参照',length(rows),'个，需与JS逐值比较\n')
