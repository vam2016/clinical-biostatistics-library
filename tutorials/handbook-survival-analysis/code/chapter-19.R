# Constructed current-status records; NOT Canadian/Swiss avalanche patient data.
a<-commandArgs(FALSE);script<-sub('^--file=','',a[grepl('^--file=',a)][1]);root<-normalizePath(file.path(dirname(script),'..'))
library(survival);options(digits=8,width=135);set.seed(20261029)
savecsv<-function(d,name)write.csv(d,file.path(root,paste0('data/ch19-',name,'.csv')),row.names=FALSE)
pava<-function(d,n){lev<-d/n;ww<-n;lo<-hi<-seq_along(n);k<-1;while(k<length(lev)){if(lev[k]>lev[k+1]+1e-14){nw<-ww[k]+ww[k+1];lev[k]<-(lev[k]*ww[k]+lev[k+1]*ww[k+1])/nw;ww[k]<-nw;hi[k]<-hi[k+1];for(nm in c('lev','ww','lo','hi')){v<-get(nm);assign(nm,v[-(k+1)])};k<-max(1,k-1)}else k<-k+1};fit<-numeric(length(n));for(j in seq_along(lev))fit[lo[j]:hi[j]]<-lev[j];fit}
toy<-data.frame(C=c(5,10,15,20,30,45),n=c(10,20,10,20,10,10),dead=c(1,8,2,14,5,9));toy$F<-pava(toy$dead,toy$n);toy$S<-1-toy$F;stopifnot(max(abs(toy$F-c(.1,1/3,1/3,19/30,19/30,.9)))<1e-12);savecsv(toy,'pava-fixture')
# Check PAVA with independent binomial likelihood optimization under cumulative
# positive logit increments. Interior optimum here; no zero/one cells.
Y<-toy$dead;N<-toy$n;opt<-optim(c(qlogis(.1),rep(-2,5)),function(v){eta<-v[1]+c(0,cumsum(exp(v[-1])));-sum(dbinom(Y,N,plogis(eta),log=TRUE))},method='BFGS',control=list(reltol=1e-12,maxit=20000));llp<-sum(dbinom(Y,N,toy$F,log=TRUE));stopifnot(abs(-opt$value-llp)<1e-5)
# Current-status Weibull PH with C depending on Z. Conditional T-C independence.
n<-1400;z<-rbinom(n,1,.4);depth<-rnorm(n,log(100),.5);eta<-log(1.8)*z+.3*(depth-log(100));b<-.7;a0<--log(60)*b;T<-(-log(runif(n))/exp(a0+eta))^(1/b);C<-rexp(n,log(2)/ifelse(z==1,18,35));C<-pmax(C,.1);y<-as.integer(T<=C);dd<-data.frame(id=1:n,C=C,y=y,z=z,logdepth_center=depth-log(100));savecsv(dd,'current-status-teaching')
f<-glm(y~log(C)+z+logdepth_center,dd,family=binomial('cloglog'));fwrong<-glm(y~z+logdepth_center,dd,family=binomial('cloglog'))
coefout<-data.frame(term=names(coef(f)),coef=coef(f),SE=sqrt(diag(vcov(f))));savecsv(coefout,'glm-results')
# Same likelihood from survreg, coding left/right endpoints explicitly.
dd$L<-ifelse(y==1,0,C);dd$R<-ifelse(y==1,C,Inf);sf<-survreg(Surv(L,R,type='interval2')~z+logdepth_center,dd,dist='weibull');convert<-c(-coef(sf)[1]/sf$scale,1/sf$scale,-coef(sf)[-1]/sf$scale);stopifnot(max(abs(convert-coef(f)))<1e-5)
# Different screen rates can reverse crude binary proportions without changing F.
# q(c) monotone and adjusted likelihood uses C; results of one teaching dataset only.
crude<-aggregate(y~z,dd,mean);crude$median_C<-as.numeric(tapply(C,z,median));savecsv(crude,'crude-comparison')
# Additive hazard filtering, exact binary-risk-set score with time-varying z*t.
# T|z exponential(.01+.006z), C|z exponential(.02exp(.4z)), conditionally independent.
n2<-2400;z2<-rbinom(n2,1,.5);T2<-rexp(n2,.01+.006*z2);C2<-rexp(n2,.02*exp(.4*z2));ad<-data.frame(C=C2,y=as.integer(T2<=C2),z=z2);savecsv(ad,'additive-teaching')
# All C records are observed terminal times; event=1-y for the filtered process.
filtered<-function(q){times<-sort(unique(q$C));g0<-findInterval(q$C,times);nr<-length(times);n0<-tabulate(g0[q$z==0],nr);n1<-tabulate(g0[q$z==1],nr);r0<-rev(cumsum(rev(n0)));r1<-rev(cumsum(rev(n1)));d0<-tabulate(g0[q$y==0&q$z==0],nr);d1<-tabulate(g0[q$y==0&q$z==1],nr);tot<-d0+d1
 score<-function(gamma,theta,istime){lin<-gamma+theta*times;prob<-plogis(log(pmax(r1,1e-100))-log(pmax(r0,1e-100))+lin);prob[r1==0]<-0;prob[r0==0]<-1;sum((d1-tot*prob)*if(istime)times else 1)}
 # First stage uses every C as event, independent of Y.
 gamma<-uniroot(function(v){p<-plogis(log(pmax(r1,1e-100))-log(pmax(r0,1e-100))+v);p[r1==0]<-0;p[r0==0]<-1;sum(n1-(n0+n1)*p)},c(-4,4),tol=1e-10)$root
 beta<--uniroot(function(v)score(gamma,v,TRUE),c(-.1,.1),tol=1e-10)$root
 naive<--uniroot(function(v)score(0,v,TRUE),c(-.1,.1),tol=1e-10)$root;c(gamma=gamma,beta=beta,assume_same_C=naive)}
fa<-filtered(ad);checkgamma<-coxph(Surv(C,rep(1,n2))~z,ad,ties='breslow');stopifnot(abs(coef(checkgamma)-fa['gamma'])<1e-6)
# Small-sample implementation check: tt() evaluates z*t at EACH risk-set time.
qa<-ad[1:250,];qq<-filtered(qa);fc<-coxph(Surv(C,1-y)~offset(qq['gamma']*z)+tt(z),qa,tt=function(x,t,...)x*t,ties='breslow');stopifnot(abs(-coef(fc)-qq['beta'])<1e-5)
boot<-t(replicate(199,filtered(ad[sample(1:n2,replace=TRUE),])));savecsv(data.frame(draw=1:199,boot),'additive-bootstrap');aci<-quantile(boot[,'beta'],c(.025,.975))
# Exact analytic fixtures, no simulation claims.
pp<-c(.1,.5,.9);are<-data.frame(p=pp,ARE=(1-pp)*log1p(-pp)^2/pp^2);savecsv(are,'are-fixture')
fix<-data.frame(F=.3,case_sampling=1,survivor_sampling=.25,Se=.9,Sp=.95);fix$selected_F<-with(fix,case_sampling*F/(case_sampling*F+survivor_sampling*(1-F)));fix$test_positive<-with(fix,(1-Sp)+(Se+Sp-1)*F);fix$recovered_F<-with(fix,(test_positive+Sp-1)/(Se+Sp-1));savecsv(fix,'observation-fixture')
unk<-data.frame(n=200,asphyxia=80,trauma=30,unknown=10,alive=80);savecsv(unk,'unknown-cause-fixture')
# Independent PH/PO plot fixture, with HR checked by derivatives of log S.
regfix<-do.call(rbind,lapply(c('PH','PO'),function(model)do.call(rbind,lapply(c(-1,-.6,0,.6,1),function(beta)do.call(rbind,lapply(c(2,20,40,120),function(t){
 S0<-function(v)exp(-(v/30)^.7);S1<-function(v)if(model=='PH')S0(v)^exp(beta) else S0(v)/(S0(v)+exp(beta)*(1-S0(v)))
 h<-1e-4;hr<-(-log(S1(t+h))+log(S1(t-h)))/(-log(S0(t+h))+log(S0(t-h)))
 data.frame(model=model,beta=beta,t=t,S0=S0(t),S1=S1(t),HR_numeric=hr,OR=((1-S1(t))/S1(t))/((1-S0(t))/S0(t)))
}))))));savecsv(regfix,'regression-fixture')
out<-capture.output({cat('R',as.character(getRversion()),'survival',as.character(packageVersion('survival')),'\n');print(toy);cat('PAVA log binomial likelihood',llp,'independent optimization',-opt$value,'\n');print(coefout);cat('Current-status Weibull survreg-vs-GLM max diff',max(abs(convert-coef(f))),'\n');cat('Adjusted country HR',exp(coef(f)['z']),'omit C HR',exp(coef(fwrong)['z']),'\n');print(crude);cat('Additive truth gamma=.4 beta=.006; filtered estimates:\n');print(fa);cat('199 full two-stage patient bootstrap CI for beta:',aci,'\n');cat('Independent tt() check on 250 subjects:',qq['beta'],-coef(fc),'\n');print(are);print(fix);cat('Unknown cause teaching counts:\n');print(unk);cat('No avalanche patient records refitted; no Tang adaptive intervals, continuous-monitoring NPMLE bootstrap CI, or competing-CIF NPMLE claimed.\n')})
writeLines(out,file.path(root,'code/chapter-19-results.txt'));cat(out,sep='\n')
