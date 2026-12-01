# 一维正态马尔可夫积分校准单侧alpha/beta消耗；无外部序贯包。
a<-commandArgs(FALSE);root<-dirname(dirname(normalizePath(sub('^--file=','',a[grepl('^--file=',a)]))));set.seed(20261029)
wcsv<-function(x,n)write.csv(x,file.path(root,'data',paste0('ch29-',n,'.csv')),row.names=FALSE)
gauss<-function(n){k<-1:(n-1);J<-matrix(0,n,n);J[cbind(k,k+1)]<-k/sqrt(4*k*k-1);J<-J+t(J);e<-eigen(J,symmetric=TRUE);list(x=e$values,w=2*e$vectors[1,]^2)}
Q<-gauss(120)
transition<-function(prev,I,theta){if(is.null(prev))return(list(mean=theta*sqrt(I),sd=1,mass=1));list(mean=prev$x*sqrt(prev$I/I)+theta*(I-prev$I)/sqrt(I),sd=sqrt((I-prev$I)/I),mass=prev$mass)}
tailP<-function(b,tr,upper=TRUE)sum(tr$mass*pnorm((b-tr$mean)/tr$sd,lower.tail=!upper))
advance<-function(lo,hi,tr,I,Q){x<-(lo+hi)/2+(hi-lo)/2*Q$x;den<-as.numeric(dnorm(outer(x,tr$mean,'-')/tr$sd)%*%tr$mass)/tr$sd;list(x=x,I=I,mass=den*Q$w*(hi-lo)/2)}
# 最末可强制花完剩余alpha/beta；maxI给定，实际信息可不等距。
bounds<-function(maxI,rho=2,binding=TRUE,Is=maxI*(1:5)/5,Q=Q,forceFinal=FALSE){p0<-pa<-NULL;bs<-aa<-numeric(length(Is));fprev<-gprev<-0
 for(k in seq_along(Is)){I<-Is[k];frac<-min(I/maxI,1);if(forceFinal&&k==length(Is))frac<-1;ff<-.025*frac^rho;gg<-.2*frac^rho;t0<-transition(p0,I,0);ta<-transition(pa,I,.5);bs[k]<-uniroot(function(b)tailP(b,t0)-(ff-fprev),c(-12,12),tol=1e-10)$root;aa[k]<-uniroot(function(b)tailP(b,ta,FALSE)-(gg-gprev),c(-12,12),tol=1e-10)$root
 if(k<length(Is)){stopifnot(aa[k]<bs[k]);p0<-advance(if(binding)aa[k]else -12,bs[k],t0,I,Q);pa<-advance(aa[k],bs[k],ta,I,Q)};fprev<-ff;gprev<-gg}
 data.frame(k=seq_along(Is),I=Is,a=aa,b=bs)}
# 避免默认参数自引用，显式传Q。
calibrate<-function(rho,binding,Q){fn<-function(m){b<-bounds(m,rho,binding,Q=Q);tail(b$a-b$b,1)};grid<-seq(30,55,by=.5);vals<-sapply(grid,function(x)tryCatch(fn(x),error=function(e)NA_real_));ok<-which(is.finite(vals));pairs<-ok[which(diff(sign(vals[ok]))!=0)];if(!length(pairs))stop('No feasible bracket');j<-pairs[1];j2<-ok[which(ok==j)+1];m<-uniroot(fn,c(grid[j],grid[j2]),tol=1e-8)$root;list(maxI=m,b=bounds(m,rho,binding,Q=Q))}
designs<-list();curves<-list()
oc<-function(theta,bb,Q){pr<-NULL;prevRej<-0;E<-0;rej<-0
 for(k in 1:nrow(bb)){tr<-transition(pr,bb$I[k],theta);up<-tailP(bb$b[k],tr);low<-tailP(bb$a[k],tr,FALSE);if(k==nrow(bb)){low<-sum(tr$mass)-up};rej<-rej+up;E<-E+(up+low)*4*bb$I[k];if(k<nrow(bb))pr<-advance(bb$a[k],bb$b[k],tr,bb$I[k],Q)}
 c(rejection=rej,expected_events=E)}
for(rho in 1:3)for(binding in c(TRUE,FALSE)){z<-calibrate(rho,binding,Q);nm<-paste0('rho',rho,if(binding)'_binding'else '_nonbinding');designs[[nm]]<-transform(z$b,rho=rho,binding=binding,maxI=z$maxI);if(binding)curves[[nm]]<-do.call(rbind,lapply(seq(-.5,1,by=.025),function(th){zz<-oc(th,z$b,Q);data.frame(rho=rho,theta=th,rejection=zz[1],expected_events=zz[2])}))}
tab<-do.call(rbind,designs);rownames(tab)<-NULL;curves<-do.call(rbind,curves);rownames(curves)<-NULL;wcsv(tab,'designs');wcsv(curves,'operating-characteristics')
ref<-calibrate(2,TRUE,gauss(240));qdiff<-abs(ref$maxI-unique(designs$rho2_binding$maxI));stopifnot(qdiff<1e-5)
original<-data.frame(k=1:5,N=c(83,126,174,195,195),deaths=c(27,58,91,129,142),I=c(5.43,12.58,21.11,30.55,33.28),Z=c(-1.04,-1,-1.21,-.73,-.87));bo<-bounds(unique(designs$rho2_binding$maxI),2,TRUE,original$I,Q=Q,forceFinal=FALSE);original$a<-bo$a;original$b<-bo$b;original$a[5]<-original$b[5];wcsv(original,'book-boundaries');forced<-bounds(unique(designs$rho2_binding$maxI),2,TRUE,original$I,Q=Q,forceFinal=TRUE);forced$a[5]<-forced$b[5];wcsv(forced,'forced-final-boundaries')
# 正态典范分布蒙特卡洛，核验设计而非患者级生存模拟。
mc<-do.call(rbind,lapply(c(0,.5),function(theta){bb<-designs$rho2_binding;M<-200000;inc<-matrix(rnorm(M*5),M,5);dI<-diff(c(0,bb$I));S<-t(apply(sweep(sweep(inc,2,sqrt(dI),'*'),2,theta*dI,'+'),1,cumsum));Z<-sweep(S,2,sqrt(bb$I),'/');active<-rep(TRUE,M);reject<-rep(FALSE,M);stop<-rep(5,M);for(k in 1:5){eff<-active&Z[,k]>bb$b[k];fut<-active&Z[,k]<bb$a[k];stop[eff|fut]<-k;reject[eff]<-TRUE;active[eff|fut]<-FALSE};p<-mean(reject);data.frame(theta=theta,M=M,rejection=p,MCSE=sqrt(p*(1-p)/M),expected_events=mean(4*bb$I[stop]))}));wcsv(mc,'canonical-simulation')
# 输出浏览器固定数据；不在浏览器随机模拟。
tojson<-function(x){if(is.data.frame(x))return(paste0('[',paste(apply(x,1,function(r)paste0('{',paste(paste0('"',names(r),'":',ifelse(r%in%c('TRUE','FALSE'),tolower(r),format(as.numeric(r),digits=15,trim=TRUE))),collapse=','),'}')),collapse=','),']'));stop('data frame only')}
writeLines(paste0('window.HSA29DATA={designs:',tojson(tab),',curves:',tojson(curves),'};'),file.path(root,'assets','chapter29-data.js'))
sink(file.path(root,'code','chapter-29-results.txt'));cat(R.version.string,'\n五次、单侧alpha.025 beta.2 真benefit-logHR .5\n');print(tab[tab$rho==2,],row.names=FALSE);cat('120/240点最大信息差',qdiff,'\n');print(curves[curves$rho==2&abs(curves$theta-round(curves$theta*2)/2)<1e-8,],row.names=FALSE);print(mc,row.names=FALSE);cat('由原书信息量重算边界（表内舍入输入，非患者数据重拟合）\n');print(original,row.names=FALSE);cat('若预设最终花完alpha，最后阈值',forced$b[5],'；按当前信息消耗的累计alpha',.025*(33.28/unique(designs$rho2_binding$maxI))^2,'\n');cat('未运行gsDesign/East；未重拟合原书分层Cox；非患者级生存功效模拟。\n');sink()
