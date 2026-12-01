# 本书第10–11章共用的教学计算；精确留一AJ/KM与工作独立非线性均值方程。
# d 必须含 time、status(0=删失,1=目标,2=竞争)。无左截断；首次事件。
jack_targets <- function(d,times){
 n<-nrow(d);S<-rep(1,n+1);F<-R<-rep(0,n+1);prev<-0
 grid<-sort(unique(c(d$time[d$status>0 & d$time<=max(times)],times)))
 ansS<-ansF<-ansR<-matrix(0,n+1,length(times))
 for(u in grid){R<-R+(u-prev)*S;prev<-u;at<-as.integer(d$time>=u);ev<-as.integer(d$time==u & d$status>0);e1<-as.integer(d$time==u & d$status==1)
  Y<-c(sum(at),sum(at)-at);D<-c(sum(ev),sum(ev)-ev);D1<-c(sum(e1),sum(e1)-e1)
  a<-ifelse(Y>0,D/Y,0);b<-ifelse(Y>0,D1/Y,0);F<-F+S*b;S<-S*(1-a)
  jj<-which(times==u);if(length(jj)){ansS[,jj]<-S;ansF[,jj]<-F;ansR[,jj]<-R}
 }
 pv<-function(m)sweep(-(n-1)*m[-1,,drop=FALSE],2,n*m[1,],'+')
 list(S=ansS[1,],F=ansF[1,],RMST=ansR[1,],pvS=pv(ansS),pvF=pv(ansF),pvRMST=pv(ansR))
}
mu_link <- function(eta,link){if(link=='logit')plogis(eta) else if(link=='cloglog')-expm1(-exp(pmin(eta,30))) else if(link=='log')exp(pmin(eta,30)) else eta}
dmu_link <- function(eta,link){if(link=='logit'){p<-plogis(eta);p*(1-p)}else if(link=='cloglog')exp(pmin(eta,30))*exp(-exp(pmin(eta,30))) else if(link=='log')exp(pmin(eta,30)) else rep(1,length(eta))}
mean_fit <- function(X,Y,id,link='logit',start=NULL,constrain=FALSE){
 if(is.null(start)){start<-rep(0,ncol(X));J<-sum(grepl('^time',colnames(X)));if(J==0)J<-1;start[1:J]<- -2}
 fn<-function(b){e<-drop(X%*%b);m<-mu_link(e,link);sum((Y-m)^2)/2}
 gr<-function(b){e<-drop(X%*%b);drop(crossprod(X,dmu_link(e,link)*(mu_link(e,link)-Y)))}
 if(constrain){z<-constrOptim(start,fn,gr,ui=-X,ci=rep(1e-7,nrow(X)),control=list(maxit=1000,reltol=1e-10))} else z<-optim(start,fn,gr,method='BFGS',control=list(maxit=1500,reltol=1e-12))
 if(!constrain)for(polish in 1:6){gg<-gr(z$par);if(max(abs(gg))<1e-7)break;HH<-optimHess(z$par,fn,gr);step<-tryCatch(solve(HH,gg),error=function(e)rep(0,length(gg)));alpha<-1;while(alpha>1e-6 && fn(z$par-alpha*step)>fn(z$par)+1e-10)alpha<-alpha/2;z$par<-z$par-alpha*step}
 e<-drop(X%*%z$par);mu<-mu_link(e,link);score<-X*(dmu_link(e,link)*(Y-mu));Us<-rowsum(score,id,reorder=FALSE);bread<-optimHess(z$par,fn,gr);iv<-tryCatch(solve(bread),error=function(e)matrix(NA,ncol(X),ncol(X)));V<-iv%*%crossprod(Us)%*%iv
 names(z$par)<-colnames(X)
 list(coef=z$par,convergence=z$convergence,score=max(abs(gr(z$par))),fixed_response_SE=sqrt(pmax(0,diag(V))),fitted=mu,objective=fn(z$par))
}
