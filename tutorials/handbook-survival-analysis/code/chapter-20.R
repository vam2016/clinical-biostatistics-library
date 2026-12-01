# 教学模拟；并非原书透析患者数据。运行：Rscript code/chapter-20.R
library(survival)
args <- commandArgs(FALSE); me <- sub('^--file=', '', args[grepl('^--file=',args)])
root <- dirname(dirname(normalizePath(me))); set.seed(20261020)
write <- function(x,n) write.csv(x,file.path(root,'data',paste0('ch20-',n,'.csv')),row.names=FALSE)
occ <- function(t,a=.12,b=.05,c=.18) {k=a+b;p0=exp(-k*t);p1=if(abs(k-c)<1e-10) a*t*exp(-c*t) else a*(exp(-c*t)-exp(-k*t))/(k-c);c(PD=p0,HD=p1,death=1-p0-p1)}
n <- 1200; z <- rbinom(n,1,.5); rows <- list(); truth <- list()
for(i in seq_len(n)) {
 a <- .12*exp(.3*z[i]);b <- .05*exp(.5*z[i]);cc <- .18*exp(.4*z[i]);
 u <- rexp(1,a+b); typ <- if(runif(1)<a/(a+b)) 1 else 2
 death <- if(typ==1) u+rexp(1,cc) else u; censor <- min(10,rexp(1,.02)); end <- min(death,censor)
 switched <- typ==1 && u<end
 rows[[length(rows)+1]] <- data.frame(id=i,start=0,stop=if(switched)u else end,from=0,to=if(switched)1 else if(death<=censor)2 else 0,event=as.integer(switched||death<=censor),z=z[i])
 if(switched) rows[[length(rows)+1]] <- data.frame(id=i,start=u,stop=end,from=1,to=if(death<=censor)2 else 1,event=as.integer(death<=censor),z=z[i])
 truth[[i]] <- data.frame(id=i,latent_switch=if(typ==1)u else NA,latent_death=death,censor=censor,z=z[i])
}
d <- do.call(rbind,rows);write(d,'paths');write(do.call(rbind,truth),'simulation-truth')
# 风险集与按事件时序的矩阵乘积。先计算t-状态，再同时应用同一时点的跳跃。
evt <- sort(unique(d$stop[d$event==1]));P <- diag(3); aj <- list()
for(t in evt) {
 Y <- sapply(0:2,function(h)sum(d$start<t & d$stop>=t & d$from==h));D <- matrix(0,3,3)
 ii <- which(d$stop==t & d$event==1)
 for(k in ii)D[d$from[k]+1,d$to[k]+1] <- D[d$from[k]+1,d$to[k]+1]+1
 A <- matrix(0,3,3);for(h in 1:3)if(Y[h]>0)A[h,] <- D[h,]/Y[h]
 diag(A) <- -rowSums(A);P <- P%*%(diag(3)+A)
 aj[[length(aj)+1]] <- data.frame(time=t,PD=P[1,1],HD=P[1,2],death=P[1,3])
}
aj <- do.call(rbind,aj);stopifnot(max(abs(rowSums(aj[,-1])-1))<1e-12,min(as.matrix(aj[,-1]))>=-1e-12)
# 独立软件核对 AJ 状态占据概率。
d$state <- factor(ifelse(d$event==0,'censor',ifelse(d$to==1,'HD','death')),levels=c('censor','PD','HD','death'))
d$initial <- factor(ifelse(d$from==0,'PD','HD'),levels=c('PD','HD','death'))
sf <- survfit(Surv(start,stop,state)~1,id=id,istate=initial,data=d,se.fit=FALSE)
ix <- match(aj$time,sf$time);delta <- max(abs(sf$pstate[ix,c('PD','HD','death')]-as.matrix(aj[,-1])))
stopifnot(delta<1e-10);write(aj,'aj')
# 每条实际风险区间为所有可能出口复制；退出其他状态的行在本出口编码为0。
long <- list();for(k in seq_len(nrow(d)))for(j in if(d$from[k]==0)c(1,2) else 2){r<-d[k,];r$trans<-paste0(r$from,j);r$status<-as.integer(r$event==1&&r$to==j);long[[length(long)+1]]<-r}
long <- do.call(rbind,long);write(long[,c('id','start','stop','trans','status','z')],'transition-long')
fitlist <- lapply(c('01','02','12'),function(tr){q<-long[long$trans==tr,];cx<-coxph(Surv(start,stop,status)~z,data=q);po<-glm(status~z+offset(log(stop-start)),poisson(),data=q);data.frame(transition=tr,events=sum(q$status),exposure=sum(q$stop-q$start),cox_beta=coef(cx)[1],cox_se=sqrt(vcov(cx)[1,1]),poisson_beta=coef(po)[2],baseline=exp(coef(po)[1]))})
fits<-do.call(rbind,fitlist);write(fits,'fits')
# 六人精确手算：1:0->1@1->2@3;2:0->2@2;3:0->1@2删失@4;
# 4:0删失@3;5:0->1@3->2@4;6:0删失@4。
micro<-data.frame(id=c(1,1,2,3,3,4,5,5,6),start=c(0,1,0,0,2,0,0,3,0),stop=c(1,3,2,2,4,3,3,4,4),from=c(0,1,0,0,1,0,0,1,0),to=c(1,2,2,1,1,0,1,2,0),event=c(1,1,1,1,0,0,1,1,0));write(micro,'micro')
Pm<-diag(3);out<-list();for(t in 1:4){y<-sapply(0:2,function(h)sum(micro$start<t&micro$stop>=t&micro$from==h));D<-matrix(0,3,3);for(k in which(micro$stop==t&micro$event==1))D[micro$from[k]+1,micro$to[k]+1]<-D[micro$from[k]+1,micro$to[k]+1]+1;A<-matrix(0,3,3);for(h in 1:3)if(y[h]>0)A[h,]<-D[h,]/y[h];diag(A)<- -rowSums(A);Pm<-Pm%*%(diag(3)+A);out[[t]]<-data.frame(time=t,Y0=y[1],Y1=y[2],PD=Pm[1,1],HD=Pm[1,2],death=Pm[1,3])};out<-do.call(rbind,out);write(out,'micro-aj')
# 图的独立解析核对；积分适用于任意正率，包括相等特例。
checks<-do.call(rbind,lapply(c(0,.17,.18,.5),function(cc){v<-occ(5,c=cc);integ<-integrate(function(u) exp(-.17*u)*.12*exp(-cc*(5-u)),0,5)$value;stopifnot(abs(v[2]-integ)<1e-10);data.frame(c=cc,time=5,t(v))}));write(checks,'analytic-checks')
# 非交换：第一阶段仅0->1，第二阶段仅1->2，反序的死亡概率不同。
A<-diag(3);A[1,]<-c(exp(-1),1-exp(-1),0);B<-diag(3);B[2,]<-c(0,exp(-1),1-exp(-1));stopifnot(abs((A%*%B)[1,3]-(1-exp(-1))^2)<1e-12,(B%*%A)[1,3]==0)
sink(file.path(root,'code','chapter-20-results.txt'));cat(R.version.string,'survival',as.character(packageVersion('survival')),'\n教学数据；非原书数据\n人数',n,'路径行',nrow(d),'\n');print(fits,row.names=FALSE);cat('手工AJ与survfit最大差',delta,'\n');print(out,row.names=FALSE);print(checks,row.names=FALSE);cat('非交换正序/反序P02:',(A%*%B)[1,3],(B%*%A)[1,3],'\n');sink()
