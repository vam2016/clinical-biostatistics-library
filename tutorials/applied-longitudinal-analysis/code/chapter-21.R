# R 4.6.0 / nlme. Synthetic pairs matching rounded Table 21.1 summaries.
# These are moment-matched teaching observations, NOT recovered patient data.
library(nlme)
a <- commandArgs(FALSE);root <- dirname(dirname(normalizePath(sub('^--file=','',a[grep('^--file=',a)][1]))));out <- file.path(root,'data')
s <- data.frame(seq=c('AB','BA','AP','PA','BP','PB'),N=c(126,127,43,43,42,42),m1=c(10.196,9.581,10.477,8.366,10.333,7.464),s1=c(3.347,3.881,3.546,3.777,3.306,4.265),m2=c(9.153,10.791,7.273,10.855,8.357,9.911),s2=c(3.429,3.530,4.451,3.204,3.944,4.183),rho=c(.2,.3,.31,.47,.72,.67))
d <- do.call(rbind,lapply(1:6,function(k){n<-s$N[k];q<-qr.Q(qr(cbind(rep(1,n),seq_len(n),sin(seq_len(n)))))[,2:3]*sqrt(n-1);e1<-q[,1];e2<-s$rho[k]*q[,1]+sqrt(1-s$rho[k]^2)*q[,2];data.frame(id=paste0(s$seq[k],'-',seq_len(n)),sequence=s$seq[k],y1=s$m1[k]+s$s1[k]*e1,y2=s$m2[k]+s$s2[k]*e2)}))
long <- do.call(rbind,lapply(1:2,function(j){z<-d;z$period<-j-1;z$y<-if(j==1)z$y1 else z$y2;z$trt<-substr(z$sequence,j,j);z$A<-as.numeric(z$trt=='A');z$B<-as.numeric(z$trt=='B');z$cA<-as.numeric(j==2 & substr(z$sequence,1,1)=='A');z$cB<-as.numeric(j==2 & substr(z$sequence,1,1)=='B');z}))
long <- long[order(long$id,long$period),];long$id<-factor(long$id)
d$da <- as.numeric(substr(d$sequence,2,2)=='A')-as.numeric(substr(d$sequence,1,1)=='A');d$db<-as.numeric(substr(d$sequence,2,2)=='B')-as.numeric(substr(d$sequence,1,1)=='B');d$cA<-as.numeric(substr(d$sequence,1,1)=='A');d$cB<-as.numeric(substr(d$sequence,1,1)=='B');d$diff<-d$y2-d$y1
res <- list()
for(carry in c(FALSE,TRUE)){
 f <- if(carry) y~A+B+period+cA+cB else y~A+B+period
 m <- lme(f,random=~1|id,data=long,method='REML')
 q <- lm(if(carry) diff~da+db+cA+cB else diff~da+db,data=d)
 for(type in c('mixed','difference')){fit<-if(type=='mixed')m else q;b<-if(type=='mixed')fixef(fit) else coef(fit);V<-vcov(fit);v<-rep(0,length(b));names(v)<-names(b);v[if(type=='mixed')'A' else 'da']<-1;v[if(type=='mixed')'B' else 'db']<--1
 res[[length(res)+1]]<-data.frame(method=type,carryover=carry,contrast='A-B',estimate=sum(v*b),SE=sqrt(drop(t(v)%*%V%*%v)))
 if(carry){v[]<-0;v['cA']<-1;v['cB']<--1;res[[length(res)+1]]<-data.frame(method=type,carryover=carry,contrast='carryA-carryB',estimate=sum(v*b),SE=sqrt(drop(t(v)%*%V%*%v)))}
 }
}
r <- do.call(rbind,res);write.csv(r,file.path(out,'ch21-crossover-fits.csv'),row.names=FALSE);write.csv(long[,c('id','sequence','period','trt','y','A','B','cA','cB')],file.path(out,'ch21-moment-matched-teaching.csv'),row.names=FALSE);write.csv(s,file.path(out,'ch21-book-summaries.csv'),row.names=FALSE)
print(r);cat('Total teaching pairs:',nrow(d),'\n')
# A non-zero covariance between separate source coefficients is required for a difference test.
sourceDemo <- data.frame(correlation=seq(-.5,.9,.05));sourceDemo$SEdifference<-sqrt(.113^2+.135^2-2*sourceDemo$correlation*.113*.135);sourceDemo$Z<-(.598-.146)/sourceDemo$SEdifference
write.csv(sourceDemo,file.path(out,'ch21-source-contrast-sensitivity.csv'),row.names=FALSE)
