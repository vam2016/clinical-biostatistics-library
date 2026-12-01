# Proper sequential normal MI and terminal IPW on explicitly simulated MAR data.
a<-commandArgs(FALSE);self<-sub('^--file=','',a[grepl('^--file=',a)]);root<-normalizePath(file.path(dirname(self),'..'));set.seed(182022)
N<-800;A<-rbinom(N,1,.5);Y0<-rnorm(N);Y1<-.5+.5*A+.7*Y0+rnorm(N);Y2<-1+.8*A+.5*Y0+.5*(Y1-.5-.5*A-.7*Y0)+rnorm(N)
R1<-rbinom(N,1,plogis(.9-.3*A-.6*Y0));R2<-R1*rbinom(N,1,plogis(.9-.3*A-.5*Y1))
d<-data.frame(id=1:N,A,Y0,Y1=ifelse(R1,Y1,NA),Y2=ifelse(R2,Y2,NA),R1,R2)
write.csv(d,file.path(root,'data/ch18-teaching-mar.csv'),row.names=FALSE)
# Noninformative-prior normal regression posterior; observed responses alone fit each stage.
impStage<-function(dd,response,predictors){form<-reformulate(predictors,response);m<-lm(form,data=dd);X<-model.matrix(reformulate(predictors),dd);missing<-is.na(dd[[response]]);df<-df.residual(m);s2<-sum(residuals(m)^2)/rchisq(1,df);V<-vcov(m)/summary(m)$sigma^2
 draw<-coef(m)+drop(t(chol(s2*V))%*%rnorm(ncol(X)));dd[[response]][missing]<-drop(X[missing,,drop=FALSE]%*%draw)+rnorm(sum(missing),0,sqrt(s2));dd}
M<-100;Q<-UU<-numeric(M);deltaQ<-numeric(M)
for(k in 1:M){dd<-impStage(d,'Y1',c('A','Y0'));dd<-impStage(dd,'Y2',c('A','Y0','Y1'));m<-lm(Y2~A,dd);Q[k]<-coef(m)[2];UU[k]<-vcov(m)[2,2]
 # Example delta sensitivity: shift only imputed terminal treatment outcomes by -1.
 dd$Y2[dd$R2==0 & dd$A==1]<-dd$Y2[dd$R2==0 & dd$A==1]-1;deltaQ[k]<-coef(lm(Y2~A,dd))[2]
}
W<-mean(UU);B<-var(Q);T<-W+(1+1/M)*B;r<-(1+1/M)*B/W;df<-(M-1)*(1+1/r)^2
MI<-data.frame(M,estimate=mean(Q),W,B,total=T,SE=sqrt(T),df,low=mean(Q)-qt(.975,df)*sqrt(T),high=mean(Q)+qt(.975,df)*sqrt(T),MCSE=sqrt(B/M),deltaMinus1Estimate=mean(deltaQ))
write.csv(data.frame(imputation=1:M,estimate=Q,variance=UU),file.path(root,'data/ch18-mi-draws.csv'),row.names=FALSE);write.csv(MI,file.path(root,'data/ch18-mi-pooled.csv'),row.names=FALSE)
f1<-glm(R1~A+Y0,binomial,data=d);f2<-glm(R2~A+Y1,binomial,data=d,subset=R1==1)
X1<-cbind(1,A,Y0);X2<-cbind(1,A,ifelse(R1,Y1,0));p1<-plogis(drop(X1%*%coef(f1)));p2<-plogis(drop(X2%*%coef(f2)));w<-ifelse(R2,1/(p1*p2),0)
Y2obs<-ifelse(R2,Y2,0) # zero contribution for unseen responses; no hidden Y2 used by IPW
mu<-sapply(0:1,function(g)sum(w[A==g]*Y2obs[A==g])/sum(w[A==g]));theta<-c(coef(f1),coef(f2),mu)
# Stacked independent-person estimating functions include both logistic nuisance scores.
score<-function(t){a1<-plogis(drop(X1%*%t[1:3]));a2<-plogis(drop(X2%*%t[4:6]));wt<-ifelse(R2,1/(a1*a2),0);cbind(X1*drop(R1-a1),X2*drop(R1*(R2-a2)),wt*(1-A)*(Y2obs-t[7]),wt*A*(Y2obs-t[8]))}
U<-score(theta);K<-length(theta);H<-matrix(0,K,K)
for(j in 1:K){h<-1e-5*(1+abs(theta[j]));tp<-tm<-theta;tp[j]<-tp[j]+h;tm[j]<-tm[j]-h;H[,j]<--(colSums(score(tp))-colSums(score(tm)))/(2*h)}
V<-solve(H)%*%crossprod(U)%*%t(solve(H));cvec<-c(rep(0,6),-1,1);adjSE<-sqrt(drop(t(cvec)%*%V%*%cvec));Hb<-H[7:8,7:8];fixV<-solve(Hb)%*%crossprod(U[,7:8])%*%t(solve(Hb));fixSE<-sqrt(drop(c(-1,1)%*%fixV%*%c(-1,1)))
IPW<-data.frame(estimate=mu[2]-mu[1],SEadjusted=adjSE,SEfixedWeight=fixSE,completers=sum(R2),maxWeight=max(w),ESS=sum(w)^2/sum(w^2))
write.csv(IPW,file.path(root,'data/ch18-ipw.csv'),row.names=FALSE);write.csv(data.frame(id=1:N,A,R1,R2,p1,p2,w),file.path(root,'data/ch18-weights.csv'),row.names=FALSE)
print(MI);print(IPW);cat('Truth .8; complete-data estimate',coef(lm(Y2~A))[2],'available terminal',coef(lm(Y2~A,data=d))[2],'\n');cat('Maximum absolute stacked score:',max(abs(colSums(U))),'\n')
