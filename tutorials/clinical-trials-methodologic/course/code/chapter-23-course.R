# Chapter 23: hypothetical means, exact linear contrasts. Base R.
X<-rbind(c(1,0,0,0),c(1,1,0,0),c(1,0,1,0),c(1,1,1,1))
mu<-c(10,14,13,19);coef<-solve(X,mu)
cat("0/1 model coefficients:\n");print(coef)
contrasts<-rbind(marginalA=c(-.5,.5,-.5,.5),A_at_B0=c(-1,1,0,0),interaction=c(1,-1,-1,1))
print(contrasts%*%mu);print(tcrossprod(contrasts)) # variances in sigma^2/n units
V<-solve(crossprod(X));cA<-c(0,1,0,.5)
stopifnot(abs(drop(t(cA)%*%V%*%cA)-1)<1e-12)
cat("Full coefficient covariance / (sigma^2/n):\n");print(V)
# Three factors; cell labels explicit to avoid expansion-order mistakes.
grid<-expand.grid(A=0:1,B=0:1,C=0:1)
ct<-with(grid,(2*A-1)*(2*B-1)*(2*C-1))
print(cbind(grid,third_order_contrast=ct))
stopifnot(sum(ct)==0,sum(ct^2)==8)
# Half fraction ABC=+1 in +/-1 coding: A=BC etc, rank cannot separate.
g<-expand.grid(A=c(-1,1),B=c(-1,1),C=c(-1,1));h<-g[with(g,A*B*C==1),]
stopifnot(all(h$A==h$B*h$C),all(h$B==h$A*h$C),all(h$C==h$A*h$B))
print(h)
write.csv(data.frame(key=c("average23","interaction23","se23"),value=c(5,2,sqrt(1600/200))),"/private/tmp/ct-course-21-25/refs23.csv",row.names=FALSE)
