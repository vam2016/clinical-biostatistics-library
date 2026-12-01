# Self-contained Gaussian CS ML/REML implementation for a teaching data set.
# No original trial individual-level model is reproduced here.
args <- commandArgs(FALSE);path <- sub('^--file=','',args[grepl('^--file=',args)])
root <- normalizePath(file.path(dirname(path),'..'))
d <- read.csv(file.path(root,'data/teaching-longitudinal.csv'))
groups <- split(d,d$id)
csfit <- function(interaction=TRUE,reml=FALSE,fixed=NULL){
 eval_theta <- function(par,details=FALSE){
  tau2 <- exp(par[1]);sigma2 <- exp(par[2]);p <- if(is.null(fixed)&&interaction)3 else 2
  A <- matrix(0,p,p);b <- numeric(p);ld <- 0;pieces <- list();K <- 0
  for(z in groups){
   X <- cbind(1,z$week);y <- z$y
   if(is.null(fixed)&&interaction) X <- cbind(X,z$group*z$week)
   if(!is.null(fixed))y <- y-fixed*z$group*z$week
   S <- tau2*matrix(1,nrow(z),nrow(z))+diag(sigma2,nrow(z));W <- solve(S)
   A <- A+t(X)%*%W%*%X;b <- b+drop(t(X)%*%W%*%y)
   ld <- ld+as.numeric(determinant(S,logarithm=TRUE)$modulus);K <- K+length(y)
   pieces[[length(pieces)+1]] <- list(X=X,y=y,W=W)
  }
  beta <- solve(A,b);Q <- sum(vapply(pieces,function(z){e=z$y-drop(z$X%*%beta);drop(t(e)%*%z$W%*%e)},numeric(1)))
  ll <- -.5*(K*log(2*pi)+ld+Q)
  if(reml)ll <- ll-.5*as.numeric(determinant(A,logarithm=TRUE)$modulus)+.5*p*log(2*pi)
  if(details)return(list(beta=beta,V=solve(A),tau2=tau2,sigma2=sigma2,ll=ll,Q=Q))
  -ll
 }
 opt <- optim(log(c(4,1)),eval_theta,method='L-BFGS-B',lower=log(c(1e-6,1e-6)),upper=log(c(1e5,1e5)),control=list(factr=1e7))
 stopifnot(opt$convergence==0)
 ans <- eval_theta(opt$par,TRUE);ans$convergence <- opt$convergence;ans
}
f <- csfit();red <- csfit(FALSE);re <- csfit(reml=TRUE)
cat('Teaching CS fits; beta order=(intercept,week,group*week)\n')
print(data.frame(method=c('ML full','ML reduced','REML full'),tau2=c(f$tau2,red$tau2,re$tau2),sigma2=c(f$sigma2,red$sigma2,re$sigma2),logLik=c(f$ll,red$ll,re$ll)))
cat('ML beta and covariance:\n');print(f$beta);print(f$V)
L <- c(0,0,6);est <- sum(L*f$beta);se <- sqrt(drop(t(L)%*%f$V%*%L))
z <- est/se;G2 <- 2*(f$ll-red$ll)
cat('Week6 difference:',est,'model SE:',se,'95% Wald:',est+c(-1,1)*qnorm(.975)*se,'\n')
cat('Wald Z:',z,'asymptotic p:',2*pnorm(-abs(z)),'LR:',G2,'df1 p:',pchisq(G2,1,lower.tail=FALSE),'\n')
# A profile likelihood for the group-by-week coefficient.
grid <- seq(-2.2,-.2,by=.025);profilell <- vapply(grid,function(g)csfit(fixed=g)$ll,numeric(1))
loss <- 2*(f$ll-profilell)
endpoint <- function(g)2*(f$ll-csfit(fixed=g)$ll)-qchisq(.95,1)
limits <- c(uniroot(endpoint,c(-3,f$beta[3]))$root,uniroot(endpoint,c(f$beta[3],0))$root)
cat('Profile beta3 95% limits:',limits,'\n')
stopifnot(G2>=0,all(eigen(f$V,symmetric=TRUE)$values>0))
# Independent teaching example for the exact K versus K-p distinction.
x <- 0:7;y <- 3+2*x+c(1,-1,1,-1,-1,1,-1,1);ind <- lm(y~x);SSE <- sum(residuals(ind)^2)
cat('Independent teaching K=8,p=2,SSE=',SSE,'ML=',SSE/8,'REML=',SSE/6,'\n')
cat('Normal/t8 critical values:',qnorm(.975),qt(.975,8),'\n')
# Export browser data without requiring a JSON package.
vec <- function(x)paste(sprintf('%.12g',x),collapse=',')
js <- paste0('window.ALAInference={source:"教学构造数据：8人×4次；自写高斯复合对称ML与REML实现",beta:[',vec(f$beta),'],cov:[',paste(apply(f$V,1,function(row)paste0('[',vec(row),']')),collapse=','),'],ml:[',vec(c(f$tau2,f$sigma2,f$ll)),'],reml:[',vec(c(re$tau2,re$sigma2,re$ll)),'],reducedLogLik:',sprintf('%.12g',red$ll),',profile:[',paste(paste0('[',sprintf('%.12g',grid),',',sprintf('%.12g',loss),']'),collapse=','),'],profileCI:[',vec(limits),']};\n')
writeLines(js,file.path(root,'assets/inference-data.js'))
cat('All calculations executed with',R.version.string,'\n')
