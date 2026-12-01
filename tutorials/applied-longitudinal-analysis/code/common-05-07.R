# Helpers for chapters 5-7. Teaching data, never original trial participants.
suppressPackageStartupMessages(library(nlme))
arg <- commandArgs(FALSE)
script <- sub('^--file=', '', arg[grepl('^--file=',arg)])
root <- if(length(script)) dirname(dirname(normalizePath(script))) else normalizePath('.')
set.seed(20261021)
times <- c(0,1,2,4,6)
S <- outer(times,times,function(a,b) 3+4*exp(-abs(a-b)/2)) + diag(1,5)
rows <- lapply(1:80,function(i){
  g <- as.integer(i>40)
  mu <- 26-.4*times + g*(-8*times+9*pmax(times-1,0))
  y <- mu + as.vector(t(chol(S)) %*% rnorm(5))
  data.frame(id=i,group=factor(g),visit=factor(seq_along(times)),time=times,y=y)
})
d <- do.call(rbind,rows)
d$hinge <- pmax(d$time-1,0)
d$ct <- d$time-mean(times)
d$baseline <- rep(d$y[d$time==0],each=5)
d$change <- d$y-d$baseline
fitUN <- function(form,method='REML') gls(form,data=d,correlation=corSymm(form=~as.numeric(visit)|id),weights=varIdent(form=~1|visit),method=method,control=glsControl(msMaxIter=500))
contrast <- function(f,c){b<-coef(f);V<-vcov(f);e<-sum(c*b);se<-sqrt(drop(t(c)%*%V%*%c));c(estimate=e,SE=se,lo=e-1.96*se,hi=e+1.96*se)}
write.csv(d,file.path(root,'data/teaching-curves.csv'),row.names=FALSE)
cat('Teaching data: 80 subjects, 5 times, complete; seed 20261021.\n')
