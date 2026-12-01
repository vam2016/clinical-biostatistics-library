# Teaching data; independent of the Six Cities study. Base R + nlme.
set.seed(9021)
N <- 60; n <- 4
id <- rep(seq_len(N),each=n)
xb <- rep(rnorm(N,0,1.5),each=n)
xw <- rep(c(-1.2,-0.4,0.4,1.2),N)
u <- rep(rnorm(N,0,0.8),each=n)
d <- data.frame(id=id,x=xb+xw,y=10+1.2*xw+3*xb+u+rnorm(N*n,0,0.7))
d$xbar <- ave(d$x,d$id); d$xwithin <- d$x-d$xbar
d$ywithin <- d$y-ave(d$y,d$id)
fe <- lm(y~x+factor(id),data=d)
re <- nlme::lme(y~x,random=~1|id,data=d)
wb <- nlme::lme(y~xwithin+xbar,random=~1|id,data=d)
bw <- sum(d$xwithin*d$ywithin)/sum(d$xwithin^2)
s2 <- sum((d$ywithin-bw*d$xwithin)^2)/(nrow(d)-N-1)
sw <- sqrt(s2/sum(d$xwithin^2))
stopifnot(abs(bw-coef(fe)["x"])<1e-10,abs(sw-summary(fe)$coef["x","Std. Error"])<1e-10)
r <- data.frame(model=c("FE dummy","FE demean correct df","RE single x","WB within","WB between"),
 estimate=c(coef(fe)["x"],bw,nlme::fixef(re)["x"],nlme::fixef(wb)["xwithin"],nlme::fixef(wb)["xbar"]),
 se=c(summary(fe)$coef["x","Std. Error"],sw,summary(re)$tTable["x","Std.Error"],summary(wb)$tTable["xwithin","Std.Error"],summary(wb)$tTable["xbar","Std.Error"]))
args <- commandArgs(trailingOnly=FALSE)
f <- sub("^--file=","",args[grepl("^--file=",args)])
root <- normalizePath(file.path(dirname(f),".."))
write.csv(d,file.path(root,"data/chapter-09-teaching.csv"),row.names=FALSE)
write.csv(r,file.path(root,"data/chapter-09-results.csv"),row.names=FALSE)
print(r); print(sessionInfo())
