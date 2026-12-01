# 教学虚构参数；base R；2026-10-18实际运行记录见sources-16-20.html
z <- qnorm(.975); zb <- qnorm(.8)
n2 <- ceiling(2*(z+zb)^2/.5^2); n1 <- n2
power.z <- function(N,d=.5,r=1) { s <- d*sqrt(N*r)/(r+1); pnorm(s-z)+pnorm(-s-z) }
cp <- binom.test(3,19)$conf.int
zero <- function(n) 1-.05^(1/n)
# 两阶段：第一关<=4停，最终>15推进；n1=19，总n=54
go <- function(p) sum(dbinom(5:19,19,p)*pbinom(15-(5:19),35,p,lower.tail=FALSE))
en <- function(p)19+35*pbinom(4,19,p,lower.tail=FALSE)
events <- function(a,A,F,l) a*(A-exp(-l*F)*(-expm1(-l*A))/l)
poisCI <- function(r,E) c(if(r==0)0 else qchisq(.025,2*r)/2/E,qchisq(.975,2*(r+1))/2/E)
print(list(per_arm=n2,total=n1+n2,power=power.z(n1+n2),CP3of19=cp,zero30=zero(30),zero300=zero(300),
          two_stage=c(alpha=go(.2),power=go(.4),ENnull=en(.2)),poisson2of10000=poisCI(2,10000),
          binomial2of750=binom.test(2,750)$conf.int,
          bernoulli_LR64_n=ceiling(log(64)/(.5*log(.5/.35)+.5*log(.5/.65))),
          t_test=power.t.test(delta=.5,sd=1,sig.level=.05,power=.8,type="two.sample")))
stopifnot(n2==63,abs(cp[1]-.0338)<.001,go(.2)<=.05,go(.4)>=.9,zero(300)<.01)
write.csv(data.frame(key=c('n16','power16','events16'),value=c(n1+n2,power.z(n1+n2),sum(sapply(c(.2,.1),function(l)events(30,3,2,l))))),
          '/private/tmp/ct-course-16-20/refs16.csv',row.names=FALSE)
