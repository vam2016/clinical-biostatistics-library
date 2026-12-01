# 第5章课程复算：全部为虚构教学数据；仅 base R，无外部数据。
pA <- .2; pB <- .4
vals <- c(RR=pA/pB, OR=(pA/(1-pA))/(pB/(1-pB)), ARR=pB-pA,NNT=1/(pB-pA),tail=pnorm(2.5,lower.tail=FALSE)/pnorm(1.5,lower.tail=FALSE),poisson_upper=-log(.05)/20,zero_prob=exp(-.1*20),KM6=(5/6)*(4/5)*(2/3))
stopifnot(abs(vals['OR']-.375)<1e-12,abs(vals['KM6']-4/9)<1e-12)
print(vals)
