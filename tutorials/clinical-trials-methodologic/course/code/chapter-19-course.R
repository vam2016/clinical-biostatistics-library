# 全部为虚构教学数据；不同情景不是实际学习者答案
all_rate <- 28/100; evaluable <- 28/70
rd <- function(a,b).04+.2*a-.1*b
bounds <- range(outer(c(0,1),c(0,1),rd))
Q <- c(.08,.12,.10,.09,.11); U <- rep(.03^2,5)
ubar <- mean(U); between <- var(Q); total <- ubar+(1+1/length(Q))*between
print(list(all=all_rate,evaluable=evaluable,RD_bounds=bounds,
           multiple_imputation=c(estimate=mean(Q),within=ubar,between=between,total=total)))
stopifnot(evaluable>all_rate,max(abs(bounds-c(-.06,.24)))<1e-12,total>ubar)
write.csv(data.frame(key=c('evaluable19','rd19'),value=c(evaluable,rd(.4,.4))),
          '/private/tmp/ct-course-16-20/refs19.csv',row.names=FALSE)
