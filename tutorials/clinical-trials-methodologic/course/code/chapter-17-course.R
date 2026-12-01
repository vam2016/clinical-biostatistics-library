# 分配与随机化检验的教学演示；不是临床分配系统
set.seed(20261018)
print(c(exact50=dbinom(50,100,.5),central47to53=sum(dbinom(47:53,100,.5)),
        central48to52=sum(dbinom(48:52,100,.5)),imbalance20plus=2*pbinom(40,100,.5),
        any_baseline_20=1-.95^20))
blocked <- unlist(replicate(10,sample(c("A","A","B","B")),simplify=FALSE))
stopifnot(all(cumsum(ifelse(blocked=="A",1,-1))[seq(4,40,4)]==0))
# 固定组量、尖锐原假设：完整20种分配
y <- 1:6
assign <- combn(1:6,3)
stat <- apply(assign,2,function(a)mean(y[-a])-mean(y[a]))
p <- mean(abs(stat)>=3-1e-12)
print(list(sequence=blocked,randomization_distribution=stat,exact_two_sided_p=p))
stopifnot(abs(p-.1)<1e-12)
k <- 3; N <- 400
nc <- N/(1+sqrt(k)); m <- N/(k+sqrt(k))
v <- 1/nc+1/m
stopifnot(v<2/(N/(k+1)),abs(nc^2-k*m^2)<1e-8)
write.csv(data.frame(key=c('control17','variance17'),value=c(nc,v)),
          '/private/tmp/ct-course-16-20/refs17.csv',row.names=FALSE)
