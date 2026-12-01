# 第1章复算。所有个体数据均为教学构造；不是 NKI 患者数据。
# 从任意目录运行：Rscript /完整路径/code/chapter-01.R
args <- commandArgs(FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)][1])
root <- normalizePath(file.path(dirname(script), ".."))
library(survival)
options(width=110, digits=8)

tiny <- data.frame(id=LETTERS[1:8], time=c(2,3,4,5,6,7,8,10),
                   event=c(1,0,1,1,0,1,1,0), x=c(1,0,0,1,1,0,1,0))
write.csv(tiny, file.path(root,"data/tiny-cohort.csv"), row.names=FALSE)
km <- survfit(Surv(time,event)~1, data=tiny, conf.type="log-log")
ks <- summary(km)
km_table <- data.frame(time=ks$time, risk=ks$n.risk, events=ks$n.event,
                       survival=ks$surv, se=ks$std.err, lower=ks$lower, upper=ks$upper)
stopifnot(max(abs(km_table$survival-c(7/8,35/48,7/12,7/18,7/36)))<1e-12)

fit <- coxph(Surv(time,event)~x, data=tiny, ties="breslow", x=TRUE, model=TRUE)
bh <- basehaz(fit, centered=FALSE)
tm <- sort(unique(tiny$time[tiny$event==1]))
b <- coef(fit)[1]
den <- vapply(tm,function(t) sum(exp(b*tiny$x[tiny$time>=t])), numeric(1))
h <- cumsum(1/den)
stopifnot(max(abs(bh$hazard[match(tm,bh$time)]-h))<1e-10)
score <- sum(vapply(tm,function(t){
  rows <- tiny$time>=t; xe <- tiny$x[tiny$time==t & tiny$event==1]
  xe-sum(tiny$x[rows]*exp(b*tiny$x[rows]))/sum(exp(b*tiny$x[rows]))
},numeric(1)))
stopifnot(abs(score)<1e-7)
res <- residuals(fit,type="martingale")
stopifnot(abs(sum(res))<1e-8, abs(sum(tiny$x*res))<1e-7)
cox_table <- data.frame(time=tm, denominator=den, deltaH=1/den, H0=h,
                        S_x0=exp(-h), S_x1=exp(-h*exp(b)))
write.csv(km_table,file.path(root,"data/tiny-km.csv"),row.names=FALSE)
write.csv(cox_table,file.path(root,"data/tiny-cox.csv"),row.names=FALSE)

# 连续时间 PH 模型的完整工作流程，生成后保存固定 CSV 方便独立复核。
set.seed(1019)
n <- 320
age10 <- rnorm(n,0,0.8)
marker <- rnorm(n)
group <- factor(sample(c("A","B"),n,replace=TRUE),levels=c("A","B"))
eta <- 0.35*age10-0.60*marker+0.40*(group=="B")
trueT <- rexp(n,rate=0.10*exp(eta))
censor <- pmin(rexp(n,rate=0.045),10)
sim <- data.frame(id=seq_len(n),time=pmin(trueT,censor),event=as.integer(trueT<=censor),
                  age10=age10,marker=marker,group=group)
write.csv(sim,file.path(root,"data/practice-cohort.csv"),row.names=FALSE)
full <- coxph(Surv(time,event)~age10+marker+group,data=sim,ties="breslow",x=TRUE,model=TRUE)
null <- coxph(Surv(time,event)~1,data=sim,ties="breslow")
ph <- cox.zph(full,transform="km")
pred <- survfit(full,newdata=data.frame(age10=c(0,0),marker=c(-1,1),
                   group=factor(c("A","A"),levels=levels(sim$group))),
                stype=2,ctype=1,conf.type="log-log")
five <- summary(pred,times=5)
# 函数形式、PH、影响点分别检查；并非同一件事。
mart <- residuals(full,type="martingale")
influence <- residuals(full,type="dfbeta")
strat <- coxph(Surv(time,event)~age10+marker+strata(group),data=sim,ties="breslow",x=TRUE)
tv <- coxph(Surv(time,event)~age10+marker+group+tt(marker),data=sim,ties="breslow",
             tt=function(x,t,...) x*log1p(t),x=TRUE)
# tt 模型只用于展示估计，不能直接对它套用 cox.zph 或普通 survfit。
tv_lrt <- 2*(tv$loglik[2]-full$loglik[2])

# 检验正确拆分数据不改变恒定协变量模型；同一人最多一个事件。
long <- survSplit(Surv(time,event)~.,data=sim,cut=c(2,5),episode="period")
splitfit <- coxph(Surv(tstart,time,event)~age10+marker+group,data=long,ties="breslow",x=TRUE)
stopifnot(max(abs(coef(splitfit)-coef(full)))<1e-8)

# 只用原书已经发表、取过三位小数的系数作代数复算。
age_hr <- exp(10*(-0.058+c(0,-1.96,1.96)*0.020))
surgery_hr <- exp(0.185+c(0,-1.96,1.96)*0.225)
zero_cross <- exp(2.28/0.95)-1
pi10 <- 2.27-0.72*log1p(10)
out <- capture.output({
  cat("R",getRversion() |> as.character(),"; survival",as.character(packageVersion("survival")),"\n")
  cat("\nTEACHING: tiny KM\n"); print(km_table)
  cat("\nTEACHING: tiny Cox\n"); print(summary(fit)$coefficients)
  print(summary(fit)$conf.int); print(cox_table)
  cat("score:",score,"sum martingale:",sum(res),"\n")
  cat("\nBOOK: HR from rounded Table 1.1 coefficients, not raw-data refit\n")
  print(list(age10_HR_CI=age_hr,surgery_HR_CI=surgery_hr,
             estrogen_HR_crossing_time=zero_cross,PI_coefficient_at10=pi10))
  cat("\nTEACHING: complete analysis\n")
  cat("n =",nrow(sim),"events =",sum(sim$event),"\n")
  print(summary(full)$coefficients); print(summary(full)$conf.int)
  cat("LR:",2*(full$loglik[2]-null$loglik[1]),"df:",length(coef(full)),"\n")
  print(ph$table)
  cat("Five-year predictions, marker -1 then +1\n")
  print(data.frame(survival=as.vector(five$surv),lower=as.vector(five$lower),upper=as.vector(five$upper)))
  cat("Time interaction LR:",tv_lrt,"p:",pchisq(tv_lrt,1,lower.tail=FALSE),"\n")
  cat("Splitting invariant:",max(abs(coef(splitfit)-coef(full))),"\n")
  cat("max abs dfbeta by coefficient:\n");print(apply(abs(influence),2,max))
  cat("\nSESSION\n"); print(sessionInfo())
})
writeLines(out,file.path(root,"code/chapter-01-results.txt"))
cat(out,sep="\n")
