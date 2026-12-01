# 第10章：虚构二状态串联管线，解析计算；base R，无随机模拟。
pipe <- function(f=.1,a=c(.1,.1),s=c(.8,.8)) {
  tp<-f*prod(s); fp<-(1-f)*prod(a)
  c(true_joint=tp,false_joint=fp,purity=tp/(tp+fp),
    retain=prod(s),final_false=prod(a),potential_any_false=1-prod(1-a))
}
print(pipe())
cost <- function(f=.1,c2=100) 1+c2*(f*.8+(1-f)*.1)
print(c(expected_cost=cost(),zero20_upper=1-.05^(1/20),tableA_total_beta=1-.95*.92))
stopifnot(abs(pipe()['purity']-64/73)<1e-12,abs(cost()-18)<1e-12)
