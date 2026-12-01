# 第14章：虚构应答与设计资源，解析；无临床数据或随机模拟。
alloc<-function(k,N=600){nt<-N/(k+sqrt(k));nc<-sqrt(k)*nt;c(nt=nt,nc=nc,variance=1/nt+1/nc,equal=2/(N/(k+1)))}
print(alloc(4)); print(alloc(3))
plus<-c(control=.2,new=.4);minus<-c(control=.4,new=.6)
print(c(RD_interaction=diff(plus)-diff(minus),RRplus=plus[2]/plus[1],RRminus=minus[2]/minus[1]))
# 简化策略：B+占.2，只在B+有+.2的药物风险差；引导对全部标准。
print(c(strategy_RD=.2*.2))
print(c(rare_n95=ceiling(log(.05)/log(1-.001)),cluster_DE=1+19*.05,post_positive=.8*.05/(.8*.05+.05*.95)))
stopifnot(alloc(4)['nc']==200,abs(alloc(4)['nt']-100)<1e-12)
