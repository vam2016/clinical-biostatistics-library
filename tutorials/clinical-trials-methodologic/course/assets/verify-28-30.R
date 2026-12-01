# Deterministic independent reference calculations, synthetic teaching assumptions.
diag <- function(p,se,sp) se*p/(se*p+(1-sp)*(1-p))
out <- c(ppv=diag(.03,.95,.95),and_se=.8^2,and_sp=1-.15^2,or_se=1-.2^2,or_sp=.85^2,
 repeats95=log(19)/log(.8/.15),repeats99=log(99)/log(.8/.15),detect=-expm1(15000*log1p(-1/100000)),
 veAZ=1-(30/5807)/(101/5829),rd=.3*(.8-.2),se=sqrt((.34*.66+.16*.84)/5000))
# SIRD independent RK4, dt .02 day, same fixed intervention at day 35.
f <- function(y,b) {v<-b*y[1]*y[2]/10000;c(-v,v-.1*y[2],.095*y[2],.005*y[2])}
y <- c(9990,10,0,0);h<-.02;peak<-10
for(k in 0:(round(240/h)-1)){b<-if((k+.5)*h>=35).15 else .3;a<-f(y,b);bb<-f(y+h*a/2,b);cc<-f(y+h*bb/2,b);d<-f(y+h*cc,b);y<-y+h*(a+2*bb+2*cc+d)/6;peak<-max(peak,y[2])}
out<-c(out,sird_S=y[1],sird_I=y[2],sird_R=y[3],sird_D=y[4],sird_peak=peak)
write.csv(data.frame(key=names(out),value=as.numeric(out)),'verify-28-30-results.csv',row.names=FALSE)
print(out)
