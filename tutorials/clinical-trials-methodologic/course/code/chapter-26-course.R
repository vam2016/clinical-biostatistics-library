# Chapter 26. Historical Table 26.1, transcribed from PDF file page 747.
# Base R only. Fixed-time binary outcomes, independent trials.
d <- data.frame(trial=c("Cardiff I","Cardiff II","PARIS I","PARIS II","AMIS","CDP-A","GAMIS","ART","ARIS","Micristin","Rome"),
 a=c(58,129,244,154,395,88,39,102,38,65,9),
 nt=c(615,847,1620,1563,2267,758,317,813,365,672,40),
 c=c(76,185,77,218,427,110,49,130,57,106,19),
 nc=c(624,878,406,1565,2257,771,309,816,362,668,40))
d$N <- d$nt+d$nc;d$K<-d$a+d$c;d$E<-d$nt*d$K/d$N;d$U<-d$a-d$E
d$V<- d$nt*(d$K/d$N)*(1-d$K/d$N)*(d$N-d$nt)/(d$N-1)
d$logOR<-log((d$a/(d$nt-d$a))/(d$c/(d$nc-d$c)))
d$se<-sqrt(1/d$a+1/(d$nt-d$a)+1/d$c+1/(d$nc-d$c))
d$OR<-exp(d$logOR);d$lo95<-exp(d$logOR-qnorm(.975)*d$se);d$hi95<-exp(d$logOR+qnorm(.975)*d$se)
U<-sum(d$U);V<-sum(d$V);Z<-U/sqrt(V);beta<-U/V
cat("Totals:",colSums(d[,c("a","nt","c","nc")]),"\n")
cat("U V Z PetoOR lower99 upper99:\n");print(c(U,V,Z,exp(beta),exp(beta-qnorm(.995)/sqrt(V)),exp(beta+qnorm(.995)/sqrt(V))))
cat("Two-sided normal p:",2*pnorm(-abs(Z)),"\n")
print(d[,c("trial","E","U","V","OR","lo95","hi95")],row.names=FALSE)
# Generic inverse variance and DL heterogeneity: supplemental, not book exact analysis.
w<-1/d$se^2;meanF<-sum(w*d$logOR)/sum(w);seF<-1/sqrt(sum(w));Q<-sum(w*(d$logOR-meanF)^2);df<-nrow(d)-1
tau2<-max(0,(Q-df)/(sum(w)-sum(w^2)/sum(w)));I2<-max(0,(Q-df)/Q)
wr<-1/(d$se^2+tau2);meanR<-sum(wr*d$logOR)/sum(wr);seR<-1/sqrt(sum(wr))
cat("IV common OR, SE(log), Q, I2, DL tau2, random OR:\n");print(c(exp(meanF),seF,Q,I2,tau2,exp(meanR)))
# Finite distribution: O~Hypergeom(N=100,K=30,n=50), exact mean and variance.
xx<-0:30;pr<-dhyper(xx,30,70,50)
stopifnot(abs(sum(pr)-1)<1e-12,abs(sum(xx*pr)-15)<1e-12,abs(sum((xx-15)^2*pr)-50*.3*.7*50/99)<1e-12)
# Cumulative order below is TABLE order, deliberately not claimed publication chronology.
cum <- data.frame(k=seq_len(nrow(d)),U=cumsum(d$U),V=cumsum(d$V))
cum$OR<-exp(cum$U/cum$V);cum$lo95<-exp(cum$U/cum$V-qnorm(.975)/sqrt(cum$V));cum$hi95<-exp(cum$U/cum$V+qnorm(.975)/sqrt(cum$V))
out <- "tutorial/clinical-trials-methodologic/course/code"
write.csv(d,file.path(out,"chapter-26-trials.csv"),row.names=FALSE)
write.csv(cum,file.path(out,"chapter-26-cumulative.csv"),row.names=FALSE)
# Hypothetical Simpson example: preserve trial strata.
s <- data.frame(trial=c("low-risk","high-risk"),a=c(9,162),nt=c(100,900),c=c(90,20),nc=c(900,100))
cat("Hypothetical pooled risks, treatment/control:",sum(s$a)/sum(s$nt),sum(s$c)/sum(s$nc),"\n")
# Derive lesson model independently at arbitrary given tau.
y<-c(-.1,-.5,-.6);ss<-c(.1,.3,.4);t2<-.09;ww<-1/(ss^2+t2)
print(c(hypothetical_weighted_mean=sum(ww*y)/sum(ww),SE=1/sqrt(sum(ww))))
