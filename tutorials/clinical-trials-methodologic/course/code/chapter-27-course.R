# Chapter 27. Hypothetical teaching examples only; not original trial observations.
# Base R. Independent two-arm binary outcome and elementary normal/Wald approximations.
pT<-32/200;pC<-40/200;benefit<-pC-pT
SE<-sqrt(pT*(1-pT)/200+pC*(1-pC)/200)
CI<-benefit+c(-1,1)*qnorm(.975)*SE
cat("Benefit pC-pT:",benefit,"; SE:",SE,"; 95% CI:",CI,"\n")
cat("Two-sided normal approximation P:",2*pnorm(-abs(benefit/SE)),"\n")
cat("Single-arm denominator example:",32/50,32/40,"\n")
# Default independent lab inputs use 4 pp estimate and 4 pp SE (not fitted SE above).
d<-4;s<-4;m<-5
cat("Lab normal interval in percentage points:",d+c(-1,1)*1.96*s,"; hypothetical MCID",m,"\n")
# Cases to demonstrate different precision/importance relationships
cases<-data.frame(estimate=c(4,4,1,7,-3),SE=c(4,1,.2,4,1),MCID=c(5,5,5,5,5))
cases$lo<-cases$estimate-1.96*cases$SE;cases$hi<-cases$estimate+1.96*cases$SE
print(cases)
stopifnot(CI[1]<0,CI[2]>.05,abs(SE*100-3.83666521865018)<1e-10)
write.csv(cases,"tutorial/clinical-trials-methodologic/course/code/chapter-27-intervals.csv",row.names=FALSE)
