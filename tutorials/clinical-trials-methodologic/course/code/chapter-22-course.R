# Chapter 22: coding, omitted variables and non-collapsibility. Base R.
# Data hypothetical; no clinical prediction tool.
x<-20:80;y<- -1+.04*(x-50)+.2*sin(x)
a<-lm(y~x);b<-lm(y~I(x+9));d<-lm(y~I((x-50)/10))
stopifnot(max(abs(fitted(a)-fitted(b)))<1e-10,max(abs(fitted(a)-fitted(d)))<1e-10)
cat("Equivalent coding coefficients:\n");print(rbind(year=coef(a),translated=coef(b),decade_centered=coef(d)))
# Exact finite orthogonal construction checks population omission formula at rho .5.
x<-scale(1:100,scale=FALSE)[,1];x<-x/sqrt(mean(x^2))
q<-sin(1:100);q<-resid(lm(q~x));q<-q/sqrt(mean(q^2))
z<-.5*x+sqrt(.75)*q;y<-1+x+z
short<-unname(coef(lm(y~x))[2]);full<-unname(coef(lm(y~x+z))[2])
stopifnot(abs(short-1.5)<1e-10,abs(full-1)<1e-10)
cat("Complete vs omitted coefficients:",full,short,"\n")
# Conditional OR .5, equal stratum proportions in both randomized arms.
pc<-c(.1,.5);pt<-.5*pc/(1-pc+.5*pc)
ORm<-(mean(pt)/(1-mean(pt)))/(mean(pc)/(1-mean(pc)))
print(c(conditional_OR=.5,marginal_OR=ORm,control_risk=mean(pc),treatment_risk=mean(pt)))
Drounded<-6.25*(1.96+1.282)^2/log(1.5)^2
Dquantile<-6.25*(qnorm(.975)+qnorm(.9))^2/log(1.5)^2
cat("PDF printed inputs give D =",Drounded,"; exact normal quantiles =",Dquantile,"; ceiling =",ceiling(Dquantile),"\n")
cat("log(1.35) =",log(1.35)," does not match printed 0.030 symptom coefficient.\n")
stopifnot(Drounded>399,Drounded<401)
score <- sum(c(-.373,.020,-.071,-.168,.295)*c(5,10,10,14,0))
cat("AIDS historical score example (hypothetical input):",score,"; CD4 HR per 100 =",exp(-.373),"\n")
stopifnot(abs(score+4.727)<1e-12)
write.csv(data.frame(key=c("coding22","or22","omission22","events22"),value=c(plogis(-.6),ORm,short,Drounded)),"/private/tmp/ct-course-21-25/refs22.csv",row.names=FALSE)
