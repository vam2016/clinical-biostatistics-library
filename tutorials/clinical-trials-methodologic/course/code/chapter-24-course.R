# Chapter 24: original Table 24.2. All outcomes: dry nights / 14 days.
# Base R only. Source rows checked against bilingual HTML table; case text PDF file page 726.
AB <- matrix(c(8,5,14,10,8,0,9,7,11,6,3,5,6,0,0,0,13,12,10,2,7,5,13,13,8,10,7,7,9,0,10,6,2,2),ncol=2,byrow=TRUE)
BA <- matrix(c(12,11,6,8,13,9,8,8,8,9,4,8,8,14,2,4,8,13,9,7,7,10,7,6),ncol=2,byrow=TRUE)
dAB <- AB[,1]-AB[,2]; dBA <- BA[,2]-BA[,1]
m <- c(mean(dAB),mean(dBA)); v <- c(var(dAB)/length(dAB),var(dBA)/length(dBA))
estimate <- mean(m); se <- sqrt(sum(v))/2
df <- sum(v)^2/sum(v^2/c(length(dAB)-1,length(dBA)-1))
cat("Sequence sample sizes:",nrow(AB),nrow(BA),"\n")
print(data.frame(sequence=c("AB","BA"),mean_treatment_difference=m,SE=sqrt(v)))
print(c(treatment=estimate,SE=se,Welch_df=df,t=estimate/se,p=2*pt(-abs(estimate/se),df),lo=estimate-qt(.975,df)*se,hi=estimate+qt(.975,df)*se,period=(m[2]-m[1])/2))
# Reconstruct 4 cell means and fit paired differences with equal sequence weighting.
stopifnot(abs(estimate-(mean(AB[,1])-mean(AB[,2])+mean(BA[,2])-mean(BA[,1]))/2)<1e-12)
# Independent formula checks: variance efficiency at matched TOTAL subjects.
rho <- c(-.5,0,.5,.8); print(data.frame(rho,ratio_total_crossover_to_parallel=(1-rho)/2))
# Direct model of unequal carryover:
delta <- 4; period <- 2; carryA <- 1; carryB <- 3
cells <- c(A1=delta,B2=period+carryA,B1=0,A2=delta+period+carryB)
naive <- ((cells["A1"]-cells["B2"])+(cells["A2"]-cells["B1"]))/2
stopifnot(abs(naive-(delta+(carryB-carryA)/2))<1e-12)
print(c(true_delta=delta,period=period,carryA=carryA,carryB=carryB,estimated=unname(naive)))
write.csv(data.frame(key=c("case24","se24","carry24","ratio24"),value=c(estimate,se,5,.25)),"/private/tmp/ct-course-21-25/refs24.csv",row.names=FALSE)
