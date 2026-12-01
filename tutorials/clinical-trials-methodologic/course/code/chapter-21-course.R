# Chapter 21: hypothetical stratified transport, not fitted clinical evidence.
# Assumes valid within-trial contrasts and stable stratum effects in target.
pc <- c(low=.10,high=.40); rr <- .75
target <- function(w) {control<-sum(pc*c(1-w,w));c(control=control,treatment=control*rr,RD=control*(1-rr))}
print(rbind(trial_20pct_high=target(.2),target_80pct_high=target(.8)))
stopifnot(abs(target(.8)["RD"]-.085)<1e-12)
write.csv(data.frame(key=c("risk21","rd21"),value=c(target(.8)["control"],target(.8)["RD"])),"/private/tmp/ct-course-21-25/refs21.csv",row.names=FALSE)
