# Chapter 4: spot checks with a faster integration algorithm
eq <- function(k) seq_len(k)/k
S <- function(t) outer(t,t,function(a,b) sqrt(pmin(a,b)/pmax(a,b)))
alg <- mvtnorm::GenzBretz(abseps=1e-7, releps=1e-7, maxpts=2e6)
two <- function(b, t, mean=0) {
  1 - mvtnorm::pmvnorm(lower=-b, upper=b, mean=mean, corr=S(t), algorithm=alg)[1]
}
cat("Table 4.1 alpha=.05 k=5,10: ",
    sprintf("%.4f %.4f", two(rep(1.96,5),eq(5)), two(rep(1.96,10),eq(10))), "\n")
cat("Table 4.1 alpha=.01 k=5,10: ",
    sprintf("%.4f %.4f", two(rep(2.5758,5),eq(5)), two(rep(2.5758,10),eq(10))), "\n")
cat("Pocock k=5 alpha=.05: ",
    sprintf("%.4f", uniroot(function(c) two(rep(c,5),eq(5))-.05,c(2,3))$root), "\n")
cat("Pocock k=2 alpha=.05: ",
    sprintf("%.4f", uniroot(function(c) two(rep(c,2),eq(2))-.05,c(2,3))$root), "\n")
A <- function(k,a) uniroot(function(A) two(A/sqrt(eq(k)),eq(k))-a,c(1.5,3))$root
cat("OBF k=5 alpha=.05: ", sprintf("%.4f", A(5,.05)), "\n")
cat("OBF k=2 alpha=.05: ", sprintf("%.4f", A(2,.05)), "\n")
cat("OBF k=5 z: ", paste(sprintf("%.3f",A(5,.05)/sqrt(eq(5))),collapse=" "), "\n")
cat("Haybittle k=5 alpha: ", sprintf("%.6f", two(c(3,3,3,3,1.96),eq(5))), "\n")
cat("Pocock 2-look power drift 3: ", sprintf("%.6f", two(rep(2.178,2),eq(2),3*sqrt(eq(2)))), "\n")
cat("Pocock 2-look drift for 85%: ", sprintf("%.4f", uniroot(function(x) two(rep(2.178,2),eq(2),x*sqrt(eq(2)))-.85,c(2,4))$root), "\n")
cat("OBF 2-look power drift 3: ", sprintf("%.6f", two(1.977/sqrt(eq(2)),eq(2),3*sqrt(eq(2)))), "\n")
cat("OBF 2-look drift for 85%: ", sprintf("%.4f", uniroot(function(x) two(1.977/sqrt(eq(2)),eq(2),x*sqrt(eq(2)))-.85,c(2,4))$root), "\n")
