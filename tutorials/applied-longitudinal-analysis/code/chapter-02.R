# All calculations: original printed summaries or explicitly labelled teaching data.
args <- commandArgs(FALSE);path <- sub('^--file=','',args[grepl('^--file=',args)])
root <- normalizePath(file.path(dirname(path),'..'))
S <- as.matrix(read.csv(file.path(root,'data/tlc-placebo-table-2-2.csv'))[,-1])
cat('Original TLC placebo covariance (Table 2.2):\n'); print(S)
cat('Correlations calculated from rounded covariance:\n'); print(round(cov2cor(S),4))
c <- c(-1,0,0,1)
cat('Placebo baseline to week6 SE (N=50):',sqrt(drop(t(c)%*%S%*%c)/50),'\n')
v <- (25.2+58.9-2*15.5)/50;v0 <- (25.2+58.9)/50
cat(sprintf('Original succimer change: variance=%.4f, SE=%.6f; independence variance=%.4f, SE=%.6f; variance ratio=%.6f\n',v,sqrt(v),v0,sqrt(v0),v0/v))
stopifnot(abs(v-1.062)<1e-12)
cat('95% t49 interval for change -13:',-13+c(-1,1)*qt(.975,49)*sqrt(v),'\n')
# Teaching: all four subjects stay constant, high subjects disappear.
y <- c(10,12,30,32)
cat('Teaching observed means: all=',mean(y),'one high dropout=',mean(y[1:3]),'two high dropouts=',mean(y[1:2]),'; paired change=0\n')
# Three independent variance sources: tau2=9, process=4, noise=3.
lag <- c(0,1,4,6)
r <- (9+4*exp(-lag/2))/16
cat('Teaching correlation for distinct replicates, including lag 0 limit:\n');print(data.frame(lag,r))
cat('All calculations executed with',R.version.string,'\n')
