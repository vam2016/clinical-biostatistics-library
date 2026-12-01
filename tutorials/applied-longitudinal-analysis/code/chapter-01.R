# Chapter 1: base R only. Book tables and teaching calculations are separate.
# Run from any directory: Rscript /absolute/path/code/chapter-01.R
args <- commandArgs(trailingOnly = FALSE)
script <- sub('^--file=', '', args[grepl('^--file=', args)])
root <- normalizePath(file.path(dirname(script), '..'))
cat('R version:', R.version.string, '\n')
a <- read.csv(file.path(root,'data','tlc-table-1-2.csv'))
s <- a[a$group=='S',]; p <- a[a$group=='P',]
stopifnot(identical(s$week,p$week))
out <- data.frame(week=s$week,S=s$mean,P=p$mean,
                  S_change=s$mean-s$mean[1],P_change=p$mean-p$mean[1])
out$difference <- out$S-out$P
out$change_difference <- out$S_change-out$P_change
cat('\nBook Table 1.2: descriptive contrasts (ug/dL)\n');print(out,row.names=FALSE)
stopifnot(max(abs(out$change_difference-c(0,-11.4,-8.8,-3)))<1e-10)
cat('\nTeaching: two occasions, sigma=5, n=25, rho=0.6\n')
sigma <- 5; n <- 25; rho <- .6
se_mean <- sqrt(sigma^2*(1+rho)/(2*n))
se_change <- sqrt(2*sigma^2*(1-rho)/n)
cat(sprintf('SE grand mean = %.6f; SE mean change = %.6f\n',se_mean,se_change))
cat(sprintf('Assuming independence: %.6f and %.6f\n',sigma/sqrt(2*n),sqrt(2*sigma^2/n)))
cat(sprintf('Covariance = %.2f; design effect = %.2f; mean n_eff = %.2f\n',rho*sigma^2,1+rho,2*n/(1+rho)))
stopifnot(abs(se_change-sqrt(.8))<1e-10)
m <- read.csv(file.path(root,'data','muscatine-table-1-3.csv'),colClasses='character')
m$count <- as.numeric(m$count)
complete <- apply(m[,2:4],1,function(z)all(z!='*'))
cat('\nBook Table 1.3, entry-age 7-9 cohort only\n')
cat('Complete:',sum(m$count[complete]),'Total:',sum(m$count),'Complete percent:',round(100*sum(m$count[complete])/sum(m$count),4),'\n')
cat('\nTeaching: cohorts, body-fat percentage points\n')
baseline <- c(16,18,20,22,24); followup <- baseline+5; cross_sectional_older <- followup-8
cat('Within-person change:',mean(followup-baseline),'; cross-sectional contrast:',mean(cross_sectional_older)-mean(baseline),'\n')
cat('\nTeaching: G x time, b=(26,-.4,.2,-1.5), t=6\n')
b <- c(26,-.4,.2,-1.5);t <- 6
cat('P mean:',b[1]+b[2]*t,'S mean:',b[1]+b[2]*t+b[3]+b[4]*t,'gap:',b[3]+b[4]*t,'\n')
cat('\nTeaching: exposure conversion (same count of 16)\n')
cat('8 weeks:',16/8,'per week; 2 weeks:',16/2,'per week\n')
cat('\nBook Table 1.1 is a 10-child illustration, not the 100-child mean sample.\n')
cat('All assertions passed. No treatment-effect model was fitted.\n')
