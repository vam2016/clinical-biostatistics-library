# Chapter 5 teaching examples; all data are fictional.
# Run with Rscript chapter-05.R. Only base R is required; no files are changed.
options(digits = 7)
cat('R version:', as.character(getRversion()), '\n')
pA <- 20 / 100; pB <- 40 / 100 # undesirable event within the same fixed window
print(c(RR = pA/pB, OR = (pA/(1-pA))/(pB/(1-pB)), ARR = pB-pA, NNT = 1/(pB-pA)))
z <- c(1, 1.5); delta <- 1
base_tail <- pnorm(z, lower.tail = FALSE)
reduced_tail <- pnorm(z + delta, lower.tail = FALSE) # mean changes from 0 to -delta
print(data.frame(z, base_tail, reduced_tail, ratio = reduced_tail/base_tail,
                 reduction = 1-reduced_tail/base_tail))
cat('If the mean shifts UP by 1, ratios are:\n')
print(pnorm(z-delta, lower.tail = FALSE)/base_tail)
T <- 20
print(c(P_zero_Poisson = dpois(0, .1*T),
        Poisson_upper_one95 = -log(.05)/T,
        binomial_upper_one95 = 1-.05^(1/20)))
print(c(Poisson_one_event_lower_two95 = qchisq(.025,2)/(2*T),
        Poisson_one_event_upper_two95 = qchisq(.975,4)/(2*T)))
# A manual Kaplan-Meier product, right-censored data, no competing event.
time <- c(2,4,4,6,8,10); event <- c(1,1,0,1,0,1)
event_time <- sort(unique(time[event == 1]))
y <- vapply(event_time, function(t) sum(time >= t), numeric(1))
d <- vapply(event_time, function(t) sum(time == t & event == 1), numeric(1))
km <- cumprod(1-d/y)
print(data.frame(event_time, risk_set=y, events=d, KM=km))
stopifnot(abs(km[3]-4/9)<1e-10, abs(pA/pB-.5)<1e-10)
cat('Interpretation: rates, fixed-window risks, and KM survival are distinct quantities.\n')
