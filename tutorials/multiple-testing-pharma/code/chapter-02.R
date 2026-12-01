# ============================================================
# Chapter 2 reproduction
# Multiple Testing Problems in Pharmaceutical Statistics
# R 4.6.0; base R + mvtnorm (multcomp not installed)
# ============================================================

## ---------- 0. Data from Table 2.1 (printed p. 51) ----------
# Raw one-sided p-values for D1-D4 vs placebo, three scenarios.
raw <- list(
  S1 = c(D1 = 0.0228, D2 = 0.0152, D3 = 0.0071, D4 = 0.0043),
  S2 = c(D1 = 0.0364, D2 = 0.0297, D3 = 0.0088, D4 = 0.0070),
  S3 = c(D1 = 0.0162, D2 = 0.0105, D3 = 0.0055, D4 = 0.0329)
)
# Mean differences and standard errors from Table 2.1.
theta <- list(
  S1 = c(D1 = 2.90, D2 = 3.14, D3 = 3.56, D4 = 3.81),
  S2 = c(D1 = 2.60, D2 = 2.73, D3 = 3.45, D4 = 3.57),
  S3 = c(D1 = 3.10, D2 = 3.35, D3 = 3.69, D4 = 2.67)
)
# The printed SE is 1.44/1.45; t and p imply 1.445 in Scenario 1.
se <- list(S1 = rep(1.445, 4), S2 = rep(1.45, 4), S3 = rep(1.45, 4))

## ---------- 1. Table 2.2: adjusted p-values ----------
fixed_seq <- function(p, ord) {
  q <- p[ord]
  adj <- cummax(q)
  out <- numeric(length(p)); names(out) <- names(p)
  out[ord] <- adj
  out
}

# Fallback, equal weights, testing order `ord`.  Returns adjusted p-values
# by finding, for each hypothesis, the smallest alpha at which it is rejected.
fallback_adj <- function(p, ord, alpha_grid = NULL) {
  m <- length(p)
  reject_at <- function(a) {
    rej <- logical(m); prev <- NA_real_
    for (k in seq_len(m)) {
      j <- ord[k]
      thr <- if (k == 1L) a / m else if (rej[k - 1L]) prev + a / m else a / m
      rej[k] <- p[j] <= thr
      prev <- thr
    }
    rej
  }
  out <- numeric(m); names(out) <- names(p)
  for (i in seq_len(m)) {
    f <- function(a) as.numeric(reject_at(a)[which(ord == names(p)[i])])
    lo <- 0; hi <- 1
    if (f(hi) < 1) { out[i] <- 1; next }
    for (b in 1:70) {
      mid <- (lo + hi) / 2
      if (f(mid) >= 1) hi <- mid else lo <- mid
    }
    out[i] <- hi
  }
  out
}

book_tab2.2 <- list(
  S1 = rbind(
    Bonferroni = c(0.0912, 0.0608, 0.0284, 0.0172),
    Holm       = c(0.0304, 0.0304, 0.0213, 0.0172),
    Fixed      = c(0.0228, 0.0152, 0.0071, 0.0043),
    Fallback   = c(0.0228, 0.0203, 0.0172, 0.0172),
    Hommel     = c(0.0228, 0.0228, 0.0213, 0.0142),
    Hochberg   = c(0.0228, 0.0228, 0.0213, 0.0172)),
  S2 = rbind(
    Bonferroni = c(0.1456, 0.1188, 0.0352, 0.0280),
    Holm       = c(0.0594, 0.0594, 0.0280, 0.0280),
    Fixed      = c(0.0364, 0.0297, 0.0088, 0.0070),
    Fallback   = c(0.0396, 0.0396, 0.0280, 0.0280),
    Hommel     = c(0.0364, 0.0364, 0.0264, 0.0210),
    Hochberg   = c(0.0364, 0.0364, 0.0264, 0.0264)),
  S3 = rbind(
    Bonferroni = c(0.0648, 0.0420, 0.0220, 0.1316),
    Holm       = c(0.0324, 0.0315, 0.0220, 0.0329),
    Fixed      = c(0.0329, 0.0329, 0.0329, 0.0329),
    Fallback   = c(0.0220, 0.0220, 0.0220, 0.1316),
    Hommel     = c(0.0324, 0.0243, 0.0210, 0.0329),
    Hochberg   = c(0.0324, 0.0315, 0.0220, 0.0329))
)

cat("=== Table 2.2: adjusted p-values (D1-D4) ===\n")
for (s in names(raw)) {
  p <- raw[[s]]
  tab <- rbind(
    Bonferroni = p.adjust(p, "bonferroni"),
    Holm       = p.adjust(p, "holm"),
    Fixed      = fixed_seq(p, c("D4", "D3", "D2", "D1")),
    Fallback   = fallback_adj(p, c("D4", "D3", "D2", "D1")),
    Hommel     = p.adjust(p, "hommel"),
    Hochberg   = p.adjust(p, "hochberg"))
  cat("\n", s, "\n", sep = "")
  print(round(tab, 4))
  cat("max |computed - book| =",
      format(max(abs(tab - book_tab2.2[[s]])), digits = 3), "\n")
}

## ---------- 2. Table 2.3: simultaneous lower limits, Scenario 1 ----------
# General fallback lower limits (Strassburger and Bretz, 2008).
fallback_limits <- function(theta, se, p, ord, alpha = 0.025) {
  m <- length(theta)
  # Reorder to testing order 1..m.
  th <- theta[ord]; ss <- se[ord]; pp <- p[ord]
  rej <- fallback_adj(p, ord) <= alpha
  R <- which(rej); A <- which(!rej)
  # Map original names to testing-order positions.
  out <- numeric(m); names(out) <- names(theta)
  if (length(R) == m) {
    out[] <- pmax(0, theta - qnorm(1 - alpha / m) * se)
    return(out)
  }
  if (length(A) > 0) {
    for (i in A) {
      J <- A
      ell <- max(c(0, J[J < i]))
      a_i <- alpha * (i - ell) / m
      out[ord[i]] <- th[i] - qnorm(1 - a_i) * ss[i]
    }
  }
  if (length(R) > 0) {
    subsets <- function(x) {
      if (length(x) == 0) return(list(integer(0)))
      unlist(lapply(0:(2^length(x) - 1), function(k) list(x[as.logical(intToBits(k)[seq_along(x)])])), recursive = FALSE)
    }
    for (i in R) {
      vals <- numeric(0)
      for (J in subsets(A)) {
        if (length(J) == 0) {
          astar <- alpha / m
        } else {
          aJ <- sapply(J, function(j) {
            ell <- max(c(0, J[J < j]))
            alpha * (j - ell) / m
          })
          astar <- (alpha - sum(aJ)) / (m - length(J))
        }
        vals <- c(vals, max(0, th[i] - qnorm(1 - astar) * ss[i]))
      }
      out[ord[i]] <- min(vals)
    }
  }
  out
}

holm_limits <- function(theta, se, p, alpha = 0.025) {
  m <- length(theta); rej <- p.adjust(p, "holm") <= alpha
  r <- sum(rej); out <- numeric(m); names(out) <- names(theta)
  if (r == m) return(pmax(0, theta - qnorm(1 - alpha / m) * se))
  out[rej] <- 0
  out[!rej] <- theta[!rej] - qnorm(1 - alpha / (m - r)) * se[!rej]
  out
}

fixed_limits <- function(theta, se, p, ord, alpha = 0.025) {
  m <- length(theta); adj <- fixed_seq(p, ord); rej <- adj <= alpha
  r <- sum(rej); out <- numeric(m); names(out) <- names(theta)
  if (r == m) return(rep(min(theta - qnorm(1 - alpha) * se), m))
  out[rej] <- 0
  first_ret <- ord[which(!rej[ord])[1]]
  out[first_ret] <- theta[first_ret] - qnorm(1 - alpha) * se[first_ret]
  out[!rej & names(out) != first_ret] <- NA_real_
  out
}

cat("\n=== Table 2.3: one-sided 97.5% simultaneous lower limits, Scenario 1 ===\n")
p1 <- raw$S1; th1 <- theta$S1; se1 <- se$S1
tab2.3 <- rbind(
  Bonferroni = th1 - qnorm(1 - 0.025 / 4) * se1,
  Holm       = holm_limits(th1, se1, p1),
  Fixed      = fixed_limits(th1, se1, p1, c("D4", "D3", "D2", "D1")),
  Fallback   = fallback_limits(th1, se1, p1, c("D4", "D3", "D2", "D1"))
)
print(round(tab2.3, 2))
cat("Book Table 2.3:\n")
print(book_tab2.3 <- rbind(
  Bonferroni = c(-0.71, -0.47, -0.05, 0.20),
  Holm       = c(-0.34, -0.10, 0.00, 0.00),
  Fixed      = c(0.07, 0.07, 0.07, 0.07),
  Fallback   = c(0.00, 0.00, 0.00, 0.20)))

## ---------- 3. Tables 2.4-2.5: Dunnett procedures ----------
library(mvtnorm)
set.seed(20261102)
GB <- GenzBretz(maxpts = 2e6, abseps = 1e-9, releps = 1e-9)
dunnett_p <- function(t, m, nu, rho = 0.5) {
  if (m == 1L) return(1 - pt(t, nu))
  R <- matrix(rho, m, m); diag(R) <- 1
  1 - pmvt(lower = rep(-Inf, m), upper = rep(t, m), df = nu, corr = R, algorithm = GB)
}
dunnett_crit <- function(m, nu, alpha = 0.025, rho = 0.5) {
  if (m == 1L) return(qt(1 - alpha, nu))
  R <- matrix(rho, m, m); diag(R) <- 1
  f <- function(x) pmvt(lower = rep(-Inf, m), upper = rep(x, m), df = nu, corr = R, algorithm = GB) - (1 - alpha)
  uniroot(f, c(0, 10), tol = 1e-9)$root
}
# Use exact t implied by the printed p-values; this removes rounding of t.
tvals <- lapply(raw, function(p) qt(1 - p, df = 380))
dunnett_single <- function(t, m = 4, nu = 380) sapply(t, dunnett_p, m = m, nu = nu)
dunnett_stepdown <- function(t, m = 4, nu = 380) {
  o <- order(t, decreasing = TRUE); ts <- t[o]
  adj <- numeric(m); prev <- 0
  for (i in seq_len(m)) {
    g <- dunnett_p(ts[i], m - i + 1, nu)
    prev <- max(prev, g); adj[i] <- prev
  }
  out <- numeric(m); out[o] <- adj; out
}
cat("\n=== Table 2.4: single-step and step-down Dunnett adjusted p-values ===\n")
for (s in names(tvals)) {
  cat("\n", s, "\n", sep = "")
  print(round(rbind(Single = dunnett_single(tvals[[s]]),
                    StepDown = dunnett_stepdown(tvals[[s]])), 4))
}
cat("\nDunnett critical values, nu = 380, alpha = 0.025:\n")
for (m in 4:1) cat("u(", m, ") = ", sprintf("%.4f", dunnett_crit(m, 380)), "\n", sep = "")

cat("\n=== Table 2.5: Dunnett simultaneous lower limits, Scenario 1 ===\n")
u4 <- dunnett_crit(4, 380); u2 <- dunnett_crit(2, 380)
sing <- th1 - u4 * se1
step <- c(th1[1] - u2 * se1[1], th1[2] - u2 * se1[2], 0, 0)
print(round(rbind(Single = sing, StepDown = step), 2))
cat("Book Table 2.5:\n")
print(rbind(Single = c(-0.64, -0.40, 0.02, 0.27),
            StepDown = c(-0.31, -0.07, 0.00, 0.00)))

## ---------- 4. Tables 2.7-2.8: Holm columns from printed p-values ----------
cat("\n=== Table 2.7: Holm adjusted p-values (m = 4) ===\n")
p27 <- c(Y1 = 0.0060, Y2 = 0.0071, Y3 = 0.0993, Y4 = 0.0095)
print(round(p.adjust(p27, "holm"), 4))
cat("Book Holm column: 0.0242 0.0242 0.0993 0.0242\n")

cat("\n=== Table 2.8: Holm adjusted p-values (m = 28) ===\n")
p28 <- c(AE1 = 0.0008, AE8 = 0.0293, AE6 = 0.0601, AE5 = 0.2213, AE10 = 0.2484)
print(round(p.adjust(p28, "holm", n = 28), 4))
cat("Book Holm column: 0.0210 0.7912 1.0000 1.0000 1.0000\n")

cat("\nNote: Tables 2.6-2.8 bootstrap/permutation columns require patient-level data;\n")
cat("they are not reconstructed here.  The Holm columns are exact functions of the\n")
cat("printed raw p-values, up to rounding of those p-values.\n")
