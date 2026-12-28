# size_helpers.R: functions copied from R_analysis/jpl_bias_analysis.R (JPL), so results are comparable
LAMBDA <- 0.657; REF_INDEX <- complex(real = 1.52, imaginary = 0.002); N_BOOT <- 1000
r2 <- function(data, y, xs) {
  d <- as.data.frame(data)[, c(y, xs)]
  d <- d[complete.cases(d), ]
  summary(lm(reformulate(xs, y), data = d))$r.squared
}
R2_LEFT_OUT <- new.env(); R2_LEFT_OUT$n <- R2_LEFT_OUT$of <- 0   # resamples left out, and all resamples
r2_ci <- function(data, y, x, B = N_BOOT) {
  d <- data.table(x = data[[x]], y = data[[y]], w = data$week)[is.finite(x) & is.finite(y)]
  s <- as.matrix(d[, .(n = .N, sx = sum(x), sy = sum(y), sxx = sum(x^2),
                       syy = sum(y^2), sxy = sum(x * y)), by = w][, -1])
  from_sums <- function(m) {
    (m[6] - m[2] * m[3] / m[1])^2 / ((m[4] - m[2]^2 / m[1]) * (m[5] - m[3]^2 / m[1]))
  }
  boot <- replicate(B, from_sums(colSums(s[sample(nrow(s), replace = TRUE), , drop = FALSE])))
  # a resample of a station with very few weeks can have no spread, so it has no R2: it is left out and counted
  bad <- sum(is.na(boot)); R2_LEFT_OUT$n <- R2_LEFT_OUT$n + bad; R2_LEFT_OUT$of <- R2_LEFT_OUT$of + B
  if (bad) cat("Resamples without an R2, left out:", bad, "of", B, "|", y, "on", x, "|", nrow(s), "weeks\n")
  q <- quantile(boot, c(.025, .975), names = FALSE, na.rm = TRUE)
  data.table(n = nrow(d), R2 = from_sums(colSums(s)), lo = q[1], hi = q[2],
             slope_sign = sign(cor(d$x, d$y)))
}
sauter <- function(n, d) as.vector(n %*% d^3) / as.vector(n %*% d^2)
q_sca <- function(x, m) {
  n_max <- as.integer(x + 4 * x^(1/3) + 2)
  mx <- m * x
  n_down <- as.integer(max(n_max, Mod(mx)) + 16)
  D <- complex(n_down + 1)                      # D[n + 1] is the log derivative at order n
  for (n in n_down:1) D[n] <- n / mx - 1 / (D[n + 1] + n / mx)
  p0 <- cos(x); p1 <- sin(x); c0 <- -sin(x); c1 <- cos(x)
  s <- 0
  for (n in seq_len(n_max)) {
    p  <- (2 * n - 1) * p1 / x - p0
    cc <- (2 * n - 1) * c1 / x - c0
    xi  <- complex(real = p,  imaginary = -cc)
    xi1 <- complex(real = p1, imaginary = -c1)
    ta <- D[n + 1] / m + n / x
    tb <- D[n + 1] * m + n / x
    a <- (ta * p - p1) / (ta * xi - xi1)
    b <- (tb * p - p1) / (tb * xi - xi1)
    s <- s + (2 * n + 1) * (Mod(a)^2 + Mod(b)^2)
    p0 <- p1; p1 <- p; c0 <- c1; c1 <- cc
  }
  2 * s / x^2
}
stopifnot(abs(q_sca(10, 1.5 + 0i) - 2.882) < 0.001)  # published test value
sizing_eff <- function(d) pmin(1, exp(-3.22 * log10(d / 0.30)))
detect_eff <- function(d) 1 / (1 + (d / 0.30)^(-log(99) / log(1.5)))
scatter <- function(d) q_sca(pi * d / LAMBDA, REF_INDEX) * pi / 4 * d^2
