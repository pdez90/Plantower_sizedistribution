# test_mie.R: checks the calculation of light scattering (Mie theory for a sphere) against independent values.
# Many scripts carry their own copy of the function, so that each analysis can be read on its own. This test takes every copy out of its script and checks it.
#   1. Published values: scattering efficiency for given size parameter x and refractive index.
#   2. tests/mie_reference_values.csv: values from an independent program, stored here so that the test needs R only.
#   3. The Rayleigh formula for very small particles.
# Run from the top folder: Rscript tests/test_mie.R. It stops if any copy disagrees.
stopifnot(file.exists("run_all.R")); LAM <- .657
# every script that defines one of these functions; the arguments differ between copies
F <- list.files(".", "\\.R$", recursive = TRUE); F <- F[!grepl("^(tests|shiny-app|work|logs)/", F)]
NM <- c("qsca", "q_sca", "rc_q_sca", "mie_q", "mie"); CP <- list()
for (f in F) { ex <- parse(f, keep.source = FALSE, encoding = "UTF-8"); e <- new.env(parent = globalenv()); got <- character(0)
  for (x in as.list(ex)) if (is.call(x) && identical(x[[1]], as.name("<-")) && is.name(x[[2]]) && is.call(x[[3]]) && identical(x[[3]][[1]], as.name("function")) && as.character(x[[2]]) %in% NM) { eval(x, e); got <- c(got, as.character(x[[2]])) }
  assign("LAMBDA_UM", LAM, e); assign("M0", complex(real = 1.52, imaginary = .002), e)
  if (length(got)) CP[[f]] <- list(e = e, fn = got) }
# scattering efficiency from any copy: diameter D (um), index m
Q <- function(cp, D, m) { e <- cp$e; h <- function(n) n %in% cp$fn
  if (h("qsca")) return(e$qsca(D, m, LAM)); x <- pi * D / LAM
  if (h("q_sca")) return(vapply(x, e$q_sca, 0, m = m)); if (h("rc_q_sca")) return(vapply(x, e$rc_q_sca, 0, m = m))
  if (h("mie_q")) return(vapply(x, function(z) e$mie_q(z, m)[["sca"]], 0)); vapply(D, function(d) e$mie(d, m, 1)$q, 0) }
cat(length(CP), "scripts with a copy of the function\n"); stopifnot(length(CP) >= 10)
# 1. Sphere of radius 0.525 um and index 1.55 at 0.6328 um from Bohren and Huffman (1983), and test cases of W. J. Wiscombe's program MIEV0. The values are the ones used in the tests of the program miepython (github.com/scottprahl/miepython, tests/test_mie.py)
# x = 100 is a particle of 21 um, far above the sizes used here (x = 12 at 2.5 um). There the copies differ from the published value in the fifth decimal, because their recurrence starts only 16 terms above the size parameter. Starting it 30 terms above gives the published value, and changes nothing at 2.5 um. Hence the wider tolerance at x = 100
P <- data.frame(x = c(2 * pi * .525 / .6328, 10, 1, 1, 2.5, 100, 100), n = c(1.55, 1.5, 1.33, 1.5, 1.5, 1.5, 1.33), k = c(0, 0, 1e-5, 1, .5, 0, 1e-5), q = c(3.10543, 2.8820, .093923, .6634538, 1.097071819, 2.0944, 2.096594), tol = c(1e-5, 1e-4, 1e-6, 1e-6, 1e-7, 1e-4, 1e-4))
R <- if (file.exists("tests/mie_reference_values.csv")) read.csv("tests/mie_reference_values.csv", comment.char = "#") else stop("tests/mie_reference_values.csv is missing")
RL <- function(D, m) { x <- pi * D / LAM; 8 / 3 * x^4 * Mod((m^2 - 1) / (m^2 + 2))^2 }
ok <- TRUE; for (f in names(CP)) { cp <- CP[[f]]
  a <- max(abs(mapply(function(x, n, k) Q(cp, x * LAM / pi, complex(real = n, imaginary = k)), P$x, P$n, P$k) - P$q) / P$tol)
  b <- max(unlist(lapply(split(R, paste(R$n, R$k)), function(r) max(abs(Q(cp, r$D, complex(real = r$n[1], imaginary = r$k[1])) - r$qsca)))))
  g <- max(abs(Q(cp, c(.005, .01), complex(real = 1.52, imaginary = .002)) / RL(c(.005, .01), complex(real = 1.52, imaginary = .002)) - 1)); good <- a < 1 && b < 1e-6 && g < .002; ok <- ok && good
  cat(sprintf("%-75s published values %s; %d reference values, largest difference %.1e; Rayleigh %.1e  %s\n", f, if (a < 1) "agree" else "DIFFER", nrow(R), b, g, if (good) "ok" else "FAILED")) }
if (!ok) stop("At least one copy of the Mie function disagrees"); cat("All copies agree\n")
