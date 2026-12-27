# Read the lognormal parameters in Tables S3 to S6 of the Wu and Boor (2021) supplement
# (https://doi.org/10.5194/acp-21-8883-2021) from the text layer of the PDF.
# Run in this folder:  Rscript wu_boor_parse.R
# In : wu_boor_tables_text.txt   (pdftotext -layout -f 15 -l 36 <supplement>.pdf)
# Out: wu_boor_modes.csv   one row per mode; wu_boor_rows.csv   one row per distribution
suppressMessages(library(data.table))
tx <- iconv(readLines("wu_boor_tables_text.txt", warn = FALSE), "UTF-8", "ASCII", sub = "?")
tab <- cumsum(grepl("^\\s*\f?\\s*Table S[3-6]\\. ", tx)) + 2L
row <- grepl("^[\f ]*(AF|CSSA|EA|EU|LA|NAAN|WA)\\s", tx) & tab >= 3
num <- "(--|[0-9.]+(E\\+[0-9]+)?)"
rows <- list(); modes <- list(); bad <- character()
n_exp <- c(`3` = 9L, `4` = 9L + 18L, `5` = 9L + 9L, `6` = 24L)
for (i in which(row)) {
  s <- sub("6-420.", "6-420", trimws(gsub("\f", "", tx[i])), fixed = TRUE); t <- tab[i]
  rg <- gregexpr("(?<![0-9.])[0-9.]+-[0-9]+(\\.[0-9]+)?(?![0-9.])", s, perl = TRUE)[[1]]
  if (rg[1] < 0) { bad <- c(bad, s); next }
  k <- rg[1]; head <- trimws(substr(s, 1, k - 1)); rest <- substr(s, k, nchar(s))
  if (t == 5 && length(rg) == 1) { # optical only: electrical columns are all "--"
    k <- regexpr("--", s)[1]; head <- trimws(substr(s, 1, k - 1)); rest <- substr(s, k, nchar(s)) }
  m <- regexpr("^(\\s*([0-9.]+-[0-9.]+|--|[0-9.]+(E\\+[0-9]+)?)(?=\\s))+", rest, perl = TRUE)
  tok <- strsplit(trimws(regmatches(rest, m)), "\\s+")[[1]]
  ref <- trimws(substr(rest, attr(m, "match.length") + 1, nchar(rest)))
  isr <- grepl("^[0-9.]+-[0-9.]+$", tok)
  if (t == 5 && !isr[1]) tok <- tail(tok, 10)          # keep the optical range and its nine values
  isr <- grepl("^[0-9.]+-[0-9.]+$", tok)
  r <- strsplit(tok[isr], "-"); v <- suppressWarnings(as.numeric(tok[!isr]))
  if (t == 5 && length(r) == 1) { v <- c(rep(NA, 9), v); r <- c(list(c(NA, NA)), r) }
  if (length(v) != n_exp[[as.character(t)]]) { bad <- c(bad, paste(length(v), s)); next }
  h <- strsplit(head, "\\s+")[[1]]; id <- length(rows) + 1L
  loc <- which(h %in% c("NU", "UB", "SUB", "TR", "TR/CC", "CC"))[1]
  if (is.na(loc)) { h <- append(h, NA, 3); loc <- 4 }   # Rotterdam: site type left blank in the table
  rows[[id]] <- data.table(id = id, table = t, region = h[1], country = h[2],
    city = paste(h[3:(loc - 1)], collapse = " "), site = h[loc], descr = paste(h[-(1:loc)], collapse = " "),
    reference = ref, lo1 = as.numeric(r[[1]][1]), hi1 = as.numeric(r[[1]][2]),
    lo2 = if (length(r) > 1) as.numeric(r[[2]][1]) else NA_real_, hi2 = if (length(r) > 1) as.numeric(r[[2]][2]) else NA_real_)
  M <- matrix(v, ncol = 3, byrow = TRUE)
  q <- switch(as.character(t), `3` = rep("N", 3), `4` = rep(c("N", "V", "M"), each = 3),
              `5` = rep(c("N", "M"), each = 3), `6` = rep(c("V", "M"), each = 4))
  modes[[id]] <- data.table(id = id, quantity = q, mode = rowid(q), amount = M[, 1], d_nm = M[, 2], sigma = M[, 3])[!is.na(amount)]
}
rows <- rbindlist(rows); modes <- rbindlist(modes)
fwrite(rows, "wu_boor_rows.csv"); fwrite(modes, "wu_boor_modes.csv")
cat("Distributions read, by table\n"); print(rows[, .(rows = .N, cities = uniqueN(city), studies = uniqueN(reference)), by = table])
cat("Rows not read:", length(bad), "\n"); if (length(bad)) print(substr(bad, 1, 260))
cat("Incomplete modes:", nrow(modes[is.na(d_nm) | is.na(sigma)]), "  sigma <= 1:", nrow(modes[sigma <= 1]), "\n")
