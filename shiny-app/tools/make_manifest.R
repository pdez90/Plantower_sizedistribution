# Writes manifest.json, which tells Posit Connect Cloud the R version and the packages the app needs.
# Run from the app folder after a change to the app's files or packages:  Rscript tools/make_manifest.R
stopifnot(file.exists("app.R"))
options(repos = c(CRAN = "https://cloud.r-project.org"))
rsconnect::writeManifest(appDir = ".", appPrimaryDoc = "app.R", appFiles = c("app.R", list.files(c("R", "data", "www"), full.names = TRUE)))
m <- jsonlite::fromJSON("manifest.json", simplifyVector = FALSE)
cat("R", m$platform, "with", length(m$packages), "packages\n")
bad <- Filter(function(p) !identical(p$Source, "CRAN") || is.null(p$Repository), m$packages); if (length(bad)) stop("Not from CRAN: ", paste(names(bad), collapse = ", "))
