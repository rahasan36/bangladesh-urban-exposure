# Mapping hidden urban exposure around Bangladesh's protected areas and species habitats
# Dr. Rakibul Ahasan

options(repos = "https://cloud.r-project.org", pkgType = "binary", install.packages.compile.from.source = "never")
lib <- Sys.getenv("R_LIBS_USER"); dir.create(lib, recursive = TRUE, showWarnings = FALSE); .libPaths(c(lib, .libPaths()))
alg <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "maxent.jar"
need <- c("terra", "ENMeval", "maxnet", "glmnet", "predicts", "rJava")
miss <- need[!need %in% rownames(installed.packages())]
if (length(miss)) install.packages(unique(c("Rcpp", miss)), lib = lib, type = "binary")
ok <- if (alg != "maxent.jar") TRUE else tryCatch({ library(rJava); .jinit(); TRUE }, error = function(e) { cat("R reported:", conditionMessage(e), "\n"); cat("JAVA_HOME =", Sys.getenv("JAVA_HOME"), "\n"); FALSE })
if (!ok) { cat("\nJava was not found by R. Install 64-bit Java (for example Eclipse Temurin JDK 21), then run this file again.\n"); quit(status = 1) }
bad <- need[!sapply(need, requireNamespace, quietly = TRUE)]
if (alg != "maxent.jar") bad <- setdiff(bad, "rJava")
if (length(bad)) { cat("\nThese R packages did not install:", paste(bad, collapse = ", "), "\nLibrary paths:", paste(.libPaths(), collapse = "; "), "\n"); quit(status = 1) }
cat("Packages", if (alg == "maxent.jar") "and Java", "ready\n")
