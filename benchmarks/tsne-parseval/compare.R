# Launch fresh processes so each fit uses its own installed native library.
dir <- "benchmarks/tsne-parseval"
libs <- Sys.getenv(c(gather = "GATHER_LIB", parseval = "PARSEVAL_LIB"))
names(libs) <- c("gather", "parseval")
stopifnot(all(dir.exists(libs)))
Sys.setenv(
  OPENBLAS_NUM_THREADS = 1,
  VECLIB_MAXIMUM_THREADS = 1,
  OMP_NUM_THREADS = 1
)
run <- function(script, dataset, variant, ...) {
  paths <- unique(c(libs[[variant]], .libPaths()))
  Sys.setenv(R_LIBS = paste(paths, collapse = .Platform$path.sep))
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("--vanilla", file.path(dir, script), dataset, variant, ...)
  )
  if (status != 0L) stop(script, " failed for ", dataset, " / ", variant)
}
datasets <- c("mnist", "fashion")
variants <- names(libs)
for (dataset in datasets) {
  for (variant in variants) {
    run("check.R", dataset, variant)
  }
}
for (pair in 1:4) {
  order <- if (pair %% 2L) datasets else rev(datasets)
  for (dataset in order) {
    first_gather <- (pair %% 2L == 1L) == (dataset == "mnist")
    for (variant in if (first_gather) variants else rev(variants)) {
      run("fit.R", dataset, variant, pair)
    }
  }
}
rows <- function(pattern) {
  files <- list.files(
    file.path(dir, "cache"),
    pattern,
    recursive = TRUE,
    full.names = TRUE
  )
  do.call(rbind, lapply(files, read.csv))
}
write.csv(
  rows("^(gather|parseval)-[1-4]\\.csv$"),
  file.path(dir, "timings.csv"),
  row.names = FALSE
)
write.csv(
  rows("^agreement\\.csv$"),
  file.path(dir, "agreement.csv"),
  row.names = FALSE
)
