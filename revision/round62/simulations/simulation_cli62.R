# Portable paths and a small command-line parser for the revision-62 R drivers.
file_arg <- grep('^--file=', commandArgs(FALSE), value=TRUE)
if (!length(file_arg)) stop('Invoke this entry point with Rscript.', call.=FALSE)
SIM62_HERE <- dirname(normalizePath(gsub('~+~',' ',sub('^--file=', '', file_arg[[1L]]),fixed=TRUE), mustWork=TRUE))
SIM62_WORKSPACE <- normalizePath(file.path(SIM62_HERE, '..', '..'), mustWork=TRUE)
sim62_args <- function(defaults, flags=character()) {
  args <- commandArgs(TRUE); result <- defaults; i <- 1L
  while (i<=length(args)) {
    key <- sub('^--', '', args[[i]])
    if (!startsWith(args[[i]], '--') && 'output' %in% names(defaults)) {
      result$output <- args[[i]]; i <- i+1L; next
    }
    if (key %in% flags) { result[[key]] <- TRUE; i <- i+1L; next }
    if (!key %in% names(defaults) || i==length(args)) stop('Unknown or incomplete option: ', args[[i]], call.=FALSE)
    result[[key]] <- args[[i+1L]]; i <- i+2L
  }
  result
}
sim62_fresh_output <- function(path) {
  if (dir.exists(path) && length(list.files(path, all.files=TRUE, no..=TRUE)))
    stop('Output directory is not empty; choose a fresh --output path: ', path, call.=FALSE)
  dir.create(path, recursive=TRUE, showWarnings=FALSE)
  normalizePath(path, mustWork=TRUE)
}
