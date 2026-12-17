# Run from the project root. Keep restricted inputs on approved storage.
mev_data <- function(...) {
  root <- Sys.getenv("MEVOTYPE_DATA_ROOT")
  if (!nzchar(root)) root <- "data"
  root <- path.expand(root)
  if (!dir.exists(root)) {
    stop("Set MEVOTYPE_DATA_ROOT to the authorised input directory or provide data/.")
  }
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  if (!length(list(...))) return(root)
  file.path(root, ...)
}

read_exclusion <- function() {
  path <- mev_data("excluded_patient.txt")
  if (!file.exists(path)) stop("The private exclusion file is required for this figure.")
  ids <- trimws(readLines(path, warn = FALSE))
  if (length(ids) != 1L || !nzchar(ids)) stop("Expected one exclusion ID.")
  ids
}

# Never assign a negative outcome simply because a record is absent.
read_outcomes <- function(ids) {
  path <- mev_data("cfDNA", "outcomes.tsv")
  if (!file.exists(path)) stop("The private cfDNA outcomes table is required.")
  tab <- read.delim(path, colClasses = "character", check.names = FALSE,
                    quote = "", comment.char = "")
  if (!identical(names(tab), c("sampleID", "relapse")) ||
      anyNA(tab) || any(!nzchar(trimws(tab$sampleID))) || anyDuplicated(tab$sampleID) ||
      any(!tab$relapse %in% c("relapse", "no relapse"))) {
    stop("Invalid cfDNA outcomes table. Check the columns, unique IDs and labels.")
  }
  index <- match(as.character(ids), tab$sampleID)
  if (anyNA(index)) stop("Missing cfDNA outcome. Check the private sample mapping.")
  tab$relapse[index]
}
