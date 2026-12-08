library(haven)
library(data.table)

# make names from vector _ instead of . and tolower
tonames <- function(names, blank_char = "_") {
  gsub(
    ".",
    blank_char,
    tolower(
      make.names(
        stringi::stri_trans_general(
          tolower(names),
          "latin-ascii"
        ),
        unique = T
      )
    ),
    fixed = T
  )
}

mynames <- function(names) {
  gsub(" +", "_", trimws(tonames(names, " ")))
}

nnames <- function(data_frame) noquote(as.matrix(names(data_frame)))

sav2rdat <- function(
  data_file,
  data_set_name,
  dir_name = NULL,
  data_set_file_name = data_set_name,
  to_factor = TRUE,
  ...
) {
  cat("Reading source", "\n")
  data_set <- read_spss(data_file)
  setnames(data_set, tonames(names(data_set)))
  # varlabs
  cat("Creating varlabs vector", "\n")
  data_set.varlabs <- unlist(sapply(data_set, function(x) attr(x, "label")))
  # vallabs
  cat("Creating vallabs list", "\n")
  n <- ncol(data_set) # number of columns in data_set
  data_set.vallabs <- purrr::map(1:n, function(x) attr(data_set[[x]], "labels"))
  names(data_set.vallabs) <- names(data_set)
  # factors
  if (to_factor) {
    cat("Creating factors", "\n")
    data_set <- as_factor(data_set, "both", ordered = T)
  }
  # To data.table
  cat("To data.table", "\n")
  data_set <- data.table(data_set)
  # New object names
  cat("Creating new objects", "\n")
  assign(data_set_name, data_set, envir = .GlobalEnv)
  assign(
    paste0(data_set_name, "_varlabs"),
    data_set.varlabs,
    envir = .GlobalEnv
  )
  assign(
    paste0(data_set_name, "_vallabs"),
    data_set.vallabs,
    envir = .GlobalEnv
  )
  # Saving RData
  cat("Saving dataset", "\n")
  save(
    list = c(
      data_set_name,
      paste0(data_set_name, "_varlabs"),
      paste0(data_set_name, "_vallabs")
    ),
    file = paste0(dir_name, data_set_file_name, ".RData")
  )
}
