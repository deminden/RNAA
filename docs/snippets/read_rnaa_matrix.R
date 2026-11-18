library(hdf5r)

rnaa_labels <- function(f, name) {
  offsets <- f[[paste0(name, "_offsets")]][]
  data <- f[[paste0(name, "_bytes")]][]
  vapply(seq_len(length(offsets) - 1), function(i) {
    if (offsets[i + 1] == offsets[i]) return("")
    rawToChar(as.raw(data[(offsets[i] + 1):offsets[i + 1]]))
  }, character(1))
}

# Return an RNAA native matrix as a genes x samples matrix (row-major on disk).
read_rnaa_matrix <- function(path) {
  f <- H5File$new(path, mode = "r")
  on.exit(f$close_all())
  dims <- as.numeric(f[["dimensions"]][])
  values <- matrix(f[["values"]][], nrow = dims[1], ncol = dims[2], byrow = TRUE)
  dimnames(values) <- list(rnaa_labels(f, "rows"), rnaa_labels(f, "columns"))
  if (f[["annotations"]][] == 1) {
    attr(values, "symbol") <- rnaa_labels(f, "symbols")
    attr(values, "biotype") <- rnaa_labels(f, "biotypes")
  }
  values
}
