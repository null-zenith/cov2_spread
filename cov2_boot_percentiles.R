library(matrixStats)   # for fast row medians/quantiles


dir_path <- ""


if (grepl("_01$", dir_path)) {
  base   <- sub("_01$", "", dir_path)
  dirs   <- paste0(base, sprintf("_%02d", 1:10))
  dirs   <- dirs[dir.exists(dirs)]
  files  <- unlist(lapply(dirs, function(d)
    list.files(d, pattern = '[0-9]+.tsv', full.names = TRUE)))
} else {
  files <- list.files(dir_path, pattern = '[0-9]+.tsv', full.names = TRUE)
}

read_one <- function(f) {
  as.matrix(read.table(f, row.names = 1, check.names = FALSE, sep = '\t'))
}

mats <- lapply(files, read_one)


all_rn <- unique(unlist(lapply(mats, rownames)))
all_cn <- unique(unlist(lapply(mats, colnames)))

if (!setequal(all_rn, all_cn)) {
  warning("Row and column label sets differ; using union of both.")
  all_rn <- all_cn <- union(all_rn, all_cn)
}
labels <- sort(all_rn)
L <- length(labels)

pad <- function(m) {
  full <- matrix(0, nrow = L, ncol = L, dimnames = list(labels, labels))
  full[rownames(m), colnames(m)] <- m
  full
}
mats <- lapply(mats, pad)
nr <- nc <- L; rn <- cn <- labels


compute_RR <- function(m) {
  s      <- sum(m)
  rs     <- rowSums(m)
  cs     <- colSums(m)
  denom  <- outer(rs, cs)
  RR     <- (m * s) / denom
  RR[!is.finite(RR)] <- NA
  diag(RR) <- 1
  RR
}

RR_list <- lapply(mats, compute_RR)
RR_arr  <- simplify2array(RR_list)         # L x L x B
B <- dim(RR_arr)[3]
cat("stacked", B, "matrices into array", paste(dim(RR_arr), collapse = " x "), "\n")


flat <- matrix(RR_arr, nrow = L * L, ncol = B)


valid <- is.finite(flat) & flat != 0
valid[is.na(valid)] <- FALSE

n_valid   <- rowSums(valid)
n_invalid <- B - n_valid
cell_ok   <- n_invalid <= (B / 2)          # TRUE = keep, FALSE = NA

flat_masked <- flat
flat_masked[!valid] <- NA_real_

med_flat <- rowMedians(flat_masked, na.rm = TRUE)
qs_flat  <- rowQuantiles(flat_masked,
                         probs = c(0.005, 0.025, 0.975, 0.995),
                         na.rm = TRUE)

med_flat[!cell_ok]     <- NA_real_
qs_flat[!cell_ok, ]    <- NA_real_


med_mat <- matrix(med_flat, nrow = L, ncol = L, dimnames = list(labels, labels))
diag(med_mat) <- 1


idx <- which(upper.tri(med_mat, diag = FALSE), arr.ind = TRUE)
flat_idx <- idx[, 1] + (idx[, 2] - 1) * L


compute_boot_p <- function(x_raw, theta0 = 1) {
  ok <- is.finite(x_raw) & x_raw != 0
  if (sum(!ok) > length(x_raw) / 2) return(NA_real_)
  x <- x_raw[ok]
  n <- length(x)
  if (n == 0) return(NA_real_)
  p_left  <- (sum(x <= theta0) + 1) / (n + 1)
  p_right <- (sum(x >= theta0) + 1) / (n + 1)
  min(1, 2 * min(p_left, p_right))
}

boot_p <- vapply(flat_idx, function(k) compute_boot_p(flat[k, ]), numeric(1))

long <- data.frame(
  name       = paste(labels[idx[, 1]], labels[idx[, 2]], sep = "|"),
  median     = med_flat[flat_idx],
  low.95.CI  = qs_flat[flat_idx, 2],
  high.95.CI = qs_flat[flat_idx, 3],
  low.99.CI  = qs_flat[flat_idx, 1],
  high.99.CI = qs_flat[flat_idx, 4],
  p_value    = boot_p,
  n_valid    = n_valid[flat_idx],
  check.names = FALSE
)


long$p_BH <- p.adjust(long$p_value, method = "BH")

sig99 <- long$p_BH < 0.01
sig95 <- long$p_BH < 0.05

long$signif <- ifelse(sig99, "**", ifelse(sig95, "*", ""))

write.table(long, paste0(dir_path, "/RR_summary_long_VALID.tsv"),
            row.names = FALSE, sep = '\t', quote = FALSE)

cat("done:", nrow(long), "cell pairs written\n")
table(long$signif, useNA = "ifany")


make_symmetric_median_matrix <- function(long, sep = "|", diag_val = 1, log.output = TRUE) {
  parts <- strsplit(long$name, sep, fixed = TRUE)
  labs  <- sort(unique(c(vapply(parts, `[`, "", 1),
                         vapply(parts, `[`, "", 2))))
  n <- length(labs)
  M <- matrix(NA_real_, n, n, dimnames = list(labs, labs))
  ri <- match(vapply(parts, `[`, "", 1), labs)
  ci <- match(vapply(parts, `[`, "", 2), labs)
  M[cbind(ri, ci)] <- long$median
  M[lower.tri(M)]  <- t(M)[lower.tri(M)]
  diag(M) <- diag_val
  if (log.output) log(M) else M
}

med_mat_from_long <- make_symmetric_median_matrix(long, log.output = TRUE)
write.table(med_mat_from_long, paste0(dir_path, "/RR_median_matrix_from_long_LOG_VALID.tsv"),
            sep = '\t', quote = FALSE)

med_mat_from_long <- make_symmetric_median_matrix(long, log.output = FALSE)
write.table(med_mat_from_long, paste0(dir_path, "/RR_median_matrix_from_long_VALID.tsv"),
            sep = '\t', quote = FALSE)



