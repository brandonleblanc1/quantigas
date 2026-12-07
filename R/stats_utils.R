.gls_mean <- function(x, sigma) {
  ones <- rep(1, length(x))
  sigma_inv <- MASS::ginv(sigma)
  denom <- as.numeric(t(ones) %*% sigma_inv %*% ones)
  w <- sigma_inv %*% ones / denom

  tibble::tibble_row(mu = as.numeric(t(w) %*% x), se = sqrt(1 / denom))
}

.nkp_decomp <- function(sigma, m, n) {
  # Filtering sigma in the case of unequal sample sizes.
  if (!all(dim(sigma) == rep(m * n, 2))) {
    subsets <- split(seq_len(nrow(sigma)), rownames(sigma))
    remove <- purrr::map(subsets, \(sub) {
      setdiff(sub, sub[1:n])
    }) %>%
      purrr::list_c()
    sigma <- sigma[-remove, -remove]
  }

  A_names <- purrr::map(dimnames(sigma), unique)
  B_names <- purrr::map_chr(seq_len(n), \(num) paste0("Rep", num))

  # Reshaping `sigma` to match expected dimensions of the Kronecker Product and
  # permuting the dimensions for SVD.
  dim(sigma) <- rep(c(n, m), 2)
  R <- `dim<-`(aperm(sigma, c(2, 4, 1, 3)), c(m^2, n^2))

  # Computing the rank-1 SVD.
  s <- svd(R, 1, 1)
  sigma1 <- s$d[1]

  A <- matrix(sqrt(sigma1) * s$u[, 1], nrow = m, dimnames = A_names)
  B <- matrix(
    sqrt(sigma1) * s$v[, 1],
    nrow = n,
    dimnames = list(B_names, B_names)
  )

  # Ensuring positive semi-definite results.
  if (sum(diag(A)) < 0) {
    A <- -A
    B <- -B
  }

  # Symmetrizing for floating point errors.
  A <- (A + t(A)) / 2
  B <- (B + t(B)) / 2

  # Scaling by average variance of `B`. `A` then represents the
  # average variance/covariance observed for a single replicate of each
  # sample, and `B` represents the average relative variance between replicates
  # (like a correlation matrix).
  scale_fct <- mean(diag(B))
  A <- A * scale_fct
  B <- B / scale_fct

  list(A = A, B = B, r_sq = sigma1^2 / sum(s$d^2), n_eff = 1 / mean(B))
}
