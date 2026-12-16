.gls_mean <- function(x, sigma, design) {
  U <- chol(sigma)
  y <- backsolve(U, design, transpose = TRUE)
  z <- backsolve(U, x, transpose = TRUE)
  S <- chol2inv(chol(crossprod(y)))

  list(mu = as.numeric(S %*% crossprod(y, z)), sigma = S)
}

.chisq <- function(r, sigma, df) {
  eig <- eigen(sigma, symmetric = TRUE)
  y <- crossprod(eig$vectors[, 1:df, drop = FALSE], r)
  chisq <- sum(y^2 / eig$values[1:df])
  list(
    red_chisq = chisq / df,
    p_val = stats::pchisq(chisq, df, lower.tail = FALSE)
  )
}

.nkp_decomp <- function(sigma, m, n) {
  A_names <- purrr::map(dimnames(sigma), unique)
  B_names <- purrr::map_chr(seq_len(n), \(num) paste0("Repl", num))

  # Filtering sigma in the case of unequal sample sizes.
  if (!all(dim(sigma) == rep(m * n, 2))) {
    subsets <- purrr::map(A_names[[1]], \(samp) {
      which(rownames(sigma) == samp)[1:n]
    }) %>%
      purrr::list_c()
    sigma <- sigma[subsets, subsets]
  }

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
