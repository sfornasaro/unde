# Synthetic data with 3 well-separated sources (known truth).
make_synthetic <- function(m = 150, seed = 10) {
  set.seed(seed)
  n <- 10
  H <- rbind(c(5, 3, 1, .2, .1, .05, .5, .02, .01, .3),
             c(.1, .2, 4, 2, 1, .1, .05, .3, .02, .01),
             c(.05, .1, .1, .2, .5, 3, 2, 1, .4, .2))
  W <- matrix(stats::rlnorm(m * 3, 0, .6), m, 3)
  X <- W %*% H
  U <- 0.05 * X + 0.02
  V <- pmax(X + matrix(stats::rnorm(length(X)), m) * U * 0.5, 1e-4)
  dimnames(V) <- dimnames(U) <- list(NULL, paste0("S", 1:n))
  list(V = V, U = U, W = W, H = H)
}
