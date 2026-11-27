## Verificações independentes: cada teste compara o pacote com uma conta
## feita por outro caminho (soma bruta sobre os índices completos de theta,
## diferenças finitas, otimizador diferente). Ver o Apêndice C e as
## Proposições 2 e 3 do artigo.

.setup <- function() {
  set.seed(7)
  n <- 40
  X <- cbind(1, runif(n), rnorm(n))
  th <- c(1, 2, -1, 1.3, 2.5)
  y <- drop(X %*% th[1:3]) + rsnorm(n, 0, th[4], th[5])
  list(X = X, y = y, th = th, n = n, p = 3L, P = 5L)
}

.J <- function(X, i) {
  p <- ncol(X)
  rbind(c(X[i, ], 0, 0), c(rep(0, p), 1, 0), c(rep(0, p), 0, 1))
}

## cumulantes completos E(U_rs U_j), E(U_rsj), E(U_r U_s U_j) por soma bruta
.full_brute <- function(X, cu) {
  P <- ncol(X) + 2L
  out <- list(k21 = array(0, c(P, P, P)), k3 = array(0, c(P, P, P)),
              k111 = array(0, c(P, P, P)))
  for (i in seq_len(nrow(X))) {
    Ji <- .J(X, i)
    for (a in 1:3) for (g in 1:3) for (h in 1:3) {
      o <- outer(outer(Ji[a, ], Ji[g, ]), Ji[h, ])
      out$k21 <- out$k21 + cu$k21[a, g, h] * o
      out$k3 <- out$k3 + cu$k3[a, g, h] * o
      out$k111 <- out$k111 + cu$k111[a, g, h] * o
    }
  }
  out
}

.num_grad <- function(f, x, h = 1e-5) {
  vapply(seq_along(x), function(j) {
    e <- replace(numeric(length(x)), j, h)
    (f(x + e) - f(x - e)) / (2 * h)
  }, numeric(1))
}

test_that("log-likelihood agrees with sn::dsn", {
  skip_if_not_installed("sn")
  s <- .setup()
  ll <- sum(sn::dsn(s$y, xi = drop(s$X %*% s$th[1:3]), omega = s$th[4],
                    alpha = s$th[5], log = TRUE))
  expect_equal(sn_loglik(s$th, s$X, s$y), ll, tolerance = 1e-10)
})

test_that("analytic score and Hessian agree with finite differences", {
  s <- .setup()
  f <- function(t) sn_loglik(t, s$X, s$y)
  expect_equal(sn_score(s$th, s$X, s$y), .num_grad(f, s$th), tolerance = 1e-6)
  Hn <- t(vapply(seq_along(s$th), function(j) {
    e <- replace(numeric(5), j, 1e-5)
    (sn_score(s$th + e, s$X, s$y) - sn_score(s$th - e, s$X, s$y)) / 2e-5
  }, numeric(5)))
  expect_equal(unname(sn_hessian(s$th, s$X, s$y)), (Hn + t(Hn)) / 2,
               tolerance = 1e-6)
})

test_that("information equals the stacked 3n x (p+2) weighted form", {
  s <- .setup()
  n <- s$n
  cu <- sn_cumulants(s$th[5], s$th[4])
  Xt <- rbind(cbind(s$X, 0, 0), cbind(matrix(0, n, 3), 1, 0),
              cbind(matrix(0, n, 3), 0, 1))
  Wt <- kronecker(-cu$k2, diag(n))
  expect_equal(unname(sn_info(s$th, s$X, cu)), crossprod(Xt, Wt %*% Xt),
               tolerance = 1e-12)
})

test_that("Cox-Snell bias equals the brute-force sum and the WLS form", {
  s <- .setup()
  n <- s$n
  P <- s$P
  cu <- sn_cumulants(s$th[5], s$th[4])
  K <- sn_info(s$th, s$X, cu)
  Ki <- solve(K)
  fb <- .full_brute(s$X, cu)
  b_brute <- vapply(seq_len(P), function(r) {
    sum(vapply(seq_len(P), function(q) {
      Ki[r, q] * sum(Ki * (fb$k21[q, , ] + 0.5 * fb$k3[q, , ]))
    }, numeric(1)))
  }, numeric(1))
  b <- unname(sn_bias(s$th, s$X, cu = cu))
  expect_equal(b, b_brute, tolerance = 1e-10)
  ## mínimos quadrados ponderados com o desenho empilhado 3n x (p+2)
  d <- t(vapply(seq_len(n), function(i) {
    L <- .J(s$X, i) %*% Ki %*% t(.J(s$X, i))
    vapply(1:3, function(a) sum((cu$k21[a, , ] + 0.5 * cu$k3[a, , ]) * L), numeric(1))
  }, numeric(3)))
  Xt <- rbind(cbind(s$X, 0, 0), cbind(matrix(0, n, 3), 1, 0),
              cbind(matrix(0, n, 3), 0, 1))
  Wt <- kronecker(-cu$k2, diag(n))
  z <- solve(Wt, c(d))
  b_wls <- drop(solve(crossprod(Xt, Wt %*% Xt), crossprod(Xt, Wt %*% z)))
  expect_equal(b, b_wls, tolerance = 1e-10)
})

test_that("penalized bias (lambda > 0) equals the brute-force sum of Proposition 3", {
  s <- .setup()
  P <- s$P
  S <- matrix(0, P, P)
  S[2:3, 2:3] <- matrix(c(2, -1, -1, 2), 2)
  lam <- 3.7
  cu <- sn_cumulants(s$th[5], s$th[4])
  K <- sn_info(s$th, s$X, cu)
  Hi <- solve(K + lam * S)
  G <- Hi %*% K %*% Hi
  fb <- .full_brute(s$X, cu)
  b_brute <- vapply(seq_len(P), function(r) {
    sum(vapply(seq_len(P), function(q) {
      Hi[r, q] * (sum(Hi * fb$k21[q, , ]) + 0.5 * sum(G * fb$k3[q, , ]))
    }, numeric(1)))
  }, numeric(1))
  expect_equal(unname(sn_bias(s$th, s$X, S, lam, cu = cu)), b_brute, tolerance = 1e-10)
})

test_that("median adjustment equals an independent implementation of Appendix C", {
  s <- .setup()
  P <- s$P
  cu <- sn_cumulants(s$th[5], s$th[4])
  K <- sn_info(s$th, s$X, cu)
  fb <- .full_brute(s$X, cu)
  m_ind <- vapply(seq_len(P), function(r) {
    l <- setdiff(seq_len(P), r)
    w <- numeric(P)
    w[r] <- 1
    w[l] <- -solve(K[l, l], K[l, r])
    Kli <- solve(K[l, l])
    t1 <- 0
    for (a in seq_along(l)) for (b in seq_along(l)) {
      t1 <- t1 + Kli[a, b] * (sum(w * fb$k21[l[a], l[b], ]) + sum(w * fb$k111[, l[a], l[b]]))
    }
    t1 <- -0.5 * t1
    t2 <- drop(crossprod(w, K %*% w))
    t3 <- 0
    for (a in seq_len(P)) for (b in seq_len(P)) for (c in seq_len(P)) {
      t3 <- t3 + fb$k111[a, b, c] * w[a] * w[b] * w[c]
    }
    (-t1 + t3 / (6 * t2)) / t2
  }, numeric(1))
  expect_equal(.median_adjustment(s$th, s$X, cu), m_ind, tolerance = 1e-10)
})

test_that("half-normal limits agree with an independent constrained optimizer", {
  s <- .setup()
  X <- s$X
  y <- s$y
  n <- s$n
  for (sg in c(1, -1)) {
    b0 <- lm.fit(X, y)$coefficients
    r0 <- y - X[, -1] %*% b0[-1]
    b0[1] <- if (sg > 0) min(r0) - 1 else max(r0) + 1
    o <- constrOptim(b0, function(b) sum((y - X %*% b)^2),
                     grad = function(b) -2 * drop(crossprod(X, y - X %*% b)),
                     ui = -sg * X, ci = -sg * y - 1e-12,
                     outer.iterations = 500, outer.eps = 1e-12)
    L <- n * log(2) - n / 2 * log(2 * pi * o$value / n) - n / 2
    expect_equal(.loglik_limit(X, y, sg)$loglik, L, tolerance = 1e-6)
  }
})

test_that("the median-adjusted score vanishes at its root", {
  s <- .setup()
  f <- sn_br(s$X, s$y, "median")
  t <- f$theta
  cu <- sn_cumulants(t[5], t[4])
  K <- sn_info(t, s$X, cu)
  A <- drop(K %*% .median_adjustment(t, s$X, cu))
  expect_lt(max(abs(sn_score(t, s$X, s$y) + A) / sqrt(diag(K))), 1e-6)
})

test_that("the median-adjusted estimator is equivariant under affine maps of y", {
  s <- .setup()
  f1 <- sn_br(s$X, s$y, "median")$theta
  f2 <- sn_br(s$X, 10 * s$y + 3 * s$X[, 2], "median")$theta
  expect_equal(unname(f2), unname(c(10 * f1[1], 10 * f1[2] + 3, 10 * f1[3], 10 * f1[4], f1[5])),
               tolerance = 1e-6)
})
