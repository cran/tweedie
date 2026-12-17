### Infinite phi (e.g., from a prior weight of zero, as phi / 0 = Inf):
### the limiting values, as phi -> Inf, with Y tending to zero

test_that("ptweedie() gives the limiting values for infinite phi", {
  y <- c(-1, 0, 0.5, 2)

  # 1 <= p < 2: all the mass at zero, so Pr(Y <= 0) = 1
  for (pw in c(1, 1.5)) {
    expect_equal(ptweedie(y, mu = 1, phi = Inf, power = pw),
                 c(0, 1, 1, 1))
  }

  # p >= 2: no point mass at zero, so Pr(Y <= 0) = 0
  for (pw in c(2, 2.5, 3, 4)) {
    expect_equal(ptweedie(y, mu = 1, phi = Inf, power = pw),
                 c(0, 0, 1, 1))
  }

  # Upper tail and log scale
  expect_equal(ptweedie(y, mu = 1, phi = Inf, power = 1.5, lower.tail = FALSE),
               c(1, 0, 0, 0))
  expect_equal(ptweedie(y, mu = 1, phi = Inf, power = 2.5, log.p = TRUE),
               c(-Inf, -Inf, 0, 0))
})


test_that("dtweedie() and qtweedie() give the limiting values for infinite phi", {
  y <- c(-1, 0, 0.5, 2)

  # Density: the point mass (1) at zero when p < 2; otherwise zero
  expect_equal(dtweedie(y, mu = 1, phi = Inf, power = 1.5),
               c(0, 1, 0, 0))
  expect_equal(dtweedie(y, mu = 1, phi = Inf, power = 2.5),
               c(0, 0, 0, 0))

  # Quantiles: all zero
  expect_equal(qtweedie(c(0.1, 0.5, 0.9), mu = 1, phi = Inf, power = 1.5),
               c(0, 0, 0))
  expect_equal(qtweedie(c(0.1, 0.5, 0.9), mu = 1, phi = Inf, power = 2.5),
               c(0, 0, 0))
})


test_that("Infinite and finite phi can be mixed (zero prior weights)", {
  y  <- c(0, 0.5, 1.2, 0)
  wt <- c(1, 0, 2, 0)                    # zero weights give phi = Inf

  # The finite-phi values are unchanged by the infinite-phi values
  P <- ptweedie(y, mu = 1, phi = 0.5 / wt, power = 1.6)
  expect_equal(P[c(1, 3)],
               ptweedie(y[c(1, 3)], mu = 1, phi = 0.5 / wt[c(1, 3)], power = 1.6))
  expect_equal(P[c(2, 4)],
               c(1, 1))

  D <- dtweedie(y, mu = 1, phi = 0.5 / wt, power = 2.5)
  expect_equal(D[c(1, 3)],
               dtweedie(y[c(1, 3)], mu = 1, phi = 0.5 / wt[c(1, 3)], power = 2.5))

  # NA in, NA out
  expect_true( is.na(ptweedie(NA, mu = 1, phi = Inf, power = 1.5)) )
})
