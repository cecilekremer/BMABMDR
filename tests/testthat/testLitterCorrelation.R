test_that("intra-litter correlation test - continuous", {

  set.seed(1)
  # simulated litters with clear intra-litter correlation
  nlit <- 8; size <- 6
  dose <- rep(c(0, 10, 30, 100), each = nlit*size)
  litter <- rep(1:(4*nlit), each = size)
  ranef <- rnorm(4*nlit, 0, 0.6)[litter]
  resp <- 5 - 0.01*dose + ranef + rnorm(length(dose), 0, 0.5)

  res <- anycorrelationC(data.frame(dose, resp, litter), nriterations = 2000, warmup = 1000)

  expect_type(res, 'list')
  expect_true(res$bf10 > 10)
  expect_true(res$rho['50%'] > 0.2)
  expect_type(res$bf.message, 'character')

  # same data without litter effect
  resp0 <- 5 - 0.01*dose + rnorm(length(dose), 0, 0.8)
  res0 <- anycorrelationC(data.frame(dose, resp0, litter), nriterations = 2000, warmup = 1000)
  expect_true(res0$bf10 < res$bf10)

})

test_that("intra-litter correlation test - quantal", {

  set.seed(2)
  nlit <- 10
  dose <- rep(c(0, 10, 30, 100), each = nlit)
  n <- sample(8:14, length(dose), replace = TRUE)
  p <- c(0.05, 0.1, 0.25, 0.5)[match(dose, c(0, 10, 30, 100))]
  rho <- 0.3; phi <- 1/rho - 1
  pl <- rbeta(length(dose), p*phi, (1-p)*phi)
  y <- rbinom(length(dose), n, pl)

  res <- anycorrelationQ(dose.a = dose, y.a = y, n.a = n, nriterations = 2000, warmup = 1000)

  expect_type(res, 'list')
  expect_true(res$bf10 > 1)
  expect_true(all(c('5%', '50%', '95%') %in% names(res$rho)))

})
