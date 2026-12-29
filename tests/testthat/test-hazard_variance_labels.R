context("Testing order of the variance matrix of hazard_tmle")
library(survtmle)

test_that("variances of hazard_tmle are in the order of the estimates (two failure types)", {
  set.seed(1234)
  n <- 1000
  trt <- rbinom(n, 1, 0.5)
  adjustVars <- data.frame(W1 = rbinom(n, 1, 0.5))
  # everybody is observed at time 1, so that the estimates are the proportions
  # of each failure type in each arm
  ftype <- ifelse(trt == 1,
    sample(0:2, n, replace = TRUE, prob = c(0.45, 0.05, 0.50)),
    sample(0:2, n, replace = TRUE, prob = c(0.25, 0.25, 0.50))
  )
  fit <- suppressWarnings(survtmle(
    ftime = rep(1, n), ftype = ftype, trt = trt, adjustVars = adjustVars,
    glm.trt = "1", glm.ftime = "trt", glm.ctime = "1",
    method = "hazard", t0 = 1
  ))

  p <- c(
    mean(ftype[trt == 0] == 1), mean(ftype[trt == 1] == 1),
    mean(ftype[trt == 0] == 2), mean(ftype[trt == 1] == 2)
  )
  expect_equal(row.names(fit$est), c("0 1", "1 1", "0 2", "1 2"))
  expect_equal(as.numeric(fit$est), p)
  expect_equal(
    as.numeric(diag(fit$var)),
    p * (1 - p) / c(sum(trt == 0), sum(trt == 1))
  )
  expect_equal(names(fit$meanIC), c("D.j1.z0", "D.j1.z1", "D.j2.z0", "D.j2.z1"))
})
