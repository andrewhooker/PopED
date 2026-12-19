test_that("parallel optimizers restore the RNG kind", {
  skip_on_os("windows")
  check_kind <- function() {
    original <- RNGkind()
    on.exit(RNGkind(original[1], original[2], original[3]))
    RNGkind("Mersenne-Twister")
    expected <- RNGkind()

    optim_LS(1, function(x) x^2, lower = -2, upper = 2,
             line_length = 4, trace = FALSE, parallel = TRUE,
             parallel_type = "multicore", num_cores = 1, seed = 42)
    expect_identical(RNGkind(), expected)

    optim_ARS(1, function(x) x^2, lower = -2, upper = 2,
              iter = 2, trace = FALSE, parallel = TRUE,
              parallel_type = "multicore", num_cores = 1, seed = 42)
    expect_identical(RNGkind(), expected)

    calls <- 0
    fail_after_start <- function(x) {
      calls <<- calls + 1
      if (calls > 1) stop("objective failed")
      x^2
    }
    expect_error(optim_LS(1, fail_after_start, lower = -2, upper = 2,
                          line_length = 4, trace = FALSE, parallel = TRUE,
                          parallel_type = "multicore", num_cores = 1, seed = 42),
                 "objective failed")
    expect_identical(RNGkind(), expected)
  }
  check_kind()
})
