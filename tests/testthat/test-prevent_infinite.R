
### generate dummy data ----

set.seed(1)
bad_proportions_matrix <- matrix(rnorm(500), ncol = 10)
colnames(bad_proportions_matrix) <- paste(rep('celltype', 10), 1:10, sep = '_')
rownames(bad_proportions_matrix) <- paste(rep('gene', 50), 1:50, sep = '_')

valid_proportions_matrix <- matrix(runif(500), ncol = 10)
colnames(valid_proportions_matrix) <- paste(rep('celltype', 10), 1:10, sep = '_')
rownames(valid_proportions_matrix) <- paste(rep('gene', 50), 1:50, sep = '_')

valid_ncell <- c(12, 8, 15, 10, 9, 11, 20, 7, 13, 10)
names(valid_ncell) <- colnames(valid_proportions_matrix)


### run tests ----

test_that('prevent_infinite function requires 0 to 1 values', {
  expect_error(prevent_infinite(bad_proportions_matrix, valid_ncell),
               'proportions matrix must values between 0 and 1')
})

test_that('infinite values are fixed', {
  valid_proportions_matrix_1 <- valid_proportions_matrix
  valid_proportions_matrix_1[valid_proportions_matrix_1 > 0.9] <- 1

  res <- prevent_infinite(valid_proportions_matrix_1, valid_ncell)

  expect_true(all(res < 1))
  expect_equal(dim(res), dim(valid_proportions_matrix_1))
  expect_equal(dimnames(res), dimnames(valid_proportions_matrix_1))
})

test_that('proportions of 1 become (n - 1) / n for their own replicate, matched by name', {
  m <- matrix(c(1, 0.5, 1, 1), nrow = 2, dimnames = list(c('g1', 'g2'), c('A', 'B')))
  expected <- matrix(c(9/10, 0.5, 3/4, 3/4), nrow = 2, dimnames = dimnames(m))

  expect_equal(prevent_infinite(m, c(A = 10, B = 4)), expected)
  expect_equal(prevent_infinite(m, c(B = 4, A = 10)), expected)
  expect_equal(prevent_infinite(m, c(10, 4)), expected)
})

test_that('a single gene matrix works', {
  m <- matrix(1, nrow = 1, ncol = 2, dimnames = list('g', c('A', 'B')))
  res <- prevent_infinite(m, c(A = 10, B = 20))
  expect_equal(res, matrix(c(0.9, 0.95), nrow = 1, dimnames = dimnames(m)))
})

test_that('bad nCell vectors throw errors', {
  m <- matrix(1, nrow = 1, ncol = 2, dimnames = list('g', c('A', 'B')))
  expect_error(prevent_infinite(m, c(A = 1, B = 20)), 'less than 2')
  expect_error(prevent_infinite(m, c(A = NA, B = 20)), 'NAs')
  expect_error(prevent_infinite(m, c(A = 10, C = 20)), 'must match')
  expect_error(prevent_infinite(m, c(A = 10)), 'do not match up')
})
