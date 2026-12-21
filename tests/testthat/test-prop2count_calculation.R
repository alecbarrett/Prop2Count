

### generate dummy data ----

set.seed(1)
bad_proportions_matrix <- matrix(rnorm(500), ncol = 10)
colnames(bad_proportions_matrix) <- paste(rep('celltype', 10), 1:10, sep = '_')
rownames(bad_proportions_matrix) <- paste(rep('gene', 50), 1:50, sep = '_')

valid_proportions_matrix <- matrix(runif(500), ncol = 10)
colnames(valid_proportions_matrix) <- paste(rep('celltype', 10), 1:10, sep = '_')
rownames(valid_proportions_matrix) <- paste(rep('gene', 50), 1:50, sep = '_')


valid_ncell <- c(12, 18, 15, 10, 19, 11, 20, 17, 13, 10)
names(valid_ncell) <- colnames(valid_proportions_matrix)

valid_ncell_allzero <- rep(0,10)
names(valid_ncell_allzero) <- colnames(valid_proportions_matrix)

short_ncell <- c(12, 18, 15, 10, 19)
names(short_ncell) <- names(valid_ncell)[1:5]



### run tests ----

test_that('prop2count function requires 0 to 1 values', {
  expect_error(prop2count(bad_proportions_matrix, valid_ncell),
               'proportions input needs to be in the range of 0 and 1')
})


test_that('prop2count requires one nCell value per replicate', {
  expect_error(prop2count(valid_proportions_matrix, short_ncell),
               "The number of entries in the nCell vector, and the number of samples in the proportions matrix, do not match up")
})

test_that('valid outputs', {

  res <- prop2count(valid_proportions_matrix, valid_ncell)

  expect_true(all(is.finite(res)))

})


test_that('infinite values are fixed', {
  valid_proportions_matrix_1 <- valid_proportions_matrix
  valid_proportions_matrix_1[valid_proportions_matrix_1 > 0.9] <- 1

  res <- prop2count(valid_proportions_matrix_1, valid_ncell)

  expect_true(all(is.finite(res)))

})


test_that("prop2count rounds correctly", {

  result_no_round <- prop2count(valid_proportions_matrix, valid_ncell, round = FALSE)

  result_round <- prop2count(valid_proportions_matrix, valid_ncell, round = TRUE)

  expect_equal(result_round, round(result_no_round))
  expect_true(all(result_round == floor(result_round)))
})


test_that("prop2count catches 0 cells values", {

  expect_error(prop2count(valid_proportions_matrix, valid_ncell_allzero))

})

test_that('NAs in proportions matrix throws an error', {

  valid_proportions_matrix_NA <- valid_proportions_matrix
  valid_proportions_matrix_NA[sample(1:length(valid_proportions_matrix_NA), 10)] <- NA

  expect_error(prop2count(valid_proportions_matrix_NA, valid_ncell))

})

test_that('NAs in nCell vector throws an error', {

  valid_ncell_NA <- valid_ncell
  valid_ncell_NA[sample(1:length(valid_ncell_NA), 2)] <- NA

  expect_error(prop2count(valid_proportions_matrix, valid_ncell_NA))

})


test_that('results matrix matches proportions input', {

  results <- prop2count(valid_proportions_matrix, valid_ncell)

  expect_true(all(dim(results) == dim(valid_proportions_matrix)))

})



test_that('results equal p / (1 - p) * nCells', {
  m <- matrix(c(0.5, 0.25, 0.75, 0), nrow = 2, dimnames = list(c('g1', 'g2'), c('A', 'B')))
  expected <- matrix(c(10, 10/3, 60, 0), nrow = 2, dimnames = dimnames(m))
  expect_equal(prop2count(m, c(A = 10, B = 20)), expected)
})

test_that('a named nCell vector is matched to columns by name', {
  m <- matrix(0.5, nrow = 1, ncol = 2, dimnames = list('g', c('A', 'B')))
  expect_equal(prop2count(m, c(B = 100, A = 10)),
               matrix(c(10, 100), nrow = 1, dimnames = dimnames(m)))
  expect_equal(prop2count(m, c(10, 100)), prop2count(m, c(A = 10, B = 100)))
  expect_error(prop2count(m, c(A = 10, C = 100)), 'must match')
})

test_that('a single replicate works', {
  m <- matrix(c(0.1, 0.5), nrow = 2, dimnames = list(c('g1', 'g2'), 'r1'))
  res <- prop2count(m, c(r1 = 10))
  expect_equal(dim(res), c(2L, 1L))
  expect_equal(res[, 1], c(g1 = 10/9, g2 = 10))
})

test_that('a single gene works, and a table can be used for nCells', {
  m <- matrix(c(0.5, 1), nrow = 1, dimnames = list('g', c('A', 'B')))
  n <- table(c(rep('A', 12), rep('B', 10)))
  expect_equal(prop2count(m, n), matrix(c(12, 90), nrow = 1, dimnames = dimnames(m)))
})

test_that('round = TRUE rounds to the nearest integer, not down', {
  m <- matrix(0.64, dimnames = list('g', 'A'))   # 0.64 / 0.36 * 10 = 17.78
  expect_equal(prop2count(m, c(A = 10), round = TRUE)[1, 1], 18)
})


test_that('replicates with fewer than 2 cells are an error', {
  m <- matrix(0.5, nrow = 1, ncol = 2, dimnames = list('g', c('A', 'B')))
  expect_error(prop2count(m, c(A = 1, B = 20)), 'fewer than 2 cells: A \\(1\\)')
  expect_error(prop2count(m, c(A = 0, B = 20)), 'fewer than 2 cells')
})

test_that('replicates with fewer than 10 cells give a warning naming them', {
  m <- matrix(0.5, nrow = 1, ncol = 3, dimnames = list('g', c('A', 'B', 'C')))
  expect_warning(res <- prop2count(m, c(A = 5, B = 20, C = 9)),
                 '2 replicate\\(s\\) have fewer than 10 cells: A \\(5\\), C \\(9\\)',
                 class = 'prop2count_small_replicate_warning')
  expect_equal(unname(res[1, ]), c(5, 20, 9))
  expect_no_warning(prop2count(m, c(A = 10, B = 20, C = 30)))
})

test_that('long lists of small replicates are truncated in the warning', {
  m <- matrix(0.5, nrow = 1, ncol = 8, dimnames = list('g', LETTERS[1:8]))
  expect_warning(prop2count(m, setNames(rep(3, 8), LETTERS[1:8])), 'and 3 more')
})
