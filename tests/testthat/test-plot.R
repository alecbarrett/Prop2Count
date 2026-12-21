
toy_p2c <- function(){
  m <- matrix(c(4, 9, 2, 7), nrow = 2, dimnames = list(c('a', 'b'), c('A', 'B')))
  p <- matrix(c(0.4, 0.6, 0.2, 0.5), nrow = 2, dimnames = dimnames(m))
  n <- table(c(rep('A', 10), rep('B', 10)))   # tied for most cells
  methods::new('Prop2Count', aggregated_counts = m, proportions = p, nCells = n,
               prop2count = prop2count(p, n), replicate.data = data.frame(),
               meta.data = list())
}

test_that('Plot_prop2count handles ties, named replicates and both models', {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  ob <- toy_p2c()

  expect_equal(Plot_prop2count(ob), 'A')
  expect_equal(Plot_prop2count(ob, replicate = 'B', model = 'poisson'), 'B')
  expect_true(Plot_prop2count(ob, replicate = 'random') %in% c('A', 'B'))
})

test_that('Plot_prop2count rejects bad arguments', {
  ob <- toy_p2c()
  expect_error(Plot_prop2count(ob, model = 'nb'), 'should be one of')
  expect_error(Plot_prop2count(ob, replicate = 'Z'), 'not found')
  expect_error(Plot_prop2count(list()), 'Prop2Count object')
})
