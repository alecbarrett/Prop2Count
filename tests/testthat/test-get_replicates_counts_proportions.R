
ident_2 <- function(sep = '__'){
  md <- toy_metadata()
  paste(md$group, md$batch, sep = sep)
}

### Seurat ----

test_that('aggregated counts and proportions match a reference calculation', {
  skip_if_not_installed('SeuratObject')
  ob <- toy_seurat()
  res <- get_replicate_counts_proportions_Seurat(ob, c('group', 'batch'))

  keep <- c('A__10', 'A__5', 'B__10', 'B__5', 'C__5')
  ref <- reference_aggregate(toy_counts(), ident_2(), keep)

  expect_equal(colnames(res$counts), keep)
  expect_equal(res$counts, ref$counts)
  expect_equal(res$proportions, ref$proportions)
  expect_equal(as.vector(res$nCells), c(20, 20, 20, 20, 12))
  expect_equal(unname(res$proportions['g1', ]), rep(1, 5))
  expect_equal(unname(res$proportions['g2', ]), rep(0, 5))
})

test_that('numeric ident columns are not padded in replicate names', {
  skip_if_not_installed('SeuratObject')
  res <- get_replicate_counts_proportions_Seurat(toy_seurat(), c('group', 'batch'))
  expect_false(any(grepl(' ', colnames(res$counts))))
})

test_that('a single ident column works', {
  skip_if_not_installed('SeuratObject')
  res <- get_replicate_counts_proportions_Seurat(toy_seurat(), 'group')
  expect_equal(colnames(res$counts), c('A', 'B', 'C'))
  expect_s3_class(res$replicate.data, 'data.frame')
  expect_equal(res$replicate.data$group, c('A', 'B', 'C'))
  expect_equal(res$replicate.data$nCells, c(40, 40, 12))
})

test_that('replicate.data rows line up with replicates', {
  skip_if_not_installed('SeuratObject')
  res <- get_replicate_counts_proportions_Seurat(toy_seurat(), c('group', 'batch'))
  rd <- res$replicate.data
  expect_equal(rownames(rd), colnames(res$counts))
  expect_equal(rd$group, c('A', 'A', 'B', 'B', 'C'))
  expect_equal(rd$batch, c(10, 5, 10, 5, 5))
  expect_equal(rd$nCells, as.vector(res$nCells))
})

test_that('min_cells is passed through and respected', {
  skip_if_not_installed('SeuratObject')
  res <- get_replicate_counts_proportions_Seurat(toy_seurat(), c('group', 'batch'), min_cells = 15)
  expect_equal(colnames(res$counts), c('A__10', 'A__5', 'B__10', 'B__5'))
  expect_equal(res$meta.data$min_cells_threshold, 15)

  expect_error(get_replicate_counts_proportions_Seurat(toy_seurat(), c('group', 'batch'), min_cells = 100),
               'no replicates pass')
  expect_error(get_replicate_counts_proportions_Seurat(toy_seurat(), 'group', min_cells = 1),
               'at least 2')
})

test_that('sep is passed through', {
  skip_if_not_installed('SeuratObject')
  res <- get_replicate_counts_proportions_Seurat(toy_seurat(), c('group', 'batch'), sep = '|')
  expect_equal(colnames(res$counts), c('A|10', 'A|5', 'B|10', 'B|5', 'C|5'))
})

test_that('a sep that makes replicate names ambiguous is an error', {
  skip_if_not_installed('SeuratObject')
  ob <- toy_seurat()
  ob$p <- rep(c('x_', 'x'), 46)
  ob$q <- rep(c('y', '_y'), 46)
  expect_error(get_replicate_counts_proportions_Seurat(ob, c('p', 'q'), sep = '_'),
               'same replicate name')
})

test_that('cells with NA idents are dropped with a warning', {
  skip_if_not_installed('SeuratObject')
  ob <- toy_seurat()
  grp <- ob$group
  grp[1:2] <- NA
  ob$group <- grp
  expect_warning(res <- get_replicate_counts_proportions_Seurat(ob, 'group'), '2 cells')
  expect_equal(as.vector(res$nCells), c(38, 40, 12))
})

test_that('the original object name is recorded', {
  skip_if_not_installed('SeuratObject')
  my_object <- toy_seurat()
  res <- get_replicate_counts_proportions_Seurat(my_object, 'group')
  expect_equal(res$meta.data$original_name, 'my_object')
  p2c <- create_Prop2Count(my_object, 'group')
  expect_equal(p2c@meta.data$original_name, 'my_object')
})

test_that('v3/v4 style Assay objects work, and V5-only function rejects older objects', {
  skip_if_not_installed('SeuratObject')
  v5 <- get_replicate_counts_proportions_Seurat(toy_seurat('v5'), 'group')
  ob <- toy_seurat('v3')
  expect_s4_class(ob[['RNA']], 'Assay')
  v3 <- get_replicate_counts_proportions_Seurat(ob, 'group')
  expect_equal(v3$counts, v5$counts)

  ob@version <- package_version('4.1.0')
  expect_equal(get_replicate_counts_proportions_Seurat(ob, 'group')$counts, v5$counts)
  expect_error(get_replicate_counts_proportions_Seurat_V5(ob, 'group'), 'V5')
})

test_that('split counts layers give a clear error', {
  skip_if_not_installed('SeuratObject')
  ob <- toy_seurat()
  ob[['RNA']] <- split(ob[['RNA']], f = ob$batch)
  expect_error(get_replicate_counts_proportions_Seurat(ob, 'group'), 'JoinLayers')
})

test_that('bad inputs throw errors', {
  skip_if_not_installed('SeuratObject')
  ob <- toy_seurat()
  expect_error(get_replicate_counts_proportions_Seurat(ob, 'NonExistentColumn'), 'not in meta data')
  expect_error(get_replicate_counts_proportions_Seurat(ob, 'group', assay = 'ADT'), 'not found')
  expect_error(get_replicate_counts_proportions_Seurat(list(), 'group'), 'Seurat')
})

### SingleCellExperiment ----

test_that('SingleCellExperiment gives the same result as Seurat', {
  skip_if_not_installed('SeuratObject')
  skip_if_not_installed('SingleCellExperiment')
  sce <- get_replicate_counts_proportions_SCE(toy_sce(), c('group', 'batch'))
  seu <- get_replicate_counts_proportions_Seurat(toy_seurat(), c('group', 'batch'))
  expect_equal(sce$counts, seu$counts)
  expect_equal(sce$proportions, seu$proportions)
  expect_equal(sce$replicate.data, seu$replicate.data)

  single <- get_replicate_counts_proportions_SCE(toy_sce(), 'group', min_cells = 15)
  expect_equal(colnames(single$counts), c('A', 'B'))
})

test_that('SingleCellExperiment without counts is an error', {
  skip_if_not_installed('SingleCellExperiment')
  sce <- toy_sce()
  SummarizedExperiment::assayNames(sce) <- 'logcounts'
  expect_error(get_replicate_counts_proportions_SCE(sce, 'group'), 'counts')
})

### create_Prop2Count ----

test_that('create_Prop2Count builds a valid object from Seurat and SCE', {
  skip_if_not_installed('SeuratObject')
  skip_if_not_installed('SingleCellExperiment')
  a <- create_Prop2Count(toy_seurat(), 'group', min_cells = 15, sep = '|', round = TRUE)
  b <- create_Prop2Count(toy_sce(), 'group', min_cells = 15, sep = '|', round = TRUE)
  expect_true(methods::validObject(a))
  expect_equal(a@prop2count, b@prop2count)
  expect_equal(colnames(a@prop2count), c('A', 'B'))
  expect_true(all(is.finite(a@prop2count)))
  expect_output(show(a), '10 genes across 2 replicates')
  expect_error(create_Prop2Count(matrix(1), 'group'), 'Seurat or Single Cell')
})

test_that('the bundled example object runs end to end', {
  skip_if_not_installed('SeuratObject')
  ob <- readRDS(system.file('extdata', 'Vignette_Seurat_object_V5.rds', package = 'Prop2CountR'))
  res <- create_Prop2Count(ob, idents = c('Cell.type', 'Experiment'), min_cells = 10, round = TRUE)
  expect_s4_class(res, 'Prop2Count')
  expect_true(all(res@nCells >= 10))
  expect_true(all(is.finite(res@prop2count)))
})

### small replicate warnings ----

## split group C (12 cells) into C (6) and D (6)
toy_seurat_small <- function(){
  ob <- toy_seurat()
  g <- ob$group
  g[87:92] <- 'D'
  ob$group <- g
  ob
}

test_that('kept replicates with fewer than 10 cells give one warning naming them', {
  skip_if_not_installed('SeuratObject')
  ob <- toy_seurat_small()
  expect_warning(res <- get_replicate_counts_proportions_Seurat(ob, 'group', min_cells = 5),
                 'fewer than 10 cells: C \\(6\\), D \\(6\\)',
                 class = 'prop2count_small_replicate_warning')
  expect_equal(colnames(res$counts), c('A', 'B', 'C', 'D'))

  ## create_Prop2Count reports it once, not again from prop2count()
  warnings <- list()
  withCallingHandlers(
    create_Prop2Count(ob, 'group', min_cells = 5),
    warning = function(w){
      warnings[[length(warnings) + 1]] <<- conditionMessage(w)
      invokeRestart('muffleWarning')
    }
  )
  expect_length(warnings, 1)
})

test_that('no warning when every kept replicate has at least 10 cells', {
  skip_if_not_installed('SeuratObject')
  ob <- toy_seurat_small()
  ## min_cells below 10 alone does not warn; only small kept replicates do
  expect_no_warning(res <- get_replicate_counts_proportions_Seurat(ob, 'group', min_cells = 7))
  expect_equal(colnames(res$counts), c('A', 'B'))
  expect_no_warning(create_Prop2Count(ob, 'group'))
})

test_that('min_cells below 2 is an error', {
  skip_if_not_installed('SeuratObject')
  expect_error(create_Prop2Count(toy_seurat_small(), 'group', min_cells = 1), 'at least 2')
})
