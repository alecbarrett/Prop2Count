## Small synthetic dataset with known structure, shared by the tests.
##   group A: 40 cells, group B: 40 cells, group C: 12 cells
##   batch is numeric (5 / 10) so pasted names would be padded if built via as.matrix()
toy_metadata <- function(){
  data.frame(
    group = c(rep(c('A', 'B'), each = 40), rep('C', 12)),
    batch = c(rep(c(5, 10), times = 40), rep(5, 12)),
    row.names = paste0('cell', 1:92)
  )
}

toy_counts <- function(){
  set.seed(42)
  m <- matrix(rpois(10 * 92, 2), nrow = 10,
              dimnames = list(paste0('g', 1:10), paste0('cell', 1:92)))
  m[1, ] <- 1   # detected in every cell -> proportion 1
  m[2, ] <- 0   # never detected -> proportion 0
  Matrix::Matrix(m, sparse = TRUE)
}

## reference aggregation, written independently of the package code
reference_aggregate <- function(m, ident, keep){
  m <- as.matrix(m)
  counts <- sapply(keep, function(x) rowSums(m[, ident == x, drop = FALSE]))
  props <- sapply(keep, function(x) rowMeans(m[, ident == x, drop = FALSE] > 0))
  list(counts = counts, proportions = props)
}

toy_seurat <- function(assay_version = 'v5'){
  old <- options(Seurat.object.assay.version = assay_version)
  on.exit(options(old))
  suppressWarnings(
    SeuratObject::CreateSeuratObject(toy_counts(), meta.data = toy_metadata())
  )
}

toy_sce <- function(){
  SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = toy_counts()),
    colData = toy_metadata()
  )
}
