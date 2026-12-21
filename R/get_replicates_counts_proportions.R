

#' Collect aggregated data from a Seurat object
#'
#' Works with Seurat v3/v4 (`Assay`) and v5 (`Assay5`) objects. Counts are read
#' from the `counts` layer of `assay`.
#'
#' @param object A Seurat object.
#' @param idents The colname(s) in the metadata to use as identifiers for aggregation & calculating proportions, what I call replicates here
#' @param min_cells A number, the minimum number of barcodes in a unique replicate (see idents) that will be aggregated, fewer than this number will be excluded from the data. Must be at least 2; replicates with fewer than 10 cells are kept but trigger a warning.
#' @param sep A character to separate the ident names, if there's more than one metadata column being used. Pick a pretty unique thing that's easy to separate on later
#' @param assay The assay to take counts from. Default = 'RNA'
#'
#' @return A list containing the following items:
#' \itemize{
#'    \item `counts`: the total counts per replicate in each gene
#'    \item `proportions`: the proportion of cells in the replicate with >0 counts in each gene
#'    \item `nCells`: the total cells in the replicate
#'    \item `replicate.data`: a replicates x idents data.frame, with an nCells column
#'    \item `meta.data`: a list of summary values
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#'    seurat_ob <- readRDS(system.file('extdata', 'Vignette_Seurat_object_V5.rds',
#'                                     package = 'Prop2CountR'))
#'    example_list <- get_replicate_counts_proportions_Seurat(seurat_ob,
#'                                                            c('Cell.type', 'Experiment'))
#' }
get_replicate_counts_proportions_Seurat <- function(object,
                                                    idents,
                                                    min_cells = 10,
                                                    sep = '__',
                                                    assay = 'RNA'){

  if(!is(object, 'Seurat')){
    stop('object must be type Seurat')
  }

  aggregate_replicates(
    counts_matrix = seurat_counts(object, assay = assay),
    metadata = object@meta.data,
    idents = idents,
    min_cells = min_cells,
    sep = sep,
    original_name = object_name(substitute(object))
  )
}


#' Collect aggregated data from a Seurat V5 object
#'
#' Same as [get_replicate_counts_proportions_Seurat()], but requires a Seurat V5 object.
#'
#' @inheritParams get_replicate_counts_proportions_Seurat
#'
#' @return See [get_replicate_counts_proportions_Seurat()]
#'
#' @export
get_replicate_counts_proportions_Seurat_V5 <- function(object,
                                                       idents,
                                                       min_cells = 10,
                                                       sep = '__',
                                                       assay = 'RNA'){

  if(!is(object, 'Seurat')){
    stop('object must be type Seurat')
  }
  major_version <- strsplit(as.character(object@version), '\\.')[[1]][1]
  if(major_version != "5"){
    stop('this function expects a V5 Seurat object')
  }

  aggregate_replicates(
    counts_matrix = seurat_counts(object, assay = assay),
    metadata = object@meta.data,
    idents = idents,
    min_cells = min_cells,
    sep = sep,
    original_name = object_name(substitute(object))
  )
}


#' Collect aggregated data from a SingleCellExperiment object
#'
#' Counts are read from the `counts` assay.
#'
#' @param object A SingleCellExperiment object.
#' @inheritParams get_replicate_counts_proportions_Seurat
#'
#' @return See [get_replicate_counts_proportions_Seurat()]
#'
#' @export
get_replicate_counts_proportions_SCE <- function(object,
                                                 idents,
                                                 min_cells = 10,
                                                 sep = '__'){
  if(!is(object, 'SingleCellExperiment')){
    stop('object must be type SingleCellExperiment')
  }

  aggregate_replicates(
    counts_matrix = sce_counts(object),
    metadata = sce_metadata(object),
    idents = idents,
    min_cells = min_cells,
    sep = sep,
    original_name = object_name(substitute(object))
  )
}


## ---- internal helpers ----

object_name <- function(expr){
  paste(deparse(expr), collapse = '')
}

seurat_counts <- function(object, assay = 'RNA'){
  if(!requireNamespace('SeuratObject', quietly = TRUE)){
    stop('the SeuratObject package is required to read Seurat objects')
  }
  if(!assay %in% names(object@assays)){
    stop('assay "', assay, '" not found in the Seurat object')
  }
  count_layers <- SeuratObject::Layers(object[[assay]], search = 'counts')
  if(length(count_layers) == 0){
    stop('no counts layer found in assay "', assay, '"')
  }
  if(length(count_layers) > 1){
    stop('assay "', assay, '" has split counts layers (',
         paste(count_layers, collapse = ', '),
         '); run SeuratObject::JoinLayers() first')
  }
  SeuratObject::LayerData(object, assay = assay, layer = count_layers)
}

sce_counts <- function(object){
  if(!requireNamespace('SummarizedExperiment', quietly = TRUE)){
    stop('the SummarizedExperiment package is required to read SingleCellExperiment objects')
  }
  if(!'counts' %in% SummarizedExperiment::assayNames(object)){
    stop('SingleCellExperiment object has no "counts" assay')
  }
  SummarizedExperiment::assay(object, 'counts')
}

sce_metadata <- function(object){
  if(!requireNamespace('SummarizedExperiment', quietly = TRUE)){
    stop('the SummarizedExperiment package is required to read SingleCellExperiment objects')
  }
  as.data.frame(SummarizedExperiment::colData(object))
}


#' Aggregate a genes x cells counts matrix into replicates
#'
#' @param counts_matrix genes x cells counts (dense or sparse)
#' @param metadata cells x features data.frame, rows in the same order as counts_matrix columns
#' @inheritParams get_replicate_counts_proportions_Seurat
#' @param original_name name of the source object, stored in meta.data
#'
#' @importFrom stats median
#' @noRd
aggregate_replicates <- function(counts_matrix,
                                 metadata,
                                 idents,
                                 min_cells,
                                 sep,
                                 original_name){

  if(length(idents) == 0 || !all(idents %in% colnames(metadata))){
    stop('columns used for replicate names are not in meta data')
  }
  if(!is.numeric(min_cells) || length(min_cells) != 1 || is.na(min_cells)){
    stop('min_cells must be a single number')
  }
  if(min_cells < 2){
    stop('minimum cells must be at least 2 to prevent infinite values')
  }
  if(ncol(counts_matrix) != nrow(metadata)){
    stop('the number of cells in the counts matrix and meta data do not match')
  }

  ident_data <- metadata[, idents, drop = FALSE]

  ## cells missing any identifier can't be assigned to a replicate
  has_na <- !stats::complete.cases(ident_data)
  if(any(has_na)){
    warning(sum(has_na), ' cells with NA in ', paste(idents, collapse = ', '),
            ' were excluded')
  }

  ## as.character avoids the padding apply()/as.matrix() adds to numeric columns
  ident <- do.call(paste, c(lapply(ident_data, as.character), sep = sep))
  ident[has_na] <- NA

  ## one row per replicate, labelled by its own ident, so rows always line up
  first <- !duplicated(ident) & !has_na
  metadata_unique <- ident_data[first, , drop = FALSE]
  if(nrow(unique(ident_data[!has_na, , drop = FALSE])) != sum(first)){
    stop('different combinations of idents produce the same replicate name; choose a sep that does not appear in the ident values')
  }
  rownames(metadata_unique) <- ident[first]

  ## count number of cells per group, and filter out groups with too few cells
  nCells <- table(ident)
  names(dimnames(nCells)) <- NULL
  if(sum(nCells >= min_cells) == 0){
    stop('no replicates pass minimum cells threshold')
  }
  nCells <- nCells[nCells >= min_cells]
  keep <- sort(names(nCells))
  nCells <- nCells[keep]
  metadata_unique <- metadata_unique[keep, , drop = FALSE]
  check_ncells(nCells)

  ## cells x replicates indicator matrix, so each aggregation is one sparse product
  in_kept <- which(ident %in% keep)
  design <- Matrix::sparseMatrix(
    i = in_kept,
    j = match(ident[in_kept], keep),
    x = 1,
    dims = c(ncol(counts_matrix), length(keep)),
    dimnames = list(colnames(counts_matrix), keep)
  )

  counts_matrix <- methods::as(counts_matrix, 'CsparseMatrix')
  counts <- as.matrix(counts_matrix %*% design)
  detected <- as.matrix((counts_matrix > 0) %*% design)
  proportions <- sweep(detected, 2, as.numeric(nCells), '/')

  rownames(counts) <- rownames(proportions) <- rownames(counts_matrix)
  colnames(counts) <- colnames(proportions) <- keep

  metadata_unique$nCells <- as.vector(nCells)

  list('counts' = counts,
       'proportions' = proportions,
       'nCells' = nCells,
       'replicate.data' = metadata_unique,
       'meta.data' = list(total_cells = sum(nCells),
                          median_cells_per_replicate = median(nCells),
                          total_replicates = ncol(proportions),
                          min_cells_threshold = min_cells,
                          original_name = original_name)
  )
}
