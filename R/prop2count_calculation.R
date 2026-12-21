
#' Converts proportions to a counts-like space
#'
#' Each proportion `p` in replicate `r` becomes `p / (1 - p) * nCells[r]`.
#'
#' @param proportions_matrix a genes x replicates matrix of proportions from 0,1.
#' @param nCell_vector a vector with integers showing the number of cells in each replicate. If named, it is matched to the columns of `proportions_matrix` by name; otherwise by position. Replicates with fewer than 2 cells are an error, and fewer than 10 cells a warning.
#' @param round a boolean value indicating whether or not to round the output to the nearest integer
#' @export
#' @return a matrix of values from 0,infinity to be used as counts for downstream applications
prop2count <- function(proportions_matrix, nCell_vector, round = FALSE){

  proportions_matrix <- as.matrix(proportions_matrix)

  if(any(is.na(proportions_matrix))){
    stop('NAs in proportions matrix')
  }
  if(any(is.na(nCell_vector))){
    stop('NAs in nCell vector')
  }

  if(ncol(proportions_matrix) != length(nCell_vector)){
    stop('The number of entries in the nCell vector, and the number of samples in the proportions matrix, do not match up')
  }
  if(any(proportions_matrix > 1) || any(proportions_matrix < 0)){
    stop('proportions input needs to be in the range of 0 and 1')
  }
  check_ncells(nCell_vector)

  nCell_vector <- match_ncells(proportions_matrix, nCell_vector)

  if(any(proportions_matrix == 1)){
    proportions_matrix <- prevent_infinite(proportions_matrix, nCell_vector)
  }

  prop2counts_mat <- sweep(proportions_matrix / (1 - proportions_matrix),
                           2, as.numeric(nCell_vector), '*')

  if(round){
    prop2counts_mat <- round(prop2counts_mat)
  }

  return(prop2counts_mat)

}


## Return nCell_vector in the column order of proportions_matrix, named by its columns.
## Named vectors are matched by name; unnamed vectors are taken in column order.
match_ncells <- function(proportions_matrix, nCell_vector){
  cols <- colnames(proportions_matrix)
  if(!is.null(names(nCell_vector)) && !is.null(cols)){
    if(!setequal(names(nCell_vector), cols) || anyDuplicated(names(nCell_vector))){
      stop('names in the ncell vector and proportions matrix columns must match')
    }
    nCell_vector <- nCell_vector[cols]
  }
  out <- as.numeric(nCell_vector)
  names(out) <- cols
  out
}
