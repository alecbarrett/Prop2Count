

#' Checks for instances where proportions == 1, and moves the value down to prevent infinite counts
#'
#' @param proportions_matrix a genes x replicates matrix of proportions from 0,1.
#' @param nCell_vector a vector with integers showing the number of cells in each replicate. If named, it is matched to the columns of `proportions_matrix` by name; otherwise by position. Every replicate needs at least 2 cells.
#'
#' @return A matrix of proportions with all proportions less than 1, modified proportions will be returned as nCells-1/nCells
#'
#' @export
#'
prevent_infinite <- function(proportions_matrix, nCell_vector){

  proportions_matrix <- as.matrix(proportions_matrix)

  if(any(is.na(nCell_vector))){
    stop('NAs found in nCell vector')
  }
  if(any(nCell_vector < 2)){
    stop('Cannot use an input where the number of cells in a replicate is less than 2')
  }
  if(ncol(proportions_matrix) != length(nCell_vector)){
    stop('The number of entries in the nCell vector, and the number of samples in the proportions matrix, do not match up')
  }
  if(any(is.na(proportions_matrix))){
    stop('NAs in proportions matrix')
  }
  if(any(proportions_matrix > 1) || any(proportions_matrix < 0)){
    stop('proportions matrix must values between 0 and 1')
  }

  nCell_vector <- match_ncells(proportions_matrix, nCell_vector)

  ## largest proportion short of 1 that each replicate can observe
  max_prop <- (nCell_vector - 1) / nCell_vector

  is_one <- which(proportions_matrix == 1, arr.ind = TRUE)
  proportions_matrix[is_one] <- max_prop[is_one[, 2]]

  return(proportions_matrix)

}





#' plot the relationship between proportions and log-counts in the original dataset
#'
#' @param Prop2Count_object a Prop2Count object, from [create_Prop2Count()]
#' @param replicate Either 'highest', 'random', or the name of a replicate. 'highest' plots the replicate with the most cells (the first, if tied), and 'random' plots a random replicate
#' @param model a character string indicating which transformation model to use. Current options are 'logit' and 'poisson'
#'
#' @importFrom graphics plot lines
#' @export
#' @return Called for its side effect of drawing a plot. Invisibly returns the name of the replicate that was plotted.
Plot_prop2count <- function(Prop2Count_object, replicate = 'highest', model = c('logit', 'poisson')){

  if(!is(Prop2Count_object, 'Prop2Count')){
    stop('Prop2Count_object must be a Prop2Count object')
  }
  model <- match.arg(model)
  if(!is.character(replicate) || length(replicate) != 1){
    stop("replicate must be 'highest', 'random', or a single replicate name")
  }

  counts <- Prop2Count_object@aggregated_counts
  proportions <- Prop2Count_object@proportions
  nCells <- Prop2Count_object@nCells

  if(replicate == 'highest'){
    replicate <- names(nCells)[which.max(nCells)]
  } else if(replicate == 'random'){
    replicate <- sample(names(nCells), size = 1)
  } else if(!replicate %in% names(nCells)){
    stop('replicate "', replicate, '" not found')
  }

  line_prop <- seq(0.001,.999, 0.001)
  line_model <- switch(model,
                       logit = log(line_prop/(1-line_prop)),
                       poisson = log(log(1/(1-line_prop))))

  nCell_replicate <- as.numeric(nCells[replicate])
  counts_replicate <- counts[, replicate]
  proportions_replicate <- proportions[, replicate]

  in_range <- proportions_replicate > 0 & proportions_replicate < 1
  counts_replicate <- counts_replicate[in_range]
  proportions_replicate <- proportions_replicate[in_range]

  plot(proportions_replicate, log(counts_replicate), main = paste(replicate, model, 'model'),
       xlab = 'proportion of non-zero cells', ylab = 'log(counts)')
  lines( x = line_prop,
         y = (line_model) + (log(nCell_replicate)) , col = 'red', lwd = 2)

  invisible(replicate)
}


## Validate the number of cells per replicate.
## Errors if any replicate has fewer than 2 cells: its proportions can only be
## 0 or 1, and a proportion of 1 cannot be moved below 1 without becoming 0.
## Warns (class 'prop2count_small_replicate_warning') if any has fewer than 10
## cells, since proportions from so few cells are very coarse.
check_ncells <- function(nCells, min_error = 2, min_warn = 10){

  describe <- function(bad){
    labels <- if(is.null(names(nCells))) as.character(which(bad)) else names(nCells)[bad]
    shown <- paste0(labels, ' (', as.numeric(nCells)[bad], ')')
    if(length(shown) > 5){
      shown <- c(shown[1:5], paste('and', length(shown) - 5, 'more'))
    }
    paste(shown, collapse = ', ')
  }

  too_few <- as.numeric(nCells) < min_error
  if(any(too_few)){
    stop(sum(too_few), ' replicate(s) have fewer than ', min_error, ' cells: ',
         describe(too_few),
         '. At least ', min_error, ' cells per replicate are needed to calculate finite counts.',
         call. = FALSE)
  }

  few <- as.numeric(nCells) < min_warn
  if(any(few)){
    warning(structure(
      class = c('prop2count_small_replicate_warning', 'warning', 'condition'),
      list(message = paste0(
        sum(few), ' replicate(s) have fewer than ', min_warn, ' cells: ',
        describe(few),
        '. Proportions from so few cells are coarse and can create artifactual counts; ',
        'consider raising min_cells or merging these replicates.'),
        call = NULL)
    ))
  }

  invisible(TRUE)
}
