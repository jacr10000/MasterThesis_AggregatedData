source("utils.R")
library(nnls)

raw.to.expanded <- function(ftable) {
  # Input: ftable
  # Output: list
  
  # Returns the transformed ftable
  # and the original ordering of elements
  ftable.dims <- dim(ftable)
  order.matrix <- matrix(0, nrow=ftable.dims[1], ncol=ftable.dims[2])
  lt.matrix <- build.lt.matrix(ftable)

  for (i in 1:ftable.dims[1]) {
    
    product.and.order <- matrix.product.with.ordering(ftable[i,],
                                                      lt.matrix)
    ftable[i,] <- unlist(as.list(product.and.order[[1]]))
    order.matrix[i,] <- product.and.order[[2]]
    
  }
  return(list(ftable = ftable, order = order.matrix))
}

expanded.to.raw <- function(ftable, order.matrix) {
  # Input: ftable, dataframe
  # Output: ftable
  
  ftable.dims <- dim(ftable)
  inverse.lt.matrix <- solve(build.lt.matrix(ftable))
  
  for (i in 1:ftable.dims[1]) {
    ftable.row <- ftable[i,]
    ith.row.order <- order.matrix[i,]
    product <- matrix.product.accepts.order(ftable.row, 
                                            inverse.lt.matrix,
                                            ith.row.order)
    ftable[i,] <- unlist(as.list(product))
  }
  return(ftable)
}

least.square.transformation <- function(ftable, order.matrix) {
  ftable.dims <- dim(ftable)
  lt.matrix <- build.lt.matrix(ftable)
  
  for (i in 1:ftable.dims[1]) {
    ftable.row <- ftable[i,]
    ith.row.order <- order.matrix[i,]
    ftable.row.ordered <- sort(ftable.row)
    least.squares <- nnls::nnls(lt.matrix, ftable.row.ordered)
    least.squares.row <- stats::coef(least.squares)
    
    least.squares.ordered <- unsort.using.index(least.squares.row, ith.row.order)
    ftable[i,] <- least.squares.ordered
    }
  
  return(ftable)
}