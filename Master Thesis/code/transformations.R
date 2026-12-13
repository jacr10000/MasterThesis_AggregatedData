source("utils.R")
library(nnls)

original.to.expanded <- function(ftable, z) {
  # Input: ftable
  # Output: list [ftable, order matrix]
  
  # Returns the transformed ftable
  # and the original ordering of elements
  ftable.dims <- dim(ftable)
  order.matrix <- matrix(0, nrow=ftable.dims[1], ncol=ftable.dims[2])

  for (i in 1:ftable.dims[1]) {
    
    lt.matrix <- build.lt.matrix.dependencies.row.optimized(ftable[i,], z[[i]])
    
    product.and.order <- matrix.product.with.ordering(ftable[i,],
                                                      lt.matrix)
    ftable[i,] <- unlist(as.list(product.and.order[[1]]))
    order.matrix[i,] <- product.and.order[[2]]
    
  }
  return(list(ftable = ftable, order = order.matrix))
}

least.square.transformation <- function(ftable, order.matrix) {
  # Input: ftable with transformed counts, original order matrix
  # Output: ftable with expectations in original space
  
  # Performs least-squares to transform the expectations back to the original space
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
