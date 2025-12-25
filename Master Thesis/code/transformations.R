source("utils.R")

raw.to.expanded <- function(ftable) {
  # Input: ftable
  # Output: list
  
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

