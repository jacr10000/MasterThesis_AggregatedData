sort.with.index <- function(x) {
  # Input: list/vector
  # Output: list 
  
  # Returns the sorted list
  # and the list with its sorting indexes
  o <- order(x, decreasing = FALSE)  # indices that sort x
  return(list(sorted = x[o], order = o))
}

unsort.using.index <- function(x, order_idx) {
  # Input: list/vector, list
  # Output: list 
  
  # Returns the list sorted using the provided sorting indexes
  inv <- integer(length(order_idx))
  inv[order_idx] <- seq_along(order_idx)  # inverse permutation
  return(x[inv])
}

build.lt.matrix <- function(matrix) # OLD; NEW VERSION BELOW. DO NOT USE
  { 
  
  # Input: ftable
  # Output: matrix
  
  # Returns the lower triangular matrix 
  # using the input matrix's column dimension
  
  m <- dim(matrix)[2]
  df <- as.data.frame(matrix(0, nrow = m, ncol = m))
  for (i in 1:m) {
    df[i,i] <- 2^(m-i)
    if (i>1) {
      m.pred = i-1
      for (j in 1:m.pred) {
        df[i,j] <- 2^(m-j-1)
      }}}
  return(as.matrix(df))
}

matrix.product.with.ordering <- function(x, matrix) {
  # Input: list, matrix
  # Output: list
  
  # Returns the re-ordered product
  # and the original indexes for ordering
  sorted.row <- sort.with.index(x)
  mat.mul <- matrix %*% sorted.row$sorted
  mat.mul.reordered <- unsort.using.index(mat.mul, sorted.row$order)
  return(list(mat.mul.reordered, sorted.row$order))
}

matrix.product <- function(x, matrix) {
  # Input: list, matrix
  # Output: list
  
  # Returns the re-ordered product
  sorted.row <- sort.with.index(x)
  mat.mul <- matrix %*% sorted.row$sorted
  mat.mul.reordered <- unsort.using.index(mat.mul, sorted.row$order)
  return(mat.mul.reordered)
}

matrix.product.accepts.order <- function(x, matrix, x_order) {
  # Input: list, matrix, list
  # Output: list
  
  # Returns the product re-ordered to the indicated order
  
  # permute x
  sorted.row <- x[x_order]
  
  # multiply: result has same length as x
  mat.mul <- matrix %*% sorted.row  # column vector (matrix)
  
  # drop to plain numeric vector
  mat.mul <- as.vector(mat.mul)
  
  # inverse permutation: order(x_order) undoes [x_order]
  result <- mat.mul[order(x_order)]
  
  return(result)
}

build.lt.matrix.dependencies <- function(matrix, C) {
  # Input: N = dimension of square matrix, C = maximum number of dependencies
  # Output: lower triangular matrix
  
  # Returns the lower triangular matrix 
  # using the input matrix's column dimension
  
  N <- dim(matrix)[2]
  df <- as.data.frame(matrix(0, nrow = N, ncol = N))
  C.minus <- C-1
  
  for (i in 1:N){
    for (j in 0:C) {
      df[i,i] <- df[i,i] + choose(N-i, j)}
    
    m.pred = i-1
    if (C.minus>=0){
      if (i > 1){
        for (k in 1:m.pred){
          for (j in 0:C.minus){
            df[i,k] <- df[i,k] + choose(N-k-1, j)
          }
        }
      }
    }
    
  }
  return(as.matrix(df))
}
