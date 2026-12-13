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

# Deprecated 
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

# Deprecated
build.lt.matrix.dependencies.optimized <- function(mat, C) {
  stopifnot(is.matrix(mat), C >= 0)
  
  N <- ncol(mat)
  out <- matrix(0, nrow = N, ncol = N)
  
  # Diagonal: still depends on i, so compute separately
  if (C >= 0) {
    for (i in seq_len(N)) {
      out[i, i] <- sum(choose(N - i, 0:C))
    }
  }
  
  # Off-diagonal: one value per column k, repeated below the diagonal
  if (C >= 1 && N > 1) {
    column_values <- vapply(
      seq_len(N - 1),
      function(k) sum(choose(N - k - 1, 0:(C - 1))),
      numeric(1)
    )
    
    for (k in seq_len(N - 1)) {
      out[(k + 1):N, k] <- column_values[k]
    }
  }
  
  out
}

#Currently used
build.lt.matrix.dependencies.row.optimized <- function(stratum, subjects) {
  
  n <- length(stratum)
  
  total.responses <- sum(stratum)
  c <- total.responses %/% subjects
  
  out <- matrix(0, nrow = n, ncol = n)
  
  # Diagonal: still depends on i, so compute separately
  if (c >= 0) {
    for (i in seq_len(n)) {
      out[i, i] <- sum(choose(n - i, 0:c))
    }
  }
  
  # Off-diagonal: one value per column k, repeated below the diagonal
  if (c >= 1 && n > 1) {
    column_values <- vapply(
      seq_len(n - 1),
      function(k) sum(choose(n - k - 1, 0:(c - 1))),
      numeric(1)
    )
    
    for (k in seq_len(n - 1)) {
      out[(k + 1):n, k] <- column_values[k]
    }
  }
  
  out
}
