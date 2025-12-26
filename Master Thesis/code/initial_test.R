
(education <- factor(c(rep("No", 20), rep("Yes", 20)), 
                     levels = c("No", "Yes")))
(pigs <- (rep(c(rep(1, 5), rep(2, 5), 
                  rep(3, 5), rep(4, 5)), 2)))
(source <- factor(rep(c("A", "B", "C", "D", "E"), 8)))

(values <- c(2, 13, 18, 22, 17,
             2, 15, 10, 11, 15, 
             7, 10, 10, 14, 11, 
             13, 10, 7, 14, 7, 
             3, 16, 21, 33, 22, 
             2, 10, 15, 22, 10, 
             1, 7, 7, 7, 6, 
             14, 9, 7, 8, 5))

table <- data.frame(v1 = education, v2 = pigs, v3 = source, v4 = values)
table
MLEs <- xtabs(v4 ~ v1 + v3 + v2,data=table)
MLEs
old_table <- ftable(MLEs, col.vars = "v3")
old_table
old_dataframe <- data.frame(old_table)
old_dataframe$v2 <- as.numeric(old_dataframe$v2)
(old_dataframe)

old.glm <- glm(Freq~v1+v2+v3, 
               family=poisson(link="log"), 
               data=old_dataframe)

sort_with_index <- function(x, decreasing = FALSE) {
  o <- order(x, decreasing = decreasing)  # indices that sort x [web:104]
  return(list(sorted = x[o], order = o))
}

unsort_using_index <- function(sorted_x, order_idx) {
  inv <- integer(length(order_idx))
  inv[order_idx] <- seq_along(order_idx)  # inverse permutation
  return(sorted_x[inv])
}

# Function for building the lower-triangular matrix
build.lt.matrix <- function(matrix) {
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

# Function to multiply the lower triangular matrix and the sorted vector of counts
# sorts the resulting vector back to its original position and outputs order vector
matrix.product.with.ordering <- function(x, matrix) {
  sorted.row <- sort_with_index(x)
  mat.mul <- matrix %*% sorted.row$sorted
  mat.mul.reordered <- unsort_using_index(mat.mul, sorted.row$order)
  return(list(mat.mul.reordered, sorted.row$order))
}

# Function to multiply the lower triangular matrix and the sorted vector of counts
# sorts the resulting vector back to its original position
matrix.product <- function(x, matrix) {
  sorted.row <- sort_with_index(x)
  mat.mul <- matrix %*% sorted.row$sorted
  mat.mul.reordered <- unsort_using_index(mat.mul, sorted.row$order)
  return(mat.mul.reordered)
}

# Function to multiply the lower triangular matrix and the sorted (chosen) vector of counts
# sorts the resulting vector back to its original position
matrix.product.accepts.order <- function(x, matrix, x_order) {
  # permute x
  sorted.row <- x[x_order]
  
  # multiply: result has same length as x
  mat.mul <- matrix %*% sorted.row   # column vector (matrix)
  
  # drop to plain numeric vector
  mat.mul <- as.vector(mat.mul)
  
  # inverse permutation: order(x_order) undoes [x_order]
  result <- mat.mul[order(x_order)]
  
  return(result)
}

# Function to create new ftable (inherits row labels)
transform_ftable <- function(x) {
  stopifnot(inherits(x, "ftable"))
  
  lower.matrix <- build.lt.matrix(x)
  X <- unclass(x)
  
  # Apply your custom multiplication to each row
  Yt <- apply(X, 1, function(r) matrix.product(as.vector(r), lower.matrix))  # returns q x n
  Y  <- t(Yt)                                                             # n x q
  
  # Dimnames: keep rownames; pick sensible colnames
  rown <- rownames(X)
  coln <- if (!is.null(colnames(lower.matrix))) colnames(lower.matrix) else colnames(X)
  dimnames(Y) <- list(rown, coln)
  
  structure(
    Y,
    class    = "ftable",
    row.vars = attr(x, "row.vars"),
    col.vars = attr(x, "col.vars")
  )
}

# Function to create list: new ftable (inherits row labels) & rows' order
transform_ftable <- function(x) {
  stopifnot(inherits(x, "ftable"))
  
  lower.matrix <- build.lt.matrix(x)
  X <- unclass(x)
  
  ## Apply: get BOTH vectors per row
  # matrix.product(v, lower.matrix) must now return list(v1, v2) or a 2-element vector-like structure
  res_list <- apply(
    X, 1,
    function(r) matrix.product.with.ordering(as.vector(r), lower.matrix)
  )
  # 'res_list' is a list (one element per row), each element is list(v1, v2)
  
  # Extract first and second vectors separately and row-bind them
  first_mat  <- t(vapply(res_list, `[[`, numeric(length(res_list[[1]][[1]])), 1))
  second_mat <- t(vapply(res_list, `[[`, numeric(length(res_list[[1]][[2]])), 2))
  
  # Dimnames for the first matrix (as before)
  rown <- rownames(X)
  # assuming you meant lower.matrix here, not lt.matrix
  coln <- if (!is.null(colnames(lower.matrix))) colnames(lower.matrix) else colnames(X)
  
  dimnames(first_mat)  <- list(rown, coln)
  dimnames(second_mat) <- list(rown, coln)  # or different colnames if appropriate
  
  # Wrap the first matrix as ftable (same as original behavior)
  first_ftable <- structure(
    first_mat,
    class    = "ftable",
    row.vars = attr(x, "row.vars"),
    col.vars = attr(x, "col.vars")
  )
  
  # Return both: original-style ftable + second numeric matrix
  list(
    first_ftable,
    second_mat
  )
}

new_table <- transform_ftable(old_table)[1]
row_order <- transform_ftable(old_table)[2]
order_matrix <- row_order[[1]]

new_dataframe <- data.frame(new_table)
new_dataframe$v2 <- as.numeric(new_dataframe$v2)

new.glm <- glm(Freq~v1*v2*v3, 
                family=poisson(link="log"), 
                data=new_dataframe)

old.glm <- glm(Freq~v1+v2+v3, 
                family=poisson(link="log"), 
                data=old_dataframe)
summary(new.glm)
new.glm.step <- step(new.glm, direction="backward")
summary(new.glm.step)


old_table
old_dataframe$Freq
old.glm$fitted.values
old.glm$fitted.values - old_dataframe$Freq

plot(old.glm$fitted.values, old_dataframe$Freq) 
abline(0,1,col="red")

fitted.dataframe <- new_dataframe
fitted.dataframe$Freq <- new.glm$fitted.values
fitted.dataframe

fitted.tabs <- xtabs(Freq ~ v1 + v3 + v2,data=fitted.dataframe)

fitted.ftable <- ftable(fitted.tabs, col.vars = "v3")
fitted.ftable

test_list
fitted.ftable.copy <- fitted.ftable

for (i in 1:dim(fitted.ftable)[1]) {
  ftable.row <- fitted.ftable[i,]
  ith_row_order <- order_matrix[i,]
  inverse <- solve(build.lt.matrix(fitted.ftable))
  
  return.to.map <- matrix.product.accepts.order(ftable.row, inverse, ith_row_order)
  #sort.back <- unsort_using_index(return.to.map, ith_row_order)
  fitted.ftable.copy[i,] <- unlist(as.list(return.to.map))
}

fitted.unclassed <- unclass(fitted.ftable.copy)          # drop 'ftable' class, keep matrix-like structure
fitted.vector <- as.vector(fitted.unclassed)        # or: v <- c(m)
fitted.vector

old_dataframe_arranged <- old_dataframe[with(old_dataframe, order(v3, v1, v2)), ]
old_dataframe_arranged
plot(fitted.vector, old_dataframe_arranged$Freq) 
abline(0,1,col="red")

# Mean Absolute Error for new method = 2.55
sum(abs(fitted.vector - old_dataframe_arranged$Freq))/40

# Mean Absolute Error for old method = 6.70
sum(abs(old.glm$fitted.values - old_dataframe$Freq))/40


plot(new.glm$fitted.values, new_dataframe$Freq) 
abline(0,1,col="red")

new.glm.step <- step(new.glm, direction="backward")
old.glm.step <- step(old.glm, direction="backward")

plot(pre.glm.step$fitted.values, old_dataframe$Freq) 
abline(0,1,col="red")

plot(new.glm.step$fitted.values, new_dataframe$Freq) 
abline(0,1,col="red")

summary(old.glm.step)
summary(new.glm.step)


library("MASS")

glm.old.NB <- glm.nb(Freq~v1*v2*v3, data=old_dataframe)
summary(glm.old.NB) 

glm.new.NB <- glm.nb(Freq~v1*v2*v3, data=new_dataframe)
summary(glm.new.NB) 

plot(glm.old.NB$fitted.values, old_dataframe$Freq) 
abline(0,1,col="red")

plot(glm.new.NB$fitted.values, new_dataframe$Freq) 
abline(0,1,col="red")
