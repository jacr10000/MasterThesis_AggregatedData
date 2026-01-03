source("transformations.R")

farms.df <- read.csv("farms.csv", header=TRUE)
farms.df

farms.xtabs <- xtabs(Freq~v1+v2+v3, data=farms.df)
farms.xtabs

farms.ftable <- ftable(farms.xtabs, col.vars="v3")
farms.ftable

transform.matrix <- build.lt.matrix(farms.ftable)
transform.matrix

expanded.table <- raw.to.expanded(farms.ftable)
expanded.table

expanded.df <- data.frame(expanded.table$ftable)
expanded.df$v2 <- as.numeric(expanded.df$v2)
expanded.df
farms.df
glm.before <- glm(Freq~v1+v2+v3, 
                  family=poisson, 
                  data=farms.df)
summary(glm.before)

glm.medium <- glm(Freq~v1+v2+v3, 
                  family=poisson, 
                  data=expanded.df)
summary(glm.medium)

plot(farms.df$Freq, glm.before$fitted.values)
abline(0,1,col="red")

plot(expanded.df$Freq, glm.medium$fitted.values)
abline(0,1,col="red")

transformed.expectations <- expanded.df
transformed.expectations$Freq <- glm.medium$fitted.values
transformed.expectations

transformed.expectations.xtabs <- xtabs(Freq~v1+v2+v3, 
                                        data=transformed.expectations)
transformed.expectations.xtabs

transformed.expectations.ftable <- ftable(transformed.expectations.xtabs, 
                                          col.vars="v3")
transformed.expectations.ftable

expectations <- expanded.to.raw(transformed.expectations.ftable, expanded.table$order)
expectations

plot(expanded.df$Freq, glm.medium$fitted.values)
abline(0,1,col="red")


# Non-Negative Least Squares
least.squares.expectations <- least.square.transformation(transformed.expectations.ftable, expanded.table$order)
least.squares.expectations

# Calculate coefficients' estimates
beta <- estimate.coefficients(least.squares.expectations, Freq~v1+v2+v3, numeric_vars=c("v2"))
beta


