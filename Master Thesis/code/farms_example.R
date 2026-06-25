source("transformations.R")
source("Utils.R")

# Import data and convert to ftable
farms.df <- read.csv("farms.csv", header=TRUE)
farms.df

farms.xtabs <- xtabs(Freq~v1+v2+v3, data=farms.df)
farms.xtabs

farms.ftable <- ftable(farms.xtabs, col.vars="v3")
farms.ftable

results_table <- list()
results_table[[1]] <- data.frame("Number of dependencies"="a", 
                        "Residual Deviance"="b", 
                        "Null Deviance"="c",
                        "Degrees of Freedom"="d")
results_table

class(transform.matrix)
# Lower-triangular matrix
#for (dep in 1:dim(farms.ftable[2])){
transform.matrix <- build.lt.matrix.dependencies(farms.ftable, 0)
transform.matrix

# Transformed table
expanded.table <- original.to.expanded(farms.ftable, 0)

expanded.df <- data.frame(expanded.table$ftable)
expanded.df$v2 <- as.numeric(expanded.df$v2)
expanded.df

# Independence Model fitting (before and after)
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

for (dep in 0:dim(farms.ftable)[2]){
  expanded.table <- original.to.expanded(farms.ftable, dep)
  expanded.df <- data.frame(expanded.table$ftable)
  expanded.df$v2 <- as.numeric(expanded.df$v2)
  
  glm.medium <- glm(Freq~v1+v2+v3, 
                    family=poisson, 
                    data=expanded.df)
  summary(glm.medium)
  
  results_table[[dep+1]] <- data.frame("Number of dependencies"=dep, 
                                   "Residual Deviance"=glm.medium$deviance,
                                   "Null Deviance"=glm.medium$null.deviance,
                                   "AIC"=AIC(glm.medium),
                                   "BIC"=BIC(glm.medium)
                                   )
}
results_table
combined <- do.call(rbind, results_table)
combined

plot(combined$Number.of.dependencies, combined$BIC)
abline(0,1,col="red")