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

