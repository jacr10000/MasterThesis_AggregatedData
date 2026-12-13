# Set the working directory
source("transformations.R")
source("Utils.R")

# Import data and convert to ftable
farms.df <- read.csv("farms.csv", header=TRUE)
farms.df

farms.xtabs <- xtabs(Freq~v1+v2+v3, data=farms.df)
farms.xtabs

farms.ftable <- ftable(farms.xtabs, col.vars="v3")

farms.ftable

# Lower-triangular matrix (example only)
(transform.matrix <- build.lt.matrix.dependencies.row.optimized(farms.ftable[3,], 22))

# Number of respondents
z = list(42, 27, 22, 27, 53, 42, 20, 29)

# Transformed table
(expanded.table <- original.to.expanded(farms.ftable, z)$ftable)

# Additional Organization
expanded.df <- data.frame(expanded.table)
expanded.df$v2 <- as.numeric(expanded.df$v2)
names(expanded.df)[names(expanded.df) == "v1"]   <- "Education"
names(expanded.df)[names(expanded.df) == "v2"]   <- "FarmSize"
names(expanded.df)[names(expanded.df) == "v3"]   <- "Categories"
names(expanded.df)[names(expanded.df) == "Freq"] <- "Y_transformed"
expanded.df


#  Beginning testing

null.model <- glm(
  Y_transformed ~ 0 + factor(Categories),
  family = poisson(link = "log"),
  data = expanded.df
)

linS.model <- glm(
  Y_transformed ~ 0 + factor(Categories) + Categories*FarmSize - FarmSize,
  family = poisson(link = "log"),
  data = expanded.df
)

catS.model <- glm(
  Y_transformed ~ 0 + factor(Categories) + Categories*factor(FarmSize) - factor(FarmSize),
  family = poisson(link = "log"),
  data = expanded.df
)

catE.model <- glm(
  Y_transformed ~ 0 + factor(Categories) + Categories*Education - Education,
  family = poisson(link = "log"),
  data = expanded.df
)

linS.catE.model <- glm(
  Y_transformed ~ 0 + factor(Categories) + Categories*Education + Categories*FarmSize - Education - FarmSize,
  family = poisson(link = "log"),
  data = expanded.df
)

linS.catE.interaction.model <- glm(
  Y_transformed ~ 0 + factor(Categories) + Categories*Education + Categories*FarmSize - Education - FarmSize + Categories*Education*FarmSize,
  family = poisson(link = "log"),
  data = expanded.df
)

summary(linS.model)

# Ending testing







# Beginning bar chart

library(ggplot2)

null.deviance <- rep(c(78.3, 476.8, 478.0), 5)


Effects <- c(rep("Lin(S)", 3), rep("Cat(S)", 3), rep("Cat(E)", 3), rep("Lin(s) + Cat(E)", 3), rep("Lin(S)*Cat(E)", 3) )
Models <- rep(c("Marginal Logit" , "Random Effects" , "Transformation + log-linear"), 5)
Deviances <- c(34.5, 414.0, 341.3,
               27.2, 406.1, 272.1,
               69.4, 467.7, 414.4,
               26.3, 405.3, 277.7,
               20.7, 398.3, 217.1)
Deviances.ratios <- Deviances*100/null.deviance
data <- data.frame(Effects,Models,Deviances.ratios)
data$Effects <- factor(data$Effects,
                       levels = c("Lin(S)", "Cat(S)", "Cat(E)",
                                  "Lin(s) + Cat(E)",
                                  "Lin(S)*Cat(E)"))

data$Models <- factor(data$Models,
                      levels = c("Random Effects","Transformation + log-linear",
                                 "Marginal Logit"))

model_cols <- c("Marginal Logit"              = "#1f77b4",
                "Random Effects"              = "#ff7f0e",
                "Transformation + log-linear" = "#d62728")


ggplot(data, aes(fill = Models, y = Deviances.ratios, x = Effects)) +
  geom_bar(position = "dodge", stat = "identity") +
  scale_fill_manual(values = model_cols) +
  labs(y="Deviance ratios (%)") + 
  theme(legend.position = "bottom")

# Ending bar chart






# Beginning Line Chart

library(ggplot2)
library(dplyr)

lvls <- c("Random Effects", "Transformation + log-linear", "Marginal Logit")

model_cols <- c("Random Effects"              = "#ff7f0e",
                "Transformation + log-linear" = "#d62728",
                "Marginal Logit"              = "#1f77b4")

df <- data.frame(
  j = rep(1:5, 3),
  method = rep(c("Marginal Logit", "Random Effects", "Transformation + log-linear"),
               each = 5),
  estimate = c( 1.069,  0.147, -0.168, -0.185, -0.204,
                1.144,  0.080, -0.214, -0.248, -0.268,
                0.520, -0.081, -0.198, -0.176, -0.226),
  se       = c( 0.174, 0.106, 0.109, 0.102, 0.106,
                0.191, 0.123, 0.125, 0.119, 0.126,
                0.067, 0.044, 0.043, 0.041, 0.044)
) %>%
  mutate(method = factor(method, levels = lvls),
         lower = estimate - 1.96 * se,
         upper = estimate + 1.96 * se)

bench <- filter(df, method != "Transformation + log-linear")
dodge <- position_dodge(width = 0.5)

p <- ggplot(df, aes(x = factor(j), y = estimate, colour = method, shape = method)) +
  geom_errorbar(data = bench, aes(ymin = lower, ymax = upper),
                width = 0.15, position = dodge, , show.legend = FALSE) +
  geom_point(size = 2.8, position = dodge) +
  scale_x_discrete(labels = function(x) paste0("k = ", x)) +
  scale_colour_manual(values = model_cols) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  labs(x = "Information Source",
       y = expression(beta[j]^S),
       colour = "Model", shape = "Model") +
  theme(legend.position = "bottom",
        legend.key = element_blank())

print(p)
ggsave("slope_estimates.pdf", p, width = 7, height = 4.5)

# End line chart

