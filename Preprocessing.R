## STEP 1: data exploration
# Reading a csv file
data <- read.csv("NHANES_20212023_merged_filtered 1 kopie.csv")

# summary of the data
summary(data)

# more detailed summary of the data
install.packages("skimr")
library(skimr)
skim(data)

# check for missing values and create summary table
install.packages("tidyverse")
library(tidyverse)

missing_summary <- data %>%
  summarise(across(everything(), ~ sum(is.na(.)))) %>%
  pivot_longer(everything(),
               names_to = "Variable",
               values_to = "Missing_Values") %>%
  mutate(Missing_Percentage = (Missing_Values / nrow(data)) * 100) %>%
  arrange(desc(Missing_Percentage))
print(missing_summary)

# visualisation of the percentage of missing values
missing_summary %>%
  ggplot(aes(x = reorder(Variable, Missing_Percentage), y = Missing_Percentage)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(title = "Percentage of missing values",
       x = "Variables", y = "Percentage of Missing Values") +
  theme_minimal()

# type of missing data: MCAR (completely at random) or MAR (predictable from
# other observed variables). Tested in STEP 2.


## STEP 2: data pre-processing (20 chosen features)

# ---- 2.1 Features and target group ------------------------------------------
features <- c("LBXTC","LBDHDD","LBXSTR","LBXSGL","LBXGH","LBXSCR","LBXSBU","LBXSUA",
              "LBXSNASI","LBXSKSI","LBXSCLSI","LBXSC3SI","LBXSCA","LBXSPH","LBXMAGN",
              "LBXHSCRP","LBXSATSI","LBXSASSI","LBXSGTSI","LBXSAPSI")

nieuwe_data <- data %>%
  mutate(
    # mean from the 3 systolic blood pressure measurements
    SBP_mean = rowMeans(across(c(BPXOSY1, BPXOSY2, BPXOSY3)), na.rm = TRUE),
    # NaN (lacking all measurements) replacing by NaN
    SBP_mean = ifelse(is.nan(SBP_mean), NA, SBP_mean)
  ) %>%
  # men aged 20-39, with a known SBP
  filter(RIAGENDR == 1, RIDAGEYR >= 20, RIDAGEYR <= 39, !is.na(SBP_mean)) %>%
  # age stays as a covatiate (no biomarker)
  select(SBP_mean, RIDAGEYR, all_of(features))

nrow(nieuwe_data)   # amount of men aged 20-39 with SBP


# ---- 2.2 Missing values: filter on max 50% ------------------------------
miss <- sapply(nieuwe_data[features], function(x) mean(is.na(x)) * 100)
sort(miss, decreasing = TRUE)

features_keep <- names(miss[miss <= 50])
length(features_keep)   # amount of biomarkers that remain 

# rows without any lab value removed (kNN) (kNN has then nothing to base it on)
bloodmarkers <- features_keep
sum(rowSums(!is.na(nieuwe_data[bloodmarkers])) == 0)   #amount of rows to delete

nieuwe_data_clean <- nieuwe_data %>%
  select(SBP_mean, RIDAGEYR, all_of(features_keep)) %>%
  filter(if_any(all_of(bloodmarkers), ~ !is.na(.x)))

nrow(nieuwe_data_clean)   

# ---- 2.3 Outliers: observing, not deleting ---------------------------
outlier_table <- sapply(nieuwe_data_clean[features_keep], function(x) {
  Q   <- quantile(x, c(.25, .75), na.rm = TRUE)
  IQR <- Q[2] - Q[1]
  sum(x < Q[1] - 1.5 * IQR | x > Q[2] + 1.5 * IQR, na.rm = TRUE)
})
outlier_table
# Not deleted: extreme values can be real biology
boxplot(nieuwe_data_clean[features_keep],
        main = "Boxplots of selected features",
        las = 2,
        col = "lightblue",
        outline = TRUE)

# ---- 2.4 Log-transformation ---------------------------
# Comparison raw and logged distribution for every candidate
for (feature in features_keep) {
  hist(nieuwe_data_clean[[feature]],
       main = feature,
       xlab = "Values",
       col = "lightblue",
       breaks = 30)
}
# LBXSTR
ggplot(nieuwe_data_clean,aes(x=LBXSTR))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXSTR",x= "LBXSTR",y="Frequency")+
  theme_minimal()

ggplot(nieuwe_data_clean,aes(x=log(LBXSTR)))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXSTR",x= "LBXSTR",y="Frequency")+
  theme_minimal()

nieuwe_data_clean$LBXSTR <- log(nieuwe_data_clean$LBXSTR)

#LBXHSCRP
ggplot(nieuwe_data_clean,aes(x=LBXHSCRP))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXHSCRP",x= "LBXHSCRP",y="Frequency")+
  theme_minimal()

ggplot(nieuwe_data_clean,aes(x=log(LBXHSCRP)))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXHSCRP",x= "LBXHSCRP",y="Frequency")+
  theme_minimal()

nieuwe_data_clean$LBXHSCRP <- log(nieuwe_data_clean$LBXHSCRP)

#LBXSGTSI
ggplot(nieuwe_data_clean,aes(x=LBXSGTSI))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXSGTSI",x= "LBXSGTSI",y="Frequency")+
  theme_minimal()

ggplot(nieuwe_data_clean,aes(x=log(LBXSGTSI)))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXSGTSI",x= "LBXSGTSI",y="Frequency")+
  theme_minimal()

nieuwe_data_clean$LBXSGTSI <- log(nieuwe_data_clean$LBXSGTSI)

#LBXSATSI
ggplot(nieuwe_data_clean,aes(x=LBXSATSI))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXSATSI",x= "LBXSATSI",y="Frequency")+
  theme_minimal()

ggplot(nieuwe_data_clean,aes(x=log(LBXSATSI)))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXSATSI",x= "LBXSATSI",y="Frequency")+
  theme_minimal()

nieuwe_data_clean$LBXSATSI <- log(nieuwe_data_clean$LBXSATSI)
# LBXSASSI
ggplot(nieuwe_data_clean,aes(x=LBXSASSI))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXSASSI",x= "LBXSASSI",y="Frequency")+
  theme_minimal()

ggplot(nieuwe_data_clean,aes(x=log(LBXSASSI)))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",alpha=0.7)+
  labs(title="Histogram of LBXSASSI",x= "LBXSASSI",y="Frequency")+
  theme_minimal()

nieuwe_data_clean$LBXSASSI <- log(nieuwe_data_clean$LBXSASSI)


# ---- 2.5 Normalisation (z-score) --------------------------
# Only the biomarkers; SBP_mean and age keep their own unit
nieuwe_data_clean <- nieuwe_data_clean %>%
  mutate(across(all_of(features_keep), ~ as.numeric(scale(.x))))

# ---- 2.6 kNN-imputation --------------------------------------------------
install.packages("VIM")
library(VIM)

set.seed(123)   # reproducible 
knn_imputed_data <- VIM::kNN(
  nieuwe_data_clean,
  variable = features_keep,                      # only fill in the biomarkers
  dist_var = c(features_keep, "RIDAGEYR"),       # distance: biomarkers + age
  # NOT SEQN and NOT SBP_mean
  k = 5,
  imp_var = FALSE
)

colSums(is.na(knn_imputed_data))   # check: all biomarkers 0 NA

## QC PCA plot 
pca_data <- knn_imputed_data[,features_keep]
pca <-prcomp(pca_data,center= TRUE, scale=FALSE)
summary(pca)

sbp_groep <- cut(knn_imputed_data$SBP_mean,
                 breaks=c(-Inf,120,130,Inf),
                 labels=c("<120","120-129",">=130"),
                 right=FALSE)
kleuren <- c("lightgreen","lightblue","lightpink")
var_expl <-summary(pca)$importance[2,]*100 
plot(pca$x[, 1], pca$x[, 2],
     pch = 20,
     col = kleuren[sbp_groep],
     xlab = paste0("PC1 (", round(var_expl[1], 1), "%)"),
     ylab = paste0("PC2 (", round(var_expl[2], 1), "%)"),
     main = "PCA van biomarkers, gekleurd op SBP")
legend("topright", legend = levels(sbp_groep),
       col = kleuren, pch = 20, title = "SBP (mmHg)")


## Part 3 - Multiple testing study 
# 3.1 - Screening all the biomarkers
analysis_data <- knn_imputed_data
features_keep   # controle which biomarkers are present

#3.2 - Univariate linear regression for every biomarker
results <- lapply(features_keep, function(var){
  
  fit <- lm(
    as.formula(paste("SBP_mean ~", var)),
    data = analysis_data
  )
  
  coef_table <- summary(fit)$coefficients
  
  data.frame(
    Biomarker = var,
    Beta = coef_table[2,1],
    SE = coef_table[2,2],
    t_value = coef_table[2,3],
    p_value = coef_table[2,4]
  )
})

results_df <- do.call(rbind, results)
results_df

#3.2 - Multiple testing for all biomarkers
features_test <- features_keep

results <- data.frame()

for(feature in features_test){
  formula <- as.formula(
    paste("SBP_mean ~ RIDAGEYR +", feature)
  )
  
  fit <- lm(formula, data = knn_imputed_data)
  
  coef_table <- summary(fit)$coefficients
  
  pvalue <- coef_table[feature,"Pr(>|t|)"]
  beta <- coef_table[feature, "Estimate"]
  
  results <- rbind(
    results,
    data.frame(
      Feature = feature,
      Beta = beta,
      P_value = pvalue
    )
  )
}

results %>%
  arrange(P_value)

#3.3 - Multiple testing correction 
results$FDR <- p.adjust(
  results$P_value,
  method = "BH"        #Benjamini-Hochberg method
)

results %>%
  arrange(FDR)

#3.4 - Selection significant biomarker
significant_results <- results %>%
  filter(FDR < 0.05) %>%
  arrange(FDR)

significant_results

significant_results <- results %>%
  filter(FDR < 0.05) %>%
  arrange(FDR)

significant_results

#3.5 - Visualisation 
#Volcano plot
library(ggplot2)

ggplot(results,
       aes(x = Beta,
           y = -log10(FDR))) +
  
  geom_point(size = 3) +
  
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed",
    color = "red"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Association of cardiometabolic biomarkers with SBP",
    x = "Regression coefficient (β)",
    y = "-log10(FDR)"
  )

#forest plot
library(ggplot2)

results %>%
  arrange(Beta) %>%
  ggplot(aes(x = Beta,
             y = reorder(Feature, Beta))) +
  geom_point(size = 3) +
  theme_minimal() +
  labs(
    title = "Effect of biomarkers on SBP",
    x = "Regression coefficient (β)",
    y = "Biomarker"
  )

#forest plot with 95% confidence interval 
library(dplyr)
library(ggplot2)

results_ci <- data.frame()

for(feature in features_keep){
  
  formula <- as.formula(
    paste("SBP_mean ~ RIDAGEYR +", feature)
  )
  
  fit <- lm(formula, data = knn_imputed_data)
  
  beta <- coef(fit)[feature]
  
  ci <- confint(fit)[feature, ]
  
  results_ci <- rbind(
    results_ci,
    data.frame(
      Feature = feature,
      Beta = beta,
      CI_low = ci[1],
      CI_high = ci[2]
    )
  )
}

ggplot(results_ci,
       aes(x = Beta,
           y = reorder(Feature, Beta))) +
  
  geom_point(size = 3) +
  
  geom_errorbarh(
    aes(xmin = CI_low,
        xmax = CI_high),
    height = 0.2
  ) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "red"
  ) +
  
  theme_minimal() +
  
  labs(
    title = "Association between biomarkers and SBP",
    x = "Regression coefficient (β)",
    y = "Biomarker"
  )
