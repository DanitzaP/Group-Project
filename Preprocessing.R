##STEP 1: data exploration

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
# other observed variables). Getoetst in STEP 2.


## STEP 2: data pre-processing (20 gekozen features)

# ---- 2.1 Features en doelgroep ------------------------------------------
features <- c("LBXTC","LBDHDD","LBXSTR","LBXSGL","LBXGH","LBXSCR","LBXSBU","LBXSUA",
              "LBXSNASI","LBXSKSI","LBXSCLSI","LBXSC3SI","LBXSCA","LBXSPH","LBXMAGN",
              "LBXHSCRP","LBXSATSI","LBXSASSI","LBXSGTSI","LBXSAPSI")

nieuwe_data <- data %>%
  mutate(
    # gemiddelde van 3 systolische bloeddrukmetingen
    SBP_mean = rowMeans(across(c(BPXOSY1, BPXOSY2, BPXOSY3)), na.rm = TRUE),
    # NaN (alle metingen ontbreken) vervangen door NA
    SBP_mean = ifelse(is.nan(SBP_mean), NA, SBP_mean)
  ) %>%
  # mannen van 20-39 jaar, met bekende SBP
  filter(RIAGENDR == 1, RIDAGEYR >= 20, RIDAGEYR <= 39, !is.na(SBP_mean)) %>%
  # leeftijd blijft erin als covariaat (geen biomarker)
  select(SEQN, SBP_mean, RIDAGEYR, all_of(features))

nrow(nieuwe_data)   # aantal mannen 20-39 jaar met SBP


# ---- 2.2 Missing values: filter op max 50% ------------------------------
miss <- sapply(nieuwe_data[features], function(x) mean(is.na(x)) * 100)
sort(miss, decreasing = TRUE)

features_keep <- names(miss[miss <= 50])
length(features_keep)   # aantal biomarkers dat overblijft 

# rijen zonder enige labwaarde verwijderen (kNN heeft dan niets om op te baseren)
bloodmarkers <- features_keep
sum(rowSums(!is.na(nieuwe_data[bloodmarkers])) == 0)   # aantal te verwijderen rijen

nieuwe_data_clean <- nieuwe_data %>%
  select(SEQN, SBP_mean, RIDAGEYR, all_of(features_keep)) %>%
  filter(if_any(all_of(bloodmarkers), ~ !is.na(.x)))

nrow(nieuwe_data_clean)   

# ---- 2.3 Outliers: bekijken, niet verwijderen ---------------------------
outlier_table <- sapply(nieuwe_data_clean[features_keep], function(x) {
  Q   <- quantile(x, c(.25, .75), na.rm = TRUE)
  IQR <- Q[2] - Q[1]
  sum(x < Q[1] - 1.5 * IQR | x > Q[2] + 1.5 * IQR, na.rm = TRUE)
})
outlier_table
# Niet verwijderd: extreme waarden kunnen echte biologie zijn.
boxplot(nieuwe_data_clean[features_keep],
        main = "Boxplots of selected features",
        las = 2,
        col = "lightblue",
        outline = TRUE)

# ---- 2.4 Log-transformatie ---------------------------
# Vergelijk voor elke kandidaat de ruwe en gelogde verdeling
for (feature in features_keep) {
  hist(nieuwe_data_clean[[feature]],
       main = feature,
       xlab = "Values",
       col = "lightblue",
       breaks = 30)
}
# LBXSTR
ggplot(nieuwe_data_clean,aes(x=LBXSTR))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",apha=0.7)+
  labs(title="Histogram of LBXSTR",x= "LBXSTR",y="Frequency")+
  theme_minimal()

ggplot(nieuwe_data_clean,aes(x=log(LBXSTR)))+
  geom_histogram(bins=100,fill="steelblue",color="lightblue",apha=0.7)+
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
# Alleen de biomarkers; SBP_mean en leeftijd houden hun eigen eenheid
nieuwe_data_clean <- nieuwe_data_clean %>%
  mutate(across(all_of(features_keep), ~ as.numeric(scale(.x))))

# ---- 2.6 kNN-imputatie --------------------------------------------------
install.packages("VIM")
library(VIM)

set.seed(123)   # reproduceerbaar
knn_imputed_data <- VIM::kNN(
  nieuwe_data_clean,
  variable = features_keep,                      # alleen biomarkers invullen
  dist_var = c(features_keep, "RIDAGEYR"),       # afstand: biomarkers + leeftijd
  # NIET SEQN en NIET SBP_mean
  k = 5,
  imp_var = FALSE
)

colSums(is.na(knn_imputed_data))   # controleer: alle biomarkers 0 NA
