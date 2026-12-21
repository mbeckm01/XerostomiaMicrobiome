# .libPaths( c( .libPaths(), "~/my_R_libs") )
library(nlme)
library(readxl)
library(dplyr)

setwd("X:/OralMedRsch/Abeoseh Flemister/MDPI IJMS Xerostomia microbiome Manuscript MB 10 29 2026/Revisions/")

microbiome_data <- read_excel("Xero-Microbiome RA data patient matched  females 10 percent MB 12 1 2026.xlsx")

microbiome_data <- relocate(microbiome_data, Group, Condition, Site, PatientID)
microbiome_data <- microbiome_data[,1:length(microbiome_data)-1] %>% as.data.frame()
colnames(microbiome_data)[7:length(microbiome_data)] <- make.names( colnames(microbiome_data[,7:length(microbiome_data)]), unique = T )
bacteria_cols <- colnames(microbiome_data)[7:length(microbiome_data)] 


non0_bacteria_cols = c()
all_0 <- c()

for(bact in bacteria_cols){
  if (sum(microbiome_data[bact]) != 0){non0_bacteria_cols <- append(non0_bacteria_cols, bact)
  }else(all_0 <- append(all_0, bact))
}

# 2. Fit lme() for each bacterium
results_list <- lapply(non0_bacteria_cols, function(bact) {
  
  form = as.formula(paste(bact, "~Group + Site"))
  
  # Fit model with random intercept for site (and sample_id if repeated measures exist)
  fit <- lme(fixed = form, random = ~ 1 | PatientID, data = microbiome_data, na.action = na.omit)
  
  # Extract fixed effects table (excluding the intercept)
  coef_table <- as.data.frame(summary(fit)$tTable)
  coef_table$taxon <- bact
  coef_table$term <- rownames(coef_table)
  return(coef_table)
})

# 3. Combine results and adjust p-values for multiple testing (Benjamini-Hochberg FDR)
final_results <- bind_rows(results_list) %>%
  filter(grepl("^Group", term)) %>%
  mutate(
    p_adj = p.adjust(`p-value`, method = "BH")) %>%
  dplyr::select(taxon, term,Value,Std.Error,DF,`t-value`, `p-value`,p_adj)

View(final_results)

write.csv(final_results, "mixed_linear_modelMB12126.csv", row.names = F)


## maaslin2 accounting for sample site
library(Maaslin2)
metadata = microbiome_data[,c("PatientID", "Group", "Site")]
features = microbiome_data[,non0_bacteria_cols]

dim(features)
dim(metadata)

rownames(features) = microbiome_data$Taxa
rownames(metadata) = microbiome_data$Taxa

fit_data <- Maaslin2(
  input_data = features,
  input_metadata = metadata,
  output = "Maaslin2_results",
  
  fixed_effects = c("Group","Site"),
  
  random_effects = c("PatientID"),
  reference = "Site,S",
  normalization = "NONE",
  transform = "LOG",
  
  analysis_method = "LM",
  
  correction = "BH",
  standardize = FALSE
)
write.csv(fit_data$results,'Maaslin2_AllSitesMB1212026.csv')


#maaslin2 S only
saliva_data = microbiome_data %>% dplyr::filter(Site=='S')
metadata_S = saliva_data[,c("PatientID", "Group")]
features_S = saliva_data[,non0_bacteria_cols]

dim(features_S)
dim(metadata_S)

rownames(features_S) = saliva_data$Taxa
rownames(metadata_S) = saliva_data$Taxa

fit_data_S <- Maaslin2(
  input_data = features_S,
  input_metadata = metadata_S,
  output = "Maaslin2_Saliva",
  fixed_effects = c("Group"),
  random_effects = NULL,
  normalization = "NONE",
  transform = "LOG",
  analysis_method = "LM",
  correction = "BH",
  standardize = FALSE
)

write.csv(fit_data_S$results,"Maaslin2_SonlyMB1212026.csv")


#maaslin2 B only
buccal_data = microbiome_data %>% dplyr::filter(Site=='B')
metadata_B = buccal_data[,c("PatientID", "Group")]
features_B = buccal_data[,non0_bacteria_cols]

dim(features_B)
dim(metadata_B)

rownames(features_B) = buccal_data$Taxa
rownames(metadata_B) = buccal_data$Taxa

fit_data_B <- Maaslin2(
  input_data = features_B,
  input_metadata = metadata_B,
  output = "Maaslin2_Buccal",
  fixed_effects = c("Group"),
  random_effects = NULL,
  normalization = "NONE",
  transform = "LOG",
  analysis_method = "LM",
  correction = "BH",
  standardize = FALSE
)

write.csv(fit_data_B$results,"Maaslin2_BonlyMB1212026.csv")


#maaslin2 T only
tongue_data = microbiome_data %>% dplyr::filter(Site=='T')
metadata_T = tongue_data[,c("PatientID", "Group")]
features_T = tongue_data[,non0_bacteria_cols]

dim(features_T)
dim(metadata_T)

rownames(features_T) = tongue_data$Taxa
rownames(metadata_T) = tongue_data$Taxa

fit_data_T <- Maaslin2(
  input_data = features_T,
  input_metadata = metadata_T,
  output = "Maaslin2_Tongue",
  fixed_effects = c("Group"),
  random_effects = NULL,
  normalization = "NONE",
  transform = "LOG",
  analysis_method = "LM",
  correction = "BH",
  standardize = FALSE
)

write.csv(fit_data_T$results,"Maaslin2_TonlyMB1212026.csv")


#upset plot showing overlaps
library(UpSetR)

#get fitdata lists of Group significant features
all_data = fit_data$results
sig_all = all_data %>% filter(metadata=='Group',qval < 0.05) %>% pull(feature)
View(sig_all)

s_data = fit_data_S$results
sig_s = s_data %>% filter(metadata=='Group',qval <0.05) %>% pull(feature)
View(sig_s)

t_data = fit_data_T$results
sig_t = t_data %>% filter(metadata=='Group',qval <0.05) %>% pull(feature)
View(sig_t)

b_data = fit_data_B$results
sig_b = b_data %>% filter(metadata=='Group',qval <0.05) %>% pull(feature)
View(sig_b)
