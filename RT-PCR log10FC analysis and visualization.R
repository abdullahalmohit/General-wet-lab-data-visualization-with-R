#load package
install.packages(c("tidyverse","multcompView"))  # run once
library(tidyverse)
library(multcompView)
library(ggplot2)
#load data
df <- read.csv(
  "D:/academic/PhD/polycomb/TG selection RT/RT-result.csv",
  check.names = FALSE
)

head(df)
colnames(df)[1] <- "Gene"
#Convert to long format
long <- df %>%
  pivot_longer(cols = -Gene,
               names_to = "Replicate",
               values_to = "ddCt")
#run anova
anova_res <- aov(ddCt ~ Gene, data = long)
summary(anova_res)
#Tukey multiple comparison
tuk <- TukeyHSD(anova_res)
print(tuk)
#Significance letters for plot
letters <- multcompLetters4(anova_res, tuk)
letters_df <- as.data.frame.list(letters$Gene)
letters_df$Gene <- rownames(letters_df)
#Convert to fold change
long$FoldChange <- 2^(-long$ddCt)
#Summary stats
summary_df <- long %>%
  group_by(Gene) %>%
  summarise(
    meanFC = mean(FoldChange),
    sdFC = sd(FoldChange)
  )

summary_df <- merge(summary_df, letters_df, by="Gene")
print(summary_df)
#log10FC
long$log10FC <- -long$ddCt * log10(2)
#Summarize
log10_summary <- long %>%
  group_by(Gene) %>%
  summarise(
    mean_log10FC = mean(log10FC),
    sd_log10FC   = sd(log10FC)
  )
#Add significance letters
log10_summary <- merge(log10_summary,
                       summary_df[, c("Gene","Letters")],
                       by = "Gene")
#Order groups
log10_summary$Gene <- factor(log10_summary$Gene,
                             levels = c("WT","TG1","TG2","TG3","TG4","TG5"))
#Plot log10FC

p <- ggplot(log10_summary, aes(Gene, mean_log10FC)) +
  
  geom_col(fill = "grey30", width = 0.7) +
  
  geom_errorbar(aes(ymin = mean_log10FC - sd_log10FC,
                    ymax = mean_log10FC + sd_log10FC),
                width = 0.15,
                linewidth = 0.8) +
  
  geom_text(aes(label = Letters,
                y = mean_log10FC + sd_log10FC + 0.2),
            size = 6,
            fontface = "bold") +
  
  labs(
    y = expression(log[10]~Fold~Change),
    x = NULL
  ) +
  
  theme_classic(base_size = 16)
print(p)

#save
ggsave("qPCR_log10FC.tiff",
       width = 6,
       height = 5,
       units = "in",
       dpi = 600,
       compression = "lzw")








