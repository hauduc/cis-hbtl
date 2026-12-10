# Intersection analysis
library(tidyverse)

vcf_analysis_names <- read.table("04_vcf_analysis_names.tsv", sep = "\t")
vcf_analysis_isec <- read.table("04_vcf_analysis_true_isec.tsv", sep = "\t")
vcf_analysis_merged <- cbind(vcf_analysis_names, vcf_analysis_isec)
names(vcf_analysis_merged) <- c("CEMT", "CEMT_again", "V3", "V4", "Identical_Variants", "V6", "V7")
vcf_analysis_merged <- vcf_analysis_merged %>% select(CEMT, CEMT_again, Identical_Variants)

vcf_analysis_merged %>% ggplot(aes(x = CEMT, y = CEMT_again, fill = Identical_Variants)) + 
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "white", high = "#4981BF", 
                       space = "Lab", 
                       name="Number of Shared Variants") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  coord_fixed() + 
  geom_text(aes(CEMT_again, CEMT, label = Identical_Variants), color = "black", size = 4) +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    panel.grid.major = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank(),
    axis.ticks = element_blank(),
    legend.justification = c(1, 0),
    legend.position = c(1.3, 0.5),
    legend.direction = "horizontal")+
  guides(fill = guide_colorbar(barwidth = 10, barheight = 1,
                               title.position = "top", title.hjust = 0.5))


vcf_analysis_jaccard <- read.table("04_vcf_analysis_jaccard.tsv", sep = "\t") %>% select(V6)
vcf_analysis_merged_jaccard <- cbind(vcf_analysis_names, vcf_analysis_jaccard)
names(vcf_analysis_merged_jaccard) <- c("CEMT", "CEMT_again", "blank", "jaccard")
vcf_analysis_merged_jaccard <- vcf_analysis_merged_jaccard %>% select(CEMT, CEMT_again, jaccard) %>% 
  mutate(across(where(is.numeric), round, 3))


vcf_analysis_merged_jaccard %>% ggplot(aes(x = CEMT, y = CEMT_again, fill = jaccard)) + 
  geom_tile(color = "white")+
  scale_fill_gradient2(low = "white", high = "#4981BF", 
                       space = "Lab", 
                       name="Jaccard index\n\na.k.a. Intersect/Union") +
  theme_minimal()+ 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, 
                                   size = 10, hjust = 1))+
  coord_fixed() + 
  geom_text(aes(CEMT_again, CEMT, label = jaccard), color = "black", size = 4) +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    panel.grid.major = element_blank(),
    panel.border = element_blank(),
    panel.background = element_blank(),
    axis.ticks = element_blank(),
    legend.justification = c(1, 0),
    legend.position = c(1.3, 0.5),
    legend.direction = "horizontal")+
  guides(fill = guide_colorbar(barwidth = 10, barheight = 1,
                               title.position = "top", title.hjust = 0.5))

