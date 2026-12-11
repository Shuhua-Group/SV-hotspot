# 
library(ggplot2)
library(dplyr)
library(ggpubr)
library(hexbin) # 

# ==========================================
# 1. 
# ==========================================
print("1.  100kb ...")
# ：Chr, Start, End, Pi_Value, SV_Count
df <- read.table("Pi_vs_INS_100kb.tsv", header=FALSE, stringsAsFactors=FALSE)
colnames(df) <- c("Chr", "Start", "End", "Pi", "SV_Count")

#  NA 
df <- df %>% filter(!is.na(Pi))

# ==========================================
# 2. ： (Hexbin)
# ==========================================
print("2.  Spearman ...")
p_hex <- ggplot(df, aes(x = SV_Count, y = Pi)) +
  geom_hex(bins = 40) + #  40 
  scale_fill_viridis_c(name = "Window\nCount", option = "magma") + # CNS 
  
  #  ()
  geom_smooth(method = "gam", color = "#3498db", fill = "#bdc3c7", alpha = 0.5) +
  
  #  Spearman  P 
  stat_cor(method = "spearman", color = "red", size = 5, label.x.npc = "left", label.y.npc = "top") +
  
  theme_classic() +
  labs(title = "Correlation: Recurrent INS vs Nucleotide Diversity",
       x = "Recurrent INS Count per 100kb",
       y = bquote(pi ~ " (Nucleotide Diversity)")) +
  theme(plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
        axis.title = element_text(face = "bold", size = 14),
        axis.text = element_text(size = 12, color = "black"))

pdf("Pi_vs_INS_Correlation_Hexbin.pdf", width = 8, height = 6)
print(p_hex)
dev.off()

# ==========================================
# 3. ：SV 
# ==========================================
print("3.  SV ...")

# ，。 0, 1, >=2 
df_box <- df %>%
  mutate(Burden_Group = case_when(
    SV_Count == 0 ~ "0 SV",
    SV_Count == 1 ~ "1 SV",
    SV_Count >= 2 ~ ">= 2 SVs"
  )) %>%
  # ，
  mutate(Burden_Group = factor(Burden_Group, levels = c("0 SV", "1 SV", ">= 2 SVs")))

# ， ggpubr 
my_comparisons <- list(c("0 SV", "1 SV"), c("1 SV", ">= 2 SVs"), c("0 SV", ">= 2 SVs"))

p_box <- ggplot(df_box, aes(x = Burden_Group, y = Pi, fill = Burden_Group)) +
  # ，
  geom_violin(alpha = 0.6, color = NA) +
  geom_boxplot(width = 0.2, outlier.shape = NA, fill = "white", alpha = 0.8) +
  
  # 
  scale_fill_manual(values = c("0 SV" = "#bdc3c7", "1 SV" = "#e67e22", ">= 2 SVs" = "#c0392b")) +
  
  #  Wilcoxon 
  stat_compare_means(comparisons = my_comparisons, method = "wilcox.test", label = "p.signif") +
  
  theme_classic() +
  labs(title = "Nucleotide Diversity stratified by SV Burden",
       x = "Recurrent INS Burden (per 100kb)",
       y = bquote(pi)) +
  theme(plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
        axis.title = element_text(face = "bold", size = 14),
        axis.text = element_text(size = 12, color = "black"),
        legend.position = "none")

#  pi  y ， ylim
# p_box <- p_box + coord_cartesian(ylim = c(0, quantile(df_box$Pi, 0.99)))

pdf("Pi_vs_INS_Burden_Boxplot.pdf", width = 6, height = 6)
print(p_box)
dev.off()

print("！")