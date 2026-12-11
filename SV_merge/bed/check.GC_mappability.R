library(ggplot2)
library(patchwork)

df <- read.table("chm13_masked_input.txt", header=TRUE)
df$sv_ac_sum <- round(df$sv_ac_sum)

# ，
summary(df$gc)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
#  0.1195  0.3679  0.3977  0.4094  0.4389  0.7274
summary(df$map)
#    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.
# 0.01337 1.00000 1.00000 0.99157 1.00000 1.00000

# 1. ， ggplot 

gc_95 <- quantile(df$gc, 0.95, na.rm = TRUE)
map_10 <- quantile(df$map, 0.1, na.rm = TRUE)

# ，
cat("GC 95% threshold:", gc_95, "\n")
cat("Mappability 10% threshold:", map_10, "\n")

# 2. 
p_gc <- ggplot(df, aes(x=gc)) +
  geom_histogram(bins=100, fill="#69b3a2", color="white", alpha=0.9) +
  geom_vline(xintercept = gc_95, color="red", linetype="dashed", size=1) +
  labs(title="Genome-wide GC Content Distribution", 
       subtitle=paste0("Dashed line: Top 5% (> ", round(gc_95, 3), ")"), 
       x="GC Content", y="Bin Count") +
  theme_minimal()

p_map <- ggplot(df, aes(x=map)) +
  geom_histogram(bins=100, fill="#404080", color="white", alpha=0.9) +
  geom_vline(xintercept = map_10, color="orange", linetype="dashed", size=1) +
  labs(title="Genome-wide Mappability Distribution", 
       subtitle=paste0("Dashed line: Bottom 10% (< ", round(map_10, 3), ")"), 
       x="Mappability", y="Bin Count") +
  theme_minimal()

# 3.  grid.arrange ， '== only defined for equally-sized' 
library(gridExtra)
pdf("GC_mappability_distribution_v2.pdf", width=10, height=10)
grid.arrange(p_gc, p_map, ncol=1)
dev.off()

