# =========================================================================================
# :  SV  WHF () 
# =========================================================================================
# :
# 1.  WHF  chrom_type  (All_100kbwindow_with_WHF.csv)
# 2.  DEL/INS  "AC Sum vs WHF" 
#    X  Y
# 3. (Hotspot)(Background)(KDE)
# 4.  Supplementary Figure  2x2
#
# : ggplot2, dplyr, cowplot
# : SV_WHF_Diagnostic_Panel.sex_considered.pdf
# =========================================================================================

# 
library(ggplot2)
library(dplyr)
library(cowplot) # 

# ==========================================
# 0.  ( Python )
# ==========================================
MIN_AF_THRESHOLD <- 0.02  #  Python  min_af=0.02
INPUT_FILE <- "All_100kbwindow_with_WHF.csv"
OUTPUT_PDF <- "SV_WHF_Diagnostic_Panel.sex_considered.pdf"

# ==========================================
# 1. 
# ==========================================
cat("1. ...\n")
df <- read.delim(INPUT_FILE, stringsAsFactors = FALSE)

# 
df$is_DEL_hot <- ifelse(df$is_DEL_hot == "True" | df$is_DEL_hot == "TRUE" | df$is_DEL_hot == TRUE, TRUE, FALSE)
df$is_INS_hot <- ifelse(df$is_INS_hot == "True" | df$is_INS_hot == "TRUE" | df$is_INS_hot == TRUE, TRUE, FALSE)

#  chrom_type ，
if(!"chrom_type" %in% colnames(df)){
  # ： csv  chrom_type ，
  df$chrom_type <- ifelse(grepl("X", df$chrom), "chrX", 
                          ifelse(grepl("Y", df$chrom), "chrY", "Auto"))
}
df$chrom_type <- factor(df$chrom_type, levels = c("Auto", "chrX", "chrY"))

#  Y  99.9% ，“”
max_y_del <- quantile(df$sv_del_ac_sum, 0.999, na.rm = TRUE)
max_y_ins <- quantile(df$sv_ins_ac_sum, 0.999, na.rm = TRUE)

cat("   ！\n")

# ==========================================
# 2.  DEL ()  ()
# ==========================================
cat("2.  DEL ...\n")
# DEL  ( shape = chrom_type)
p_del_scatter <- ggplot(df, aes(x = WHF_del, y = sv_del_ac_sum, shape = chrom_type)) +
  geom_point(data = filter(df, is_DEL_hot == FALSE), color = "grey80", alpha = 0.5, size = 1.5) +
  geom_point(data = filter(df, is_DEL_hot == TRUE), color = "#1f78b4", alpha = 0.8, size = 2.5) + 
  geom_vline(xintercept = MIN_AF_THRESHOLD, linetype = "dashed", color = "black", size = 0.8) +
  scale_shape_manual(values = c("Auto" = 16, "chrX" = 15, "chrY" = 17)) + # 、、
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  coord_cartesian(ylim = c(0, max_y_del)) + 
  theme_classic(base_size = 14) +
  theme(legend.position = c(0.1, 0.8), legend.background = element_blank()) +
  labs(title = "DEL: SV Burden vs WHF", x = "WHF", y = "DEL AC Sum", shape = "Chromosome")

# DEL 
p_del_density <- ggplot(df, aes(x = WHF_del, fill = is_DEL_hot)) +
  geom_density(alpha = 0.6, adjust = 1.5) +
  scale_fill_manual(values = c("FALSE" = "grey70", "TRUE" = "#1f78b4"),
                    labels = c("Background", "DEL Hotspots")) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_classic(base_size = 14) +
  theme(legend.position = c(0.8, 0.8), legend.background = element_blank()) +
  labs(title = "DEL: WHF Distribution", x = "WHF", y = "Density", fill = "Region")


# ==========================================
# 3.  INS ()  ()
# ==========================================
cat("3.  INS ...\n")
# INS 
p_ins_scatter <- ggplot(df, aes(x = WHF_ins, y = sv_ins_ac_sum, shape = chrom_type)) +
  geom_point(data = filter(df, is_INS_hot == FALSE), color = "grey80", alpha = 0.5, size = 1.5) +
  geom_point(data = filter(df, is_INS_hot == TRUE), color = "#e31a1c", alpha = 0.8, size = 2.5) + 
  geom_vline(xintercept = MIN_AF_THRESHOLD, linetype = "dashed", color = "black", size = 0.8) +
  scale_shape_manual(values = c("Auto" = 16, "chrX" = 15, "chrY" = 17)) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  coord_cartesian(ylim = c(0, max_y_ins)) + 
  theme_classic(base_size = 14) +
  theme(legend.position = "none") + # ，
  labs(title = "INS: SV Burden vs WHF", x = "WHF", y = "INS AC Sum", shape = "Chromosome")

# INS 
p_ins_density <- ggplot(df, aes(x = WHF_ins, fill = is_INS_hot)) +
  geom_density(alpha = 0.6, adjust = 1.5) +
  scale_fill_manual(values = c("FALSE" = "grey70", "TRUE" = "#e31a1c"),
                    labels = c("Background", "INS Hotspots")) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
  theme_classic(base_size = 14) +
  theme(legend.position = "none") + 
  labs(title = "INS: WHF Distribution", x = "WHF", y = "Density", fill = "Region")


# ==========================================
# 4. 
# ==========================================
cat("4.  PDF...\n")

combined_plot <- plot_grid(
  p_del_scatter, p_ins_scatter, 
  p_del_density, p_ins_density,
  labels = c("A", "B", "C", "D"), 
  ncol = 2, nrow = 2,
  align = "hv" 
)

#  PDF
pdf(OUTPUT_PDF, width = 14, height = 10)
print(combined_plot)
dev.off()

cat(sprintf("   All done! : %s\n", OUTPUT_PDF))