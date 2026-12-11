# 
library(circlize)
library(dplyr)
library(readr)

# ==========================================
# 1. 
# ==========================================
print("Loading data...")
#  ( chrom, start, end， name  giemsa_stain )
#  bed ， chr, start, end
cytoband_df <- read_tsv("${DATA_DIR}/PATH", 
                        col_names = FALSE)
#  circlize，，
cytoband_df <- cytoband_df[, 1:3]
colnames(cytoband_df) <- c("chr", "start", "end")
cytoband_df$start <- as.numeric(cytoband_df$start)
cytoband_df$end <- as.numeric(cytoband_df$end)

# 2.  NA （， NA）
cytoband_df <- na.omit(cytoband_df)

# 3. ： end <= start 
cytoband_df <- cytoband_df[cytoband_df$start < cytoband_df$end, ]

# 
df <- read_tsv("All_100kbwindow.csv")

# 
# 1. DEL Count
del_count_df <- df %>% select(chrom, start, end, sv_del_ac_sum)

# 2. DEL Hotspot ( is_DEL_hot  TRUE )
del_hot_df <- df %>% filter(is_DEL_hot == TRUE) %>% select(chrom, start, end)

# 3. INS Count
# ： 'sv_ins_ac_sumsv_ac_sum'，， sv_ins_ac_sum
ins_count_df <- df %>% select(chrom, start, end, sv_ins_ac_sum)

# 4. INS Hotspot ( is_INS_hot  TRUE )
ins_hot_df <- df %>% filter(is_INS_hot == TRUE) %>% select(chrom, start, end)

#  count ， count  ( 99% )
cap_del <- quantile(del_count_df$sv_del_ac_sum, 0.99, na.rm=TRUE)
del_count_df$sv_del_ac_sum[del_count_df$sv_del_ac_sum > cap_del] <- cap_del

cap_ins <- quantile(ins_count_df$sv_ins_ac_sum, 0.99, na.rm=TRUE)
ins_count_df$sv_ins_ac_sum[ins_count_df$sv_ins_ac_sum > cap_ins] <- cap_ins


# ==========================================
# 2.  Circos Plot
# ==========================================
print("Drawing Circos plot...")

#  PDF
pdf("CHM13_SV_Hotspots_Landscape.pdf", width = 10, height = 10)

# ：，
circos.par(start.degree = 90, track.margin = c(0.01, 0.01), cell.padding = c(0, 0, 0, 0))

# 【】： ( cytoband)
circos.genomicInitialize(cytoband_df, plotType = c("axis", "labels"))

# 
col_del_count <- "#9ecae1" #  (DEL)
col_del_hot   <- "#08519c" #  (DEL)
col_ins_count <- "#fcbba1" #  (INS)
col_ins_hot   <- "#cb181d" #  (INS)

# 【 4  ()】：DEL Hotspot  ( bar)
circos.genomicTrack(del_hot_df, track.height = 0.03, bg.border = NA,
                    ylim = c(0, 1),  # <--- 【】： Y 
                    panel.fun = function(region, value, ...) {
                        circos.genomicRect(region, ytop = 1, ybottom = 0, 
                                           col = col_del_hot, border = NA)
                    })

# 【 3 】：DEL AC Count 
circos.genomicTrack(del_count_df, track.height = 0.15, bg.border = "#dddddd",
                    ylim = c(0, cap_del),
                    panel.fun = function(region, value, ...) {
                        circos.genomicRect(region, ytop = value[[1]], ybottom = 0, 
                                           col = col_del_count, border = NA)
                    })

# 【 2 】：INS Hotspot  ( bar)

circos.genomicTrack(ins_hot_df, track.height = 0.03, bg.border = NA,
                    ylim = c(0, 1),  # <--- 【】： Y 
                    panel.fun = function(region, value, ...) {
                        circos.genomicRect(region, ytop = 1, ybottom = 0, 
                                           col = col_ins_hot, border = NA)
                    })

# 【 1 】：INS AC Count 
circos.genomicTrack(ins_count_df, track.height = 0.15, bg.border = "#dddddd",
                    ylim = c(0, cap_ins),
                    panel.fun = function(region, value, ...) {
                        circos.genomicRect(region, ytop = value[[1]], ybottom = 0, 
                                           col = col_ins_count, border = NA)
                    })


# ，
circos.clear()
dev.off()

print("Done! Saved to CHM13_SV_Hotspots_Landscape.pdf")