# 
gc_high_threshold <- 0.525  # Top 5% 
map_low_threshold <- 0.8    # 1，0.8

# 1.  A： GC  Mappability 
# ： GC （）
target_high_gc <- df[df$gc > gc_high_threshold & df$map > 0.95, ]
spike_high_gc  <- target_high_gc[sample(nrow(target_high_gc), 1), ]

# 2.  B： Mappability ()
# ：，“”“”
target_low_map <- df[df$map < 0.1 & df$map > 0.01, ]
spike_low_map  <- target_low_map[sample(nrow(target_low_map), 1), ]

# 3.  C：“”
# ：（Sensitivity）
target_normal  <- df[df$gc > 0.38 & df$gc < 0.42 & df$map == 1, ]
spike_normal   <- target_normal[sample(nrow(target_normal), 1), ]

# 4.  D： Mappability 
# ：
noise_control  <- target_low_map[sample(nrow(target_low_map), 1), ]

# 
sim_targets <- rbind(spike_high_gc, spike_low_map, spike_normal, noise_control)
sim_targets$sim_group <- c("High_GC_Spike", "Low_Map_Spike", "Normal_Spike", "Noise_Control")

print("：")
print(sim_targets[, c("sim_group", "chrom", "start", "end", "gc", "map")])