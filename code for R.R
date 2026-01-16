library(tidyverse);library(readxl);library(metafor);library(parallel);library(boot);library(meta);
library(ggh4x);library(cowplot);library(ggtext);library(patchwork);library(readxl);
library(randomForest);library(varSelRF);library(pROC);library(rfPermute);library(VSURF);library(sp);
library(gridExtra);library(colorspace);library(ggspatial)
# ==================================================================================
# Script name: code for R.R
# Description: Includes Global Distribution Mapping, Meta-analysis (Bootstrap), 
#              Forest Plot Visualizations, and Random Forest Modeling (RFM).
# Environment: R 4.4.3
# ==================================================================================

# ==================================================================================
# Part 1: Global Distribution Map
# Description: Visualizes the study sites on a global map.
# ==================================================================================

# Supplementary Fig.1----
color_legend <- c("CO2 emission" = "#CC7276",
                  "CH4 emission" = "#2575B2",
                  "CH4 uptake" = "#74AB6D",
                  "N2O emission" = "#F5BA6E",
                  "NH3 emission" = "#F08E40",
                  "SOC content" = "#9F6CAE",
                  "DOC content" = "#C2C4E3",
                  "MBC content" = "#DAC8E3",
                  "TN content" = "#F07858",
                  "NO3 content" = "#D62F81",
                  "NH4 content" = "#349979",
                  "DON content" = "#DDA713",
                  "MBN content" = "#EFA7AA",
                  "Urease activity" = "#795548")

costal <- st_read('GSHHS_l_L1.shp')
border <- st_read('WDBII_border_l_L1.shp')

scatter_df <- read_xlsx("Source data for figure.xlsx",sheet = 4,col_names = T)
type.order <- c("SOC content",
                "MBC content",
                "DOC content",
                "TN content",
                "MBN content",
                "DON content",
                "NH4 content",
                "NO3 content",
                "CH4 emission",
                "CH4 uptake",
                "CO2 emission",
                "N2O emission",
                "NH3 emission",
                "Urease activity")

scatter_df <- scatter_df %>% 
  mutate(variable = factor(variable,levels = type.order)) %>% 
  arrange(variable)

world_map <- ggplot() +
  geom_sf(data = costal, fill = "#f9f9f9", color = "black",size = 0.3) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.1) +
  geom_point(data = scatter_df,aes(x = longitude,y = latitude,size = n,fill = variable),
             shape = 21,alpha = 0.8) +  
  scale_fill_manual(values = color_legend,
                    label = c("CO2 emission" = bquote(CO[2]~emission),
                              "CH4 emission" = bquote(CH[4]~emission),
                              "CH4 uptake" = bquote(CH[4]~uptake),
                              "N2O emission" = bquote(N[2]*O~emission),
                              "NH3 emission" = bquote(NH[3]~emission),
                              "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content),
                              "NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content)),
                    name = "Study site",
                    guide = guide_legend(override.aes = list(size = 5)))+
  scale_size_continuous(range = c(2,6), name = "n") +
  xlab("Longitude") + ylab("Latitude") +
  coord_sf(expand = FALSE) +
  scale_x_continuous(breaks = seq(-180, 180, by = 60), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-60,90),breaks = seq(-60, 90, by = 60), expand = c(0, 0)) +
  theme_test()+
  theme(
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text = element_text(color = "black", size = 17),
    axis.title = element_text(color = "black", size = 20),
    legend.position = "right",
    legend.key.size = unit(1, "cm"),
    legend.title = element_text(face = "bold"),
    text = element_text(size = 20),
    legend.background = element_blank(),
    strip.text = element_blank()) + 
  facet_wrap(~Type, ncol = 2)

north_arrow_plot <- ggplot() +
  annotation_north_arrow(
    location = "center",
    which_north = "true",
    style = north_arrow_nautical(fill = c("black", "white")),
    height = unit(3, "cm"),
    width = unit(3, "cm")
  ) +
  theme_void() +
  theme(
    plot.background = element_rect(fill = NA, color = "black"),
    plot.margin = margin(2, 2, 2, 2, "mm")
  )

combined_plot <- world_map + 
  inset_element(
    north_arrow_plot,
    left = 0.94,  
    bottom = 0.75,
    right = 1.14,
    top = 0.92
  )
ggsave("Supplementary Fig.1.tif",plot = combined_plot,width = 3740/300,height = 4200/300,dpi = 300)

# ==================================================================================
# Part 2: Meta-analysis
# Description: Main execution script for Meta-analysis.
#              Loads data, configures subgroups, and runs bootstrap meta-analysis
#              across multiple response variables.
# ==================================================================================

# 1. Setup Environment----
no_cores <- detectCores() - 1
cl <- makeCluster(no_cores)
clusterEvalQ(cl, {
  library(metafor)})

source("Source_formula.R")

# 2. Data loading and pre-processing----
file_path <- "Source data.xlsx"
var_type <- c("SOC","MBC","DOC","TN",
              "MBN","DON","NH4-N","NO3-N",
              "CH4_emission","CH4_uptake","CO2","N2O",
              "NH3","urease_activity")

df_list <- lapply(var_type, function(sheet) {
  read_xlsx(file_path, sheet = sheet, col_names = TRUE)
})

names(df_list) <- paste0("df_", var_type)

df_list <- map(df_list, ~ calc_effect(.x, n = "n", mean_con = "mean_con", mean_treat = "mean_treat"))

# 3. Define analysis configurations----
# List containing settings for Overall analysis and various Subgroup analyses.
analysis_configs <- list(
  list(var = NULL, bins = NULL, labels = "Overall"),
  list(var = "depth",bins = NULL,labels = NULL),
  list(var = "MAP", bins = c(-Inf, 400, 550, 1000, Inf), labels = c("< 400", "400-550", "550-1000", "> 1000")),
  list(var = "MAT", bins = c(-Inf, 5, 10, 15, 20, Inf), labels = c("< 5", "5-10", "10-15", "15-20", "> 20")),
  list(var = "pH", bins = c(-Inf, 6, 8, Inf), labels = c("< 6", "6-8", "> 8")),
  list(var = "BD", bins = c(-Inf, 1.3, 1.5, Inf), labels = c("< 1.3", "1.3-1.5", "> 1.5")),
  list(var = "TN", bins = c(-Inf, 1, 2, Inf), labels = c("< 1", "1-2", "> 2")),
  list(var = "SOC",bins = c(-Inf, 8, 12, Inf),labels = c("< 8","8-12","> 12")),
  list(var = "AP",bins = c(-Inf, 10, 20, Inf),labels = c("< 10","10-20","> 20")),
  list(var = "AK",bins = c(-Inf, 100, 200, Inf),labels = c("< 100","100-200","> 200")),
  list(var = "texture_class",bins = NULL, labels = NULL),
  list(var = "cropland_type", bins = NULL, labels = NULL),
  list(var = "fertilizer_N",bins = c(-Inf,150,300,Inf),labels = c("< 150","150-300","> 300")),
  list(var = "duration", bins = c(0, 5, 10, 15, 20, Inf), 
       labels = c("< 5", "5-10", "10-15", "15-20", "> 20")),
  list(var = "residue", bins = NULL, labels = NULL),
  list(var = "rotation", bins = NULL, labels = NULL),
  list(var = "legume", bins = NULL, labels = NULL),
  list(var = "irrigation", bins = NULL, labels = NULL)
  )

# 4. Main analysis loop----
all_results_list <- list()

for (resp_name in names(df_list)) {
  current_df_base <- df_list[[resp_name]]
  message(paste0("\n========== Analyzing the response variable: ", resp_name, " =========="))
  
  for (cfg in analysis_configs) {
    current_var <- if (is.null(cfg$var)) "Overall" else cfg$var
    current_loop_df <- current_df_base
    if (!is.null(cfg$var) && is.null(cfg$bins)) {
      if (is.character(current_loop_df[[cfg$var]])) {
        current_loop_df[[cfg$var]] <- toupper(trimws(current_loop_df[[cfg$var]]))
      }
    }
    
    message(paste("  --> Processing subgroup: ", current_var))
    
    tryCatch({
      res <- subgroup_meta_analysis(
        data = current_loop_df, 
        group_var = cfg$var,
        bins = cfg$bins,
        labels = cfg$labels,
        is_continuous = !is.null(cfg$bins),
        cluster_obj = cl  
      )
      
      
      if (nrow(res) > 0) {
        res$Response_Type <- resp_name  
        res$Group_Variable <- current_var 
        unique_id <- paste(resp_name, current_var, sep = "_")
        all_results_list[[unique_id]] <- res
      }
    }, error = function(e) {
      message(paste("    !!! Error in", resp_name, "-", current_var, ":", e$message))
    })
  }
}
# 5. Export results----
# Combine all results into a single dataframe
final_results_all <- bind_rows(all_results_list) %>% 
  select(Response_Type, Group_Variable, everything())

write.csv(final_results_all,file = "final_results.csv")
stopCluster(cl)


# ==================================================================================
# Part 3: Visualization - Forest Plot
# Description: Visualizes the meta-analysis results (Effect size + 95% CI)
#              using forest plots for each response variable.
# ==================================================================================

# Figure 1----
windowsFonts(Arial = windowsFont("Arial"))
color_legend <- c("CO2 emission" = "#CC7276",
                  "CH4 emission" = "#2575B2",
                  "CH4 uptake" = "#74AB6D",
                  "N2O emission" = "#F5BA6E",
                  "NH3 emission" = "#F08E40",
                  "SOC content" = "#9F6CAE",
                  "DOC content" = "#C2C4E3",
                  "MBC content" = "#DAC8E3",
                  "TN content" = "#F07858",
                  "NO3 content" = "#D62F81",
                  "NH4 content" = "#349979",
                  "DON content" = "#DDA713",
                  "MBN content" = "#EFA7AA",
                  "Urease activity" = "#795548")

forest_data <- read_xlsx("Source data for figure.xlsx",sheet = 1,col_names = T)
forest_data$n <- paste0("(",forest_data$n,")")
forest_data$variable <- factor(forest_data$variable,
                                   levels = c("Urease activity",
                                              "NH3 emission",
                                              "N2O emission",
                                              "CO2 emission",
                                              "CH4 uptake",
                                              "CH4 emission",
                                              "NO3 content",
                                              "NH4 content",
                                              "DON content",
                                              "MBN content",
                                              "TN content",
                                              "DOC content",
                                              "MBC content",
                                              "SOC content"))
Figure_1 <- forest_data %>% ggplot(aes(y = variable, 
                                       x = yi)) +
  annotate('rect',xmin = -Inf,xmax = Inf,ymin = 2-0.5,ymax = 2+0.5,fill = "#F4F6F9",alpha = 1)+
  annotate('rect',xmin = -Inf,xmax = Inf,ymin = 4-0.5,ymax = 4+0.5,fill = "#F4F6F9",alpha = 1)+
  annotate('rect',xmin = -Inf,xmax = Inf,ymin = 6-0.5,ymax = 6+0.5,fill = "#F4F6F9",alpha = 1)+
  annotate('rect',xmin = -Inf,xmax = Inf,ymin = 8-0.5,ymax = 8+0.5,fill = "#F4F6F9",alpha = 1)+
  annotate('rect',xmin = -Inf,xmax = Inf,ymin = 10-0.5,ymax = 10+0.5,fill = "#F4F6F9",alpha = 1)+
  annotate('rect',xmin = -Inf,xmax = Inf,ymin = 12-0.5,ymax = 12+0.5,fill = "#F4F6F9",alpha = 1)+
  annotate('rect',xmin = -Inf,xmax = Inf,ymin = 14-0.5,ymax = 14+0.5,fill = "#F4F6F9",alpha = 1)+
  geom_violin(aes(color = variable),linewidth = 0.7,width = 0.5)+
  geom_point(aes(color = variable),shape = 16,size = 3.5,alpha = 0.05,position = position_jitter(width = 0.1))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 1)+
  geom_point(aes(y = variable,x = mean),size = 2.5,shape = 21)+
  geom_errorbar(aes(xmin = ci.lb,xmax = ci.ub),width = 0.1,linewidth = 0.5)+
  geom_text(mapping = aes(x = -117,y = variable,label = n),size = 5,color = "black")+
  xlab("Mean Effect size (%)")+
  theme_test()+
  scale_x_continuous(limits = c(-120,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.035,0),labels = c("CO2 emission" = bquote(CO[2]~emission),
                                                  "CH4 emission" = bquote(CH[4]~emission),
                                                  "CH4 uptake" = bquote(CH[4]~uptake),
                                                  "N2O emission" = bquote(N[2]*O~emission),
                                                  "NH3 emission" = bquote(NH[3]~emission),
                                                  "NO3 content" = bquote(NO[3]^"-"*"-"*N~content),
                                                  "NH4 content" = bquote(NH[4]^"+"*"-"*N~content)))+
  theme(legend.position = "None",
        panel.background = element_rect(),
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1.5,
                                    linetype = "solid"),
        axis.text.y = element_text(family = "Arial",color = "black",size = 18,face = "bold"),
        axis.text.x = element_text(family = "Arial",color = "black",size = 18),
        axis.title.x = element_text(size = 20,face = "bold"),
        axis.title.y = element_blank())+
  scale_color_manual(values = color_legend)+
  scale_fill_manual(values = color_legend);Figure_1

ggsave("Figure 1.tif",plot = Figure_1,dpi = 500,width = 3750/500,height = 5600/500)

# Supplementary Fig.2----
color_legend <- c("SOC content" = "#DE582B",
                  "TN content" = "#1868B2",
                  "NO3 content" = "#018A67",
                  "NH4 content" = "#F3A332")
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 5,col_names = T)
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)
forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Depth(cm)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,50,50))+
  scale_y_discrete(expand = c(0.15,0.15));forest_plot

ggsave("Supplementary Fig.2.tif",plot = forest_plot,dpi = 600,width = 5,height = 7.5)
# Supplementary Fig.3----
color_legend <- c("SOC content" = "#DE582B",
                  "TN content" = "#1868B2",
                  "NO3 content" = "#018A67",
                  "NH4 content" = "#F3A332")

# MAP
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 6,col_names = T) %>% 
  filter(`Group type`== "mean annual precipitation (MAP, mm)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "MAP (mm)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.15,0.15))
forest_plot_MAP <- forest_plot

# MAT
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 6,col_names = T) %>% 
  filter(`Group type`== "mean annual temperature (MAT, °C)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "MAT (°C)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,110,50))+
  scale_y_discrete(expand = c(0.15,0.15))
forest_plot_MAT <- forest_plot
# Combinations
combined_plot_climate <- forest_plot_MAP | forest_plot_MAT
combined_plot_climate <- combined_plot_climate + 
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 24, face = "bold"),
        legend.position = "bottom",
        legend.justification = "center");combined_plot_climate

ggsave("Supplementary Fig.3.tif",plot = combined_plot_climate,dpi = 300,height = 160,width = 180,units = "mm")
# Supplementary Fig.4----
color_legend <- c("SOC content" = "#DE582B",
                  "TN content" = "#1868B2",
                  "NO3 content" = "#018A67",
                  "NH4 content" = "#F3A332")

forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 7,col_names = T)
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Cropland type",
           hjust = 1.15, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.82,0.13),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,130),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot
ggsave("Supplementary Fig.4.tif", plot = forest_plot, dpi = 600, width = 4, height = 5)

# Supplementary Fig.5----
color_legend <- c("SOC content" = "#DE582B",
                  "TN content" = "#1868B2",
                  "NO3 content" = "#018A67",
                  "NH4 content" = "#F3A332")

# Soil initial pH
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 8,col_names = T) %>% 
  filter(`Group type` == "Soil initial pH")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "pH",
           hjust = 1.8, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_pH <- forest_plot

# Soil initial total nitrogen content(TN, g/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 8,col_names = T) %>% 
  filter(`Group type` == "Soil initial total nitrogen content (TN, g/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "TN(g/kg)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_TN <- forest_plot

# Soil initial organic carbon content (SOC, g/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 8,col_names = T) %>% 
  filter(`Group type` == "Soil initial organic carbon content (SOC, g/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "SOC(g/kg)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_SOC <- forest_plot

# Soil initial bulk density (BD, g/cm3)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 8,col_names = T) %>% 
  filter(`Group type` == "Soil initial bulk density (BD, g/cm3)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate(
    "text",x = Inf, y = Inf,label = "bold(BD(g/cm^3))",
    hjust = 1.1, vjust = 1.6, size = 4,
    parse = TRUE) +
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,70),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_BD <- forest_plot

# Soil initial available phosphorus content (AP, mg/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 8,col_names = T) %>% 
  filter(`Group type` == "Soil initial available phosphorus content (AP, mg/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "AP(mg/kg)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,70),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_AP <- forest_plot

# Soil initial available potassium content (AK, mg/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 8,col_names = T) %>% 
  filter(`Group type` == "Soil initial available potassium content (AK, mg/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "AK(mg/kg)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_AK <- forest_plot

# Soil texture
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 8,col_names = T) %>% 
  filter(`Group type` == "Soil texture")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Texture",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_texture <- forest_plot

# Combinations
layout <- "
ABC
DEF
G##
"
combined_plot <- forest_plot_pH + forest_plot_TN + forest_plot_SOC + 
  forest_plot_BD + forest_plot_AP + forest_plot_AK +
  forest_plot_texture +
  plot_layout(design = layout,
              guides = "collect")
combined_plot <- combined_plot + 
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 24, face = "bold"),
        legend.text = element_text(size = 14),
        legend.position = "bottom",
        legend.justification = "center");combined_plot
ggsave("Supplementary Fig.5.tif",plot = combined_plot,dpi = 300,width = 12,height = 12)
# Supplementary Fig.6----
color_legend <- c("SOC content" = "#DE582B",
                  "TN content" = "#1868B2",
                  "NO3 content" = "#018A67",
                  "NH4 content" = "#F3A332")

# Fertilizer nitrogen input rate (kg/ha)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 9,col_names = T) %>% 
  filter(`Group type` == "Fertilizer nitrogen input rate (kg/ha)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "N input(kg/ha)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_N_input <- forest_plot 

# Duration
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 9,col_names = T) %>% 
  filter(`Group type` == "Duration")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Duration",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.15,0.15));forest_plot
forest_plot_duration <- forest_plot 

# Residue management
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 9,col_names = T) %>% 
  filter(`Group type` == "Residue management")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Residue",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot
forest_plot_residue <- forest_plot 

# Rotation
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 9,col_names = T) %>% 
  filter(`Group type` == "Rotation")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Rotation",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot
forest_plot_rotation <- forest_plot 

# Legume
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 9,col_names = T) %>% 
  filter(`Group type` == "Legume")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Legume",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot
forest_plot_legume <- forest_plot 

# Legume
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 9,col_names = T) %>% 
  filter(`Group type` == "Irrigation")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Irrigation",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("SOC content","TN content","NH4 content","NO3 content"),
                    labels = c("NH4 content" = bquote(NH[4]^"+"*"-"*"N"~content),
                               "NO3 content" = bquote(NO[3]^"-"*"-"*"N"~content)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot
forest_plot_Irrigation <- forest_plot 
# Combinations
layout <- "
ABC
DEF
"
combined_plot <- forest_plot_N_input + forest_plot_duration + 
  forest_plot_residue + forest_plot_rotation +
  forest_plot_legume + forest_plot_Irrigation + 
  plot_layout(design = layout,
              guides = "collect")


combined_plot <- combined_plot + 
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 24, face = "bold"),
        plot.tag.position = c(0.08,0.99),
        legend.text = element_text(size = 13),
        legend.position = "bottom",
        legend.justification = "center")
combined_plot
ggsave("Supplementary Fig.6.tif",plot = combined_plot,dpi = 600,width = 11,height = 12)

# Supplementary Fig.7----
color_legend <- c("CO2 emission" = "#DE582B",
                  "CH4 emission" = "#1868B2",
                  "CH4 uptake" = "#018A67")

# mean annual precipitation (MAP, mm)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 10,col_names = T) %>% 
  filter(`Group type` == "mean annual precipitation (MAP, mm)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "MAP (mm)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.15,0.15))
forest_plot_MAP <- forest_plot

# mean annual temperature (MAT, °C)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 10,col_names = T) %>% 
  filter(`Group type` == "mean annual temperature (MAT, °C)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "MAT (°C)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.85,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,320),breaks = seq(-100,300,100))+
  scale_y_discrete(expand = c(0.15,0.15));forest_plot
forest_plot_MAT <- forest_plot

# Combinations
combined_plot <- forest_plot_MAP | forest_plot_MAT
combined_plot <- combined_plot + 
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 24, face = "bold"),
        legend.position = "bottom",
        legend.justification = "center")
combined_plot
ggsave("Supplementary Fig.7.tif",plot = combined_plot,dpi = 300,height = 160,width = 180,units = "mm")
# Supplementary Fig.8----
color_legend <- c("CO2 emission" = "#DE582B",
                  "CH4 emission" = "#1868B2",
                  "CH4 uptake" = "#018A67")

forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 11,col_names = T)
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Cropland type",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot

ggsave("Supplementary Fig.8.tif",plot = forest_plot,dpi = 600,width = 4,height = 5)


# Supplementary Fig.9----
color_legend <- c("CO2 emission" = "#DE582B",
                  "CH4 emission" = "#1868B2",
                  "CH4 uptake" = "#018A67")

# Soil initial pH
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 12,col_names = T) %>% 
  filter(`Group type` == "Soil initial pH")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "pH",
           hjust = 2.0, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_pH <- forest_plot

# Soil initial total nitrogen content (TN, g/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 12,col_names = T) %>% 
  filter(`Group type` == "Soil initial total nitrogen content (TN, g/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "TN(g/kg)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_TN <- forest_plot

# Soil initial organic carbon content (SOC, g/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 12,col_names = T) %>% 
  filter(`Group type` == "Soil initial organic carbon content (SOC, g/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "SOC(g/kg)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_SOC <- forest_plot

# Soil initial bulk density (BD, g/cm3)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 12,col_names = T) %>% 
  filter(`Group type` == "Soil initial bulk density (BD, g/cm3)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text",x = Inf, y = Inf,
    label = "bold(BD(g/cm^3))",hjust = 1.1, vjust = 1.6, size = 4,
    parse = TRUE) +
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,160),breaks = seq(-100,150,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_BD <- forest_plot

# Soil initial available phosphorus content (AP, mg/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 12,col_names = T) %>% 
  filter(`Group type` == "Soil initial available phosphorus content (AP, mg/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "AP(mg/kg)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,260),breaks = seq(-100,250,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_AP <- forest_plot

# Soil initial available potassium content (AK, mg/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 12,col_names = T) %>% 
  filter(`Group type` == "Soil initial available potassium content (AK, mg/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "AK(mg/kg)",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,160),breaks = seq(-100,150,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_AK <- forest_plot

# Soil texture
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 12,col_names = T) %>% 
  filter(`Group type` == "Soil texture")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Texture",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_texture <- forest_plot
# Combinations
layout <- "
ABC
DEF
G##
"
combined_plot <- forest_plot_pH + forest_plot_TN + forest_plot_SOC + 
  forest_plot_BD + forest_plot_AP + forest_plot_AK +
  forest_plot_texture +
  plot_layout(design = layout,
              guides = "collect")
combined_plot <- combined_plot + 
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 24, face = "bold"),
        plot.tag.position = c(0,1),
        legend.text = element_text(size = 13),
        legend.position = "bottom",
        legend.justification = "center");combined_plot

ggsave("Supplementary Fig.9.tif",plot = combined_plot,dpi = 600,width = 12,height = 12)

# Supplementary Fig.10----
color_legend <- c("CO2 emission" = "#DE582B",
                  "CH4 emission" = "#1868B2",
                  "CH4 uptake" = "#018A67")

# Fertilizer nitrogen input rate (kg/ha)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 13,col_names = T) %>% 
  filter(`Group type` == "Fertilizer nitrogen input rate (kg/ha)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "N input(kg/ha)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_N_input <- forest_plot

# Duration
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 13,col_names = T) %>% 
  filter(`Group type` == "Duration")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Duration",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,130),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_duration <- forest_plot

# Residue management
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 13,col_names = T) %>% 
  filter(`Group type` == "Residue management")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Residue",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot
forest_plot_residue <- forest_plot

# Rotation
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 13,col_names = T) %>% 
  filter(`Group type` == "Rotation")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Rotation",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot
forest_plot_rotation <- forest_plot

# Legume
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 13,col_names = T) %>% 
  filter(`Group type` == "Legume")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Legume",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,120),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot
forest_plot_legume <- forest_plot

# Irrigation
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 13,col_names = T) %>% 
  filter(`Group type` == "Irrigation")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Irrigation",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = c(0.83,0.09),
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("CH4 emission","CH4 uptake","CO2 emission"),
                    labels = c("CH4 emission" = bquote(CH[4]~emission),
                               "CH4 uptake" = bquote(CH[4]~uptake),
                               "CO2 emission" = bquote(CO[2]~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.3,0.3));forest_plot
forest_plot_Irrigation <- forest_plot
# Combinations
layout <- "
ABC
DEF
"
combined_plot <- forest_plot_N_input + forest_plot_duration + 
  forest_plot_residue + forest_plot_rotation +
  forest_plot_legume + forest_plot_Irrigation + 
  plot_layout(design = layout,
              guides = "collect")

combined_plot <- combined_plot + 
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 24, face = "bold"),
        plot.tag.position = c(0.08,0.99),
        legend.text = element_text(size = 13),
        legend.position = "bottom",
        legend.justification = "center");combined_plot

ggsave("Supplementary Fig.10.tif",plot = combined_plot,dpi = 600,width = 11,height = 12)

# Supplementary Fig.11----
color_legend <- c("N2O emission" = "#F3A332")

# mean annual precipitation (MAP, mm)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 14,col_names = T) %>% 
  filter(`Group type` == "mean annual precipitation (MAP, mm)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "MAP(mm)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_MAP <- forest_plot

# mean annual temperature (MAT, °C)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 14,col_names = T) %>% 
  filter(`Group type` == "mean annual temperature (MAT, °C)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.3,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.3,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "MAT(°C)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_MAT <- forest_plot

combined_plot <- forest_plot_MAP | forest_plot_MAT
combined_plot <- combined_plot + 
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 24, face = "bold"));combined_plot

ggsave("Supplementary Fig.11.tif",plot = combined_plot,dpi = 300,height = 160,width = 180,units = "mm")
# Supplementary Fig.12----
color_legend <- c("N2O emission" = "#F3A332")

forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 15,col_names = T) %>% 
  filter(`Group type` == "Cropland type")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Cropland type",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.4,0.4));forest_plot

ggsave("Supplementary Fig.12.tif",plot = forest_plot,dpi = 600,width = 4,height = 5)

# Supplementary Fig.13----
color_legend <- c("N2O emission" = "#F3A332")

# Soil initial pH
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 16,col_names = T) %>% 
  filter(`Group type` == "Soil initial pH")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "pH",
           hjust = 1.5, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_pH <- forest_plot

# Soil initial total nitrogen content (TN, g/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 16,col_names = T) %>% 
  filter(`Group type` == "Soil initial total nitrogen content (TN, g/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "TN(g/kg)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_TN <- forest_plot
# Soil initial organic carbon content (SOC, g/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 16,col_names = T) %>% 
  filter(`Group type` == "Soil initial organic carbon content (SOC, g/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "SOC(g/kg)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_SOC <- forest_plot
# Soil initial bulk density (BD, g/cm3)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 16,col_names = T) %>% 
  filter(`Group type` == "Soil initial bulk density (BD, g/cm3)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text",x = Inf, y = Inf,label = "bold(BD(g/cm^3))",
    hjust = 1.1, vjust = 1.6, size = 4,parse = TRUE) +
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_BD <- forest_plot
# Soil initial available phosphorus content (AP, mg/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 16,col_names = T) %>% 
  filter(`Group type` == "Soil initial available phosphorus content (AP, mg/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "AP(mg/kg)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_AP <- forest_plot
# Soil initial available potassium content (AK, mg/kg)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 16,col_names = T) %>% 
  filter(`Group type` == "Soil initial available potassium content (AK, mg/kg)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "AK(mg/kg)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,260),breaks = seq(-100,250,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_AK <- forest_plot
# Soil texture
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 16,col_names = T) %>% 
  filter(`Group type` == "Soil texture")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Texture",
           hjust = 1.2, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_texture <- forest_plot
# Combinations
layout <- "
ABC
DEF
G##
"
combined_plot <- forest_plot_pH + forest_plot_TN + forest_plot_SOC + 
  forest_plot_BD + forest_plot_AP + forest_plot_AK +
  forest_plot_texture +
  plot_layout(design = layout)
combined_plot <- combined_plot + 
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 24, face = "bold"),
        legend.text = element_text(size = 1),
        legend.position = "none");combined_plot

ggsave("Supplementary Fig.13.tif",plot = combined_plot,dpi = 600,width = 12,height = 12)

# Supplementary Fig.14----
color_legend <- c("N2O emission" = "#F3A332")

# Fertilizer nitrogen input rate (kg/ha)
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 17,col_names = T) %>% 
  filter(`Group type` == "Fertilizer nitrogen input rate (kg/ha)")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "N input(kg/ha)",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_N_input <- forest_plot

# Duration
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 17,col_names = T) %>% 
  filter(`Group type` == "Duration")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Duration",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.2,0.2));forest_plot
forest_plot_duration <- forest_plot

# Residue management
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 17,col_names = T) %>% 
  filter(`Group type` == "Residue management")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -110,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Residue",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-110,110),breaks = seq(-100,100,50))+
  scale_y_discrete(expand = c(0.4,0.4));forest_plot
forest_plot_residue <- forest_plot

# Rotation
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 17,col_names = T) %>% 
  filter(`Group type` == "Rotation")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Rotation",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.4,0.4));forest_plot
forest_plot_rotation <- forest_plot

# Legume
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 17,col_names = T) %>% 
  filter(`Group type` == "Legume")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Legume",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.4,0.4));forest_plot
forest_plot_legume <- forest_plot

# Irrigation
forest_plot_data <- read_xlsx("Source data for figure.xlsx",sheet = 17,col_names = T) %>% 
  filter(`Group type` == "Irrigation")
forest_plot_data$n <- paste0("(",forest_plot_data$n,")")
forest_plot_data <- forest_plot_data %>% 
  mutate(order = row_number(), .before = 1)

forest_plot <- forest_plot_data %>% 
  ggplot(aes(x = mean,
             y = reorder(Group,order,decreasing = T)))+ 
  geom_rect(aes(xmin = -60,  
                xmax = mean,
                ymin = as.numeric(reorder(Group, order, decreasing = T)) - 0.2,
                ymax = as.numeric(reorder(Group, order, decreasing = T)) + 0.2,
                fill = reorder(Variable,order,decreasing = T)),
            alpha = 0.7,color = "black",
            position = position_dodge(width = 0.7)
  ) +
  geom_errorbarh(aes(xmin = ci.lb,xmax = ci.ub,group = reorder(Variable,order,decreasing = T)),linewidth = 0.5,color = "black",height = 0.2,
                 position = position_dodge(width = 0.7))+
  geom_vline(aes(xintercept = 0),linetype = "dashed",linewidth = 0.5)+
  geom_text(aes(x = ci.ub, y = reorder(Group, order, decreasing = F),
                label = n, hjust = -0.1,group = reorder(Variable,order,decreasing = T)), size = 3,
            position = position_dodge(width = 0.7))+
  xlab("Mean Effect size (%)") + 
  theme_test() + 
  annotate("text", x = Inf, y = Inf, label = "Irrigation",
           hjust = 1.1, vjust = 2.0, size = 4, fontface = "bold")+
  theme(panel.background = element_rect(fill = "#f5f5f5"), 
        legend.position = "none",
        axis.title.y = element_blank(), 
        legend.text = element_text(size = 8), 
        legend.title = element_blank(),
        legend.background = element_blank(),
        axis.text.x = element_text(color = "black",size = 13), 
        axis.text.y = element_text(color = "black",size = 13), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1, 
                                    linetype = "solid"),
        axis.title.x = element_text(size = 13,face = "bold"),
        strip.text = element_blank())+
  scale_fill_manual(values = color_legend,
                    breaks = c("N2O emission"),
                    labels = c("N2O emission" = bquote(N[2]*O~emission)))+
  scale_x_continuous(expand = c(0,0),limits = c(-60,60),breaks = seq(-50,50,25))+
  scale_y_discrete(expand = c(0.4,0.4));forest_plot
forest_plot_Irrigation <- forest_plot
# Combinations
layout <- "
ABC
DEF
"
combined_plot <- forest_plot_N_input + forest_plot_duration + 
  forest_plot_residue + forest_plot_rotation +
  forest_plot_legume + forest_plot_Irrigation + 
  plot_layout(design = layout,
              guides = "collect")

combined_plot <- combined_plot + 
  plot_annotation(tag_levels = 'a') & 
  theme(plot.tag = element_text(size = 24, face = "bold"),
        plot.tag.position = c(0.08,0.99),
        legend.text = element_text(size = 13),
        legend.position = "none")
combined_plot
ggsave("Supplementary Fig.14.tif",plot = combined_plot,dpi = 600,width = 11,height = 10)

# ==================================================================================
# Part 4: Random Forest Model
# Description: 
#   1. Initial model setup and baseline RMSE calculation.
#   2. Hyperparameter tuning (Grid Search for mtry and nodesize).
#   3. Variable Importance stability check (1000 iterations) and output figures.
#   4. Leave-One-Out Cross-Validation (LOOCV) for performance assessment.
#   5. Prediction on New Dataset (Ensemble Approach).
#   6. Spatial Visualization of predictions.
# ==================================================================================
# Load Map Elements (Spatial Data)----
costal <- st_read('Map/GSHHS_l_L1.shp')
border <- st_read('Map/WDBII_border_l_L1.shp')

borders <- st_graticule() |>
  st_bbox() |>
  st_as_sfc() |>
  st_transform(3857) |>
  st_segmentize(500000) |>
  st_transform("+proj=robin") |>
  st_cast("POLYGON")

robin_crs <- "+proj=robin"

color_palette <- colorRampPalette(c("blue","lightgreen","red"))(21)

lon_labels <- data.frame(
  lon = seq(-180, 180, by = 60),
  lat = -90) %>%
  mutate(
    label = case_when(
      lon > 0 ~ paste0(lon, "°E"),
      lon < 0 ~ paste0(abs(lon), "°W"),
      lon == 0 ~ "0°"))

lat_labels <- data.frame(
  lon = -180,
  lat = seq(-60, 60, by = 30)) %>%
  mutate(
    label = case_when(
      lat > 0 ~ paste0(lat, "°N"),
      lat < 0 ~ paste0(abs(lat), "°S"),
      lat == 0 ~ "0°"))

grat <- st_graticule(lon = seq(-180, 180, by = 30), 
                     lat = seq(-90, 90, by = 30))
# SOC_paddy----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/SOC_rice.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
# Figure output
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

SOC_RFM_paddy <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#9F6CAE",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,0.32),breaks = seq(0,0.3,0.15))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Paddy",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetpaddy.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_SOC_paddy <- readRDS("Source data for RFM/SOC_paddy_predictmean.Rds")
df_SOC_paddy <- na.omit(df_SOC_paddy)
SOC_paddy <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_SOC_paddy,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: -1.68%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(SOC~content~paddy)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-15,-10,-5, -2.5, 0, 2, 3, 4, 5)),
    limits = c(-15, 5),
    breaks = seq(-15, 5, by = 5)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# SOC_dryland----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/SOC_dryland.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
# Figure output
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

SOC_RFM_dryland <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#9F6CAE",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,2.2),breaks = seq(0,2,1))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Dryland",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))
# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetdryland.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_SOC_dryland <- readRDS("Source data for RFM/SOC_dryland_predictmean.Rds")
df_SOC_dryland <- na.omit(df_SOC_dryland)
SOC_dryland <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_SOC_dryland,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: 15.87%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(SOC~content~dryland)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-20,0, 20, 40, 60, 80)),
    limits = c(-20, 80),
    breaks = seq(-20, 80, by = 20)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# TN_paddy----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/TN_rice.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
# Figure output
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

TN_RFM_paddy <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#F07858",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,0.45),breaks = seq(0,0.4,0.2))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Paddy",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetpaddy.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_TN_paddy <- readRDS("Source data for RFM/TN_paddy_predictmean.Rds")
df_TN_paddy <- na.omit(df_TN_paddy)
TN_paddy <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_TN_paddy,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: 3.11%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(TN~content~paddy)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-20,-15,-10, -5, 0, 5, 10, 15, 20)),
    limits = c(-20, 20),
    breaks = seq(-20, 20, by = 10)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# TN_dryland----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/TN_dryland.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
# Figure output
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

TN_RFM_dryland <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#F07858",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,1.6),breaks = seq(0,1.5,0.5))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Dryland",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))
# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetdryland.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_TN_dryland <- readRDS("Source data for RFM/TN_dryland_predictmean.Rds")
df_TN_dryland <- na.omit(df_TN_dryland)

TN_dryland <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_TN_dryland,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: 17.52%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(TN~content~dryland)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-10,-5, 0, 10, 20, 30, 40, 50)),
    limits = c(-10, 50),
    breaks = seq(-10, 50, by = 10)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# NH4_paddy----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/NH4_rice.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

NH4_RFM_paddy <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#349979",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,0.035),breaks = seq(0,0.03,0.01))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Paddy",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetpaddy.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_NH4_paddy <- readRDS("Source data for RFM/NH4_paddy_predictmean.Rds")
df_NH4_paddy <- na.omit(df_NH4_paddy)

NH4_paddy <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_NH4_paddy,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: 8.32%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(NH[4]^"+"*"-"*N~content~paddy)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(0,5,10, 15, 20, 25)),
    limits = c(0, 25),
    breaks = seq(0, 25, by = 25)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# NH4_dryland----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/NH4_dryland.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

NH4_RFM_dryland <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#349979",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,0.45),breaks = seq(0,0.4,0.2))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Dryland",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetdryland.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_NH4_dryland <- readRDS("Source data for RFM/NH4_dryland_predictmean.Rds")
df_NH4_dryland <- na.omit(df_NH4_dryland)

NH4_dryland <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_NH4_dryland,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: 8.15%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(NH[4]^"+"*"-"*N~content~dryland)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-30,-15,-10, -5, 0, 10, 20, 40, 60)),
    limits = c(-30, 60),
    breaks = seq(-30, 60, by = 30)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# NO3_paddy----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/NO3_rice.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

NO3_RFM_paddy <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#D62F81",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,0.055),breaks = seq(0,0.05,0.01))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Paddy",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetpaddy.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_NO3_paddy <- readRDS("Source data for RFM/NO3_paddy_predictmean.Rds")
df_NO3_paddy <- na.omit(df_NO3_paddy)

NO3_paddy <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_NO3_paddy,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: 15.12%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(NO[3]^"-"*"-"*N~content~paddy)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(5,10,15, 20, 25, 30, 35, 40)),
    limits = c(5, 35),
    breaks = seq(5, 35, by = 10)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# NO3_dryland----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/NO3_dryland.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

NO3_RFM_dryland <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#D62F81",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,2),breaks = seq(0,1.8,0.6))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Dryland",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))
# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetdryland.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_NO3_dryland<- readRDS("Source data for RFM/NO3_dryland_predictmean.Rds")
df_NO3_dryland <- na.omit(df_NO3_dryland)

NO3_dryland <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_NO3_dryland,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: -2.45%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(NO[3]^"-"*"-"*N~content~dryland)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-40,-30,-20, -10, 0, 5, 10, 15, 20)),
    limits = c(-40, 20),
    breaks = seq(-40, 20, by = 20)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# CH4_paddy----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/CH4_rice.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

CH4_RFM_paddy <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#2575B2",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,10.2),breaks = seq(0,10,2))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Paddy",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetpaddy.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_CH4_paddy <- readRDS("Source data for RFM/CH4_paddy_predictmean.Rds")
df_CH4_paddy <- na.omit(df_CH4_paddy)

CH4_paddy <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_CH4_paddy,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: -52.07%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(CH[4]~emission~paddy)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-90,-80,-70, -60, -50, -40, -30, -20, -10, 0)),
    limits = c(-90, 0),
    breaks = seq(-90, 0, by = 30)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# CH4_dryland----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/CH4_dryland.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

CH4_RFM_dryland <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#74AB6D",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,10.2),breaks = seq(0,10,2))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Dryland",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetdryland.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")
# 6. Spatial distribution
df_CH4_dryland <- readRDS("Source data for RFM/CH4_dryland_predictmean.Rds")
df_CH4_dryland <- na.omit(df_CH4_dryland)

CH4_dryland <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_CH4_dryland,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: -13.71%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(CH[4]~uptake~dryland)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-60,-40, -20, 0, 5, 15, 30)),
    limits = c(-60, 30),
    breaks = seq(-60, 30, by = 30)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# CO2_paddy----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/CO2_rice.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

CO2_RFM_paddy <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#DE582B",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,2.2),breaks = seq(0,2,1))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Paddy",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetpaddy.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_CO2_paddy <- readRDS("Source data for RFM/CO2_paddy_predictmean.Rds")
df_CO2_paddy <- na.omit(df_CO2_paddy)

CO2_paddy <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_CO2_paddy,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: -4.51%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(CO[2]~emission~paddy)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-40,-30,-20, -10, 0, 20, 40, 60, 80)),
    limits = c(-40, 80),
    breaks = seq(-40, 80, by = 40)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# CO2_dryland----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/CO2_dryland.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

CO2_RFM_dryland <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#DE582B",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,3.2),breaks = seq(0,3,1))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Dryland",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetdryland.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_CO2_dryland <- readRDS("Source data for RFM/CO2_dryland_predictmean.Rds")
df_CO2_dryland <- na.omit(df_CO2_dryland)

CO2_dryland <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_CO2_dryland,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: -9.30%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(CO[2]~emission~dryland)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-30, -20, -10, 0, 20, 40, 60)),
    limits = c(-30, 60),
    breaks = seq(-30, 60, by = 30)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# N2O_paddy----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/N2O_rice.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

N2O_RFM_paddy <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#F5BA6E",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,4.2),breaks = seq(0,4,2))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Paddy",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetpaddy.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_N2O_paddy <- readRDS("Source data for RFM/N2O_paddy_predictmean.Rds")
df_N2O_paddy <- na.omit(df_N2O_paddy)

N2O_paddy <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_N2O_paddy,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: 7.46%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(N[2]*O~emission~paddy)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-40,-30,-20, -10, 0, 10, 20, 30, 40)),
    limits = c(-40, 40),
    breaks = seq(-40, 40, by = 20)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# N2O_dryland----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/N2O_dryland.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

N2O_RFM_dryland <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#F5BA6E",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,11),breaks = seq(0,10,2))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Dryland",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetdryland.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_N2O_dryland <- readRDS("Source data for RFM/N2O_dryland_predictmean.Rds")
df_N2O_dryland <- na.omit(df_N2O_dryland)

N2O_dryland <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_N2O_dryland,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: -2.90%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(N[2]*O~emission~dryland)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(-50,-25,-15, -5, 0, 5, 15, 25, 50)),
    limits = c(-50, 50),
    breaks = seq(-50, 50, by = 25)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# NH3_paddy----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/NH3_rice.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
# Figure output
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

NH3_RFM_paddy <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#F08E40",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,0.5),breaks = seq(0,0.51,0.1))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Paddy",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetpaddy.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_NH3_paddy <- readRDS("Source data for RFM/NH3_paddy_predictmean.Rds")
df_NH3_paddy <- na.omit(df_NH3_paddy)

NH3_paddy <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_NH3_paddy,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(NH[3]~emission~paddy)) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: 31.02%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(25, 27.5, 30, 32.5, 35, 37.5, 40)),
    limits = c(25, 40),
    breaks = seq(25, 40, by = 5)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# NH3_dryland----
# 1. Load Data and Build Initial Model
lnRR <- readRDS("Source data for RFM/NH3_dryland.Rds")
set.seed(2025)
rmse_rf1 <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                        data = lnRR,
                        ntree =1000,
                        mtry=floor(10/3),
                        nodesize=5,
                        importance=TRUE,
                        proximity=TRUE)
plot(rmse_rf1)
default_mse <- mean((rmse_rf1$predicted-rmse_rf1$y)^2)
default_mse

# 2. Hyperparameter Tuning (Grid Search)
hyper_grid <- expand.grid(
  mtry = c(1,2,3,4,5,6,7,8,9,10),
  nodesize = c(1,2,3,4,5,6,7,8,9,10))

dim(hyper_grid)

for(i in seq_len(nrow(hyper_grid))) {
  # fit model for ith hyperparameter combination
  set.seed(2025)
  print(i)
  fit <-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                     data = lnRR,
                     ntree =1000,
                     mtry=hyper_grid$mtry[i],
                     nodesize=hyper_grid$nodesize[i],
                     importance=TRUE,
                     proximity=TRUE)
  # export Mean of squared residuals
  hyper_grid$mse[i] <- mean((fit$predicted-fit$y)^2)
}
full_model<-hyper_grid %>% arrange(mse) %>%
  mutate(perc_gain = (default_mse - mse) / default_mse * 100) 
best_model<-full_model[1,]
write.csv(full_model,file="full_model.csv")
# 3. Variable Importance Stability Analysis
wine_randomforest2<-data.frame(matrix(NA,10,1))
wine_randomforest3<-data.frame(matrix(NA,10,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  wine_randomforest<-randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                                  data=lnRR,
                                  ntree=1000,
                                  mtry= best_model$mtry,
                                  nodesize = best_model$nodesize,
                                  importance=TRUE,
                                  proximity=TRUE)
  #plot(wine_randomforest)
  wine_randomforest1<-importance(wine_randomforest)[,1]
  wine_randomforest1<-as.data.frame(wine_randomforest1)
  wine_randomforest2<-data.frame(wine_randomforest2,wine_randomforest1)
  
  wine_randomforest4<-importance(wine_randomforest)[,2]
  wine_randomforest4<-as.data.frame(wine_randomforest4)
  wine_randomforest3<-data.frame(wine_randomforest3,wine_randomforest4)
  
}
df_importance <- wine_randomforest3[,-1] %>% 
  rownames_to_column(var = "X") %>%
  mutate(avg = rowMeans(select(., -X))) %>% 
  select(X,avg)

NH3_RFM_dryland <- df_importance %>% ggplot(aes(x = avg,y = reorder(X,avg)))+
  geom_col(width = 0.5,fill = "#F08E40",color = NA)+
  labs(title = NULL,y = NULL,x = 'Increase in NodePurity',fill = NULL)+
  scale_y_discrete(limits = rev(levels(df_importance$X)),
                   labels = c("silt" = "Silt content",
                              "sand" = "Sand content",
                              "clay" = "Clay content",
                              "fertilizer_N" = "N input", 
                              "SOC" = "Initial SOC",
                              "BD" = "Initial BD",
                              "TN" = "Initial TN",
                              "pH" = "Initial pH"))+
  scale_x_continuous(expand = c(0, 0),limits = c(0,0.085),breaks = seq(0,0.08,0.02))+
  #scale_alpha_continuous(range = c(0.5, 1))+
  annotate('text',label = "Dryland",x = Inf, y = Inf, 
           hjust = 1.5, vjust = 27, size = 4, 
           fontface = "bold", family = "Arial")+
  theme(panel.grid = element_blank(), 
        panel.background = element_blank(), 
        panel.border = element_rect(fill = NA,
                                    color = "black",
                                    size = 1,
                                    linetype = "solid"),
        legend.position = "None",
        axis.text = element_text(face = "bold",family = "Arial",
                                 color = "black",size = 11),
        axis.title.x = element_text(size = 12,face = "bold",family = "Arial"))

# 4. Leave-One-Out Cross-Validation (LOOCV)
data<-lnRR
rownumber=dim(data)[1]
data<-mutate(data,Observation=1:rownumber)
RepLeave_result1<-data.frame(matrix(NA,rownumber,1))

Leave_pred1<-data.frame(matrix(NA,1,2))
colnames(Leave_pred1)<- c("datapredlea.Observation","iris_pred")
set.seed(2025)
for(i in 1:rownumber){
  print(i)
  datatrainlea<-data[-i,]
  datapredlea<-data[i,]
  iris_rf <- randomForest(yi ~ MAT + MAP + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = datatrainlea,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapredlea)
  Leave_pred<-data.frame(datapredlea$Observation,iris_pred)
  Leave_pred1<-rbind(Leave_pred1,Leave_pred)
}
Leave_pred1<-Leave_pred1[-1,]
data.frame(Leave_pred1[,2])
RepLeave_result1<-data.frame(RepLeave_result1,data.frame(Leave_pred1[,2]))

Leavefinal<-data.frame(RepLeave_result1[,-1]) 
make_pct <- function(x) (exp(x) - 1) * 100
basic.lm <-lm(make_pct(Leavefinal$RepLeave_result1....1.)~make_pct(data$yi))
true.lm <- lm(Leavefinal$RepLeave_result1....1.~data$yi)
summary(basic.lm)
plot(true.lm,which =1)
sqrt(mean(true.lm$residuals^2))
write.csv(data.frame(data$yi,Leavefinal,make_pct(Leavefinal$RepLeave_result1....1.),
                     make_pct(data$yi)),file="RFM/RepLeave_result.csv")
final <- data.frame(data$yi,Leavefinal)
summary(lm(data$yi ~ Leavefinal$RepLeave_result1....1.))

# 5.Prediction on New Dataset (Ensemble Approach)
data<-lnRR
datapred=read.csv("Predicteddatasetdryland.csv",header=T,fill=TRUE,sep=",")
rownumberpred=dim(datapred)[1]
datapred<-mutate(datapred,Observation=1:rownumberpred)
pred1<-data.frame(matrix(NA,rownumberpred,1))

for(i in 1:1000){
  set.seed(i)
  print(i)
  iris_rf <- randomForest(yi ~ MAT + MAP  + pH + SOC + TN + fertilizer_N + BD + sand + silt + clay,
                          data = data,
                          ntree =1000,
                          mtry= best_model$mtry,
                          nodesize = best_model$nodesize,
                          importance=TRUE,
                          proximity=TRUE)
  iris_pred<-predict(iris_rf, newdata=datapred)
  BRU_pred<-data.frame(datapred$Observation,iris_pred)
  pred1<-data.frame(pred1,BRU_pred[,2])
}
A<-pred1[,-1]
row_mean = apply(A,1,mean)
make_pct <- function(x) (exp(x) - 1) * 100
finalmean<-data.frame(row_mean,make_pct(row_mean))
names(finalmean)= c("RRmean","Effectmean")
write.csv(finalmean,file="RFM/finalpredmean.csv")

# 6. Spatial distribution
df_NH3_dryland <- readRDS("Source data for RFM/NH3_dryland_predictmean.Rds")
df_NH3_dryland <- na.omit(df_NH3_dryland)

NH3_dryland <- ggplot() +
  geom_sf(data = grat,color ="black", linetype ="dotted", linewidth = 0.3) +
  geom_tile(data = df_NH3_dryland,aes(x = x, y = y, fill = Effectmean)) +
  geom_sf(data = costal, fill = NA, color = "black", size = 0.5) +
  geom_sf(data = border, fill = NA, color = "black",linewidth = 0.3) +
  geom_sf(data = borders, fill = NA, color = "black", linewidth = 0.5) +
  geom_text(data = lon_labels, 
            aes(x = lon, y = lat, label = label),
            size = 5.5, vjust = 2, hjust = 0.5) +
  geom_text(data = lat_labels,
            aes(x = lon, y = lat, label = label),
            size = 5.5, hjust = 1.5, vjust = 0.5) +
  annotate(
    "text",
    x = 0, y = -56,
    label = "bold('mean: 30.12%')",
    #hjust = 5, vjust = 5, 
    size = 10, color = "red",
    parse = TRUE
  ) +
  labs(fill = expression("NT effect (%)"),
       title = bquote(NH[3]~emission~dryland)) +
  xlab("") + ylab("") +
  coord_sf(crs = robin_crs,
           default_crs = st_crs(4326)) +
  scale_fill_gradientn(
    colors = color_palette,
    values = scales::rescale(c(10, 20, 22.5, 25, 30, 32.5, 35, 37.5, 40, 50)),
    limits = c(10, 50),
    breaks = seq(10, 50, by = 10)) +
  guides(fill = guide_colorbar(
    barwidth = 15,
  ))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    axis.text  = element_blank(),
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.title = element_text(
      size = 24,
      face = "bold",
      hjust = 0.5,
      color = "black",
      margin = margin(b = -20)),
    legend.position = "bottom",
    legend.background = element_blank(),
    legend.title = element_text(size = 20,
                                margin = margin(r = 10)),
    legend.text = element_text(size = 18))
# Figure 2----
layout <- "
AB
CD
EF
GH"
figure_2 <- SOC_paddy + SOC_dryland +
  TN_paddy + TN_dryland +
  NH4_paddy + NH4_dryland + 
  NO3_paddy + NO3_dryland + plot_layout(design = layout)

figure_2 <- figure_2 + 
  plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(size = 42, face = "bold"),
        plot.tag.position = c(0.1,0.98))
ggsave("Figure 2.jpg",plot = figure_2,width = 70, height = 90,units = "cm",dpi = 300)
# Figure 3----
layout <- "
AB
CD
EF
GH"
figure_3 <- CH4_paddy + CH4_dryland +
  CO2_paddy + CO2_dryland +
  N2O_paddy + N2O_dryland + 
  NH3_paddy + NH3_dryland + plot_layout(design = layout)

figure_3 <- figure_3 +
  plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(size = 42, face = "bold"),
        plot.tag.position = c(0.1,0.98))
ggsave("Figure 3.jpg",plot = figure_3,width = 70, height = 90,units = "cm",dpi = 300)
# Supplementary Fig.15----
layout <- "
AB
CD
EF
GH"

Supplementary_fig_15 <- SOC_RFM_paddy + SOC_RFM_dryland +
  TN_RFM_paddy + TN_RFM_dryland +
  NH4_RFM_paddy + NH4_RFM_dryland + 
  NO3_RFM_paddy + NO3_RFM_dryland + plot_layout(design = layout)
Supplementary_fig_15 <- Supplementary_fig_15 + 
  plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(size = 18, face = "bold"),
        plot.tag.position = c(0.01,0.98))
ggsave("Supplementary Fig.15.tif",plot = Supplementary_fig_15,dpi = 600,width = 2490/300,height = 4600/300)
# Supplementary Fig.16----
layout <- "
AB
CD
EF
GH"

Supplementary_fig_16 <- CH4_RFM_paddy + CH4_RFM_dryland +
  CO2_RFM_paddy + CO2_RFM_dryland +
  N2O_RFM_paddy + N2O_RFM_dryland +
  NH3_RFM_paddy + NH3_RFM_dryland + plot_layout(design = layout)


Supplementary_fig_16 <- Supplementary_fig_16 + 
  plot_annotation(tag_levels = 'a') &
  theme(plot.tag = element_text(size = 18, face = "bold"),
        plot.tag.position = c(0,1))
ggsave("Supplementary Fig.16.tif",plot = Supplementary_fig_16,dpi = 600,width = 2490/300,height = 4600/300)