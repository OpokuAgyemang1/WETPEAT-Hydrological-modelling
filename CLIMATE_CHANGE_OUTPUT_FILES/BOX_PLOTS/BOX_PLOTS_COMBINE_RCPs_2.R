#====================================
#Prepared by : EMMANUEL OPOKU-AGYEMANG, NOVERMBER 2026
#              University of Galway,
#              Galway, Ireland
#              e.opokuagyemang1@universityofgalway.ie



# ============================================================
# RCP 4.5 AND RCP 8.5 PANEL FIGURE
# 2 columns x 3 rows
#
# Column 1 = RCP 4.5
# Column 2 = RCP 8.5
#
# Row 1 = Flooded Area
# Row 2 = Sphagnum Support Area
# Row 3 = Dry Area
# ============================================================


# ------------------------------------------------------------
# 1. Install packages if necessary
# ------------------------------------------------------------

# install.packages("readxl")
# install.packages("tidyr")
# install.packages("ggplot2")
# install.packages("dplyr")
# install.packages("patchwork")

library(readxl)
library(tidyr)
library(ggplot2)
library(dplyr)
library(patchwork)


# ------------------------------------------------------------
# 2. Working directory
# ------------------------------------------------------------




setwd("C:/Users/22240237/OneDrive - National University of Ireland, Galway/Desktop/convert/DATA_ANALYSIS_SCENARIOS/RESULTS_ANALYSIS_FOR_JAN_24-JUN_26/COMBINE_RCP_85_45/NEW_PLOTS")
# ============================================================
# 3. READ DATA
# ============================================================
#
# CHANGE THE FILENAMES BELOW TO YOUR ACTUAL FILE NAMES
#
# ------------------------------------------------------------

# RCP 4.5
flood_45 <- read_excel("Flooded_45.xlsx")
ssa_45   <- read_excel("SSZ_45.xlsx")
dry_45   <- read_excel("DRY_45.xlsx")

# RCP 8.5
flood_85 <- read_excel("Flooded_85.xlsx")
ssa_85   <- read_excel("SSZ_85.xlsx")
dry_85   <- read_excel("DRY_85.xlsx")


# ============================================================
# 4. FUNCTION TO CONVERT DATA TO LONG FORMAT
# ============================================================

convert_long <- function(df) {
  
  df %>%
    pivot_longer(
      cols = -Number,
      names_to = "Scenario",
      values_to = "Area"
    )
}


# ============================================================
# 5. CONVERT EACH DATASET
# ============================================================

flood_45_long <- convert_long(flood_45)
ssa_45_long   <- convert_long(ssa_45)
dry_45_long   <- convert_long(dry_45)

flood_85_long <- convert_long(flood_85)
ssa_85_long   <- convert_long(ssa_85)
dry_85_long   <- convert_long(dry_85)


# ============================================================
# 6. FUNCTION FOR CREATING EACH BOXPLOT
# ============================================================

make_boxplot <- function(data, title_text) {
  
  # Order simulation periods
  data$Scenario <- factor(
    data$Scenario,
    levels = c(
      "2025",
      "2028",
      "2033",
      "2038",
      "2043"
    )
  )
  
  
  ggplot(
    data,
    aes(
      x = Scenario,
      y = Area,
      fill = Scenario
    )
  ) +
    
    geom_boxplot(
      width = 0.65,
      outlier.shape = NA,
      linewidth = 0.7,
      staplewidth = 0.5
    ) +
    
    # Mean
    stat_summary(
      fun = mean,
      geom = "point",
      shape = 18,
      size = 2.5,
      colour = "red"
    ) +
    
    # Same colours as your original figures
    scale_fill_manual(
      values = c(
        "2025" = "#1F4E79",
        "2028"  = "yellow",
        "2033"  = "#E67E22",
        "2038"  = "green",
        "2043"  = "#2E9AEF"
      )
    ) +
    
    scale_y_continuous(
      limits = c(0, 60),
      breaks = seq(0, 60, 10)
    ) +
    
    labs(
      title = title_text,
      x = "Simulation period",
      y = "Bog Area (%)"
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      
      # Panel title
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 15
      ),
      
      # Axis titles
      axis.title.y = element_text(
        face = "bold",
        size = 15
      ),
      
      axis.title.x = element_text(
        face = "bold",
        size = 15
      ),
      
      # Axis text
      axis.text = element_text(
        size = 17
      ),
      
      # No legend
      legend.position = "none",
      
      # Border
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.5
      ),
      
      # Reduce margins
      plot.margin = margin(
        t = 5,
        r = 5,
        b = 5,
        l = 5
      )
    )
}


# ============================================================
# 7. CREATE THE SIX INDIVIDUAL PLOTS
# ============================================================


# -----------------------------
# RCP 4.5
# -----------------------------

p_flood_45 <- make_boxplot(
  flood_45_long,
  "Flooded Area"
)

p_ssa_45 <- make_boxplot(
  ssa_45_long,
  "Sphagnum Support Area"
)

p_dry_45 <- make_boxplot(
  dry_45_long,
  "Dry Area"
)


# -----------------------------
# RCP 8.5
# -----------------------------

p_flood_85 <- make_boxplot(
  flood_85_long,
  "Flooded Area"
)

p_ssa_85 <- make_boxplot(
  ssa_85_long,
  "Sphagnum Support Area"
)

p_dry_85 <- make_boxplot(
  dry_85_long,
  "Dry Area"
)


# ============================================================
# 8. CREATE COLUMN HEADINGS
# ============================================================

rcp45_title <- ggplot() +
  annotate(
    "text",
    x = 1,
    y = 1,
    label = "RCP 4.5",
    fontface = "bold",
    size = 6
  ) +
  theme_void()


rcp85_title <- ggplot() +
  annotate(
    "text",
    x = 1,
    y = 1,
    label = "RCP 8.5",
    fontface = "bold",
    size = 6
  ) +
  theme_void()


# ============================================================
# 9. COMBINE
# ============================================================

final_plot <-
  
  (rcp45_title | rcp85_title) /
  
  (p_flood_45 | p_flood_85) /
  
  (p_ssa_45 | p_ssa_85) /
  
  (p_dry_45 | p_dry_85) +
  
  plot_layout(
    heights = c(
      0.12,
      1,
      1,
      1
    )
  ) +
  
  plot_annotation(
    title = "Flooded, Sphagnum Support and Dry Areas under Future Climate Conditions",
    subtitle = "Current condition compared with 5-year climate projection intervals",
    theme = theme(
      
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 17
      ),
      
      plot.subtitle = element_text(
        hjust = 0.5,
        size = 15
      )
    )
  )


# ============================================================
# 10. DISPLAY
# ============================================================

print(final_plot)


# ============================================================
# 11. SAVE
# ============================================================

ggsave(
  "RCP45_RCP85_Panel_Flooded_SSA_Dry.png",
  plot = final_plot,
  width = 12,
  height = 14,
  dpi = 600
)
