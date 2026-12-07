#============================================================
#Prepared by EMMANUEL OPOKU-AGYEMANG
#School Engineering
#University of Galway
#Ireland
#Email: e.opokuagyemang1@universityofgalway.ie
#============================================================
# ============================================================
# LOAD PACKAGES
# ============================================================



install.packages("readxl")
install.packages("dplyr")
install.packages("tidyr")
install.packages("ggplot2")

install.packages("remotes")
remotes::install_version("gghalves", version = "0.1.4")


library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(gghalves)

#set your the path to your working directory where the files are located
setwd("C:/Users/eopok/OneDrive/Desktop/NEW_DISTRIBUTION_AFTER_CORRETED_CODE")


# ============================================================
# QUARTERLY WTD DISTRIBUTION: PR vs CC
# ============================================================


# ============================================================
# 1. READ EXCEL FILE
# ============================================================

df <- read_excel(
  "WTD_PR_VS_CC.xlsx",
  col_names = FALSE
)


# ============================================================
# 2. GET DATE HEADERS
# ============================================================

# Row 1 contains the dates
date_raw <- unlist(df[1, ])


# ------------------------------------------------------------
# Fill merged-cell blanks manually
# ------------------------------------------------------------

for (i in 2:length(date_raw)) {
  
  if (is.na(date_raw[i]) || date_raw[i] == "") {
    date_raw[i] <- date_raw[i - 1]
  }
  
}


# ============================================================
# 3. CONVERT EXCEL DATE NUMBERS
# ============================================================

date_num <- as.numeric(date_raw)

date_values <- as.Date(
  date_num,
  origin = "1899-12-30"
)


# ============================================================
# 4. CREATE DATE LABELS
# ============================================================

date_labels <- format(
  date_values,
  "%b-%y"
)


# ============================================================
# 5. GET SCENARIO NAMES
# ============================================================

scenario_names <- as.character(
  unlist(df[2, ])
)


# ============================================================
# 6. REMOVE HEADER ROWS
# ============================================================

wtd <- df[-c(1, 2), ]


# ============================================================
# 7. CREATE UNIQUE COLUMN NAMES
# ============================================================

colnames(wtd) <- paste(
  date_labels,
  scenario_names,
  sep = "_"
)


# ============================================================
# 8. CONVERT TO LONG FORMAT
# ============================================================

wtd_long <- wtd %>%
  pivot_longer(
    cols = everything(),
    names_to = c("Date", "Scenario"),
    names_sep = "_",
    values_to = "WTD"
  )


# ============================================================
# 9. CONVERT WTD TO NUMERIC
# ============================================================

wtd_long$WTD <- as.numeric(
  wtd_long$WTD
)


# ============================================================
# 10. REMOVE -999 AND NA
# ============================================================

wtd_long <- wtd_long %>%
  filter(
    !is.na(WTD),
    WTD != -999
  )


# ============================================================
# 11. CREATE CORRECT CHRONOLOGICAL DATE ORDER
# ============================================================

# Take dates in the exact order they occur in Excel
quarter_order <- unique(date_labels)


# Make Date a factor using this exact order
wtd_long$Date <- factor(
  wtd_long$Date,
  levels = quarter_order
)


# ============================================================
# 12. SET SCENARIO ORDER
# ============================================================

wtd_long$Scenario <- factor(
  wtd_long$Scenario,
  levels = c("PR", "CC")
)


# ============================================================
# 13. CHECK THE ORDER BEFORE PLOTTING
# ============================================================

print(levels(wtd_long$Date))

print(levels(wtd_long$Scenario))


# ============================================================
# 14. PLOT
# ============================================================



p <- ggplot(
  wtd_long,
  aes(
    x = Date,
    y = WTD,
    fill = Scenario
  )
) +
  
  
  # PR = LEFT HALF
  geom_half_violin(
    data = filter(wtd_long, Scenario == "PR"),
    aes(
      x = Date,
      y = WTD,
      fill = Scenario,
      group = Date
    ),
    side = "l",
    trim = TRUE,
    scale = "width",
    alpha = 0.65,
    linewidth = 0.4
  ) +
  
  # CC = RIGHT HALF
  geom_half_violin(
    data = filter(wtd_long, Scenario == "CC"),
    aes(
      x = Date,
      y = WTD,
      fill = Scenario,
      group = Date
    ),
    side = "r",
    trim = TRUE,
    scale = "width",
    alpha = 0.65,
    linewidth = 0.4
  ) +
  
  
  
# ----------------------------------------------------------
# MEDIAN LINES
# ----------------------------------------------------------

  stat_summary(
    aes(
      group = Scenario,
      colour = paste(Scenario, "Median")
    ),
    fun = median,
    geom = "line",
    linewidth = 1.1
  ) +
  
  
  geom_hline(
      yintercept = 0,
      colour = "red",
      linetype = "dashed",
      linewidth = 0.5
  ) +
  
  geom_hline(
    yintercept = 20,
    colour = "blue",
    linetype = "dashed",
    linewidth = 0.5
  ) +  
  
#=================================================================================

# ----------------------------------------------------------
# FILL COLOURS
# ----------------------------------------------------------

scale_fill_manual(
  name = NULL,
  values = c(
    "PR" = "goldenrod",
    "CC" = "forestgreen"
  ),
  breaks = c("PR", "CC")
) +
  
  # ----------------------------------------------------------
# MEDIAN LINE COLOURS
# ----------------------------------------------------------

scale_colour_manual(
  name = NULL,
  values = c(
    "PR Median" = "goldenrod",
    "CC Median" = "forestgreen"
  ),
  breaks = c(
    "PR Median",
    "CC Median"
  )
) +
  
  # ----------------------------------------------------------
# REVERSED Y-AXIS
# ----------------------------------------------------------

scale_y_reverse(
  limits = c(200, -100),
  breaks = seq(-100, 200, 50),
  expand = expansion(
    mult = c(0.02, 0.02)
  )
) +
  
# ----------------------------------------------------------
# LABELS
# ----------------------------------------------------------

labs(
  title = "Seasonal WTD Distributions: PR vs CC",
  x = NULL,
  y = "Water Table Depth (cm)"
) +
  
# ----------------------------------------------------------
# LEGEND ORDER
# ----------------------------------------------------------

guides(
  fill = guide_legend(
    order = 1,
    nrow = 1
  ),
  colour = guide_legend(
    order = 2,
    nrow = 1
  )
) +
  
# ----------------------------------------------------------
# THEME
# ----------------------------------------------------------

theme_classic(
  base_size = 14
) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      size = 28
    ),
    
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 25
    ),
    
    axis.text.y = element_text(
      size = 28
    ),
    
    axis.title.y = element_text(
      size =28
    ),
    
    legend.position = "bottom",
    
    legend.title = element_text(
      size = 22
    ),
    
    legend.text = element_text(
      size = 28
    )
  )



print(p)


# Save the plot
ggsave(
  filename = "Quarterly_WTD_PR_vs_CC.png",
  plot = p,
  width = 14,
  height = 8,
  dpi = 300
)


wtd_statistics <- wtd_long %>%
  group_by(Date, Scenario) %>%
  summarise(
    Mean_WTD = mean(WTD, na.rm = TRUE),
    SD_WTD = sd(WTD, na.rm = TRUE),
    Median_WTD = median(WTD, na.rm = TRUE),
    N = sum(!is.na(WTD)),
    .groups = "drop"
  )


# ============================================================
# SAVE STATISTICS AS CSV
# ============================================================

write.csv(
  wtd_statistics,
  "WTD_statistics_PR_S2.csv",
  row.names = FALSE
)



















