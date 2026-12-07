#====================================
#Prepared by : EMMANUEL OPOKU-AGYEMANG, NOVERMBER 2026
#              University of Galway,
#              Galway, Ireland
#              e.opokuagyemang1@universityofgalway.ie



install.packages("tidyr")
install.packages("readxl")
install.packages("ggplot2")
install.packages("dplyr")

library(readxl)
library(tidyr)
library(ggplot2)
library(dplyr)


#--------------------------------------------------
# 1. Read shapefiles
#--------------------------------------------------
#Set the path to your working directory containing the files
setwd("C:/Users/22240237/OneDrive - National University of Ireland, Galway/Desktop/convert/DATA_ANALYSIS_SCENARIOS/EPA")

#-----------------------------------------------------------
# Read Excel file
#-----------------------------------------------------------

# Read Excel file
df <- read_excel("Flooded.xlsx")

# Convert to long format
df_long <- pivot_longer(
  df,
  cols = -Date,
  names_to = "Scenario",
  values_to = "Area"
)



#-----------------------------------------------------------
# Calculate summary statistics
#-----------------------------------------------------------

#-----------------------------------------------------------
# Summary statistics by scenario
#-----------------------------------------------------------

summary_stats <- df_long %>%
  group_by(Scenario) %>%
  summarise(
    N       = n(),
    Mean    = mean(Area, na.rm = TRUE),
    Median  = median(Area, na.rm = TRUE),
    SD      = sd(Area, na.rm = TRUE),
    Minimum = min(Area, na.rm = TRUE),
    Q1      = quantile(Area, 0.25, na.rm = TRUE),
    Q3      = quantile(Area, 0.75, na.rm = TRUE),
    Maximum = max(Area, na.rm = TRUE)
  )

# Display in R console
print(summary_stats)

#-----------------------------------------------------------
# Save summary statistics
#-----------------------------------------------------------

write.csv(
  summary_stats,
  "Summary_Statistics_flooded.csv",
  row.names = FALSE
)



# Order scenarios
df_long$Scenario <- factor(
  df_long$Scenario,
  levels = c("PR", "CC", "DB", "S1", "S2")
)


# Create boxplot
p <- ggplot(df_long,
            aes(x = Scenario,
                y = Area,
                fill = Scenario)) +
  
  geom_boxplot(
    width = 0.65,
    outlier.shape = NA,
    linewidth = 0.7,
    staplewidth = 0.5
  ) +
  
  # Mean value
  stat_summary(
    fun = mean,
    geom = "point",
    shape = 18,
    size = 3,
    colour = "red"
  ) +

  scale_fill_manual(values=c(
    PR="#1F4E79",
    CC="yellow",
    DB="#E67E22",
    S1 ="green",
    S2 ="#2E9AEF"
  )) +

   
  scale_y_continuous(
    limits = c(0,85),
    breaks = seq(0,85,20)
  ) +

  labs(
    title = "Flooded Area",
    subtitle = "Mean symbol superimposed\n Jan-24 - Jun-26",
    x = "Scenarios ",
    y = "Bog Area (%)"
  ) +


  theme_classic(base_size = 12) +
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 26
    ),
    
    
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 24,
      margin = margin(b = 10)
    ),
    
    axis.title.y = element_text(
      face = "bold",
      size = 27
    ),
    
    
    axis.title.x = element_text(
      face = "bold",
      size = 27
    ),
    
    
    axis.text = element_text(size = 24),
    
    legend.position = "none",
    
  
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.5
    )
  )

# Display plot
print(p)

# Save figure
ggsave(
  "Flooded1_Boxplot.png",
  plot = p,
  width = 10,
  height = 6,
  dpi = 600
)

