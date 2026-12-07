#====================================
#Prepared by : EMMANUEL OPOKU-AGYEMANG, NOVERMBER 2026
#              University of Galway,
#              Galway, Ireland
#              e.opokuagyemang1@universityofgalway.ie


install.packages("tidyr")
install.packages("readxl")
install.packages("dplyr")
install.packages("ggplot2")
installed.packages("patchwork")


library(readxl)
library(tidyr)
library(dplyr)
library(ggplot2)
library(patchwork)



#-----------------------------------------------------------
# Read data
#-----------------------------------------------------------

#Set the path to your working directory containing the files
setwd("C:/Users/22240237/OneDrive - National University of Ireland, Galway/Desktop/convert/DATA_ANALYSIS_SCENARIOS/RESULTS_ANALYSIS_FOR_JAN_24-JUN_26/FULL_SIM_YEAR/NEW_BOX_POLTS/NEW_BOX_PLOT_TIME_SERIES_10_10/DATA_TIME_SERIES")


df <- read_excel("Flooded.xlsx")


df$Date <- as.Date(df$Date)

#-----------------------------------------------------------
# Convert scenario columns to long format
#-----------------------------------------------------------

df_long <- df %>%
  pivot_longer(
    cols = PR:S2,
    names_to = "Scenario",
    values_to = "Area"
  )

df_long$Scenario <- factor(
  df_long$Scenario,
  levels = c("PR", "CC", "DB", "S1", "S2")
)
#-----------------------------------------------------------
# Rainfall panel
#-----------------------------------------------------------

p_rain <- ggplot(df,
                 aes(Date, NetRain)) +
  
  geom_col(
    fill = "skyblue",
    colour = "skyblue",
    width = 0.4
  ) +
  
  scale_y_reverse() +
  
  labs(
    y = "Net WB (mm)",
    x = NULL
  ) +
  
  theme_classic(base_size = 15) +
  
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    
    axis.title.y = element_text(face="bold"),
    
    panel.border = element_rect(
      colour="black",
      fill=NA,
      linewidth=1
    )
  )



season_lines <- as.Date(c(
  "2024-03-31",  # End of Winter
  "2024-06-30",  # End of Spring
  "2024-09-30",  # End of Summer
  "2025-03-31",  # End of Winter
  "2025-06-30",  # End of Spring
  "2025-09-30",  # End of Summer
  "2026-03-31",  # End of Winter
  "2026-06-30"   # End of Spring
))

season_labels <- data.frame(
  Date = as.Date(c(
   # "2024-02-15",  # Winter 2024
    "2024-08-15",  # Summer 2024
   # "2025-02-15",  # Winter 2025
    "2025-08-15",  # Summer 2025
  #  "2026-02-15",  # Winter 2026
    "2026-05-15"   # Spring 2026
  )),
  
  Season = c(
     "Summer",
     "Summer",
     "Spring"
  ),
  
  
  y = 85
)

p_area <- ggplot(df_long,
                 aes(Date,
                     Area,
                     colour=Scenario,
                     linetype=Scenario)) +
  
  geom_line(linewidth=0.65) +
  
  
  geom_text(
    data = season_labels,
    mapping = aes(x = Date, y = y, label = Season),
    inherit.aes = FALSE,
    fontface = "bold",
    colour = "black",
    size = 6
  ) +
 
  

  geom_vline(
    xintercept = season_lines,
    linetype = "dashed",
    colour = "grey60",
    linewidth = 0.6,
    alpha = 0.5
  ) +
  
  
  scale_x_date(
    date_breaks="6 month",
    date_labels="%d-%b-%y"
  ) +
  
   scale_y_continuous(
     limits=c(0,85),
     breaks=seq(0,85,20)
   ) +

  scale_colour_manual(values=c(
    PR="red",
    CC="black",
    DB="blue",
    S1="green",
    S2="goldenrod"
  )) +
  
  
  
  scale_linetype_manual(values=c(
    PR="solid",
    CC="solid",
    DB="solid",
    S1="solid",
    S2="solid"
  )) + 
  

  
  labs(
    title="Flooded area",
    y="Bog Area (%)",
    x=" "
  ) +
  
  theme_classic(base_size=15) +
  
  theme(
    plot.title=element_text(
      hjust=0.5,
      face="bold",
      size=20
    ),
    
    axis.title.y=element_text(face="bold"),
    
    axis.text.x=element_text(
      angle=45,
      hjust=1
    ),
    
    axis.text = element_text(size = 15),
    
    
    
    legend.position="bottom",
    
    legend.title=element_blank(),
    
    legend.text = element_text(size = 16),   # <- Increase BL, DB, S1, S2 font size
    
    panel.border=element_rect(
      colour="black",
      fill=NA,
      linewidth=1
    )
  )

#-----------------------------------------------------------
# Combine the two plots
#-----------------------------------------------------------

final_plot <- p_rain / p_area +
  plot_layout(
    heights = c(1,3)
  )

print(final_plot)

#-----------------------------------------------------------
# Save figure
#-----------------------------------------------------------

ggsave(
  "Flooded_with_NetRain1.png",
  final_plot,
  width=10,
  height=8,
  dpi=600
)

