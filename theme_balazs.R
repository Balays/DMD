


theme_balazs <- function(base_size = 12, base_family = "") {
  
 # theme_bw(base_size = base_size, base_family = base_family) +
  
  theme_ipsum(base_size = base_size, base_family = base_family) +
  theme(
    #text         = element_text(size = 14),
    
    plot.title.position = "plot",
    plot.title = element_text(size = 18, face = "bold"),
    
    panel.grid.major = element_line(linewidth = 0.25),
    panel.grid.minor = element_blank(),
    
    axis.title   = element_text(size = 20, face = "bold"),
    #axis.title.x = element_text(size = 20),
    
    axis.text    = element_text(size = 16),
    
    legend.title    = element_text(face = "bold"),
    legend.position = "bottom",
    legend.text     = element_text(size = 12),
    
    strip.text.x       = element_text(size = 18, face = "bold"),
    strip.text.y       = element_text(size = 18, face = "italic"),
    strip.background = element_rect(linewidth = 0),
    
    plot.margin = margin(7, 7, 7, 7)
  )
}
