#### Function to plot a dh map with red/blue colors -----------------------------------------------

func_plot_demdiff <- function(demdiff_r,
                              outlines_v = NULL,
                              title_str = NULL,
                              colorscale_lim = 10,
                              xlim = ext(demdiff_r)[1:2],
                              ylim = ext(demdiff_r)[3:4],
                              theme_base_size = 11) {
  
  # Generate polygon to white-mask the outside of the glacier.
  bg_v <- vect(ext(demdiff_r), crs = crs(demdiff_r)) - outlines_v
  
  theme_map_massbal <- theme_void(base_size = theme_base_size) +
    theme(legend.position = "bottom",
          legend.key.width = unit(3, "cm"),
          legend.key.height = unit(0.25, "cm"),
          legend.box.margin = margin(0,0,5,0),
          legend.box.background = element_rect(fill = "white", color = "white"),
          legend.title = element_text(vjust = 1, face = "bold", size = 16),
          legend.text = element_text(face = "bold", size = 12),
          plot.margin = margin(0,0,0,0, unit = "pt"),
          plot.background = element_rect(fill = "white", color = "white"))
  
  # Prepare color scale, inspired by DMBSim.
  palette_RdBu_ext <- c("#33000F", RColorBrewer::brewer.pal(11, "RdBu")[c(1:4,6,8:11)], "#011830")
  colorscale_breaks <- seq(-colorscale_lim, colorscale_lim, length.out = length(palette_RdBu_ext))
  
  # This computes one extra element of the color palette, to support values above and below the max/min.
  max_dz <- abs(2*colorscale_breaks[1] - colorscale_breaks[2])
  
  df_plot <- as.data.frame(demdiff_r, xy=T)
  names(df_plot) <- c("x", "y", "dz")
  pl <- ggplot(df_plot) +
    geom_raster(aes(x = x, y = y, fill = dz)) +
    scale_fill_stepsn(colors = palette_RdBu_ext,
                      limits = max_dz*c(-1,1),
                      breaks = colorscale_breaks,
                      oob = scales::oob_squish,
                      name = "dh [m]") +
    {if (!is.null(outlines_v)) geom_spatvector(data = outlines_v, color = "black", fill = NA)} +
    {if (!is.null(outlines_v)) geom_spatvector(data = bg_v, color = NA, fill = "#FFFFFFB0")} +
    {if (!is.null(title_str)) ggtitle(label = title_str)} +
    coord_sf(datum = sf::st_crs(32642),
             xlim = xlim,
             ylim = ylim,
             expand = FALSE) +
    scale_x_continuous(name = bquote("UTM X [10"^3*" m]"),
                       labels = function(x) {as.character(x/1e3)}) +
    scale_y_continuous(name = bquote("UTM Y [10"^3*" m]"),
                       labels = function(x) {as.character(x/1e3)}) +
    theme_bw(base_size = theme_base_size) +
    theme_map_massbal +
    theme(plot.title = element_text(hjust = 0.5))
  return(pl)
}
