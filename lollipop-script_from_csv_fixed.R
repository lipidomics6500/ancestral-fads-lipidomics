library(tidyverse)
library(patchwork)
library(svglite)

# =========================
# 1) Rutas
# =========================
output_dir <- "G://Mi unidad//Articulos compartidos en proceso//4. FADS_ski_2026//lolipop-label left"

# =========================
# 2) Leer CSV directamente
# =========================
combined_csv <- read_csv(
  "lolipop_ALL_TT_vs_GG.csv",
  show_col_types = FALSE
)

# =========================
# 3) Parámetros
# =========================
COMPARISON  <- "TT_vs_GG"
LIPID_CLASSES <- c("DG", "PC", "PE", "PI", "PS", "PG")

SIZE_7PT <- 7 / 2.845
SIZE_6PT <- 6 / 2.845
SIZE_5PT <- 5 / 2.845

# =========================
# 4) Niveles y colores de FA
# =========================
FA_LEVELS <- c(
  "14:0", "16:0", "16:1",
  "18:0", "18:1", "18:2", "18:3",
  "20:0", "20:1", "20:2", "20:3", "20:4", "20:5",
  "22:0", "22:1", "22:4", "22:5", "22:6",
  "Other"
)

FA_COLORS <- c(
  "14:0"  = "#8B0000",
  "16:0"  = "#D55E00",
  "16:1"  = "#E69F00",
  "18:0"  = "#7F7F00",
  "18:1"  = "#4D9221",
  "18:2"  = "#008000",
  "18:3"  = "#00A65A",
  "20:0"  = "#666666",   # gris medio
  "20:1"  = "#009E73",
  "20:2"  = "#00BFC4",
  "20:3"  = "#56B4E9",
  "20:4"  = "#0072B2",
  "20:5"  = "#0000CD",
  "22:0"  = "#999999",
  "22:1"  = "#6A3D9A",
  "22:4"  = "#984EA3",
  "22:5"  = "#CC79A7",
  "22:6"  = "#FF1493",
  "Other" = "#000000"
)

# =========================
# 5) CORRECCIÓN CLAVE: limpiar FA_class del CSV
#    El CSV trae "20:04", "20:00", etc. → hay que eliminar ceros de relleno
# =========================
fix_fa_class <- function(x) {
  # Convierte "20:04" → "20:4", "18:00" → "18:0", etc.
  # Patrón: dígitos : dígitos con posibles ceros a la izquierda
  str_replace(x, "^(\\d+):0*(\\d+)$", "\\1:\\2")
}

combined_csv <- combined_csv %>%
  mutate(
    FA_class = fix_fa_class(FA_class),
    FA_class = factor(FA_class, levels = FA_LEVELS)
  )

# Verificar que todos los FA_class están cubiertos
cat("FA_class únicos después de corrección:\n")
print(levels(droplevels(combined_csv$FA_class)))

# =========================
# 6) Preparar plot_data
# =========================
plot_data <- combined_csv %>%
  filter(Class %in% LIPID_CLASSES) %>%
  mutate(
    sig = ifelse(pvalue < 0.05, "p < 0.05", "p \u2265 0.05"),
    sig = factor(sig, levels = c("p < 0.05", "p \u2265 0.05"))
  ) %>%
  group_by(Class) %>%
  arrange(log2FC, .by_group = TRUE) %>%
  mutate(
    Lipid_plot = factor(Lipid_label, levels = unique(Lipid_label))
  ) %>%
  ungroup()

# El CSV ya contiene la selección final de especies — se usa tal cual, sin re-filtrar.

# =========================
# 8) Función para cada lollipop
#    Ajuste anti-empalme: expand en el eje Y y tamaño de texto adaptativo
# =========================
make_lollipop_panel <- function(dat, panel_title, show_legend = FALSE) {

  label_size <- SIZE_5PT

  ggplot(dat, aes(x = log2FC, y = Lipid_plot, color = FA_class)) +

    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "black",
      linewidth = 0.3
    ) +

    geom_segment(
      aes(x = 0, xend = log2FC, yend = Lipid_plot, alpha = sig),
      linewidth = 0.45
    ) +

    geom_point(
      aes(shape = sig, alpha = sig),
      size = 1.35,
      stroke = 0.3
    ) +

    geom_text(
      aes(
        x     = -1.12,
        label = Lipid_label
      ),
      color  = "black",
      hjust  = 0,
      size   = label_size,
      family = "sans"
    ) +

    scale_color_manual(
      values = FA_COLORS,
      limits = FA_LEVELS,
      drop   = FALSE,
      name   = "Fatty acid"
    ) +

    scale_shape_manual(
      values = c("p < 0.05" = 19, "p \u2265 0.05" = 21),
      name   = "Significance"
    ) +

    scale_alpha_manual(
      values = c("p < 0.05" = 1, "p \u2265 0.05" = 0.45),
      name   = "Significance"
    ) +

    scale_x_continuous(
      limits = c(-1.15, 0.9),
      breaks = c(-0.5, 0, 0.5)
    ) +

    # expand en Y para dar aire entre el primer/último label y el borde
    scale_y_discrete(
      expand = expansion(add = c(0.8, 0.8))
    ) +

    coord_cartesian(clip = "off") +

    labs(
      title = panel_title,
      x     = "log2FC",
      y     = NULL
    ) +

    theme_classic(base_size = 7, base_family = "sans") +
    theme(
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y  = element_blank(),

      axis.text.x  = element_text(size = 5, color = "black"),
      axis.title.x = element_text(size = 6, face = "bold", color = "black"),
      axis.ticks.x = element_line(linewidth = 0.25, color = "black"),
      axis.line.x  = element_line(linewidth = 0.25, color = "black"),

      plot.title = element_text(size = 7, face = "bold", color = "black"),

      legend.position  = ifelse(show_legend, "right", "none"),
      legend.title     = element_text(size = 6, face = "bold", color = "black"),
      legend.text      = element_text(size = 5, color = "black"),
      legend.key.size  = unit(2.5, "mm"),
      legend.spacing.y = unit(0.5, "mm"),

      plot.margin = margin(t = 8, r = 8, b = 8, l = 46, unit = "pt")
    )
}

# =========================
# 9) Crear paneles
# =========================
p_DG <- make_lollipop_panel(filter(plot_data, Class == "DG"), "A. DG")
p_PC <- make_lollipop_panel(filter(plot_data, Class == "PC"), "B. PC")
p_PE <- make_lollipop_panel(filter(plot_data, Class == "PE"), "C. PE", show_legend = TRUE)
p_PI <- make_lollipop_panel(filter(plot_data, Class == "PI"), "D. PI")
p_PS <- make_lollipop_panel(filter(plot_data, Class == "PS"), "E. PS")
p_PG <- make_lollipop_panel(filter(plot_data, Class == "PG"), "F. PG")

# =========================
# 10) Multipanel
# =========================
fig4 <- (p_DG | p_PC | p_PE) /
  (p_PI | p_PS | p_PG) +
  plot_layout(widths = c(1, 1, 1), heights = c(1, 1)) +
  plot_annotation(
    title = "FADS genotype-associated remodeling of DG and phospholipid fatty-acyl esterification",
    theme = theme(
      plot.title = element_text(
        size   = 7,
        face   = "bold",
        family = "sans",
        color  = "black"
      )
    )
  )

# =========================
# 11) Ver en RStudio
# =========================
print(fig4)

# =========================
# 12) Exportar
# =========================
ggsave(
  filename = file.path(output_dir, "Figure4_FADS_lollipop_multipanel_final.pdf"),
  plot     = fig4,
  width    = 180,
  height   = 150,
  units    = "mm",
  bg       = "white",
  device   = cairo_pdf
)

ggsave(
  filename = file.path(output_dir, "Figure4_FADS_lollipop_multipanel_final.svg"),
  plot     = fig4,
  width    = 180,
  height   = 150,
  units    = "mm",
  bg       = "white",
  device   = svglite
)

ggsave(
  filename = file.path(output_dir, "Figure4_FADS_lollipop_multipanel_final_preview.png"),
  plot     = fig4,
  width    = 180,
  height   = 150,
  units    = "mm",
  dpi      = 600,
  bg       = "white"
)
