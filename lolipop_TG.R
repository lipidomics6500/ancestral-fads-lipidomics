library(tidyverse)
library(ggrepel)
library(svglite)

# =========================
# 1) Leer archivo
# =========================
df <- read_csv("2-output/stat_results_logfc_0.5.csv", show_col_types = FALSE)
colnames(df)[1] <- "Lipid"

# =========================
# 2) Comparación
# =========================
COMPARISON <- "TT_vs_GG"

log2fc_col <- paste0("log2FC_", COMPARISON)
pvalue_col <- paste0("pvalue_", COMPARISON)
groups     <- str_split(COMPARISON, "_vs_")[[1]]
g_right    <- groups[1]
g_left     <- groups[2]

# =========================
# 3) Filtrar TG
# =========================
tg <- df %>%
  filter(Class == "TG") %>%
  select(Lipid,
         log2FC = all_of(log2fc_col),
         pvalue = all_of(pvalue_col)) %>%
  filter(is.finite(log2FC), !is.na(pvalue))

# =========================
# 4) Clasificar por ácido graso
# =========================
tg <- tg %>%
  mutate(
    FA_class = case_when(
      str_detect(Lipid, "FA12:0") ~ "12:0",
      str_detect(Lipid, "FA14:0") ~ "14:0",
      str_detect(Lipid, "FA14:1") ~ "14:1",
      str_detect(Lipid, "FA16:0") ~ "16:0",
      str_detect(Lipid, "FA16:1") ~ "16:1",
      str_detect(Lipid, "FA18:0") ~ "18:0",
      str_detect(Lipid, "FA18:1") ~ "18:1",
      str_detect(Lipid, "FA18:2") ~ "18:2",
      str_detect(Lipid, "FA18:3") ~ "18:3",
      str_detect(Lipid, "FA20:3") ~ "20:3",
      str_detect(Lipid, "FA20:4") ~ "20:4",
      str_detect(Lipid, "FA20:5") ~ "20:5",
      str_detect(Lipid, "FA22:1") ~ "22:1",
      str_detect(Lipid, "FA22:6") ~ "22:6",
      TRUE                        ~ "Other"
    )
  )

# =========================
# 5) Significativos
# =========================
tg_sig <- tg %>%
  filter(pvalue < 0.05) %>%
  mutate(score = -log10(pvalue) * abs(log2FC))

cat("✓ TG significativos (p < 0.05):", nrow(tg_sig), "\n")

# =========================
# 6) Top 40
# =========================
tg_top40 <- bind_rows(
  tg %>%
    filter(log2FC < 0) %>%
    mutate(score = -log10(pvalue) * abs(log2FC)) %>%
    slice_max(score, n = 20),
  tg_sig %>%
    filter(log2FC > 0) %>%
    slice_max(score, n = 20)
) %>%
  distinct(Lipid, .keep_all = TRUE) %>%
  arrange(log2FC) %>%
  mutate(
    Lipid = factor(Lipid, levels = Lipid),
    sig   = ifelse(pvalue < 0.05, "p < 0.05", "p \u2265 0.05")
  )

cat("✓ Lipidos en el plot:", nrow(tg_top40), "\n")

# =========================
# 7) Parámetros Nature
# =========================
FONT_FAMILY <- "sans"
BASE_SIZE   <- 7
REPEL_SIZE  <- 5 * 0.352778   # 5pt → mm
ANNOT_SIZE  <- 6 * 0.352778   # 6pt → mm

# =========================
# 8) Lollipop plot
# =========================
p <- ggplot(tg_top40, aes(x = log2FC, y = Lipid, color = FA_class)) +
  
  geom_vline(
    xintercept = 0,
    linetype = "dashed", color = "grey40", linewidth = 0.3
  ) +
  
  geom_segment(
    aes(x = 0, xend = log2FC, yend = Lipid, alpha = sig),
    linewidth = 0.5
  ) +
  
  geom_point(aes(shape = sig, alpha = sig), size = 1.8) +
  
  scale_shape_manual(
    values = c("p < 0.05" = 19, "p \u2265 0.05" = 21),
    name   = "Significance"
  ) +
  
  scale_alpha_manual(
    values = c("p < 0.05" = 1.0, "p \u2265 0.05" = 0.4),
    name   = "Significance"
  ) +
  
  geom_text_repel(
    data          = tg_top40 %>% filter(log2FC > 0),
    aes(label     = Lipid),
    size          = REPEL_SIZE,
    family        = FONT_FAMILY,
    direction     = "y",
    hjust         = 0,
    nudge_x       = 0.06,
    xlim          = c(0, NA),
    box.padding   = 0.3,
    point.padding = 0.2,
    segment.color = "grey60",
    segment.size  = 0.2,
    min.segment.length = 0,
    max.overlaps  = Inf,
    show.legend   = FALSE
  ) +
  
  geom_text_repel(
    data          = tg_top40 %>% filter(log2FC < 0),
    aes(label     = Lipid),
    size          = REPEL_SIZE,
    family        = FONT_FAMILY,
    direction     = "y",
    hjust         = 1,
    nudge_x       = -0.06,
    xlim          = c(NA, 0),
    box.padding   = 0.3,
    point.padding = 0.2,
    segment.color = "grey60",
    segment.size  = 0.2,
    min.segment.length = 0,
    max.overlaps  = Inf,
    show.legend   = FALSE
  ) +
  
  annotate(
    "text",
    x = -Inf, y = Inf,
    label    = g_left,
    hjust = -0.05, vjust = 1.5,
    fontface = "italic",
    size     = ANNOT_SIZE,
    family   = FONT_FAMILY,
    color    = "grey30"
  ) +
  
  annotate(
    "text",
    x = Inf, y = Inf,
    label    = g_right,
    hjust = 1.05, vjust = 1.5,
    fontface = "italic",
    size     = ANNOT_SIZE,
    family   = FONT_FAMILY,
    color    = "grey30"
  ) +
  
  labs(
    title = NULL,
    x     = "log2FC",
    y     = NULL,
    color = "Fatty acid"
  ) +
  
  theme_classic(base_size = BASE_SIZE, base_family = FONT_FAMILY) +
  theme(
    axis.text.y      = element_blank(),
    axis.ticks.y     = element_blank(),
    axis.line.y      = element_blank(),
    axis.title.x     = element_text(size = 7, face = "bold", family = FONT_FAMILY),
    axis.text.x      = element_text(size = 6, family = FONT_FAMILY),
    axis.line.x      = element_line(linewidth = 0.3),
    axis.ticks.x     = element_line(linewidth = 0.3),
    legend.position  = "right",
    legend.title     = element_text(size = 6, face = "bold", family = FONT_FAMILY),
    legend.text      = element_text(size = 5, family = FONT_FAMILY),
    legend.key.size  = unit(0.25, "cm"),
    plot.title       = element_blank(),
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(t = 3, r = 25, b = 4, l = 25, unit = "mm")
  )

# =========================
# 9) Guardar — Nature single column
# =========================
W_mm <- 180
H_mm <- 120   # alto generoso para las etiquetas del lollipop

fname <- paste0("3-figures_final/lolipop_TG_", COMPARISON)

ggsave(
  paste0(fname, ".pdf"),
  plot   = p,
  device = cairo_pdf,
  width  = W_mm,
  height = H_mm,
  units  = "mm",
  bg     = "white"
)
cat("✓ PDF guardado\n")

ggsave(
  paste0(fname, ".svg"),
  plot   = p,
  device = svglite::svglite,
  width  = W_mm,
  height = H_mm,
  units  = "mm",
  fix_text_size = FALSE,
)
cat("✓ SVG guardado\n")
