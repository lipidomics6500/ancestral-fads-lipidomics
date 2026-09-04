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
COMPARISON   <- "TT_vs_GG"
log2fc_col   <- paste0("log2FC_",       COMPARISON)
pvalue_col   <- paste0("pvalue_",       COMPARISON)
neglog10_col <- paste0("neglog10padj_", COMPARISON)

res <- df %>%
  filter(Class == "TG") %>%
  select(Lipid, Class,
         log2FC    = all_of(log2fc_col),
         pvalue    = all_of(pvalue_col),
         neglog10p = all_of(neglog10_col)) %>%
  filter(is.finite(log2FC), is.finite(neglog10p))

# =========================
# 3) Clasificar por insaturación
# =========================
res <- res %>%
  mutate(
    total_db = str_match(Lipid, "TG\\s*(\\d+):(\\d+)")[, 3] %>% as.numeric(),
    unsat_group = case_when(
      total_db == 0                   ~ "0",
      total_db == 1                   ~ "1",
      total_db >= 2  & total_db <= 3  ~ "2-3",
      total_db >= 4  & total_db <= 5  ~ "4-5",
      total_db >= 6  & total_db <= 7  ~ "6-7",
      total_db >= 8  & total_db <= 9  ~ "8-9",
      total_db >= 10 & total_db <= 12 ~ "10-12",
      TRUE                            ~ "Other"
    ),
    unsat_group = factor(
      unsat_group,
      levels = c("0", "1", "2-3", "4-5", "6-7", "8-9", "10-12", "Other")
    )
  )

# =========================
# 4) Etiquetas top 15 por lado
# =========================
top_left <- res %>%
  filter(log2FC < 0, neglog10p > 1) %>%
  arrange(log2FC, desc(neglog10p)) %>%
  slice_head(n = 15)

top_right <- res %>%
  filter(log2FC > 0, neglog10p > 1) %>%
  arrange(desc(log2FC), desc(neglog10p)) %>%
  slice_head(n = 15)

labels_df <- bind_rows(top_left, top_right) %>%
  distinct(Lipid, .keep_all = TRUE)

res <- res %>%
  mutate(label = ifelse(Lipid %in% labels_df$Lipid, Lipid, ""))

# =========================
# 5) Parámetros Nature
# =========================
FONT_FAMILY   <- "sans"          # Arial en Windows con cairo
BASE_SIZE     <- 7               # Nature: 5-7 pt
REPEL_SIZE    <- 5 * 0.352778    # 5pt → mm para geom_text_repel
ANNOT_SIZE    <- 6 * 0.352778    # 6pt → mm para annotate

groups      <- str_split(COMPARISON, "_vs_")[[1]]
g_right     <- groups[1]
g_left      <- groups[2]
label_left  <- paste("Higher in", g_left)
label_right <- paste("Higher in", g_right)

# =========================
# 6) Volcano plot
# =========================
p <- ggplot(res, aes(x = log2FC, y = neglog10p)) +
  
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed", color = "grey45", linewidth = 0.3
  ) +
  
  geom_vline(
    xintercept = c(-0.5, 0.5),
    linetype = "dashed", color = "grey45", linewidth = 0.3
  ) +
  
  geom_point(
    aes(fill = unsat_group),
    shape = 21, color = "black",
    stroke = 0.15, size = 1.5, alpha = 0.65
  ) +
  
  geom_text_repel(
    data          = res %>% filter(label != ""),
    aes(label     = label),
    size          = REPEL_SIZE,
    family        = FONT_FAMILY,
    max.overlaps  = Inf,
    box.padding   = 0.35,
    point.padding = 0.22,
    segment.color = "grey50",
    segment.size  = 0.2,
    min.segment.length = 0,
    seed = 123
  ) +
  
  annotate(
    "text", x = -Inf, y = Inf,
    label    = label_left,
    hjust = -0.1, vjust = 1.5,
    fontface = "italic",
    size     = ANNOT_SIZE,
    family   = FONT_FAMILY
  ) +
  
  annotate(
    "text", x = Inf, y = Inf,
    label    = label_right,
    hjust = 1.1, vjust = 1.5,
    fontface = "italic",
    size     = ANNOT_SIZE,
    family   = FONT_FAMILY
  ) +
  
  scale_fill_manual(
    values = c(
      "0"     = "#E41A1C",
      "1"     = "#FF7F00",
      "2-3"   = "#FDBF6F",
      "4-5"   = "#B2DF8A",
      "6-7"   = "#33A02C",
      "8-9"   = "#1F78B4",
      "10-12" = "#6A3D9A",
      "Other" = "grey80"
    ),
    name = "Total double bonds"
  ) +
  
  coord_cartesian(xlim = c(-2, 2), ylim = c(0, 4.5)) +
  
  labs(
    title = NULL,
    x     = "log2FC",
    y     = expression(-log[10](italic(p)~"-value"))
  ) +
  
  theme_classic(base_size = BASE_SIZE, base_family = FONT_FAMILY) +
  theme(
    axis.title       = element_text(size = 7,  family = FONT_FAMILY, face = "bold"),
    axis.text        = element_text(size = 6,  family = FONT_FAMILY),
    axis.line        = element_line(linewidth = 0.3),
    axis.ticks       = element_line(linewidth = 0.3),
    legend.title     = element_text(size = 6,  family = FONT_FAMILY, face = "bold"),
    legend.text      = element_text(size = 5,  family = FONT_FAMILY),
    legend.key.size  = unit(0.25, "cm"),
    legend.position  = "right",
    plot.title       = element_blank(),        # ← elimina espacio del título
    plot.background  = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin      = margin(t = 2, r = 4, b = 4, l = 4, unit = "mm")
  )

# =========================
# 7) Guardar — Nature single column (89mm)
# =========================
W_mm <- 89    # single column
H_mm <- 80    # ajusta si las etiquetas quedan cortadas

fname <- paste0("3-figures/Volcano_TG_", COMPARISON, "_dbgroups")

# PDF vectorial (cairo embebe Arial/sans correctamente)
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

# SVG con texto editable (para Inkscape)
ggsave(
  paste0(fname, ".svg"),
  plot   = p,
  device = svglite::svglite,
  width  = W_mm,
  height = H_mm,
  units  = "mm",
  fix_text_size = FALSE
)
cat("✓ SVG guardado\n")

# =========================
# 8) Exportar TG significativos
# =========================
sig_tg <- res %>%
  filter(pvalue < 0.05, abs(log2FC) > 0.5) %>%
  arrange(desc(abs(log2FC))) %>%
  select(Lipid, Class, unsat_group, log2FC, pvalue, neglog10p)

write_csv(sig_tg, paste0("2-output/sig_TG_", COMPARISON, ".csv"))
cat("✓ CSV exportado:", nrow(sig_tg), "TG significativos\n")
