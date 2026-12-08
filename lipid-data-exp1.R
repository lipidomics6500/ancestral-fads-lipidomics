library(tidyverse)
library(openxlsx)
library(readxl)

# =========================================================
# 1) Leer archivo Excel y guardar orden original
# =========================================================
input_file <- "concentration_m1_m2_data.xlsx"

df <- read_excel(input_file, sheet = 1) %>%
  mutate(.row_order = row_number())

# =========================================================
# 2) Detectar columnas metadata automáticamente
# =========================================================
meta_candidates <- c("Number", "ExpNum", "ExpName",
                     "GroupNum", "GroupName",
                     "SampleID", "SampleNorm", "NormType")

meta_cols <- meta_candidates[meta_candidates %in% colnames(df)]
cat("Columnas metadata detectadas:", paste(meta_cols, collapse = ", "), "\n")

meta_with_order <- c(meta_cols, ".row_order")
lipid_cols <- setdiff(colnames(df), c(meta_cols, ".row_order"))
cat("Columnas de lípidos:", length(lipid_cols), "\n")

# =========================================================
# 3) Función para limpiar números
# =========================================================
clean_numeric <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x <- stringr::str_replace_all(x, ",", ".")
  x[x %in% c("", "NA", "ND", "NaN", "NULL", "null")] <- NA
  suppressWarnings(as.numeric(x))
}

# =========================================================
# 4) Convertir lípidos a numéricos
# =========================================================
df2 <- df %>%
  mutate(across(all_of(lipid_cols), clean_numeric))

# =========================================================
# 5) Funciones auxiliares
# =========================================================
get_class_name <- function(lipid) {
  stringr::str_extract(stringr::str_trim(lipid), "^[A-Za-z0-9]+")
}

# Devuelve una lista de filas: cada fila = c(col_key, fa_value)
# col_key es el nombre de columna en FattyAcid Norm: "CE (18:1)", "Cer d18:1 (24:1)", etc.
get_fa_rows <- function(lipid) {
  lipid <- stringr::str_trim(lipid)
  
  # ---- Esfingolípidos con notación d: Cer, HexCER, LacCER, SM ----
  # Formato: "Cer d18:1/24:1" -> clave = "Cer d18:1 (24:1)"
  m_sph <- stringr::str_match(lipid,
                              "^(Cer|HexCER|LacCER|SM)\\s+(d\\d+:\\d+)/(\\d+:\\d+)")
  if (!is.na(m_sph[1,1])) {
    cls      <- m_sph[1,2]
    subclass <- m_sph[1,3]
    fa       <- m_sph[1,4]
    return(list(c(paste0(cls, " ", subclass, " (", fa, ")"), fa)))
  }
  
  # ---- TG con notación -FA: "TG 52:2-FA16:0" -> clave = "TG (16:0)" ----
  m_tg <- stringr::str_match(lipid, "^(TG)\\s+\\d+:\\d+-FA(\\d+:\\d+)")
  if (!is.na(m_tg[1,1])) {
    cls <- m_tg[1,2]
    fa  <- m_tg[1,3]
    return(list(c(paste0(cls, " (", fa, ")"), fa)))
  }
  
  # ---- PE O- y PE P- (plasmalógenos): "PE O-16:0/18:1" -> clave = "PE (18:1)" ----
  m_pep <- stringr::str_match(lipid,
                              "^(PE)\\s+[OP]-\\d+:\\d+/(\\d+:\\d+)")
  if (!is.na(m_pep[1,1])) {
    cls <- m_pep[1,2]
    fa  <- m_pep[1,3]
    return(list(c(paste0(cls, " (", fa, ")"), fa)))
  }
  
  # ---- Diacil con _ (DG, PC, PE, PG, PI, PS, PA, etc.) ----
  # "DG 14:0_16:0" -> dos FAs: "DG (14:0)" y "DG (16:0)"
  if (stringr::str_detect(lipid, "_")) {
    cls <- stringr::str_extract(lipid, "^[A-Za-z0-9]+")
    fas <- stringr::str_extract_all(lipid, "\\d+:\\d+")[[1]]
    if (length(fas) >= 2) {
      return(lapply(fas, function(fa) c(paste0(cls, " (", fa, ")"), fa)))
    }
  }
  
  # ---- PA y similares con una sola notación total (PA 34:1) ----
  # Estos tienen solo un número compuesto; se pasan tal cual como FA
  # (no se descomponen, se mantienen como "PA (34:1)")
  cls  <- stringr::str_extract(lipid, "^[A-Za-z0-9]+")
  fas  <- stringr::str_extract_all(lipid, "\\d+:\\d+")[[1]]
  if (length(fas) == 1) {
    return(list(c(paste0(cls, " (", fas, ")"), fas)))
  }
  
  return(list())  # sin FA identificable
}

# =========================================================
# Función robusta para composición %
# =========================================================
make_composition <- function(data, meta_cols_used) {
  value_cols <- setdiff(colnames(data), c(meta_cols_used, ".row_order"))
  out  <- data
  mat  <- as.matrix(out[, value_cols, drop = FALSE])
  storage.mode(mat) <- "numeric"
  mat[!is.finite(mat)] <- NA_real_
  totals    <- rowSums(mat, na.rm = TRUE)
  comp_mat  <- sweep(mat, 1, totals, "/") * 100
  comp_mat[totals == 0, ] <- NA_real_
  comp_mat[!is.finite(comp_mat)] <- NA_real_
  out[, value_cols] <- comp_mat
  out
}

order_df_cols <- function(data, meta_cols_used) {
  other_cols <- setdiff(colnames(data), meta_cols_used)
  data %>% select(any_of(meta_cols_used), sort(other_cols))
}

# =========================================================
# 6) Species Norm
# =========================================================
species_norm <- df2 %>%
  select(any_of(meta_with_order), all_of(lipid_cols)) %>%
  arrange(.row_order)

species_norm_export <- species_norm %>%
  select(-.row_order) %>%
  order_df_cols(meta_cols)

# =========================================================
# 7) Formato largo base
# =========================================================
long_df <- df2 %>%
  select(any_of(meta_with_order), all_of(lipid_cols)) %>%
  pivot_longer(
    cols      = all_of(lipid_cols),
    names_to  = "Lipid",
    values_to = "Value"
  ) %>%
  mutate(
    Value = clean_numeric(Value),
    Class = purrr::map_chr(Lipid, get_class_name)
  )

# =========================================================
# 8) Class Norm
# =========================================================
class_norm <- long_df %>%
  group_by(across(all_of(meta_with_order)), Class) %>%
  summarise(Value = sum(Value, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Class, values_from = Value) %>%
  arrange(.row_order)

class_norm_export <- class_norm %>%
  select(-.row_order) %>%
  order_df_cols(meta_cols)

# =========================================================
# 9) FattyAcid Norm
#    Columnas = "Clase (FA)" con sumatoria por muestra
# =========================================================

# Expandir cada lípido en sus pares (col_key, value)
fa_long <- long_df %>%
  filter(!is.na(Value)) %>%
  mutate(fa_rows = purrr::map(Lipid, get_fa_rows)) %>%
  filter(purrr::map_int(fa_rows, length) > 0) %>%
  unnest(fa_rows) %>%
  mutate(
    FA_col = purrr::map_chr(fa_rows, 1)   # nombre de columna "Clase (FA)"
  ) %>%
  select(-fa_rows, -Lipid, -Class)

fattyacid_norm <- fa_long %>%
  group_by(across(all_of(meta_with_order)), FA_col) %>%
  summarise(Value = sum(Value, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = FA_col, values_from = Value) %>%
  arrange(.row_order)

fattyacid_norm_export <- fattyacid_norm %>%
  select(-.row_order) %>%
  order_df_cols(meta_cols)

# =========================================================
# 10) Species Composit
# =========================================================
species_composit_export <- make_composition(species_norm, meta_with_order) %>%
  arrange(.row_order) %>%
  select(-.row_order) %>%
  order_df_cols(meta_cols)

# =========================================================
# 11) Class Composit
# =========================================================
class_composit_export <- make_composition(class_norm, meta_with_order) %>%
  arrange(.row_order) %>%
  select(-.row_order) %>%
  order_df_cols(meta_cols)

# =========================================================
# 12) FattyAcid Composit
# =========================================================
fattyacid_composit_export <- make_composition(fattyacid_norm, meta_with_order) %>%
  arrange(.row_order) %>%
  select(-.row_order) %>%
  order_df_cols(meta_cols)

# =========================================================
# 13) Exportar a Excel
# =========================================================
output_file <- "lipidomics_results.xlsx"

wb <- createWorkbook()

sheets <- list(
  "Species_Norm"       = species_norm_export,
  "Species_Composit"   = species_composit_export,
  "Class_Norm"         = class_norm_export,
  "Class_Composit"     = class_composit_export,
  "FattyAcid_Norm"     = fattyacid_norm_export,
  "FattyAcid_Composit" = fattyacid_composit_export
)

for (sheet_name in names(sheets)) {
  addWorksheet(wb, sheet_name)
  writeData(wb, sheet_name, sheets[[sheet_name]])
}

saveWorkbook(wb, output_file, overwrite = TRUE)
message("✔ Archivo guardado: ", output_file)
