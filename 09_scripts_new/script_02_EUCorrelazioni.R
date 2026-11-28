library(dplyr)
library(corrplot)
library(ggplot2)

# 1. Caricamento dataset pulito a 0 NA
df <- read.csv("panel_tesi_0NA_definitivo.csv")

target <- "tfr_tot"
escludi <- c("geo", "year", target, "tfr_1", "tfr_2", "quota_primo_figlio", "quota_secondo_figlio")
regressori <- setdiff(names(df), escludi)
tutte_vars <- c(target, regressori) # 23 variabili (1 target + 22 regressori)

# ==============================================================================
# 2. TRASFORMAZIONI PANEL (WITHIN E BETWEEN) E CORRELAZIONI LINEARI / RANGHI
# ==============================================================================

df_within <- df %>%
  group_by(geo) %>%
  mutate(across(all_of(tutte_vars), ~ .x - mean(.x))) %>%
  ungroup()

df_between <- df %>%
  group_by(geo) %>%
  summarise(across(all_of(tutte_vars), mean), .groups = "drop")

cor_pearson_within  <- cor(df_within[, tutte_vars], method = "pearson")
cor_pearson_between <- cor(df_between[, tutte_vars], method = "pearson")
cor_spearman_within <- cor(df_within[, tutte_vars], method = "spearman")

# ==============================================================================
# 3. GREY RELATIONAL ANALYSIS (DENG, ZETA = 0.5) COMPLETA (23 x 23)
# ==============================================================================

calcola_grg <- function(y, x, zeta = 0.5) {
  y_norm <- (y - min(y)) / (max(y) - min(y) + 1e-12)
  x_norm <- (x - min(x)) / (max(x) - min(x) + 1e-12)
  
  diff_dir <- abs(y_norm - x_norm)
  diff_inv <- abs(y_norm - (1 - x_norm))
  
  grg_dir <- mean((min(diff_dir) + zeta * max(diff_dir)) / (diff_dir + zeta * max(diff_dir)))
  grg_inv <- mean((min(diff_inv) + zeta * max(diff_inv)) / (diff_inv + zeta * max(diff_inv)))
  
  max(grg_dir, grg_inv)
}

p <- length(tutte_vars)
mat_grg_23 <- matrix(1, nrow = p, ncol = p, dimnames = list(tutte_vars, tutte_vars))

for (i in 1:(p - 1)) {
  for (j in (i + 1):p) {
    val_ij <- mean(sapply(unique(df$geo), function(paese) {
      sub_df <- df %>% filter(geo == paese)
      calcola_grg(sub_df[[tutte_vars[i]]], sub_df[[tutte_vars[j]]])
    }))
    mat_grg_23[i, j] <- val_ij
    mat_grg_23[j, i] <- val_ij
  }
}

# ==============================================================================
# 4. TABELLA SINTETICA DELLE QUATTRO METRICHE VERSO TFR_TOT
# ==============================================================================

tabella_4_metriche <- data.frame(
  Variabile       = regressori,
  Pearson_Within  = round(cor_pearson_within[regressori, target], 3),
  Pearson_Between = round(cor_pearson_between[regressori, target], 3),
  Spearman_Within = round(cor_spearman_within[regressori, target], 3),
  Grey_GRG_Within = round(mat_grg_23[regressori, target], 3)
) %>%
  arrange(desc(abs(Pearson_Within)))

cat("\n=== CONFRONTO 4 METRICHE DI CORRELAZIONE VERSO TFR_TOT ===\n")
print(tabella_4_metriche, row.names = FALSE)

# ==============================================================================
# 5. LE 4 MATRICI COLORATE COMPLETE (23 x 23: TFR_TOT IN TESTA + 22 REGRESSORI)
# ==============================================================================

palette_div <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(200)
palette_seq <- colorRampPalette(c("#F7FBFF", "#6BAED6", "#08306B"))(200)

ordine_reg <- corrMatOrder(cor_pearson_within[regressori, regressori], order = "hclust")
vars_ord <- c(target, regressori[ordine_reg])

# Matrice 1: Pearson Within (23x23)
corrplot(
  cor_pearson_within[vars_ord, vars_ord],
  method = "color",
  type = "upper",
  col = palette_div,
  col.lim = c(-1, 1),
  tl.col = "black",
  tl.cex = 0.70,
  tl.srt = 45,
  addCoef.col = "black",
  number.cex = 0.45,
  diag = FALSE,
  title = "1. Matrice Pearson Within (tfr_tot + 22 Regressori)",
  mar = c(0, 0, 2, 0)
)

# Matrice 2: Pearson Between (23x23)
corrplot(
  cor_pearson_between[vars_ord, vars_ord],
  method = "color",
  type = "upper",
  col = palette_div,
  col.lim = c(-1, 1),
  tl.col = "black",
  tl.cex = 0.70,
  tl.srt = 45,
  addCoef.col = "black",
  number.cex = 0.45,
  diag = FALSE,
  title = "2. Matrice Pearson Between (tfr_tot + 22 Regressori)",
  mar = c(0, 0, 2, 0)
)

# Matrice 3: Spearman Within (23x23)
corrplot(
  cor_spearman_within[vars_ord, vars_ord],
  method = "color",
  type = "upper",
  col = palette_div,
  col.lim = c(-1, 1),
  tl.col = "black",
  tl.cex = 0.70,
  tl.srt = 45,
  addCoef.col = "black",
  number.cex = 0.45,
  diag = FALSE,
  title = "3. Matrice Spearman Within (tfr_tot + 22 Regressori)",
  mar = c(0, 0, 2, 0)
)

# Matrice 4: Grey Relational Grade Within (23x23)
corrplot(
  mat_grg_23[vars_ord, vars_ord],
  is.corr = FALSE,
  method = "color",
  type = "upper",
  col = palette_seq,
  col.lim = c(0.55, 1),
  tl.col = "black",
  tl.cex = 0.70,
  tl.srt = 45,
  addCoef.col = "black",
  number.cex = 0.45,
  diag = FALSE,
  title = "4. Matrice Grey Relational Grade Within (tfr_tot + 22 Regressori)",
  mar = c(0, 0, 2, 0)
)

# ==============================================================================
# 6. PCA PANEL: STAMPA DIAGNOSTICA, LOADINGS E GRAFICI DI SCELTA DELLE COMPONENTI
# ==============================================================================

pca_between <- prcomp(df_between[, regressori], center = TRUE, scale. = TRUE)
pca_within  <- prcomp(df_within[, regressori], center = TRUE, scale. = TRUE)

estrai_diagnostica_pca <- function(pca_obj, tipo_label) {
  eig <- pca_obj$sdev^2
  var_pct <- eig / sum(eig) * 100
  cum_pct <- cumsum(var_pct)
  data.frame(
    Tipo = tipo_label,
    PC = factor(paste0("PC", seq_along(eig)), levels = paste0("PC", seq_along(eig))),
    Indice = seq_along(eig),
    Autovalore = round(eig, 3),
    Varianza_Pct = round(var_pct, 2),
    Cumulata_Pct = round(cum_pct, 2),
    Kaiser = ifelse(eig > 1, "Autovalore > 1 (Kaiser)", "Autovalore <= 1")
  )
}

diag_b <- estrai_diagnostica_pca(pca_between, "PCA Between (Strutturale, N = 29)")
diag_w <- estrai_diagnostica_pca(pca_within,  "PCA Within (Dinamica Intra-Paese, NT = 406)")
diag_pca <- rbind(diag_b, diag_w)

# --- STAMPA RISULTATI PCA BETWEEN A CONSOLE ---
cat("\n=== PCA BETWEEN: AUTOVALORI E VARIANZA SPIEGATA (PC1-PC8) ===\n")
print(diag_b[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")], row.names = FALSE)

loadings_b <- as.data.frame(round(pca_between$rotation[, 1:4], 3)) %>%
  mutate(Variabile = rownames(.)) %>%
  arrange(desc(abs(PC1)))

cat("\n=== TOP LOADINGS PCA BETWEEN (PC1 - PC4) ===\n")
print(head(loadings_b[, c("Variabile", "PC1", "PC2", "PC3", "PC4")], 12), row.names = FALSE)

# --- STAMPA RISULTATI PCA WITHIN A CONSOLE ---
cat("\n=== PCA WITHIN: AUTOVALORI E VARIANZA SPIEGATA (PC1-PC8) ===\n")
print(diag_w[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")], row.names = FALSE)

loadings_w <- as.data.frame(round(pca_within$rotation[, 1:4], 3)) %>%
  mutate(Variabile = rownames(.)) %>%
  arrange(desc(abs(PC1)))

cat("\n=== TOP LOADINGS PCA WITHIN (PC1 - PC4) ===\n")
print(head(loadings_w[, c("Variabile", "PC1", "PC2", "PC3", "PC4")], 12), row.names = FALSE)

# --- GRAFICO A: SCREE PLOT E CRITERIO DI KAISER ---
print(
  ggplot(diag_pca %>% filter(Indice <= 12), aes(x = Indice, y = Autovalore)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "#B2182B", linewidth = 0.8) +
    geom_line(color = "#2166AC", linewidth = 0.9) +
    geom_point(aes(color = Kaiser), size = 3.2) +
    geom_text(aes(label = round(Autovalore, 2)), vjust = -0.8, size = 2.9) +
    scale_color_manual(values = c("Autovalore > 1 (Kaiser)" = "#B2182B", "Autovalore <= 1" = "#636363")) +
    scale_x_continuous(breaks = 1:12) +
    facet_wrap(~ Tipo, scales = "free_y") +
    labs(
      title = "Scree Plot e Criterio di Kaiser per la Scelta delle Componenti Principali",
      subtitle = "Linea rossa tratteggiata: soglia di Kaiser (Autovalore = 1, pari al 4.55% di varianza per variabile)",
      x = "Componente Principale (PC1 - PC12)",
      y = "Autovalore (Lambda)",
      color = "Criterio di selezione"
    ) +
    theme_minimal() +
    theme(legend.position = "bottom")
)

# --- GRAFICO B: VARIANZA SPIEGATA INDIVIDUALE E CUMULATA (%) ---
print(
  ggplot(diag_pca %>% filter(Indice <= 10), aes(x = Indice)) +
    geom_col(aes(y = Varianza_Pct), fill = "#6BAED6", alpha = 0.85, width = 0.65) +
    geom_line(aes(y = Cumulata_Pct), color = "#08306B", linewidth = 1) +
    geom_point(aes(y = Cumulata_Pct), color = "#08306B", size = 2.6) +
    geom_hline(yintercept = 60, linetype = "dotted", color = "#B2182B", linewidth = 0.8) +
    geom_text(aes(y = Cumulata_Pct, label = paste0(round(Cumulata_Pct, 1), "%")),
              vjust = -0.7, size = 2.8, color = "#08306B", fontface = "bold") +
    scale_x_continuous(breaks = 1:10) +
    scale_y_continuous(limits = c(0, 105)) +
    facet_wrap(~ Tipo) +
    labs(
      title = "Quota di Varianza Spiegata Individuale e Cumulata (%)",
      subtitle = "Barre: varianza singola componente | Linea: varianza cumulata | Linea rossa: soglia 60%",
      x = "Numero di Componenti Principali",
      y = "Varianza Spiegata (%)"
    ) +
    theme_minimal()
)

# --- GRAFICO C: MAPPA STRUTTURALE PCA BETWEEN (29 PAESI) ---
var_exp_b <- round(summary(pca_between)$importance[2, 1:5] * 100, 1)

scores_b <- as.data.frame(pca_between$x[, 1:2]) %>%
  mutate(geo = df_between$geo, tfr_tot = df_between$tfr_tot)

print(
  ggplot(scores_b, aes(x = PC1, y = PC2, color = tfr_tot, label = geo)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
    geom_point(size = 3.5) +
    geom_text(vjust = -0.7, size = 3.3, fontface = "bold", show.legend = FALSE) +
    scale_color_gradient(low = "#2166AC", high = "#B2182B", name = "TFR Medio") +
    labs(
      title = "PCA Between (2010-2023): Posizionamento Strutturale dei 29 Paesi",
      subtitle = paste0("PC1 (", var_exp_b[1], "% var.) vs PC2 (", var_exp_b[2], "% var.)"),
      x = paste0("PC1 (", var_exp_b[1], "%)"),
      y = paste0("PC2 (", var_exp_b[2], "%)")
    ) +
    theme_minimal()
)