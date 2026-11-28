library(dplyr)
library(corrplot)
library(ggplot2)
library(car)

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
# 6. PCA PANEL: DIAGNOSTICA, LOADINGS E GRAFICI DI SCELTA DELLE COMPONENTI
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

cat("\n=== PCA BETWEEN: AUTOVALORI E VARIANZA SPIEGATA (PC1-PC8) ===\n")
print(diag_b[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")], row.names = FALSE)

loadings_b <- as.data.frame(round(pca_between$rotation[, 1:4], 3)) %>%
  mutate(Variabile = rownames(.)) %>%
  arrange(desc(abs(PC1)))

cat("\n=== TOP LOADINGS PCA BETWEEN (PC1 - PC4) ===\n")
print(head(loadings_b[, c("Variabile", "PC1", "PC2", "PC3", "PC4")], 12), row.names = FALSE)

cat("\n=== PCA WITHIN: AUTOVALORI E VARIANZA SPIEGATA (PC1-PC8) ===\n")
print(diag_w[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")], row.names = FALSE)

loadings_w <- as.data.frame(round(pca_within$rotation[, 1:4], 3)) %>%
  mutate(Variabile = rownames(.)) %>%
  arrange(desc(abs(PC1)))

cat("\n=== TOP LOADINGS PCA WITHIN (PC1 - PC4) ===\n")
print(head(loadings_w[, c("Variabile", "PC1", "PC2", "PC3", "PC4")], 12), row.names = FALSE)

# Grafico A: Scree Plot e Criterio di Kaiser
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

# Grafico B: Varianza Spiegata Individuale e Cumulata (%)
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

# Grafico C: Mappa Strutturale PCA Between (29 Paesi)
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

# ==============================================================================
# 7. SCREENING DI MULTICOLLINEARITÀ (COPPIE CORRELATE E VIF PRE / POST SELEZIONE)
# ==============================================================================

estrai_coppie_alte <- function(mat_cor, tipo, soglia = 0.65) {
  idx <- which(abs(mat_cor) > soglia & upper.tri(mat_cor), arr.ind = TRUE)
  if (nrow(idx) == 0) return(NULL)
  data.frame(
    Dimensione = tipo,
    Var_1 = rownames(mat_cor)[idx[, 1]],
    Var_2 = colnames(mat_cor)[idx[, 2]],
    Correlazione = round(mat_cor[idx], 3)
  ) %>%
    arrange(desc(abs(Correlazione)))
}

coppie_w <- estrai_coppie_alte(cor_pearson_within[regressori, regressori], "Within", 0.65)
coppie_b <- estrai_coppie_alte(cor_pearson_between[regressori, regressori], "Between", 0.65)

cat("\n=== COPPIE DI REGRESSORI CON |r| > 0.65 (WITHIN) ===\n")
print(coppie_w, row.names = FALSE)

cat("\n=== COPPIE DI REGRESSORI CON |r| > 0.65 (BETWEEN) ===\n")
print(coppie_b, row.names = FALSE)

# 7A. VIF completi (22 regressori)
form_completa <- as.formula(paste(target, "~", paste(regressori, collapse = " + ")))
vif_pooled_pre <- vif(lm(form_completa, data = df))
vif_within_pre <- vif(lm(form_completa, data = df_within))

# 7B. VIF post-selezione (21 regressori: rimossa disocc_giovanile per r = 0.953 con disocc_femm)
regressori_sel <- setdiff(regressori, c("disocc_giovanile"))
form_sel <- as.formula(paste(target, "~", paste(regressori_sel, collapse = " + ")))
vif_pooled_post <- vif(lm(form_sel, data = df))
vif_within_post <- vif(lm(form_sel, data = df_within))

tabella_vif_confronto <- data.frame(
  Variabile       = regressori,
  VIF_Pooled_Pre  = round(vif_pooled_pre[regressori], 2),
  VIF_Within_Pre  = round(vif_within_pre[regressori], 2),
  VIF_Pooled_Post = round(vif_pooled_post[regressori], 2),
  VIF_Within_Post = round(vif_within_post[regressori], 2)
) %>%
  arrange(desc(VIF_Within_Pre))

cat("\n=== CONFRONTO VIF PRE (22 REG.) VS POST SELEZIONE (21 REG. - RIMOSSA disocc_giovanile) ===\n")
print(tabella_vif_confronto, row.names = FALSE)

library(knitr)

# Creazione cartelle di output per lo Script 2
dir_tab_02 <- file.path("10_images", "tables", "02_Esplorativa")
dir_gfx_02 <- file.path("10_images", "graphics", "02_Esplorativa")
dir.create(dir_tab_02, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gfx_02, recursive = TRUE, showWarnings = FALSE)

options(knitr.kable.NA = "-")

salva_tabella_tex_02 <- function(df, nome_file, caption, label, longtable = FALSE) {
  tab_tex <- knitr::kable(
    df,
    format = "latex",
    booktabs = TRUE,
    longtable = longtable,
    escape = TRUE,
    caption = caption,
    label = label
  )
  writeLines(as.character(tab_tex), file.path(dir_tab_02, nome_file))
}

# --- ESPORTAZIONE TABELLE (.tex) ---

salva_tabella_tex_02(
  df = tabella_4_metriche,
  nome_file = "tab_correlazioni_4_metriche.tex",
  caption = "Confronto delle quattro metriche di associazione lineare, per ranghi e relazionale verso tfr_tot",
  label = "correlazioni_4_metriche",
  longtable = FALSE
)

salva_tabella_tex_02(
  df = diag_b[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")],
  nome_file = "tab_pca_between_eig.tex",
  caption = "PCA Between (strutturale, N = 29): autovalori e varianza spiegata delle prime otto componenti",
  label = "pca_between_eig",
  longtable = FALSE
)

salva_tabella_tex_02(
  df = loadings_b[1:12, c("Variabile", "PC1", "PC2", "PC3", "PC4")],
  nome_file = "tab_pca_between_loadings.tex",
  caption = "PCA Between: principali loadings sulle prime quattro componenti principali",
  label = "pca_between_loadings",
  longtable = FALSE
)

salva_tabella_tex_02(
  df = diag_w[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")],
  nome_file = "tab_pca_within_eig.tex",
  caption = "PCA Within (dinamica intra-Paese, NT = 406): autovalori e varianza spiegata delle prime otto componenti",
  label = "pca_within_eig",
  longtable = FALSE
)

salva_tabella_tex_02(
  df = loadings_w[1:12, c("Variabile", "PC1", "PC2", "PC3", "PC4")],
  nome_file = "tab_pca_within_loadings.tex",
  caption = "PCA Within: principali loadings sulle prime quattro componenti principali",
  label = "pca_within_loadings",
  longtable = FALSE
)

coppie_alte_tot <- dplyr::bind_rows(coppie_w, coppie_b)
salva_tabella_tex_02(
  df = coppie_alte_tot,
  nome_file = "tab_coppie_correlate.tex",
  caption = "Coppie di regressori con correlazione superiore a 0.65 in valore assoluto (dimensione within e between)",
  label = "coppie_correlate",
  longtable = FALSE
)

salva_tabella_tex_02(
  df = tabella_vif_confronto,
  nome_file = "tab_vif_confronto.tex",
  caption = "Screening di multicollinearità: Variance Inflation Factor (VIF) pre e post esclusione di disocc_giovanile",
  label = "vif_confronto",
  longtable = FALSE
)

# --- ESPORTAZIONE GRAFICI (.png a 300 dpi) ---

salva_corrplot <- function(mat, nome_file, titolo, is_corr = TRUE, pal = palette_div, lim = c(-1, 1)) {
  png(file.path(dir_gfx_02, nome_file), width = 2800, height = 2600, res = 300)
  corrplot(
    mat,
    is.corr = is_corr,
    method = "color",
    type = "upper",
    col = pal,
    col.lim = lim,
    tl.col = "black",
    tl.cex = 0.70,
    tl.srt = 45,
    addCoef.col = "black",
    number.cex = 0.45,
    diag = FALSE,
    title = titolo,
    mar = c(0, 0, 2, 0)
  )
  dev.off()
}

salva_corrplot(
  cor_pearson_within[vars_ord, vars_ord],
  "matrice_pearson_within.png",
  "1. Matrice Pearson Within (tfr_tot + 22 Regressori)"
)

salva_corrplot(
  cor_pearson_between[vars_ord, vars_ord],
  "matrice_pearson_between.png",
  "2. Matrice Pearson Between (tfr_tot + 22 Regressori)"
)

salva_corrplot(
  cor_spearman_within[vars_ord, vars_ord],
  "matrice_spearman_within.png",
  "3. Matrice Spearman Within (tfr_tot + 22 Regressori)"
)

salva_corrplot(
  mat_grg_23[vars_ord, vars_ord],
  "matrice_grg_within.png",
  "4. Matrice Grey Relational Grade Within (tfr_tot + 22 Regressori)",
  is_corr = FALSE,
  pal = palette_seq,
  lim = c(0.55, 1)
)

p_scree <- ggplot(diag_pca %>% filter(Indice <= 12), aes(x = Indice, y = Autovalore)) +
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

ggsave(file.path(dir_gfx_02, "pca_scree_kaiser.png"), plot = p_scree, width = 11, height = 5.5, dpi = 300, bg = "white")

p_var_cum <- ggplot(diag_pca %>% filter(Indice <= 10), aes(x = Indice)) +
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

ggsave(file.path(dir_gfx_02, "pca_varianza_cumulata.png"), plot = p_var_cum, width = 11, height = 5.5, dpi = 300, bg = "white")

p_map_b <- ggplot(scores_b, aes(x = PC1, y = PC2, color = tfr_tot, label = geo)) +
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

ggsave(file.path(dir_gfx_02, "pca_mappa_between.png"), plot = p_map_b, width = 9, height = 6.5, dpi = 300, bg = "white")