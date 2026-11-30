# ==============================================================================
# SCRIPT 2: ANALISI ESPLORATIVA MULTIMETRICA, PCA (BETWEEN/WITHIN) E VIF
# Input:  panel_tesi_0NA_definitivo.csv (N = 29 Paesi, 2010-2023, NT = 406)
# Output: Stampe diagnostiche complete su console R e grafici nel pannello Plots
#         7 tabelle LaTeX in 10_images/tables/02_Esplorativa/
#         7 grafici PNG in 10_images/graphics/02_Esplorativa/
# ==============================================================================

rm(list = ls())
if (length(dev.list()) > 0) graphics.off()

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(knitr)
})

set.seed(123)

# ------------------------------------------------------------------------------
# 1. CARICAMENTO DATASET E DEFINIZIONE DEI REGRESSORI
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat("1. CARICAMENTO DATASET PANEL E VERIFICA INTEGRITÀ\n")
cat("==============================================================================\n")

df <- read.csv("panel_tesi_0NA_definitivo.csv", stringsAsFactors = FALSE) %>%
  arrange(geo, year) %>%
  as.data.frame()

escludi_vars <- c(
  "geo", "year", "tfr_tot",
  "quota_primo_figlio", "quota_secondo_figlio", "tfr_1", "tfr_2"
)

regressori_22 <- setdiff(names(df), escludi_vars)
vars_23 <- c("tfr_tot", regressori_22)

stopifnot(
  nrow(df) == 406,
  length(unique(df$geo)) == 29,
  length(regressori_22) == 22,
  sum(is.na(df[, vars_23])) == 0
)

cat(sprintf("Osservazioni totali (NT): %d | Paesi (N): %d | Anni (T): %d\n",
            nrow(df), length(unique(df$geo)), length(unique(df$year))))
cat(sprintf("Variabile dipendente: tfr_tot | Regressori candidati: %d | NA residui: %d\n\n",
            length(regressori_22), sum(is.na(df[, vars_23]))))

# ------------------------------------------------------------------------------
# 2. DECOMPOSIZIONE BETWEEN E WITHIN
# ------------------------------------------------------------------------------
df_between <- df %>%
  group_by(geo) %>%
  summarise(across(all_of(vars_23), mean), .groups = "drop") %>%
  arrange(geo) %>%
  as.data.frame()

df_within <- df %>%
  group_by(geo) %>%
  mutate(across(all_of(vars_23), ~ .x - mean(.x))) %>%
  ungroup() %>%
  as.data.frame()

# ------------------------------------------------------------------------------
# 3. ANALISI DELLE CORRELAZIONI MULTIMETRICHE (PEARSON, SPEARMAN, GRG DENG)
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat("2. CORRELAZIONI MULTIMETRICHE RISPETTO A tfr_tot (ORDINATE PER |PEARSON W|)\n")
cat("==============================================================================\n")

cor_pearson_within  <- cor(df_within[, vars_23], method = "pearson")
cor_pearson_between <- cor(df_between[, vars_23], method = "pearson")
cor_spearman_within <- cor(df_within[, vars_23], method = "spearman")

calcola_matrice_grg <- function(mat_dati, zeta = 0.5) {
  p <- ncol(mat_dati)
  nomi <- colnames(mat_dati)
  
  mat_norm <- apply(mat_dati, 2, function(x) {
    rng <- max(x) - min(x)
    if (rng == 0) rep(0, length(x)) else (x - min(x)) / rng
  })
  
  mat_grg <- matrix(1, nrow = p, ncol = p, dimnames = list(nomi, nomi))
  
  for (i in 1:(p - 1)) {
    for (j in (i + 1):p) {
      delta <- abs(mat_norm[, i] - mat_norm[, j])
      d_min <- min(delta)
      d_max <- max(delta)
      xi <- (d_min + zeta * d_max) / (delta + zeta * d_max)
      val_grg <- mean(xi)
      mat_grg[i, j] <- val_grg
      mat_grg[j, i] <- val_grg
    }
  }
  return(mat_grg)
}

mat_grg_23 <- calcola_matrice_grg(as.matrix(df_within[, vars_23]), zeta = 0.5)

tabella_4_metriche <- data.frame(
  Variabile       = regressori_22,
  Pearson_Within  = round(cor_pearson_within["tfr_tot", regressori_22], 3),
  Pearson_Between = round(cor_pearson_between["tfr_tot", regressori_22], 3),
  Spearman_Within = round(cor_spearman_within["tfr_tot", regressori_22], 3),
  Grey_GRG_Within = round(mat_grg_23["tfr_tot", regressori_22], 3),
  row.names       = NULL
) %>%
  arrange(desc(abs(Pearson_Within)))

print(tabella_4_metriche, row.names = FALSE)
cat("\n")

dist_within <- as.dist(1 - cor_pearson_within[regressori_22, regressori_22])
hc_within   <- hclust(dist_within, method = "complete")
vars_ord    <- c("tfr_tot", regressori_22[hc_within$order])

# ------------------------------------------------------------------------------
# 4. ANALISI DELLE COMPONENTI PRINCIPALI (PCA BETWEEN E PCA WITHIN)
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat("3. ANALISI DELLE COMPONENTI PRINCIPALI (PCA BETWEEN E PCA WITHIN)\n")
cat("==============================================================================\n")

# 4.1 PCA Between
pca_b <- prcomp(df_between[, regressori_22], center = TRUE, scale. = TRUE)

if (pca_b$rotation["sovraffollamento_abitativo", 1] < 0) {
  pca_b$rotation[, 1] <- -pca_b$rotation[, 1]
  pca_b$x[, 1]        <- -pca_b$x[, 1]
}
if (pca_b$rotation["disocc_giovanile", 2] < 0) {
  pca_b$rotation[, 2] <- -pca_b$rotation[, 2]
  pca_b$x[, 2]        <- -pca_b$x[, 2]
}

eig_b     <- pca_b$sdev^2
var_exp_b <- round(100 * eig_b / sum(eig_b), 1)

diag_b <- data.frame(
  Tipo         = "PCA Between (Strutturale, N = 29)",
  Indice       = seq_along(eig_b),
  PC           = paste0("PC", seq_along(eig_b)),
  Autovalore   = round(eig_b, 3),
  Varianza_Pct = round(100 * eig_b / sum(eig_b), 2),
  Cumulata_Pct = round(cumsum(100 * eig_b / sum(eig_b)), 2),
  Kaiser       = ifelse(eig_b > 1, "Autovalore > 1 (Kaiser)", "Autovalore <= 1"),
  row.names    = NULL
)

loadings_b <- as.data.frame(round(pca_b$rotation[, 1:4], 3))
loadings_b$Variabile <- rownames(loadings_b)
loadings_b <- loadings_b %>%
  select(Variabile, PC1, PC2, PC3, PC4) %>%
  arrange(desc(abs(PC1)))
rownames(loadings_b) <- NULL

scores_b <- data.frame(
  geo     = df_between$geo,
  tfr_tot = df_between$tfr_tot,
  PC1     = pca_b$x[, 1],
  PC2     = pca_b$x[, 2]
)

cat("--- PCA BETWEEN: Autovalori e Varianza Spiegata (Prime 8 PC) ---\n")
print(diag_b[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")], row.names = FALSE)
cat("\n--- PCA BETWEEN: Principali Loadings (Top 12 per |PC1|) ---\n")
print(loadings_b[1:12, ], row.names = FALSE)
cat("\n")

# 4.2 PCA Within
pca_w <- prcomp(df_within[, regressori_22], center = TRUE, scale. = TRUE)

if (pca_w$rotation["eta_primo_figlio", 1] < 0) {
  pca_w$rotation[, 1] <- -pca_w$rotation[, 1]
  pca_w$x[, 1]        <- -pca_w$x[, 1]
}
if (pca_w$rotation["gender_pay_gap", 2] < 0) {
  pca_w$rotation[, 2] <- -pca_w$rotation[, 2]
  pca_w$x[, 2]        <- -pca_w$x[, 2]
}

eig_w <- pca_w$sdev^2

diag_w <- data.frame(
  Tipo         = "PCA Within (Dinamica Intra-Paese, NT = 406)",
  Indice       = seq_along(eig_w),
  PC           = paste0("PC", seq_along(eig_w)),
  Autovalore   = round(eig_w, 3),
  Varianza_Pct = round(100 * eig_w / sum(eig_w), 2),
  Cumulata_Pct = round(cumsum(100 * eig_w / sum(eig_w)), 2),
  Kaiser       = ifelse(eig_w > 1, "Autovalore > 1 (Kaiser)", "Autovalore <= 1"),
  row.names    = NULL
)

loadings_w <- as.data.frame(round(pca_w$rotation[, 1:4], 3))
loadings_w$Variabile <- rownames(loadings_w)
loadings_w <- loadings_w %>%
  select(Variabile, PC1, PC2, PC3, PC4) %>%
  arrange(desc(abs(PC1)))
rownames(loadings_w) <- NULL

cat("--- PCA WITHIN: Autovalori e Varianza Spiegata (Prime 8 PC) ---\n")
print(diag_w[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")], row.names = FALSE)
cat("\n--- PCA WITHIN: Principali Loadings (Top 12 per |PC1|) ---\n")
print(loadings_w[1:12, ], row.names = FALSE)
cat("\n")

diag_pca <- bind_rows(diag_b, diag_w) %>%
  mutate(Tipo = factor(
    Tipo,
    levels = c(
      "PCA Between (Strutturale, N = 29)",
      "PCA Within (Dinamica Intra-Paese, NT = 406)"
    )
  ))

# ------------------------------------------------------------------------------
# 5. SCREENING DI MULTICOLLINEARITÀ (COPPIE |r| > 0.65 E VIF PRE/POST)
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat("4. SCREENING DI MULTICOLLINEARITÀ (COPPIE |r| > 0.65 E VIF PRE/POST)\n")
cat("==============================================================================\n")

estrai_coppie_alte <- function(mat_cor, nome_dim, soglia = 0.65) {
  idx <- which(upper.tri(mat_cor, diag = FALSE), arr.ind = TRUE)
  res <- data.frame(
    Dimensione   = nome_dim,
    `Var 1`      = rownames(mat_cor)[idx[, 1]],
    `Var 2`      = colnames(mat_cor)[idx[, 2]],
    Correlazione = round(mat_cor[idx], 3),
    check.names  = FALSE
  )
  res %>%
    filter(abs(Correlazione) > soglia) %>%
    arrange(desc(abs(Correlazione)))
}

coppie_w <- estrai_coppie_alte(cor_pearson_within[regressori_22, regressori_22], "Within", 0.65)
coppie_b <- estrai_coppie_alte(cor_pearson_between[regressori_22, regressori_22], "Between", 0.65)
coppie_alte_tot <- bind_rows(coppie_w, coppie_b)

cat("--- Coppie di regressori con |r| > 0.65 ---\n")
print(coppie_alte_tot, row.names = FALSE)
cat("\n")

calcola_vif_mat <- function(mat_x) {
  r_mat <- cor(mat_x)
  diag(solve(r_mat))
}

regressori_21 <- setdiff(regressori_22, "disocc_giovanile")

vif_pool_pre  <- calcola_vif_mat(df[, regressori_22])
vif_win_pre   <- calcola_vif_mat(df_within[, regressori_22])
vif_pool_post <- calcola_vif_mat(df[, regressori_21])
vif_win_post  <- calcola_vif_mat(df_within[, regressori_21])

tabella_vif_confronto <- data.frame(
  Variabile       = regressori_22,
  VIF_Pooled_Pre  = round(vif_pool_pre[regressori_22], 2),
  VIF_Within_Pre  = round(vif_win_pre[regressori_22], 2),
  VIF_Pooled_Post = round(vif_pool_post[regressori_22], 2),
  VIF_Within_Post = round(vif_win_post[regressori_22], 2),
  row.names       = NULL
) %>%
  arrange(desc(VIF_Within_Pre))

cat("--- Confronto VIF Pooled e Within (Pre vs Post esclusione disocc_giovanile) ---\n")
print(tabella_vif_confronto, row.names = FALSE)
cat("\n")

# ------------------------------------------------------------------------------
# 6. ESPORTAZIONE TABELLE (.tex) E GRAFICI (.png + RSTUDIO PLOTS)
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat("5. ESPORTAZIONE TABELLE (.tex) E GRAFICI (.png)\n")
cat("==============================================================================\n")

dir_tab_02 <- file.path("10_images", "tables", "02_Esplorativa")
dir_gfx_02 <- file.path("10_images", "graphics", "02_Esplorativa")
dir.create(dir_tab_02, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gfx_02, recursive = TRUE, showWarnings = FALSE)

options(knitr.kable.NA = "-")

salva_tabella_tex_02 <- function(df_tab, nome_file, caption, label, longtable = FALSE) {
  rownames(df_tab) <- NULL
  tab_tex <- knitr::kable(
    df_tab,
    format    = "latex",
    booktabs  = TRUE,
    longtable = longtable,
    row.names = FALSE,
    escape    = TRUE,
    caption   = caption,
    label     = label
  )
  writeLines(as.character(tab_tex), file.path(dir_tab_02, nome_file))
}

# --- 6.1 Tabelle LaTeX (row.names = FALSE per evitare colonne duplicate) ---
tab_4m_export <- tabella_4_metriche %>%
  rename(
    `Pearson W`  = Pearson_Within,
    `Pearson B`  = Pearson_Between,
    `Spearman W` = Spearman_Within,
    `GRG W`      = Grey_GRG_Within
  )

salva_tabella_tex_02(
  df_tab    = tab_4m_export,
  nome_file = "tab_correlazioni_4_metriche.tex",
  caption   = "Confronto delle quattro metriche di associazione lineare, per ranghi e relazionale verso \\texttt{tfr\\_tot}",
  label     = "correlazioni_4_metriche"
)

salva_tabella_tex_02(
  df_tab    = diag_b[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")] %>%
    rename(`Var. (%)` = Varianza_Pct, `Cum. (%)` = Cumulata_Pct),
  nome_file = "tab_pca_between_eig.tex",
  caption   = "PCA Between (strutturale, $N = 29$): autovalori e varianza spiegata delle prime otto componenti",
  label     = "pca_between_eig"
)

salva_tabella_tex_02(
  df_tab    = loadings_b[1:12, c("Variabile", "PC1", "PC2", "PC3", "PC4")],
  nome_file = "tab_pca_between_loadings.tex",
  caption   = "PCA Between: principali loadings sulle prime quattro componenti principali",
  label     = "pca_between_loadings"
)

salva_tabella_tex_02(
  df_tab    = diag_w[1:8, c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")] %>%
    rename(`Var. (%)` = Varianza_Pct, `Cum. (%)` = Cumulata_Pct),
  nome_file = "tab_pca_within_eig.tex",
  caption   = "PCA Within (dinamica intra-Paese, $NT = 406$): autovalori e varianza spiegata delle prime otto componenti",
  label     = "pca_within_eig"
)

salva_tabella_tex_02(
  df_tab    = loadings_w[1:12, c("Variabile", "PC1", "PC2", "PC3", "PC4")],
  nome_file = "tab_pca_within_loadings.tex",
  caption   = "PCA Within: principali loadings sulle prime quattro componenti principali",
  label     = "pca_within_loadings"
)

salva_tabella_tex_02(
  df_tab    = coppie_alte_tot,
  nome_file = "tab_coppie_correlate.tex",
  caption   = "Coppie di regressori con correlazione superiore a $0{,}65$ in valore assoluto (dimensione \\textit{within} e \\textit{between})",
  label     = "coppie_correlate"
)

tab_vif_export <- tabella_vif_confronto %>%
  rename(
    `VIF Pool Pre`  = VIF_Pooled_Pre,
    `VIF Win Pre`   = VIF_Within_Pre,
    `VIF Pool Post` = VIF_Pooled_Post,
    `VIF Win Post`  = VIF_Within_Post
  )

salva_tabella_tex_02(
  df_tab    = tab_vif_export,
  nome_file = "tab_vif_confronto.tex",
  caption   = "Screening di multicollinearità: Variance Inflation Factor (VIF) pre e post esclusione di \\texttt{disocc\\_giovanile}",
  label     = "vif_confronto"
)

# --- 6.2 Grafici PNG ottimizzati per A4 verticale + visualizzazione in Plots ---
salva_matrice_gg <- function(mat, nome_file, is_corr = TRUE, lim = c(-1, 1), legend_title = "Correlazione") {
  n <- nrow(mat)
  nomi <- rownames(mat)
  idx <- which(upper.tri(mat, diag = FALSE), arr.ind = TRUE)
  
  df_plot <- data.frame(
    riga    = factor(nomi[idx[, 1]], levels = rev(nomi[-n])),
    colonna = factor(nomi[idx[, 2]], levels = nomi[-1]),
    val     = mat[idx]
  )
  
  if (is_corr) {
    df_plot$testo_col <- ifelse(abs(df_plot$val) > 0.62, "white", "black")
    scala_fill <- scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
      midpoint = 0, limits = lim, name = legend_title
    )
  } else {
    soglia_scura <- lim[1] + 0.65 * (lim[2] - lim[1])
    df_plot$testo_col <- ifelse(df_plot$val > soglia_scura, "white", "black")
    scala_fill <- scale_fill_gradientn(
      colours = c("#F7FBFF", "#6BAED6", "#08306B"),
      limits = lim, name = legend_title
    )
  }
  
  p <- ggplot(df_plot, aes(x = colonna, y = riga, fill = val)) +
    geom_tile(color = "white", linewidth = 0.35) +
    geom_text(aes(label = sprintf("%.2f", val), color = testo_col), size = 2.25) +
    scale_color_identity() +
    scala_fill +
    scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 9.5) +
    theme(
      panel.grid        = element_blank(),
      axis.text.x.top   = element_text(angle = 45, hjust = 0, vjust = 0, color = "black", size = 7.6),
      axis.text.y       = element_text(color = "black", size = 7.6),
      legend.position   = "bottom",
      legend.key.width  = unit(1.6, "cm"),
      legend.key.height = unit(0.32, "cm"),
      legend.title      = element_text(size = 8.5, face = "bold"),
      legend.text       = element_text(size = 8),
      plot.margin       = margin(t = 4, r = 18, b = 4, l = 4, unit = "pt")
    )
  
  print(p)
  ggsave(file.path(dir_gfx_02, nome_file), plot = p, width = 7.3, height = 6.4, dpi = 300, bg = "white")
}

salva_matrice_gg(
  cor_pearson_within[vars_ord, vars_ord],
  "matrice_pearson_within.png",
  legend_title = "Pearson Within"
)

salva_matrice_gg(
  cor_pearson_between[vars_ord, vars_ord],
  "matrice_pearson_between.png",
  legend_title = "Pearson Between"
)

salva_matrice_gg(
  cor_spearman_within[vars_ord, vars_ord],
  "matrice_spearman_within.png",
  legend_title = "Spearman Within"
)

salva_matrice_gg(
  mat_grg_23[vars_ord, vars_ord],
  "matrice_grg_within.png",
  is_corr = FALSE,
  lim = c(0.55, 1),
  legend_title = "Grey Relational Grade (GRG)"
)

p_scree <- ggplot(diag_pca %>% filter(Indice <= 12), aes(x = Indice, y = Autovalore)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#B2182B", linewidth = 0.8) +
  geom_line(color = "#2166AC", linewidth = 0.9) +
  geom_point(aes(color = Kaiser), size = 3.0) +
  geom_text(aes(label = round(Autovalore, 2)), vjust = -0.8, size = 3.3) +
  scale_color_manual(values = c("Autovalore > 1 (Kaiser)" = "#B2182B", "Autovalore <= 1" = "#636363")) +
  scale_x_continuous(breaks = 1:12) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.18))) +
  facet_wrap(~ Tipo, ncol = 1, scales = "free_y") +
  labs(
    x = "Componente Principale (PC1 - PC12)",
    y = "Autovalore (Lambda)",
    color = "Criterio di selezione"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "bottom")

print(p_scree)
ggsave(file.path(dir_gfx_02, "pca_scree_kaiser.png"), plot = p_scree, width = 6.2, height = 6.6, dpi = 300, bg = "white")

p_var_cum <- ggplot(diag_pca %>% filter(Indice <= 10), aes(x = Indice)) +
  geom_col(aes(y = Varianza_Pct), fill = "#6BAED6", alpha = 0.85, width = 0.62) +
  geom_line(aes(y = Cumulata_Pct), color = "#08306B", linewidth = 1) +
  geom_point(aes(y = Cumulata_Pct), color = "#08306B", size = 2.6) +
  geom_hline(yintercept = 60, linetype = "dotted", color = "#B2182B", linewidth = 0.8) +
  geom_text(aes(y = Cumulata_Pct, label = paste0(round(Cumulata_Pct, 1), "%")),
            vjust = -0.7, size = 3.2, color = "#08306B", fontface = "bold") +
  scale_x_continuous(breaks = 1:10) +
  scale_y_continuous(limits = c(0, 112)) +
  facet_wrap(~ Tipo, ncol = 1) +
  labs(
    x = "Numero di Componenti Principali",
    y = "Varianza Spiegata (%)"
  ) +
  theme_minimal(base_size = 11)

print(p_var_cum)
ggsave(file.path(dir_gfx_02, "pca_varianza_cumulata.png"), plot = p_var_cum, width = 6.2, height = 6.6, dpi = 300, bg = "white")

p_map_b <- ggplot(scores_b, aes(x = PC1, y = PC2, color = tfr_tot, label = geo)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70") +
  geom_point(size = 3.5) +
  geom_text(vjust = -0.7, size = 3.8, fontface = "bold", show.legend = FALSE) +
  scale_color_gradient(low = "#2166AC", high = "#B2182B", name = "TFR Medio") +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.14))) +
  labs(
    x = paste0("PC1 (", var_exp_b[1], "% var.)"),
    y = paste0("PC2 (", var_exp_b[2], "% var.)")
  ) +
  theme_minimal(base_size = 11)

print(p_map_b)
ggsave(file.path(dir_gfx_02, "pca_mappa_between.png"), plot = p_map_b, width = 6.2, height = 4.6, dpi = 300, bg = "white")

cat("Esportazione completata:\n")
cat(" - Tabelle .tex salvate in:", normalizePath(dir_tab_02), "\n")
cat(" - Grafici .png salvati in:", normalizePath(dir_gfx_02), "\n")