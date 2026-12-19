# ==============================================================================
# SCRIPT 2: ANALISI ESPLORATIVA MULTIMETRICA, PCA (BETWEEN/WITHIN) E VIF
# Input:  01_data/panel_tesi_0NA_definitivo.csv (output di 01_DataDownload.R)
# Output: Stampe diagnostiche complete su console R e grafici nel pannello Plots
#         8 tabelle LaTeX in 03_outputs/tables/02_Esplorativa/
#         7 grafici PDF vettoriali in 03_outputs/graphics/02_Esplorativa/
#         Lista regressori validati in 01_data/regressori_esplorativa.rds
# Dipendenze opzionali: ggrepel (raccomandato per la mappa PCA Between)
# ==============================================================================

rm(list = ls())
if (length(dev.list()) > 0) graphics.off()

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(knitr)
})

has_ggrepel <- requireNamespace("ggrepel", quietly = TRUE)
if (!has_ggrepel) {
  warning("Pacchetto 'ggrepel' non installato: nella mappa PCA Between le etichette potrebbero sovrapporsi. Esegui install.packages('ggrepel').")
}

set.seed(123)

# --- Parametri configurabili ---
path_input   <- file.path("01_data", "panel_tesi_0NA_definitivo.csv")
path_reg_out <- file.path("01_data", "regressori_esplorativa.rds")
dir_tab_02   <- file.path("03_outputs", "tables", "02_Esplorativa")
dir_gfx_02   <- file.path("03_outputs", "graphics", "02_Esplorativa")

soglia_cor_alta <- 0.65
soglia_asse_pca <- 0.25

# Aggiornare questo vettore solo DOPO aver ispezionato i nuovi VIF post-01_DataDownload.R
vars_escluse_init <- c("disocc_giovanile")

# ------------------------------------------------------------------------------
# 1. CARICAMENTO DATASET, VERIFICA INTEGRITÀ E CONTROLLO VARIABILI CRITICHE
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat("1. CARICAMENTO DATASET PANEL E VERIFICA INTEGRITÀ\n")
cat("==============================================================================\n")

if (!file.exists(path_input)) {
  stop("File non trovato: ", path_input, ". Eseguire prima 01_DataDownload.R.")
}

df <- read.csv(path_input, stringsAsFactors = FALSE) %>%
  dplyr::arrange(geo, year) %>%
  as.data.frame()

id_vars     <- c("geo", "year")
target_sec  <- c("quota_primo_figlio", "quota_secondo_figlio", "tfr_1", "tfr_2")
escludi_reg <- c(id_vars, "tfr_tot", target_sec)

regressori <- setdiff(names(df), escludi_reg)
vars_all   <- c("tfr_tot", regressori)

n_geo <- length(unique(df$geo))
n_yr  <- length(unique(df$year))

if (n_geo != 29L) {
  warning(sprintf("Attesi 29 Paesi, trovati %d.", n_geo))
}

stopifnot(
  all(c(id_vars, "tfr_tot") %in% names(df)),
  !any(duplicated(df[, id_vars])),
  n_geo >= 4L,
  n_yr  >= 2L,
  nrow(df) == n_geo * n_yr,
  length(regressori) >= 2L,
  all(vapply(df[, vars_all], is.numeric, logical(1))),
  sum(is.na(df[, vars_all])) == 0L
)

cat(sprintf("Input: %s\n", path_input))
cat(sprintf("Osservazioni totali (NT): %d | Paesi (N): %d | Anni (T): %d (%d-%d)\n",
            nrow(df), n_geo, n_yr, min(df$year), max(df$year)))
cat(sprintf("Target principale: tfr_tot | Regressori candidati: %d | NA su target+regressori: %d\n\n",
            length(regressori), sum(is.na(df[, vars_all]))))

# NA residui sulle variabili dipendenti secondarie (non imputate in 01_DataDownload.R)
sec_presenti <- intersect(target_sec, names(df))
if (length(sec_presenti) > 0L) {
  cat("--- NA residui nelle variabili dipendenti secondarie (non imputate) ---\n")
  tab_na_sec <- data.frame(
    Variabile = sec_presenti,
    N_Obs     = vapply(df[sec_presenti], function(x) sum(!is.na(x)), integer(1)),
    N_NA      = vapply(df[sec_presenti], function(x) sum(is.na(x)), integer(1)),
    Perc_NA   = round(vapply(df[sec_presenti], function(x) mean(is.na(x)) * 100, numeric(1)), 2),
    row.names = NULL
  )
  print(tab_na_sec, row.names = FALSE)
  cat("\n")
}

# Sanity check sulle variabili critiche o recuperate da 01_DataDownload.R
vars_check <- c(
  "quota_affitto", "housing_overburden", "spesa_famiglia_pps_hab",
  "nati_fuori_matrimonio", "quota_donne_15_49"
)
cat("--- Sanity check variabili critiche / recuperate (da confrontare con Eurostat) ---\n")
check_rows <- lapply(vars_check, function(v) {
  if (!(v %in% names(df))) {
    return(data.frame(
      Variabile = v, Stato = "ASSENTE", N = 0L,
      Media = NA_real_, Mediana = NA_real_, Min = NA_real_, Max = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  x <- df[[v]]
  data.frame(
    Variabile = v, Stato = "PRESENTE", N = sum(!is.na(x)),
    Media   = round(mean(x, na.rm = TRUE), 2),
    Mediana = round(median(x, na.rm = TRUE), 2),
    Min     = round(min(x, na.rm = TRUE), 2),
    Max     = round(max(x, na.rm = TRUE), 2),
    stringsAsFactors = FALSE
  )
})
print(dplyr::bind_rows(check_rows), row.names = FALSE)
cat("\n")

# ------------------------------------------------------------------------------
# 2. DECOMPOSIZIONE BETWEEN, ONE-WAY WITHIN E TWO-WAY WITHIN (PANEL BILANCIATO)
# ------------------------------------------------------------------------------
df_between <- df %>%
  dplyr::group_by(geo) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(vars_all), mean), .groups = "drop") %>%
  dplyr::arrange(geo) %>%
  as.data.frame()

df_within <- df %>%
  dplyr::group_by(geo) %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(vars_all), ~ .x - mean(.x))) %>%
  dplyr::ungroup() %>%
  as.data.frame()

# Two-way demean (Paese + Anno): esatto per panel bilanciato (corrisponde a TWFE Cap. 2)
df_twoway <- df %>%
  dplyr::group_by(geo) %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(vars_all), ~ .x - mean(.x))) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(year) %>%
  dplyr::mutate(dplyr::across(dplyr::all_of(vars_all), ~ .x - mean(.x))) %>%
  dplyr::ungroup() %>%
  as.data.frame()

# Verifica algebrica che le medie per Paese e per anno in df_twoway siano nulle
max_res_geo <- max(abs(unlist(df_twoway %>% dplyr::group_by(geo) %>%
                                dplyr::summarise(dplyr::across(dplyr::all_of(vars_all), mean), .groups = "drop") %>%
                                dplyr::select(-geo))))
max_res_yr  <- max(abs(unlist(df_twoway %>% dplyr::group_by(year) %>%
                                dplyr::summarise(dplyr::across(dplyr::all_of(vars_all), mean), .groups = "drop") %>%
                                dplyr::select(-year))))
stopifnot(max_res_geo < 1e-9, max_res_yr < 1e-9)

# Controllo assenza di colonne costanti su ciascuna dimensione
controlla_varianza <- function(dat, cols, nome_dim) {
  sds <- vapply(dat[, cols, drop = FALSE], stats::sd, numeric(1))
  costanti <- names(sds)[!is.finite(sds) | sds <= 1e-12]
  if (length(costanti) > 0L) {
    stop(sprintf("[%s] Variabili a varianza nulla/indefinita: %s",
                 nome_dim, paste(costanti, collapse = ", ")))
  }
}
controlla_varianza(df,         vars_all, "Pooled")
controlla_varianza(df_between, vars_all, "Between")
controlla_varianza(df_within,  vars_all, "One-Way Within")
controlla_varianza(df_twoway,  vars_all, "Two-Way Within")

# ------------------------------------------------------------------------------
# 3. ASSOCIAZIONI MULTIMETRICHE: PEARSON, SPEARMAN E dCor* (Szekely-Rizzo 2014)
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat("2. CORRELAZIONI MULTIMETRICHE VERSO tfr_tot (ORDINATE PER |PEARSON W|)\n")
cat("==============================================================================\n")

cor_pearson_within  <- stats::cor(df_within[, vars_all],  method = "pearson")
cor_pearson_twoway  <- stats::cor(df_twoway[, vars_all],  method = "pearson")
cor_pearson_between <- stats::cor(df_between[, vars_all], method = "pearson")
cor_spearman_within <- stats::cor(df_within[, vars_all],  method = "spearman")

# Distance correlation corretta per bias (U-centering, Szekely & Rizzo 2014)
# Strumento puramente descrittivo (nessun p-value per dipendenza panel seriale/sezionale)
calcola_matrice_dcor_u <- function(mat_dati) {
  x <- as.matrix(mat_dati)
  n <- nrow(x)
  p <- ncol(x)
  nomi <- colnames(x)
  stopifnot(n >= 4L)
  
  z <- scale(x, center = TRUE, scale = TRUE)
  u_list <- vector("list", p)
  var_u  <- numeric(p)
  denom  <- as.numeric(n) * (as.numeric(n) - 3)
  
  for (j in seq_len(p)) {
    zj <- z[, j]
    d  <- abs(outer(zj, zj, "-"))
    rs <- rowSums(d)
    cs <- colSums(d)
    ts <- sum(d)
    u  <- (d - outer(rs, cs, "+") / (n - 2)) + ts / ((n - 1) * (n - 2))
    diag(u) <- 0
    if (j == 1L) stopifnot(max(abs(rowSums(u))) < 1e-6)
    u_list[[j]] <- u
    var_u[j]    <- sum(u * u) / denom
  }
  
  mat_r2   <- diag(1, nrow = p, ncol = p)
  mat_dcor <- diag(1, nrow = p, ncol = p)
  dimnames(mat_r2)   <- list(nomi, nomi)
  dimnames(mat_dcor) <- list(nomi, nomi)
  
  for (i in seq_len(p - 1L)) {
    for (j in (i + 1L):p) {
      if (var_u[i] <= 0 || var_u[j] <= 0) {
        r2_val <- 0
      } else {
        cov_ij <- sum(u_list[[i]] * u_list[[j]]) / denom
        r2_val <- cov_ij / sqrt(var_u[i] * var_u[j])
      }
      dcor_val <- sqrt(min(1, max(0, r2_val)))
      mat_r2[i, j]     <- r2_val
      mat_r2[j, i]     <- r2_val
      mat_dcor[i, j]   <- dcor_val
      mat_dcor[j, i]   <- dcor_val
    }
  }
  list(dcor = mat_dcor, r2_u = mat_r2)
}

res_dcor_w <- calcola_matrice_dcor_u(df_within[, vars_all])
mat_dcor_w <- res_dcor_w$dcor
mat_r2u_w  <- res_dcor_w$r2_u

n_neg_r2u <- sum(mat_r2u_w["tfr_tot", regressori] < 0)

tabella_4_metriche <- data.frame(
  Variabile       = regressori,
  Pearson_Within  = round(cor_pearson_within["tfr_tot", regressori], 3),
  Pearson_Between = round(cor_pearson_between["tfr_tot", regressori], 3),
  Spearman_Within = round(cor_spearman_within["tfr_tot", regressori], 3),
  dCor_Within     = round(mat_dcor_w["tfr_tot", regressori], 3),
  Scarto_NL       = round(mat_dcor_w["tfr_tot", regressori] - abs(cor_pearson_within["tfr_tot", regressori]), 3),
  row.names       = NULL
) %>%
  dplyr::arrange(dplyr::desc(abs(Pearson_Within)))

print(tabella_4_metriche, row.names = FALSE)
cat(sprintf(
  "Nota: dCor* = sqrt(max(0, R*^2)) sulle serie within standardizzate (uso solo descrittivo, no p-value).\n      Valori R*^2 < 0 troncati a 0 rispetto a tfr_tot: %d su %d.\n      Scarto_NL = dCor* - |Pearson W| (segnala potenziali legami non lineari/non monotoni se ben > 0).\n\n",
  n_neg_r2u, length(regressori)
))

# Ordinamento gerarchico comune per tutte le matrici grafiche
dist_within <- stats::as.dist(1 - cor_pearson_within[regressori, regressori])
hc_within   <- stats::hclust(dist_within, method = "complete")
vars_ord    <- c("tfr_tot", regressori[hc_within$order])

# ------------------------------------------------------------------------------
# 4. ANALISI DELLE COMPONENTI PRINCIPALI (PCA BETWEEN E PCA WITHIN)
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat("3. ANALISI DELLE COMPONENTI PRINCIPALI (PCA BETWEEN E PCA WITHIN)\n")
cat("==============================================================================\n")
cat(sprintf("AVVISO PCA Between: N = %d Paesi vs p = %d regressori (rapporto N/p = %.2f).\n",
            n_geo, length(regressori), n_geo / length(regressori)))
cat("Interpretare la PCA Between solo come sintesi descrittiva esplorativa.\n\n")

orienta_pc <- function(pca_obj, pc_idx, var_anchor = NULL) {
  if (pc_idx > ncol(pca_obj$rotation)) return(pca_obj)
  ld <- pca_obj$rotation[, pc_idx]
  if (!is.null(var_anchor) && var_anchor %in% names(ld)) {
    flip <- ld[[var_anchor]] < 0
  } else {
    flip <- ld[[which.max(abs(ld))]] < 0
  }
  if (isTRUE(flip)) {
    pca_obj$rotation[, pc_idx] <- -pca_obj$rotation[, pc_idx]
    pca_obj$x[, pc_idx]        <- -pca_obj$x[, pc_idx]
  }
  pca_obj
}

# 4.1 PCA Between
pca_b <- stats::prcomp(df_between[, regressori], center = TRUE, scale. = TRUE)
pca_b <- orienta_pc(pca_b, 1L, "sovraffollamento_abitativo")
pca_b <- orienta_pc(pca_b, 2L, "disocc_giovanile")

eig_b     <- pca_b$sdev^2
var_exp_b <- round(100 * eig_b / sum(eig_b), 1)
n_pc_b    <- length(eig_b)
n_load_b  <- min(4L, n_pc_b)
n_tab_b   <- min(8L, n_pc_b)

lbl_b <- sprintf("PCA Between (Strutturale, N = %d, p = %d)", n_geo, length(regressori))
diag_b <- data.frame(
  Tipo         = lbl_b,
  Indice       = seq_along(eig_b),
  PC           = paste0("PC", seq_along(eig_b)),
  Autovalore   = round(eig_b, 3),
  Varianza_Pct = round(100 * eig_b / sum(eig_b), 2),
  Cumulata_Pct = round(cumsum(100 * eig_b / sum(eig_b)), 2),
  Kaiser       = ifelse(eig_b > 1, "Autovalore > 1 (Kaiser)", "Autovalore <= 1"),
  row.names    = NULL
)

loadings_b <- as.data.frame(round(pca_b$rotation[, seq_len(n_load_b), drop = FALSE], 3))
loadings_b$Variabile <- rownames(loadings_b)
loadings_b <- loadings_b %>%
  dplyr::select(Variabile, dplyr::everything()) %>%
  dplyr::arrange(dplyr::desc(abs(PC1)))
rownames(loadings_b) <- NULL

scores_b_plot <- data.frame(
  geo     = df_between$geo,
  tfr_tot = df_between$tfr_tot,
  PC1     = pca_b$x[, 1],
  PC2     = pca_b$x[, 2],
  stringsAsFactors = FALSE
)

tab_quadranti_b <- scores_b_plot %>%
  dplyr::mutate(
    Quadrante = dplyr::case_when(
      PC1 >= 0 & PC2 >= 0 ~ "I: Alto-Destra (+,+)",
      PC1 <  0 & PC2 >= 0 ~ "II: Alto-Sinistra (-,+)",
      PC1 <  0 & PC2 <  0 ~ "III: Basso-Sinistra (-,-)",
      TRUE                ~ "IV: Basso-Destra (+,-)"
    ),
    Nota_Asse = dplyr::case_when(
      abs(PC1) < soglia_asse_pca & abs(PC2) < soglia_asse_pca ~ "vicino origine",
      abs(PC1) < soglia_asse_pca                              ~ "vicino asse y",
      abs(PC2) < soglia_asse_pca                              ~ "vicino asse x",
      TRUE                                                    ~ "-"
    ),
    PC1       = round(PC1, 3),
    PC2       = round(PC2, 3),
    TFR_Medio = round(tfr_tot, 3)
  ) %>%
  dplyr::select(geo, PC1, PC2, TFR_Medio, Quadrante, Nota_Asse) %>%
  dplyr::arrange(PC1, PC2) %>%
  as.data.frame()

cor_b_tfr <- round(as.numeric(stats::cor(pca_b$x[, seq_len(n_load_b), drop = FALSE], df_between$tfr_tot)), 3)
names(cor_b_tfr) <- paste0("PC", seq_len(n_load_b))

cat(sprintf("--- PCA BETWEEN: %d componenti con autovalore > 1 (Kaiser) ---\n", sum(eig_b > 1)))
print(diag_b[seq_len(n_tab_b), c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")], row.names = FALSE)
cat("\nCorrelazione Between con tfr_tot:\n")
print(cor_b_tfr)
cat("\n--- PCA BETWEEN: Principali Loadings (Top 12 per |PC1|) ---\n")
print(loadings_b[seq_len(min(12L, nrow(loadings_b))), ], row.names = FALSE)
cat("\n--- PCA BETWEEN: Coordinate esatte e quadranti di tutti i Paesi (riferimento testo pag. 25) ---\n")
print(tab_quadranti_b, row.names = FALSE)
cat("\n")

# 4.2 PCA Within
pca_w <- stats::prcomp(df_within[, regressori], center = TRUE, scale. = TRUE)
pca_w <- orienta_pc(pca_w, 1L, "eta_primo_figlio")
pca_w <- orienta_pc(pca_w, 2L, "gender_pay_gap")

eig_w    <- pca_w$sdev^2
n_pc_w   <- length(eig_w)
n_load_w <- min(4L, n_pc_w)
n_tab_w  <- min(8L, n_pc_w)

lbl_w <- sprintf("PCA Within (Intra-Paese, NT = %d, p = %d)", nrow(df), length(regressori))
diag_w <- data.frame(
  Tipo         = lbl_w,
  Indice       = seq_along(eig_w),
  PC           = paste0("PC", seq_along(eig_w)),
  Autovalore   = round(eig_w, 3),
  Varianza_Pct = round(100 * eig_w / sum(eig_w), 2),
  Cumulata_Pct = round(cumsum(100 * eig_w / sum(eig_w)), 2),
  Kaiser       = ifelse(eig_w > 1, "Autovalore > 1 (Kaiser)", "Autovalore <= 1"),
  row.names    = NULL
)

loadings_w <- as.data.frame(round(pca_w$rotation[, seq_len(n_load_w), drop = FALSE], 3))
loadings_w$Variabile <- rownames(loadings_w)
loadings_w <- loadings_w %>%
  dplyr::select(Variabile, dplyr::everything()) %>%
  dplyr::arrange(dplyr::desc(abs(PC1)))
rownames(loadings_w) <- NULL

cor_w_tfr  <- round(as.numeric(stats::cor(pca_w$x[, seq_len(n_load_w), drop = FALSE], df_within$tfr_tot)), 3)
cor_w_year <- round(as.numeric(stats::cor(pca_w$x[, seq_len(n_load_w), drop = FALSE], df_within$year)), 3)
names(cor_w_tfr)  <- paste0("PC", seq_len(n_load_w))
names(cor_w_year) <- paste0("PC", seq_len(n_load_w))

cat(sprintf("--- PCA WITHIN: %d componenti con autovalore > 1 (Kaiser) ---\n", sum(eig_w > 1)))
print(diag_w[seq_len(n_tab_w), c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")], row.names = FALSE)
cat("\nCorrelazione Within con tfr_tot:\n")
print(cor_w_tfr)
cat("Correlazione Within con trend temporale (year):\n")
print(cor_w_year)
cat("\n--- PCA WITHIN: Principali Loadings (Top 12 per |PC1|) ---\n")
print(loadings_w[seq_len(min(12L, nrow(loadings_w))), ], row.names = FALSE)
cat("\n")

diag_pca <- dplyr::bind_rows(diag_b, diag_w) %>%
  dplyr::mutate(Tipo = factor(Tipo, levels = c(lbl_b, lbl_w)))

# ------------------------------------------------------------------------------
# 5. SCREENING DI MULTICOLLINEARITÀ (COPPIE |r| > 0.65 E VIF POOLED / W1 / TWFE)
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat(sprintf("4. SCREENING DI MULTICOLLINEARITÀ (|r| > %.2f E VIF PRE/POST)\n", soglia_cor_alta))
cat("==============================================================================\n")

estrai_coppie_alte <- function(mat_cor, nome_dim, soglia = 0.65) {
  idx <- which(upper.tri(mat_cor, diag = FALSE), arr.ind = TRUE)
  res <- data.frame(
    Dimensione   = nome_dim,
    `Var 1`      = rownames(mat_cor)[idx[, 1]],
    `Var 2`      = colnames(mat_cor)[idx[, 2]],
    Correlazione = round(mat_cor[idx], 3),
    check.names  = FALSE,
    stringsAsFactors = FALSE
  )
  res %>%
    dplyr::filter(abs(Correlazione) > soglia) %>%
    dplyr::arrange(dplyr::desc(abs(Correlazione)))
}

coppie_w1 <- estrai_coppie_alte(cor_pearson_within[regressori, regressori],  "Within (1-way)", soglia_cor_alta)
coppie_tw <- estrai_coppie_alte(cor_pearson_twoway[regressori, regressori],  "Within (2-way)", soglia_cor_alta)
coppie_b  <- estrai_coppie_alte(cor_pearson_between[regressori, regressori], "Between",        soglia_cor_alta)
coppie_alte_tot <- dplyr::bind_rows(coppie_w1, coppie_tw, coppie_b)

cat(sprintf("--- Coppie di regressori con |r| > %.2f ---\n", soglia_cor_alta))
if (nrow(coppie_alte_tot) > 0L) {
  print(coppie_alte_tot, row.names = FALSE)
} else {
  cat("Nessuna coppia oltre la soglia.\n")
}
cat("\n")

calcola_vif_mat <- function(mat_x, nome_spec = "") {
  x <- as.matrix(mat_x)
  p <- ncol(x)
  nomi <- colnames(x)
  r_mat <- stats::cor(x)
  rc <- tryCatch(rcond(r_mat), error = function(e) 0)
  
  if (is.finite(rc) && rc > 1e-10) {
    v <- tryCatch(diag(solve(r_mat)), error = function(e) NULL)
    if (!is.null(v) && all(is.finite(v))) {
      names(v) <- nomi
      return(v)
    }
  }
  
  warning(sprintf(
    "[%s] Matrice di correlazione singolare o quasi singolare (rcond = %.2e): VIF calcolati via regressioni ausiliarie.",
    nome_spec, rc
  ))
  v <- numeric(p)
  names(v) <- nomi
  for (j in seq_len(p)) {
    xj <- as.numeric(scale(x[, j]))
    x_rest <- scale(x[, -j, drop = FALSE])
    fit <- stats::lm.fit(x = cbind(1, x_rest), y = xj)
    tss <- sum((xj - mean(xj))^2)
    rss <- sum(fit$residuals^2)
    r2  <- if (tss <= 0) 1 else 1 - rss / tss
    v[j] <- if (r2 >= 1 - 1e-12) Inf else 1 / (1 - r2)
  }
  v
}

vars_escluse_vif <- intersect(vars_escluse_init, regressori)
regressori_post  <- setdiff(regressori, vars_escluse_vif)
if (length(regressori_post) < 2L) {
  stop("Dopo l'esclusione VIF restano meno di 2 regressori: verificare vars_escluse_init.")
}

vif_pool_pre  <- calcola_vif_mat(df[, regressori],        "Pooled Pre")
vif_win_pre   <- calcola_vif_mat(df_within[, regressori], "Within 1-way Pre")
vif_tw_pre    <- calcola_vif_mat(df_twoway[, regressori], "Within 2-way Pre")

vif_pool_post <- calcola_vif_mat(df[, regressori_post],        "Pooled Post")
vif_win_post  <- calcola_vif_mat(df_within[, regressori_post], "Within 1-way Post")
vif_tw_post   <- calcola_vif_mat(df_twoway[, regressori_post], "Within 2-way Post")

tabella_vif_confronto <- data.frame(
  Variabile       = regressori,
  VIF_Pooled_Pre  = round(vif_pool_pre[regressori],  2),
  VIF_Within_Pre  = round(vif_win_pre[regressori],   2),
  VIF_TW_Pre      = round(vif_tw_pre[regressori],    2),
  VIF_Pooled_Post = round(vif_pool_post[regressori], 2),
  VIF_Within_Post = round(vif_win_post[regressori],  2),
  VIF_TW_Post     = round(vif_tw_post[regressori],   2),
  row.names       = NULL
) %>%
  dplyr::arrange(dplyr::desc(VIF_TW_Pre), dplyr::desc(VIF_Within_Pre))

cat(sprintf("--- Confronto VIF (escluse in Post: %s) ---\n",
            if (length(vars_escluse_vif) == 0L) "nessuna" else paste(vars_escluse_vif, collapse = ", ")))
print(tabella_vif_confronto, row.names = FALSE)
cat("\n")

# Riepilogo automatico delle soglie VIF
cat("--- Audit automatico soglie VIF (> 10 e 5-10) ---\n")
cols_vif <- c("VIF_Pooled_Pre", "VIF_Within_Pre", "VIF_TW_Pre",
              "VIF_Pooled_Post", "VIF_Within_Post", "VIF_TW_Post")
for (cc in cols_vif) {
  vals <- tabella_vif_confronto[[cc]]
  noms <- tabella_vif_confronto$Variabile
  ok   <- !is.na(vals)
  sopra10 <- noms[ok & vals > 10]
  tra5_10 <- noms[ok & vals > 5 & vals <= 10]
  cat(sprintf("  %-15s | > 10 (%d): %s | (5, 10] (%d): %s\n",
              cc,
              length(sopra10), if (length(sopra10) == 0L) "nessuna" else paste(sopra10, collapse = ", "),
              length(tra5_10), if (length(tra5_10) == 0L) "nessuna" else paste(tra5_10, collapse = ", ")))
}
cat("\nNOTA LEAKAGE (Cap. 3, commento pag. 46):\n")
cat("  Lo screening VIF qui eseguito utilizza l'intero campione (NT osservazioni).\n")
cat("  Nel Capitolo 3 dichiarare esplicitamente questo limite (o ripetere la selezione dentro train/CV).\n\n")

# Salvataggio lista regressori validati per gli script successivi
saveRDS(
  list(
    regressori_candidati   = regressori,
    vars_escluse_vif       = vars_escluse_vif,
    regressori_selezionati = regressori_post,
    n_obs                  = nrow(df),
    n_geo                  = n_geo,
    anni                   = sort(unique(df$year)),
    data_run               = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  ),
  file = path_reg_out
)

# ------------------------------------------------------------------------------
# 6. ESPORTAZIONE TABELLE (.tex) E GRAFICI PDF VETTORIALI
# ------------------------------------------------------------------------------
cat("==============================================================================\n")
cat("5. ESPORTAZIONE TABELLE (.tex) E GRAFICI (.pdf vettoriali)\n")
cat("==============================================================================\n")

dir.create(dir_tab_02, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gfx_02, recursive = TRUE, showWarnings = FALSE)

old_na_opt <- getOption("knitr.kable.NA")
options(knitr.kable.NA = "-")
on.exit(options(knitr.kable.NA = old_na_opt), add = TRUE)

# Escape sicuro solo sui dati/intestazioni, così le caption LaTeX restano integre
escape_latex_vec <- function(x) {
  x <- as.character(x)
  out <- gsub("\\", "\001", x, fixed = TRUE)
  out <- gsub("{", "\\{", out, fixed = TRUE)
  out <- gsub("}", "\\}", out, fixed = TRUE)
  out <- gsub("&", "\\&", out, fixed = TRUE)
  out <- gsub("%", "\\%", out, fixed = TRUE)
  out <- gsub("$", "\\$", out, fixed = TRUE)
  out <- gsub("#", "\\#", out, fixed = TRUE)
  out <- gsub("_", "\\_", out, fixed = TRUE)
  out <- gsub("~", "\\textasciitilde{}", out, fixed = TRUE)
  out <- gsub("^", "\\textasciicircum{}", out, fixed = TRUE)
  out <- gsub("\001", "\\textbackslash{}", out, fixed = TRUE)
  out
}

salva_tabella_tex_02 <- function(df_tab, nome_file, caption, label, longtable = FALSE) {
  df_out <- as.data.frame(df_tab, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(df_out) <- NULL
  for (j in seq_along(df_out)) {
    if (is.character(df_out[[j]]) || is.factor(df_out[[j]])) {
      df_out[[j]] <- escape_latex_vec(df_out[[j]])
    }
  }
  col_names_esc <- escape_latex_vec(names(df_out))
  
  tab_tex <- knitr::kable(
    df_out,
    format    = "latex",
    booktabs  = TRUE,
    longtable = longtable,
    row.names = FALSE,
    col.names = col_names_esc,
    escape    = FALSE,
    caption   = caption,
    label     = label
  )
  lines <- unlist(strsplit(as.character(tab_tex), "\n", fixed = TRUE))
  
  if (longtable) {
    idx_top <- which(trimws(lines) == "\\toprule")[1]
    idx_mid <- which(trimws(lines) == "\\midrule")[1]
    if (!is.na(idx_top) && !is.na(idx_mid) && idx_mid > idx_top) {
      hdr <- lines[(idx_top + 1):(idx_mid - 1)]
      lines <- append(lines, c("\\endfirsthead", "\\toprule", hdr, "\\midrule", "\\endhead"), after = idx_mid)
    }
  }
  
  writeLines(lines, file.path(dir_tab_02, nome_file))
}

# --- 6.1 Tabelle LaTeX ---
tab_4m_export <- tabella_4_metriche %>%
  dplyr::rename(
    `Pearson W`  = Pearson_Within,
    `Pearson B`  = Pearson_Between,
    `Spearman W` = Spearman_Within,
    `dCor* W`    = dCor_Within,
    `Scarto NL`  = Scarto_NL
  )

salva_tabella_tex_02(
  df_tab    = tab_4m_export,
  nome_file = "tab_correlazioni_4_metriche.tex",
  caption   = "Confronto delle metriche di associazione lineare, per ranghi e di dipendenza generale ($\\text{dCor}^*$, corretta per bias) verso \\texttt{tfr\\_tot}. Scarto NL $= \\text{dCor}^* - |\\text{Pearson W}|$ (uso descrittivo su dati panel)",
  label     = "correlazioni_4_metriche",
  longtable = TRUE
)

salva_tabella_tex_02(
  df_tab    = diag_b[seq_len(n_tab_b), c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")] %>%
    dplyr::rename(`Var. (%)` = Varianza_Pct, `Cum. (%)` = Cumulata_Pct),
  nome_file = "tab_pca_between_eig.tex",
  caption   = sprintf("PCA Between (strutturale, $N = %d$, $p = %d$): autovalori e varianza spiegata delle prime %d componenti",
                      n_geo, length(regressori), n_tab_b),
  label     = "pca_between_eig"
)

salva_tabella_tex_02(
  df_tab    = loadings_b[seq_len(min(12L, nrow(loadings_b))), ],
  nome_file = "tab_pca_between_loadings.tex",
  caption   = sprintf("PCA Between ($N = %d$, $p = %d$): principali loadings sulle prime %d componenti principali (valenza esplorativa)",
                      n_geo, length(regressori), n_load_b),
  label     = "pca_between_loadings"
)

salva_tabella_tex_02(
  df_tab    = tab_quadranti_b,
  nome_file = "tab_pca_between_quadranti.tex",
  caption   = "PCA Between: coordinate su PC1 e PC2, TFR medio e quadrante di appartenenza dei 29 Paesi",
  label     = "pca_between_quadranti",
  longtable = TRUE
)

salva_tabella_tex_02(
  df_tab    = diag_w[seq_len(n_tab_w), c("PC", "Autovalore", "Varianza_Pct", "Cumulata_Pct", "Kaiser")] %>%
    dplyr::rename(`Var. (%)` = Varianza_Pct, `Cum. (%)` = Cumulata_Pct),
  nome_file = "tab_pca_within_eig.tex",
  caption   = sprintf("PCA Within (dinamica intra-Paese, $NT = %d$, $p = %d$): autovalori e varianza spiegata delle prime %d componenti",
                      nrow(df), length(regressori), n_tab_w),
  label     = "pca_within_eig"
)

salva_tabella_tex_02(
  df_tab    = loadings_w[seq_len(min(12L, nrow(loadings_w))), ],
  nome_file = "tab_pca_within_loadings.tex",
  caption   = sprintf("PCA Within: principali loadings sulle prime %d componenti principali", n_load_w),
  label     = "pca_within_loadings"
)

tab_coppie_export <- if (nrow(coppie_alte_tot) > 0L) {
  coppie_alte_tot
} else {
  data.frame(Nota = sprintf("Nessuna coppia di regressori supera %.2f in valore assoluto.", soglia_cor_alta),
             stringsAsFactors = FALSE)
}

salva_tabella_tex_02(
  df_tab    = tab_coppie_export,
  nome_file = "tab_coppie_correlate.tex",
  caption   = sprintf("Coppie di regressori con $|r| > %.2f$ (dimensione \\textit{within} 1-way, \\textit{within} 2-way e \\textit{between})",
                      soglia_cor_alta),
  label     = "coppie_correlate",
  longtable = TRUE
)

tab_vif_export <- tabella_vif_confronto %>%
  dplyr::rename(
    `Pool Pre`  = VIF_Pooled_Pre,
    `Win Pre`   = VIF_Within_Pre,
    `TW Pre`    = VIF_TW_Pre,
    `Pool Post` = VIF_Pooled_Post,
    `Win Post`  = VIF_Within_Post,
    `TW Post`   = VIF_TW_Post
  )

txt_escluse <- if (length(vars_escluse_vif) == 0L) {
  "nessuna variabile esclusa"
} else {
  paste0("\\texttt{", escape_latex_vec(vars_escluse_vif), "}", collapse = ", ")
}

salva_tabella_tex_02(
  df_tab    = tab_vif_export,
  nome_file = "tab_vif_confronto.tex",
  caption   = paste0(
    "Screening di multicollinearità: Variance Inflation Factor (VIF) su specificazioni Pooled, Within 1-way e Within 2-way (TWFE), pre e post esclusione di ",
    txt_escluse
  ),
  label     = "vif_confronto",
  longtable = TRUE
)

# --- 6.2 Grafici PDF vettoriali ---
salva_pdf <- function(plot_obj, nome_file, width_cm = 16, height_cm = 14) {
  percorso <- file.path(dir_gfx_02, nome_file)
  if (isTRUE(capabilities("cairo"))) {
    ggplot2::ggsave(
      filename = percorso, plot = plot_obj,
      device   = grDevices::cairo_pdf,
      width    = width_cm, height = height_cm, units = "cm",
      bg       = "white"
    )
  } else {
    ggplot2::ggsave(
      filename    = percorso, plot = plot_obj,
      device      = "pdf",
      useDingbats = FALSE,
      width       = width_cm, height = height_cm, units = "cm",
      bg          = "white"
    )
  }
}

etichette_brevi <- c(
  tfr_tot                     = "TFR totale",
  eta_primo_figlio            = "Età primo figlio",
  indice_dipendenza_anziani   = "Dipendenza anziani",
  saldo_migratorio_tasso      = "Saldo migratorio",
  densita_popolazione         = "Densità pop.",
  gini                        = "Indice di Gini",
  reddito_mediano_pps         = "Reddito med. (PPS)",
  housing_overburden          = "Sovraccarico casa",
  quota_affitto               = "Quota affitto",
  sovraffollamento_abitativo  = "Sovraffollamento",
  inflazione_hicp             = "Inflazione HICP",
  inflazione_affitti          = "Inflazione affitti",
  disocc_femm                 = "Disocc. femminile",
  disocc_giovanile            = "Disocc. giovanile",
  occupazione_femm_25_49      = "Occup. femm. 25-49",
  contratti_termine_giovani   = "Contr. termine giov.",
  gender_pay_gap              = "Gender pay gap",
  occupati_hightech_pct       = "Occupati high-tech",
  istruzione_terz_f           = "Istruz. terz. femm.",
  spesa_famiglia_pil          = "Spesa fam. (% PIL)",
  asili_nido_0_2              = "Asili nido 0-2",
  tasso_divorzi               = "Tasso divorzi",
  nati_fuori_matrimonio       = "Nati fuori matrim.",
  spesa_famiglia_pps_hab      = "Spesa fam. (PPS)",
  quota_donne_15_49           = "Donne 15-49 (%)"
)

salva_matrice_gg <- function(mat, nome_file, is_corr = TRUE, lim = c(-1, 1), legend_title = "Correlazione") {
  n        <- nrow(mat)
  nomi_raw <- rownames(mat)
  nomi     <- ifelse(nomi_raw %in% names(etichette_brevi), unname(etichette_brevi[nomi_raw]), nomi_raw)
  idx      <- which(upper.tri(mat, diag = FALSE), arr.ind = TRUE)
  
  df_plot <- data.frame(
    riga    = factor(nomi[idx[, 1]], levels = rev(nomi[-n])),
    colonna = factor(nomi[idx[, 2]], levels = nomi[-1]),
    val     = pmin(pmax(mat[idx], lim[1]), lim[2])
  )
  
  # Convenzione uniforme al Cap. 2 e a corrplot: rosso = negativo, bianco = 0, blu = positivo
  if (is_corr) {
    df_plot$testo_col <- ifelse(abs(df_plot$val) > 0.58, "white", "black")
    scala_fill <- ggplot2::scale_fill_gradient2(
      low = "#B2182B", mid = "#F7F7F7", high = "#2166AC",
      midpoint = 0, limits = lim, name = legend_title,
      guide = ggplot2::guide_colorbar(title.position = "top", title.hjust = 0.5)
    )
  } else {
    soglia_scura <- lim[1] + 0.60 * (lim[2] - lim[1])
    df_plot$testo_col <- ifelse(df_plot$val > soglia_scura, "white", "black")
    scala_fill <- ggplot2::scale_fill_gradientn(
      colours = c("#F7FBFF", "#6BAED6", "#08306B"),
      limits  = lim, name = legend_title,
      guide = ggplot2::guide_colorbar(title.position = "top", title.hjust = 0.5)
    )
  }
  
  p <- ggplot(df_plot, aes(x = colonna, y = riga, fill = val)) +
    geom_tile(color = "white", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.2f", val), color = testo_col), size = 2.45) +
    scale_color_identity() +
    scala_fill +
    scale_x_discrete(position = "top") +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 9.5) +
    theme(
      panel.grid        = element_blank(),
      axis.text.x.top   = element_text(angle = 40, hjust = 0, vjust = 0, color = "black", size = 7.8),
      axis.text.y       = element_text(color = "black", size = 7.8),
      legend.position   = "bottom",
      legend.key.width  = grid::unit(3.2, "cm"),
      legend.key.height = grid::unit(0.35, "cm"),
      legend.title      = element_text(size = 8.5, face = "bold"),
      legend.text       = element_text(size = 8.0),
      plot.margin       = margin(t = 8, r = 28, b = 4, l = 6, unit = "pt")
    )
  
  print(p)
  salva_pdf(p, nome_file, width_cm = 22.5, height_cm = 13.5)
}

salva_matrice_gg(
  cor_pearson_within[vars_ord, vars_ord],
  "matrice_pearson_within.pdf",
  legend_title = "Pearson Within (1-way)"
)

salva_matrice_gg(
  cor_pearson_between[vars_ord, vars_ord],
  "matrice_pearson_between.pdf",
  legend_title = "Pearson Between"
)

salva_matrice_gg(
  cor_spearman_within[vars_ord, vars_ord],
  "matrice_spearman_within.pdf",
  legend_title = "Spearman Within (1-way)"
)

salva_matrice_gg(
  mat_dcor_w[vars_ord, vars_ord],
  "matrice_dcor_within.pdf",
  is_corr      = FALSE,
  lim          = c(0, 1),
  legend_title = "dCor* Within (bias-corrected)"
)

n_scree <- min(12L, max(diag_b$Indice), max(diag_w$Indice))
p_scree <- ggplot(diag_pca %>% dplyr::filter(Indice <= n_scree), aes(x = Indice, y = Autovalore)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#B2182B", linewidth = 0.75) +
  geom_line(color = "#2166AC", linewidth = 0.85) +
  geom_point(aes(color = Kaiser), size = 2.6) +
  geom_text(aes(label = sprintf("%.2f", Autovalore)), vjust = -0.8, size = 2.8) +
  scale_color_manual(values = c("Autovalore > 1 (Kaiser)" = "#B2182B", "Autovalore <= 1" = "#636363")) +
  scale_x_continuous(breaks = seq_len(n_scree)) +
  scale_y_continuous(expand = expansion(mult = c(0.06, 0.20))) +
  facet_wrap(~ Tipo, ncol = 1, scales = "free_y") +
  labs(
    x     = paste0("Componente Principale (PC1 - PC", n_scree, ")"),
    y     = "Autovalore (Lambda)",
    color = "Criterio di selezione"
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    legend.position = "bottom",
    strip.text      = element_text(face = "bold", size = 9)
  )

print(p_scree)
salva_pdf(p_scree, "pca_scree_kaiser.pdf", width_cm = 16, height_cm = 15)

n_cum <- min(10L, max(diag_b$Indice), max(diag_w$Indice))
p_var_cum <- ggplot(diag_pca %>% dplyr::filter(Indice <= n_cum), aes(x = Indice)) +
  geom_col(aes(y = Varianza_Pct), fill = "#6BAED6", alpha = 0.85, width = 0.62) +
  geom_line(aes(y = Cumulata_Pct), color = "#08306B", linewidth = 0.9) +
  geom_point(aes(y = Cumulata_Pct), color = "#08306B", size = 2.3) +
  geom_hline(yintercept = 60, linetype = "dotted", color = "#B2182B", linewidth = 0.75) +
  geom_text(aes(y = Cumulata_Pct, label = paste0(round(Cumulata_Pct, 1), "%")),
            vjust = -0.75, size = 2.7, color = "#08306B", fontface = "bold") +
  scale_x_continuous(breaks = seq_len(n_cum)) +
  scale_y_continuous(limits = c(0, 114), breaks = seq(0, 100, by = 20)) +
  facet_wrap(~ Tipo, ncol = 1) +
  labs(
    x = "Numero di Componenti Principali",
    y = "Varianza Spiegata (%)"
  ) +
  theme_minimal(base_size = 9.5) +
  theme(strip.text = element_text(face = "bold", size = 9))

print(p_var_cum)
salva_pdf(p_var_cum, "pca_varianza_cumulata.pdf", width_cm = 16, height_cm = 15)

p_map_b <- ggplot(scores_b_plot, aes(x = PC1, y = PC2, fill = tfr_tot, label = geo)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey65") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey65") +
  geom_point(shape = 21, size = 3.2, color = "grey30", stroke = 0.45) +
  {
    if (has_ggrepel) {
      ggrepel::geom_text_repel(
        size               = 3.0,
        fontface           = "bold",
        color              = "grey15",
        box.padding        = 0.35,
        point.padding      = 0.25,
        min.segment.length = 0.15,
        segment.color      = "grey55",
        segment.size       = 0.3,
        max.overlaps       = Inf,
        seed               = 123,
        show.legend        = FALSE
      )
    } else {
      geom_text(vjust = -0.7, size = 3.0, fontface = "bold", color = "grey15", show.legend = FALSE)
    }
  } +
  scale_fill_gradient2(
    low      = "#B2182B",
    mid      = "#F7F7F7",
    high     = "#2166AC",
    midpoint = stats::median(scores_b_plot$tfr_tot),
    name     = "TFR Medio"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.10, 0.10))) +
  scale_y_continuous(expand = expansion(mult = c(0.10, 0.12))) +
  coord_cartesian(clip = "off") +
  labs(
    x = paste0("PC1 (", var_exp_b[1], "% var.)"),
    y = paste0("PC2 (", var_exp_b[2], "% var.)")
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    legend.position = "right",
    plot.margin     = margin(t = 8, r = 12, b = 8, l = 8, unit = "pt")
  )

print(p_map_b)
salva_pdf(p_map_b, "pca_mappa_between.pdf", width_cm = 16, height_cm = 11.5)

cat("Esportazione completata:\n")
cat(" - Tabelle .tex salvate in:  ", normalizePath(dir_tab_02, mustWork = FALSE), "\n")
cat(" - Grafici .pdf salvati in:  ", normalizePath(dir_gfx_02, mustWork = FALSE), "\n")
cat(" - Regressori salvati in:    ", normalizePath(path_reg_out, mustWork = FALSE), "\n")