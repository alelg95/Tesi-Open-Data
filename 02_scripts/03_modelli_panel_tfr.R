# ==============================================================================
# SCRIPT 3: ANALISI ECONOMETRICA PANEL (STATICA, DINAMICA, ORDINE DI NASCITA
#           E ROBUSTEZZA CON PREZZI DELLE ABITAZIONI SU 28 PAESI)
# Input:  01_data/panel_tesi_0NA_definitivo.csv (output di 01_DataDownload.R)
#         01_data/regressori_esplorativa.rds    (output di 02_analisi_esplorativa_tfr.R)
#         01_data/raw/prc_hpi_a.rds             (snapshot Eurostat prezzi abitazioni)
# Output: Stampe diagnostiche complete su console R e 7 grafici nel pannello Plots
#         10 tabelle LaTeX in 03_outputs/tables/03_Modelli_Panel/
#         7 grafici PDF vettoriali (16 cm, A4) in 03_outputs/graphics/03_Modelli_Panel/
# ==============================================================================

rm(list = ls())
if (length(dev.list()) > 0) graphics.off()

suppressPackageStartupMessages({
  library(dplyr)
  library(plm)
  library(lmtest)
  library(sandwich)
  library(car)
  library(ggplot2)
  library(scales)
  library(knitr)
})

# --- Percorsi coerenti con Script 1 e Script 2 ---
path_input   <- file.path("01_data", "panel_tesi_0NA_definitivo.csv")
path_reg_in  <- file.path("01_data", "regressori_esplorativa.rds")
path_hpi_raw <- file.path("01_data", "raw", "prc_hpi_a.rds")
dir_tab_03   <- file.path("03_outputs", "tables", "03_Modelli_Panel")
dir_gfx_03   <- file.path("03_outputs", "graphics", "03_Modelli_Panel")

dir.create(dir_tab_03, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gfx_03, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. CARICAMENTO DATASET, RISCALATURA (NOTA PAG. 33) E STRUTTURA PANEL
# ==============================================================================

if (!file.exists(path_input)) {
  stop("File non trovato: ", path_input, ". Eseguire prima 01_DataDownload.R.")
}

df <- read.csv(path_input, stringsAsFactors = FALSE) %>%
  arrange(geo, year)

target <- "tfr_tot"

if (file.exists(path_reg_in)) {
  reg_info       <- readRDS(path_reg_in)
  regressori_sel <- reg_info$regressori_selezionati
  cat("Caricata lista regressori validati da:", path_reg_in, "\n")
} else {
  warning("File ", path_reg_in, " non trovato: uso fallback automatico sui nomi colonna.")
  escludi <- c("geo", "year", target, "tfr_1", "tfr_2",
               "quota_primo_figlio", "quota_secondo_figlio", "disocc_giovanile")
  regressori_sel <- setdiff(names(df), escludi)
}

k_reg <- length(regressori_sel)

# Riscalatura variabili ad alta magnitudine per eliminare stime/SE pari a 0.0000
df <- df %>%
  mutate(
    reddito_mediano_pps    = reddito_mediano_pps / 1000,    # migliaia di PPS
    densita_popolazione    = densita_popolazione / 100,     # centinaia di ab./km^2
    spesa_famiglia_pps_hab = spesa_famiglia_pps_hab / 100,  # centinaia di PPS/ab.
    tfr_diff               = tfr_1 - tfr_2                  # differenza per test H0: b1 = b2
  )

stopifnot(
  all(c("geo", "year", target, regressori_sel) %in% names(df)),
  sum(is.na(df[, c("geo", "year", target, regressori_sel)])) == 0L
)

cat(sprintf("Panel caricato: NT = %d | Paesi = %d | Anni = %d (%d-%d) | Regressori = %d\n",
            nrow(df), length(unique(df$geo)), length(unique(df$year)),
            min(df$year), max(df$year), k_reg))
cat("Riscalature applicate: reddito_mediano_pps (/1000, migliaia PPS), ",
    "densita_popolazione (/100, centinaia ab./km^2), ",
    "spesa_famiglia_pps_hab (/100, centinaia PPS/ab.).\n", sep = "")
cat(sprintf("Osservazioni non mancanti sui target secondari: tfr_1 = %d, tfr_2 = %d, tfr_diff = %d\n\n",
            sum(!is.na(df$tfr_1)), sum(!is.na(df$tfr_2)), sum(!is.na(df$tfr_diff))))

pdata <- pdata.frame(df, index = c("geo", "year"))

form_panel <- as.formula(paste(target, "~", paste(regressori_sel, collapse = " + ")))

# Helper formattazione: stima + stelle + (SE robusto Arellano)
format_coef <- function(ct_obj, vars) {
  sapply(vars, function(v) {
    if (!v %in% rownames(ct_obj)) return("-")
    b  <- ct_obj[v, "Estimate"]
    se <- ct_obj[v, "Std. Error"]
    p  <- ct_obj[v, "Pr(>|t|)"]
    stars <- ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.10, "*", "")))
    sprintf("%.4f%s (%.4f)", b, stars, se)
  })
}

# Tema grafico calibrato per stampa A4 (larghezza 16 cm)
tema_tesi <- function(base_size = 10.5) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", size = base_size + 1.0, color = "grey10"),
      plot.subtitle    = element_text(size = base_size - 1.2, color = "grey30", margin = margin(b = 8)),
      axis.title       = element_text(face = "bold", size = base_size - 0.5, color = "grey15"),
      axis.text        = element_text(size = base_size - 1.2, color = "grey15"),
      legend.title     = element_text(face = "bold", size = base_size - 0.8, color = "grey15"),
      legend.text      = element_text(size = base_size - 1.2, color = "grey15"),
      legend.position  = "bottom",
      strip.background = element_rect(fill = "grey94", color = "grey75"),
      strip.text       = element_text(face = "bold", size = base_size - 1.2, color = "grey10"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey88", linewidth = 0.4),
      plot.margin      = margin(t = 8, r = 12, b = 8, l = 8, unit = "pt")
    )
}

# ==============================================================================
# 2. STIMA DEI 4 MODELLI ECONOMETRICI PANEL STATICI SU TFR_TOT
# ==============================================================================

mod_pooled <- plm(form_panel, data = pdata, model = "pooling")
mod_fe     <- plm(form_panel, data = pdata, model = "within", effect = "individual")
mod_re     <- plm(form_panel, data = pdata, model = "random", effect = "individual")
mod_twfe   <- plm(form_panel, data = pdata, model = "within", effect = "twoways")

# ==============================================================================
# 3. TEST FORMALI DI SPECIFICAZIONE (POOLABILITY, HAUSMAN, EFFETTI TEMPORALI)
# ==============================================================================

f_ind   <- pFtest(mod_fe, mod_pooled)
f_time  <- pFtest(mod_twfe, mod_fe)
haus    <- phtest(mod_fe, mod_re)

cat("\n=== 1. TEST F PER EFFETTI FISSI INDIVIDUALI (FE vs POOLED OLS) ===\n")
print(f_ind)

cat("\n=== 2. TEST F PER EFFETTI FISSI TEMPORALI (TWFE vs ONE-WAY FE) ===\n")
print(f_time)

cat("\n=== 3. TEST DI HAUSMAN (ONE-WAY FE vs RANDOM EFFECTS) ===\n")
print(haus)

# Verifica VIF Two-Way Within (depurando sia da medie Paese che da medie Anno)
df_tw_within <- df %>%
  group_by(geo) %>%
  mutate(across(all_of(c(target, regressori_sel)), ~ .x - mean(.x))) %>%
  ungroup() %>%
  group_by(year) %>%
  mutate(across(all_of(c(target, regressori_sel)), ~ .x - mean(.x))) %>%
  ungroup()

vif_tw <- round(vif(lm(form_panel, data = df_tw_within))[regressori_sel], 2)
cat(sprintf("\n=== VIF TWO-WAY WITHIN (%d REGRESSORI DEPURATI DA PAESE E ANNO) ===\n", k_reg))
print(sort(vif_tw, decreasing = TRUE))

# ==============================================================================
# 4. DIAGNOSTICA DEI RESIDUI (AUTOCORRELAZIONE, DIPENDENZA TRASVERSALE, ETEROSCH.)
# ==============================================================================

bg_test <- pbgtest(mod_twfe)
cd_fe   <- pcdtest(mod_fe, test = "cd")
cd_twfe <- pcdtest(mod_twfe, test = "cd")
bp_test <- bptest(form_panel, data = df, studentize = TRUE)

cat("\n=== 4A. TEST DI CORRELAZIONE SERIALE DI BREUSCH-GODFREY / WOOLDRIDGE (TWFE) ===\n")
print(bg_test)

cat("\n=== 4B. TEST DI DIPENDENZA TRASVERSALE DI PESARAN CD (FE vs TWFE) ===\n")
cat("--- Su One-Way FE ---\n")
print(cd_fe)
cat("--- Su Two-Way FE ---\n")
print(cd_twfe)

cat("\n=== 4C. TEST DI ETEROSCHEDASTICITÀ DI BREUSCH-PAGAN ===\n")
print(bp_test)

# ==============================================================================
# 5. INFERENZA ROBUSTA (CLUSTER-ROBUST STANDARD ERRORS DI ARELLANO)
# ==============================================================================

rob_pooled <- coeftest(mod_pooled, vcov = vcovHC(mod_pooled, method = "arellano", type = "HC1", cluster = "group"))
rob_fe     <- coeftest(mod_fe,     vcov = vcovHC(mod_fe,     method = "arellano", type = "HC1", cluster = "group"))
rob_re     <- coeftest(mod_re,     vcov = vcovHC(mod_re,     method = "arellano", type = "HC1", cluster = "group"))
rob_twfe   <- coeftest(mod_twfe,   vcov = vcovHC(mod_twfe,   method = "arellano", type = "HC1", cluster = "group"))

cat("\n=== RISULTATI DETTAGLIATI TWO-WAY FIXED EFFECTS (SE ROBUSTI ARELLANO) ===\n")
print(rob_twfe)

tabella_modelli <- data.frame(
  Variabile  = regressori_sel,
  Pooled_OLS = format_coef(rob_pooled, regressori_sel),
  FE_OneWay  = format_coef(rob_fe,     regressori_sel),
  Random_Eff = format_coef(rob_re,     regressori_sel),
  TWFE       = format_coef(rob_twfe,   regressori_sel),
  row.names  = NULL,
  stringsAsFactors = FALSE
)

cat("\n=== TABELLA COMPARATA DEI 4 MODELLI PANEL (STIMA E SE ROBUSTO CLUSTER PAESE) ===\n")
print(tabella_modelli, row.names = FALSE)

cat("\n=== R-QUADRO E STATISTICHE DI ADATTAMENTO (4 MODELLI BASE) ===\n")
fit_stats <- data.frame(
  Modello = c("Pooled OLS", "One-Way FE", "Random Effects", "Two-Way FE"),
  R2      = round(c(summary(mod_pooled)$r.squared["rsq"],
                    summary(mod_fe)$r.squared["rsq"],
                    summary(mod_re)$r.squared["rsq"],
                    summary(mod_twfe)$r.squared["rsq"]), 4),
  Adj_R2  = round(c(summary(mod_pooled)$r.squared["adjrsq"],
                    summary(mod_fe)$r.squared["adjrsq"],
                    summary(mod_re)$r.squared["adjrsq"],
                    summary(mod_twfe)$r.squared["adjrsq"]), 4),
  N_Oss   = c(nobs(mod_pooled), nobs(mod_fe), nobs(mod_re), nobs(mod_twfe)),
  stringsAsFactors = FALSE
)
print(fit_stats, row.names = FALSE)

# ==============================================================================
# 6. GRAFICO 1: EFFETTI FISSI TEMPORALI (TWFE: SHOCK COMUNI EUROPEI 2010-2023)
# ==============================================================================

ef_anni <- fixef(mod_twfe, effect = "time")
df_ef_anni <- data.frame(
  Anno          = as.numeric(names(ef_anni)),
  Effetto_Tempo = as.numeric(ef_anni) - as.numeric(ef_anni)[1]
)

cat("\n=== EFFETTI FISSI TEMPORALI STIMATI (BASE 2010 = 0) ===\n")
print(df_ef_anni %>% mutate(Effetto_Tempo = round(Effetto_Tempo, 4)), row.names = FALSE)

g1_ef_anni <- ggplot(df_ef_anni, aes(x = Anno, y = Effetto_Tempo)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.7) +
  geom_line(color = "#B2182B", linewidth = 1.15) +
  geom_point(color = "#B2182B", size = 3.0) +
  geom_text(
    aes(
      label = sprintf("%.3f", Effetto_Tempo),
      vjust = ifelse(Anno %in% c(2011, 2013, 2015, 2020, 2022, 2023), 1.8, -1.1)
    ),
    size = 3.0, fontface = "bold", color = "grey15"
  ) +
  scale_x_continuous(breaks = 2010:2023) +
  scale_y_continuous(expand = expansion(mult = c(0.18, 0.16))) +
  labs(
    title    = "Effetti Fissi Temporali Stimati nel Modello TWFE (Base: 2010 = 0)",
    subtitle = sprintf("Variazione media comune del TFR europeo al netto dei %d regressori e degli effetti Paese", k_reg),
    x        = "Anno",
    y        = "Effetto Fisso Temporale (Delta TFR vs 2010)"
  ) +
  tema_tesi(base_size = 10.5) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

print(g1_ef_anni)

# ==============================================================================
# 7. ESTENSIONE A: TWFE CONTEMPORANEO (t) VS RITARDATI (t - 1 E t - 2)
# ==============================================================================

regressori_lag1 <- paste0("lag(", regressori_sel, ", 1)")
form_lag1       <- as.formula(paste("tfr_tot ~", paste(regressori_lag1, collapse = " + ")))
mod_twfe_lag1   <- plm(form_lag1, data = pdata, model = "within", effect = "twoways")
rob_twfe_lag1   <- coeftest(mod_twfe_lag1, vcov = vcovHC(mod_twfe_lag1, method = "arellano", type = "HC1", cluster = "group"))
rownames(rob_twfe_lag1) <- sub("^lag\\((.+), [0-9]+\\)$", "\\1", rownames(rob_twfe_lag1))

regressori_lag2 <- paste0("lag(", regressori_sel, ", 2)")
form_lag2       <- as.formula(paste("tfr_tot ~", paste(regressori_lag2, collapse = " + ")))
mod_twfe_lag2   <- plm(form_lag2, data = pdata, model = "within", effect = "twoways")
rob_twfe_lag2   <- coeftest(mod_twfe_lag2, vcov = vcovHC(mod_twfe_lag2, method = "arellano", type = "HC1", cluster = "group"))
rownames(rob_twfe_lag2) <- sub("^lag\\((.+), [0-9]+\\)$", "\\1", rownames(rob_twfe_lag2))

tabella_lag <- data.frame(
  Variabile         = regressori_sel,
  TWFE_Contemp_t    = format_coef(rob_twfe,      regressori_sel),
  TWFE_Ritardato_t1 = format_coef(rob_twfe_lag1, regressori_sel),
  TWFE_Ritardato_t2 = format_coef(rob_twfe_lag2, regressori_sel),
  row.names         = NULL,
  stringsAsFactors  = FALSE
)

cat("\n=== CONFRONTO TWFE CONTEMPORANEO (t) VS RITARDATI (t-1 E t-2) ===\n")
print(tabella_lag, row.names = FALSE)

fit_lag <- data.frame(
  Specificazione = c("TWFE Contemporaneo (t)", "TWFE Ritardato (t-1)", "TWFE Ritardato (t-2)"),
  `R2 Within`    = round(c(summary(mod_twfe)$r.squared["rsq"],
                           summary(mod_twfe_lag1)$r.squared["rsq"],
                           summary(mod_twfe_lag2)$r.squared["rsq"]), 4),
  `Adj. R2`      = round(c(summary(mod_twfe)$r.squared["adjrsq"],
                           summary(mod_twfe_lag1)$r.squared["adjrsq"],
                           summary(mod_twfe_lag2)$r.squared["adjrsq"]), 4),
  Osservazioni   = c(nobs(mod_twfe), nobs(mod_twfe_lag1), nobs(mod_twfe_lag2)),
  check.names    = FALSE,
  stringsAsFactors = FALSE
)

cat("\n--- Statistiche di adattamento (t vs t-1 vs t-2) ---\n")
print(fit_lag, row.names = FALSE)

# ==============================================================================
# 8. ESTENSIONE B: ORDINE DI NASCITA (TFR_TOT vs TFR_1 vs TFR_2) E TEST UGUAGLIANZA
# ==============================================================================

form_tfr1 <- as.formula(paste("tfr_1 ~",    paste(regressori_sel, collapse = " + ")))
form_tfr2 <- as.formula(paste("tfr_2 ~",    paste(regressori_sel, collapse = " + ")))
form_diff <- as.formula(paste("tfr_diff ~", paste(regressori_sel, collapse = " + ")))

mod_twfe_1    <- plm(form_tfr1, data = pdata, model = "within", effect = "twoways")
mod_twfe_2    <- plm(form_tfr2, data = pdata, model = "within", effect = "twoways")
mod_twfe_diff <- plm(form_diff, data = pdata, model = "within", effect = "twoways")

rob_twfe_1    <- coeftest(mod_twfe_1,    vcov = vcovHC(mod_twfe_1,    method = "arellano", type = "HC1", cluster = "group"))
rob_twfe_2    <- coeftest(mod_twfe_2,    vcov = vcovHC(mod_twfe_2,    method = "arellano", type = "HC1", cluster = "group"))
rob_twfe_diff <- coeftest(mod_twfe_diff, vcov = vcovHC(mod_twfe_diff, method = "arellano", type = "HC1", cluster = "group"))

# Verifica algebrica: b(tfr_diff) == b(tfr_1) - b(tfr_2) sullo stesso campione (N = 400)
max_diff_check <- max(abs(rob_twfe_diff[regressori_sel, "Estimate"] -
                            (rob_twfe_1[regressori_sel, "Estimate"] - rob_twfe_2[regressori_sel, "Estimate"])))
stopifnot(max_diff_check < 1e-8)

tabella_ordini <- data.frame(
  Variabile          = regressori_sel,
  TFR_Totale         = format_coef(rob_twfe,      regressori_sel),
  TFR_Primo_Figlio   = format_coef(rob_twfe_1,    regressori_sel),
  TFR_Secondo_Figlio = format_coef(rob_twfe_2,    regressori_sel),
  Diff_1_vs_2        = format_coef(rob_twfe_diff, regressori_sel),
  row.names          = NULL,
  stringsAsFactors   = FALSE
)

cat("\n=== CONFRONTO TWFE PER ORDINE DI NASCITA + TEST FORMALE H0: b(tfr_1) = b(tfr_2) ===\n")
print(tabella_ordini, row.names = FALSE)

fit_ordini <- data.frame(
  `Variabile Dipendente` = c("tfr_tot (Totale)", "tfr_1 (Primo figlio)", "tfr_2 (Secondo figlio)"),
  `R2 Within`            = round(c(summary(mod_twfe)$r.squared["rsq"],
                                   summary(mod_twfe_1)$r.squared["rsq"],
                                   summary(mod_twfe_2)$r.squared["rsq"]), 4),
  `Adj. R2`              = round(c(summary(mod_twfe)$r.squared["adjrsq"],
                                   summary(mod_twfe_1)$r.squared["adjrsq"],
                                   summary(mod_twfe_2)$r.squared["adjrsq"]), 4),
  Osservazioni           = c(nobs(mod_twfe), nobs(mod_twfe_1), nobs(mod_twfe_2)),
  check.names            = FALSE,
  stringsAsFactors       = FALSE
)

cat("\n--- Statistiche di adattamento per Ordine di Nascita ---\n")
print(fit_ordini, row.names = FALSE)

# ==============================================================================
# 8B. CONTROLLO TEST MULTIPLI (CORREZIONE BENJAMINI-HOCHBERG, NOTA PAG. 42)
# ==============================================================================

p_all_twfe <- c(
  rob_twfe[regressori_sel,      "Pr(>|t|)"],
  rob_twfe_lag1[regressori_sel, "Pr(>|t|)"],
  rob_twfe_lag2[regressori_sel, "Pr(>|t|)"],
  rob_twfe_1[regressori_sel,    "Pr(>|t|)"],
  rob_twfe_2[regressori_sel,    "Pr(>|t|)"]
)
p_bh_globale <- p.adjust(p_all_twfe, method = "BH")
p_bh_modello <- p.adjust(rob_twfe[regressori_sel, "Pr(>|t|)"], method = "BH")

tabella_bh <- data.frame(
  Variabile         = regressori_sel,
  Stima_TWFE        = round(rob_twfe[regressori_sel, "Estimate"], 4),
  SE_Arellano       = round(rob_twfe[regressori_sel, "Std. Error"], 4),
  p_grezzo          = round(rob_twfe[regressori_sel, "Pr(>|t|)"], 4),
  p_BH_modello      = round(p_bh_modello, 4),
  p_BH_capitolo     = round(p_bh_globale[seq_len(k_reg)], 4),
  row.names         = NULL,
  stringsAsFactors  = FALSE
) %>%
  arrange(p_grezzo)

cat(sprintf("\n=== CONTROLLO TEST MULTIPLI (BH su %d coeff. TWFE base e su %d coeff. TWFE totali nel Cap. 2) ===\n",
            k_reg, length(p_all_twfe)))
print(tabella_bh, row.names = FALSE)

# ==============================================================================
# 8C. VERIFICA DI ROBUSTEZZA: INCLUSIONE PREZZI ABITAZIONI (prc_hpi_a, 28 PAESI)
# ==============================================================================

has_hpi <- file.exists(path_hpi_raw)
tabella_hpi_export <- NULL

if (!has_hpi) {
  warning("Snapshot non trovato: ", path_hpi_raw, ". Verifica di robustezza HPI saltata.")
} else {
  hpi_raw <- as.data.frame(readRDS(path_hpi_raw))
  tcol_hpi <- intersect(c("TIME_PERIOD", "time"), names(hpi_raw))[1]
  stopifnot(!is.na(tcol_hpi))
  
  if ("freq" %in% names(hpi_raw) && "A" %in% unique(hpi_raw$freq)) {
    hpi_raw <- hpi_raw[hpi_raw$freq == "A", , drop = FALSE]
  }
  
  hpi_raw$year <- as.integer(round(as.numeric(as.character(hpi_raw[[tcol_hpi]]))))
  hpi_df <- hpi_raw %>%
    filter(
      geo %in% unique(df$geo),
      year %in% unique(df$year),
      purchase == "TOTAL",
      unit == "RCH_A_AVG",
      !is.na(values)
    ) %>%
    transmute(
      geo             = as.character(geo),
      year            = year,
      prezzi_case_var = as.numeric(values)
    )
  
  stopifnot(
    nrow(hpi_df) > 0L,
    !any(duplicated(hpi_df[, c("geo", "year")]))
  )
  
  # Unione sul panel completo (preserva l'indice temporale esatto per il lag t-1)
  df_full_hpi <- df %>%
    left_join(hpi_df, by = c("geo", "year")) %>%
    arrange(geo, year)
  
  df_hpi <- df_full_hpi %>% filter(!is.na(prezzi_case_var))
  
  paesi_hpi_esclusi <- setdiff(unique(df$geo), unique(df_hpi$geo))
  cat("\n=== 8C. ROBUSTEZZA: PREZZI DELLE ABITAZIONI (prc_hpi_a, variazione annua %) ===\n")
  cat(sprintf(
    "Osservazioni valide HPI: %d su %d | Paesi inclusi: %d | Esclusi interamente: %s\n",
    nrow(df_hpi), nrow(df), length(unique(df_hpi$geo)),
    if (length(paesi_hpi_esclusi) == 0L) "nessuno" else paste(paesi_hpi_esclusi, collapse = ", ")
  ))
  cat(sprintf(
    "Descrittive prezzi_case_var (N=%d): Media = %.2f | SD = %.2f | Mediana = %.2f | Min = %.2f | Max = %.2f\n",
    nrow(df_hpi), mean(df_hpi$prezzi_case_var), sd(df_hpi$prezzi_case_var),
    median(df_hpi$prezzi_case_var), min(df_hpi$prezzi_case_var), max(df_hpi$prezzi_case_var)
  ))
  
  regressori_hpi <- c("prezzi_case_var", regressori_sel)
  
  # VIF Two-Way Within esatto su panel sbilanciato (residui da regressione su dummy Paese + Anno)
  X_tw_hpi <- as.data.frame(lapply(df_hpi[, regressori_hpi], function(col) {
    residuals(lm(col ~ factor(df_hpi$geo) + factor(df_hpi$year)))
  }))
  vif_hpi_tw <- round(diag(solve(cor(as.matrix(X_tw_hpi)))), 2)
  names(vif_hpi_tw) <- regressori_hpi
  cat(sprintf(
    "VIF Two-Way Within (sotto-campione HPI): prezzi_case_var = %.2f | Max su tutti i %d regressori = %.2f (%s)\n",
    vif_hpi_tw["prezzi_case_var"], length(regressori_hpi),
    max(vif_hpi_tw), names(which.max(vif_hpi_tw))
  ))
  
  pdata_hpi      <- pdata.frame(df_hpi,      index = c("geo", "year"))
  pdata_full_hpi <- pdata.frame(df_full_hpi, index = c("geo", "year"))
  
  # 1) Stesso sotto-campione (28 Paesi, N = 381) SENZA prezzi_case_var (controllo cambio campione)
  mod_hpi_base <- plm(form_panel, data = pdata_hpi, model = "within", effect = "twoways")
  rob_hpi_base <- coeftest(mod_hpi_base, vcov = vcovHC(mod_hpi_base, method = "arellano", type = "HC1", cluster = "group"))
  
  # 2) Stesso sotto-campione (28 Paesi, N = 381) CON prezzi_case_var (contemporaneo t)
  form_hpi_t <- as.formula(paste(target, "~", paste(regressori_hpi, collapse = " + ")))
  mod_hpi_t  <- plm(form_hpi_t, data = pdata_hpi, model = "within", effect = "twoways")
  rob_hpi_t  <- coeftest(mod_hpi_t, vcov = vcovHC(mod_hpi_t, method = "arellano", type = "HC1", cluster = "group"))
  
  # 3) Specificazione ritardata (t - 1) su tutti i 24 regressori (usa pdata_full_hpi per lag di calendario esatti)
  form_hpi_lag1 <- as.formula(paste(target, "~", paste(paste0("lag(", regressori_hpi, ", 1)"), collapse = " + ")))
  mod_hpi_lag1  <- plm(form_hpi_lag1, data = pdata_full_hpi, model = "within", effect = "twoways")
  rob_hpi_lag1  <- coeftest(mod_hpi_lag1, vcov = vcovHC(mod_hpi_lag1, method = "arellano", type = "HC1", cluster = "group"))
  rownames(rob_hpi_lag1) <- sub("^lag\\((.+), [0-9]+\\)$", "\\1", rownames(rob_hpi_lag1))
  
  n_paesi_base <- length(unique(df$geo))
  n_paesi_hpi  <- length(unique(df_hpi$geo))
  n_paesi_lag1 <- pdim(mod_hpi_lag1)$nT$n
  
  tabella_hpi <- data.frame(
    Variabile            = regressori_hpi,
    `TWFE Base (29 P.)`  = format_coef(rob_twfe,     regressori_hpi),
    `28 P. senza HPI`    = format_coef(rob_hpi_base, regressori_hpi),
    `28 P. + HPI (t)`    = format_coef(rob_hpi_t,    regressori_hpi),
    `28 P. + HPI (t-1)`  = format_coef(rob_hpi_lag1, regressori_hpi),
    check.names          = FALSE,
    row.names            = NULL,
    stringsAsFactors     = FALSE
  )
  
  fit_hpi_rows <- data.frame(
    Variabile            = c("R2 Within", "Adj. R2", "Osservazioni", "Paesi"),
    `TWFE Base (29 P.)`  = c(sprintf("%.4f", summary(mod_twfe)$r.squared["rsq"]),
                             sprintf("%.4f", summary(mod_twfe)$r.squared["adjrsq"]),
                             as.character(nobs(mod_twfe)),
                             as.character(n_paesi_base)),
    `28 P. senza HPI`    = c(sprintf("%.4f", summary(mod_hpi_base)$r.squared["rsq"]),
                             sprintf("%.4f", summary(mod_hpi_base)$r.squared["adjrsq"]),
                             as.character(nobs(mod_hpi_base)),
                             as.character(n_paesi_hpi)),
    `28 P. + HPI (t)`    = c(sprintf("%.4f", summary(mod_hpi_t)$r.squared["rsq"]),
                             sprintf("%.4f", summary(mod_hpi_t)$r.squared["adjrsq"]),
                             as.character(nobs(mod_hpi_t)),
                             as.character(n_paesi_hpi)),
    `28 P. + HPI (t-1)`  = c(sprintf("%.4f", summary(mod_hpi_lag1)$r.squared["rsq"]),
                             sprintf("%.4f", summary(mod_hpi_lag1)$r.squared["adjrsq"]),
                             as.character(nobs(mod_hpi_lag1)),
                             as.character(n_paesi_lag1)),
    check.names          = FALSE,
    stringsAsFactors     = FALSE
  )
  
  tabella_hpi_export <- bind_rows(tabella_hpi, fit_hpi_rows)
  
  cat("\n--- Dettaglio prezzi_case_var (t e t-1) ---\n")
  cat(sprintf("  Contemporaneo (t)   : b = %.4f, SE = %.4f, t = %.3f, p = %.4f\n",
              rob_hpi_t["prezzi_case_var", "Estimate"],
              rob_hpi_t["prezzi_case_var", "Std. Error"],
              rob_hpi_t["prezzi_case_var", "t value"],
              rob_hpi_t["prezzi_case_var", "Pr(>|t|)"]))
  cat(sprintf("  Ritardato (t - 1)   : b = %.4f, SE = %.4f, t = %.3f, p = %.4f\n\n",
              rob_hpi_lag1["prezzi_case_var", "Estimate"],
              rob_hpi_lag1["prezzi_case_var", "Std. Error"],
              rob_hpi_lag1["prezzi_case_var", "t value"],
              rob_hpi_lag1["prezzi_case_var", "Pr(>|t|)"]))
  
  cat("--- Tabella di confronto robustezza HPI ---\n")
  print(tabella_hpi_export, row.names = FALSE)
}

# --- GRAFICO 2: Intervalli di confidenza al 95% per ordine di nascita (tfr_1 vs tfr_2) ---
vars_focus <- intersect(
  c("eta_primo_figlio", "sovraffollamento_abitativo", "disocc_femm",
    "tasso_divorzi", "istruzione_terz_f", "spesa_famiglia_pil",
    "asili_nido_0_2", "contratti_termine_giovani", "gender_pay_gap"),
  regressori_sel
)

estrai_ci <- function(ct_obj, label_mod) {
  sub_ct <- ct_obj[vars_focus, , drop = FALSE]
  data.frame(
    Modello   = label_mod,
    Variabile = rownames(sub_ct),
    Stima     = sub_ct[, "Estimate"],
    SE        = sub_ct[, "Std. Error"],
    CI_low    = sub_ct[, "Estimate"] - 1.96 * sub_ct[, "Std. Error"],
    CI_high   = sub_ct[, "Estimate"] + 1.96 * sub_ct[, "Std. Error"],
    stringsAsFactors = FALSE
  )
}

df_plot_ordini <- rbind(
  estrai_ci(rob_twfe_1, "TFR Primo Figlio (tfr_1)"),
  estrai_ci(rob_twfe_2, "TFR Secondo Figlio (tfr_2)")
)

g2_ordini <- ggplot(df_plot_ordini, aes(x = Stima, y = reorder(Variabile, abs(Stima)), color = Modello)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.7) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.28,
                orientation = "y", position = position_dodge(width = 0.55), linewidth = 0.9) +
  geom_point(position = position_dodge(width = 0.55), size = 2.8) +
  scale_color_manual(values = c("TFR Primo Figlio (tfr_1)"   = "#2166AC",
                                "TFR Secondo Figlio (tfr_2)" = "#B2182B")) +
  labs(
    title    = "Determinanti della Fecondità per Ordine di Nascita\n(TWFE, IC 95% Arellano)",
    subtitle = "Confronto tra passaggio al primo figlio (tfr_1) e al secondo figlio (tfr_2)",
    x        = "Coefficiente Stimato (IC 95%)",
    y        = NULL,
    color    = NULL
  ) +
  tema_tesi(base_size = 10.5)

print(g2_ordini)

# ==============================================================================
# 9. GRAFICI AGGIUNTIVI PER IL CAPITOLO ECONOMETRICO
# ==============================================================================

vars_confronto_mod <- intersect(
  c("eta_primo_figlio", "sovraffollamento_abitativo", "disocc_femm",
    "tasso_divorzi", "istruzione_terz_f", "spesa_famiglia_pil",
    "inflazione_hicp"),
  regressori_sel
)

estrai_mod_plot <- function(ct_obj, nome_mod) {
  sub <- ct_obj[vars_confronto_mod, , drop = FALSE]
  data.frame(
    Modello   = nome_mod,
    Variabile = rownames(sub),
    Stima     = sub[, "Estimate"],
    CI_low    = sub[, "Estimate"] - 1.96 * sub[, "Std. Error"],
    CI_high   = sub[, "Estimate"] + 1.96 * sub[, "Std. Error"],
    stringsAsFactors = FALSE
  )
}

# --- GRAFICO 3: Confronto Coefficienti tra i 4 Modelli Panel ---
df_plot_4mod <- rbind(
  estrai_mod_plot(rob_pooled, "1. Pooled OLS"),
  estrai_mod_plot(rob_fe,     "2. One-Way FE"),
  estrai_mod_plot(rob_re,     "3. Random Effects"),
  estrai_mod_plot(rob_twfe,   "4. Two-Way FE (TWFE)")
)

g3_4mod <- ggplot(df_plot_4mod, aes(x = Stima, y = Variabile, color = Modello)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.7) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.30,
                orientation = "y", position = position_dodge(width = 0.65), linewidth = 0.85) +
  geom_point(position = position_dodge(width = 0.65), size = 2.5) +
  scale_color_manual(values = c(
    "1. Pooled OLS"        = "#636363",
    "2. One-Way FE"        = "#2166AC",
    "3. Random Effects"    = "#1B7837",
    "4. Two-Way FE (TWFE)" = "#B2182B"
  )) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  labs(
    title    = "Confronto delle Stime tra Specificazioni Panel\n(IC 95% Arellano)",
    subtitle = "Sensibilità dei coefficienti all'introduzione degli effetti fissi Paese e Anno",
    x        = "Coefficiente Stimato (IC 95%)",
    y        = NULL,
    color    = NULL
  ) +
  tema_tesi(base_size = 10.5)

print(g3_4mod)

# --- GRAFICO 4: Effetti Fissi Individuali per Paese (blu = positivo, rosso = negativo) ---
ef_paesi <- fixef(mod_twfe, effect = "individual")
df_ef_paesi <- data.frame(
  Paese         = names(ef_paesi),
  Effetto_Paese = as.numeric(ef_paesi) - mean(as.numeric(ef_paesi)),
  stringsAsFactors = FALSE
) %>%
  arrange(Effetto_Paese)

g4_ef_paesi <- ggplot(df_ef_paesi, aes(x = Effetto_Paese, y = reorder(Paese, Effetto_Paese),
                                       fill = Effetto_Paese > 0)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.7) +
  geom_col(width = 0.74, show.legend = FALSE) +
  geom_text(
    aes(
      label = sprintf("%+.3f", Effetto_Paese),
      hjust = ifelse(Effetto_Paese >= 0, -0.15, 1.15)
    ),
    size = 2.9, fontface = "bold", color = "grey15"
  ) +
  scale_fill_manual(values = c("TRUE" = "#2166AC", "FALSE" = "#B2182B")) +
  scale_x_continuous(expand = expansion(mult = c(0.18, 0.18))) +
  labs(
    title    = "Effetti Fissi Individuali Stimati nel Modello TWFE (Media = 0)",
    subtitle = sprintf("Componente strutturale non osservata del TFR nazionale a parità di %d regressori", k_reg),
    x        = "Effetto Fisso Nazionale (Delta TFR rispetto alla media del campione)",
    y        = "Paese"
  ) +
  tema_tesi(base_size = 10)

print(g4_ef_paesi)

# --- GRAFICO 5: Confronto Dinamico Completo (Tutti i Regressori: t, t - 1, t - 2) ---
estrai_tutti_lag <- function(ct_obj, nome_mod) {
  data.frame(
    Modello   = nome_mod,
    Variabile = rownames(ct_obj),
    Stima     = ct_obj[, "Estimate"],
    SE        = ct_obj[, "Std. Error"],
    CI_low    = ct_obj[, "Estimate"] - 1.96 * ct_obj[, "Std. Error"],
    CI_high   = ct_obj[, "Estimate"] + 1.96 * ct_obj[, "Std. Error"],
    stringsAsFactors = FALSE
  )
}

df_plot_lag_all <- rbind(
  estrai_tutti_lag(rob_twfe,      "1. Contemporaneo (t)"),
  estrai_tutti_lag(rob_twfe_lag1, "2. Ritardato (t - 1)"),
  estrai_tutti_lag(rob_twfe_lag2, "3. Ritardato (t - 2)")
)

g5_lag_all <- ggplot(df_plot_lag_all, aes(x = Stima, y = Modello, color = Modello)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.65) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.28,
                orientation = "y", linewidth = 0.8) +
  geom_point(size = 2.2) +
  facet_wrap(~ Variabile, scales = "free_x", ncol = 2) +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
  scale_color_manual(values = c(
    "1. Contemporaneo (t)" = "#08306B",
    "2. Ritardato (t - 1)" = "#D95F02",
    "3. Ritardato (t - 2)" = "#1B9E77"
  )) +
  labs(
    title    = sprintf("Confronto Dinamico su Tutti i %d Regressori: Lag t, t - 1 e t - 2", k_reg),
    subtitle = "Stime puntuali e IC 95% (SE robusti Arellano, scale orizzontali libere per variabile)",
    x        = "Coefficiente Stimato",
    y        = NULL,
    color    = NULL
  ) +
  tema_tesi(base_size = 9.5) +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    strip.text   = element_text(size = 8.5, face = "bold")
  )

print(g5_lag_all)

# --- GRAFICO 6: Traiettoria Dinamica degli Effetti (t -> t - 1 -> t - 2) ---
vars_lag_focus <- intersect(
  c("eta_primo_figlio", "sovraffollamento_abitativo", "disocc_femm",
    "tasso_divorzi", "spesa_famiglia_pil", "inflazione_affitti"),
  regressori_sel
)

df_traj_lag <- df_plot_lag_all %>%
  filter(Variabile %in% vars_lag_focus) %>%
  mutate(Lag_Num = case_when(
    Modello == "1. Contemporaneo (t)" ~ 0,
    Modello == "2. Ritardato (t - 1)" ~ 1,
    Modello == "3. Ritardato (t - 2)" ~ 2
  ))

g6_traj <- ggplot(df_traj_lag, aes(x = Lag_Num, y = Stima)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.65) +
  geom_ribbon(aes(ymin = CI_low, ymax = CI_high), fill = "#2166AC", alpha = 0.22) +
  geom_line(color = "#08306B", linewidth = 1.05) +
  geom_point(color = "#B2182B", size = 2.8) +
  facet_wrap(~ Variabile, scales = "free_y", ncol = 2) +
  scale_x_continuous(breaks = c(0, 1, 2), labels = c("t (0)", "t - 1", "t - 2")) +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 4)) +
  labs(
    title    = "Traiettoria Dinamica degli Effetti al Variare del Ritardo (t, t - 1, t - 2)",
    subtitle = "Evoluzione del coefficiente stimato con banda di confidenza al 95% (SE Arellano)",
    x        = "Ritardo Temporale del Regressore",
    y        = "Coefficiente Stimato"
  ) +
  tema_tesi(base_size = 10)

print(g6_traj)

# --- GRAFICO 7: Osservati vs Predetti (Bontà di Adattamento Complessiva TWFE) ---
df_fit <- data.frame(
  geo       = df$geo,
  year      = df$year,
  Osservato = as.numeric(pdata$tfr_tot),
  Predetto  = as.numeric(pdata$tfr_tot - residuals(mod_twfe))
)

r2_complessivo <- cor(df_fit$Osservato, df_fit$Predetto)^2
r2_within_twfe <- as.numeric(summary(mod_twfe)$r.squared["rsq"])
cat(sprintf("\n[INFO ADATTAMENTO TWFE] R2 complessivo (inclusi FE Paese+Anno) = %.4f | R2 within (solo %d regressori) = %.4f\n",
            r2_complessivo, k_reg, r2_within_twfe))

g7_fit <- ggplot(df_fit, aes(x = Predetto, y = Osservato)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#B2182B", linewidth = 0.95) +
  geom_point(alpha = 0.72, color = "#2166AC", size = 2.2) +
  labs(
    title    = "Adattamento Complessivo del Modello TWFE: TFR Osservato vs Predetto",
    subtitle = sprintf("Include effetti fissi Paese e Anno (N = %d; R2 tot. = %.3f, R2 within = %.3f)",
                       nrow(df_fit), r2_complessivo, r2_within_twfe),
    x        = "TFR Predetto dal Modello TWFE",
    y        = "TFR Osservato"
  ) +
  tema_tesi(base_size = 10.5)

print(g7_fit)

# ==============================================================================
# 10. ESPORTAZIONE TABELLE (.tex) E GRAFICI PDF VETTORIALI (A4, 16 cm)
# ==============================================================================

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

salva_tabella_tex_03 <- function(df_tab, nome_file, caption, label, longtable = FALSE, fit_width = FALSE, midrule_before = NULL) {
  df_out <- as.data.frame(df_tab, stringsAsFactors = FALSE, check.names = FALSE)
  rownames(df_out) <- NULL
  for (j in seq_along(df_out)) {
    if (is.character(df_out[[j]]) || is.factor(df_out[[j]])) {
      df_out[[j]] <- escape_latex_vec(df_out[[j]])
    }
  }
  col_names_esc <- escape_latex_vec(names(df_out))
  
  tab_tex <- as.character(knitr::kable(
    df_out,
    format    = "latex",
    booktabs  = TRUE,
    longtable = longtable,
    row.names = FALSE,
    col.names = col_names_esc,
    escape    = FALSE,
    caption   = caption,
    label     = label
  ))
  if (!is.null(midrule_before)) {
    pat <- paste0("(", escape_latex_vec(midrule_before), " &)")
    tab_tex <- sub(pat, "\\\\midrule\n\\1", tab_tex)
  }
  if (fit_width && !longtable) {
    tab_tex <- sub("\\\\begin\\{tabular\\}", "\\\\resizebox{\\\\textwidth}{!}{\\\\begin{tabular}", tab_tex)
    tab_tex <- sub("\\\\end\\{tabular\\}", "\\\\end{tabular}}", tab_tex)
  }
  writeLines(tab_tex, file.path(dir_tab_03, nome_file))
}

salva_pdf_03 <- function(plot_obj, nome_file, width_cm = 16, height_cm = 11) {
  percorso <- file.path(dir_gfx_03, nome_file)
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

# --- 10.1 Tabelle LaTeX ---

tabella_test_diagnostici <- data.frame(
  Test = c(
    "Test F effetti fissi individuali (FE vs Pooled OLS)",
    "Test F effetti fissi temporali (TWFE vs One-Way FE)",
    "Test di Hausman (One-Way FE vs Random Effects)",
    "Correlazione seriale Breusch-Godfrey / Wooldridge (TWFE)",
    "Dipendenza trasversale Pesaran CD (One-Way FE)",
    "Dipendenza trasversale Pesaran CD (Two-Way FE)",
    "Eteroschedasticità Breusch-Pagan studentizzato"
  ),
  Statistica = round(c(
    as.numeric(f_ind$statistic),
    as.numeric(f_time$statistic),
    as.numeric(haus$statistic),
    as.numeric(bg_test$statistic),
    as.numeric(cd_fe$statistic),
    as.numeric(cd_twfe$statistic),
    as.numeric(bp_test$statistic)
  ), 3),
  `P-value` = format.pval(c(
    f_ind$p.value,
    f_time$p.value,
    haus$p.value,
    bg_test$p.value,
    cd_fe$p.value,
    cd_twfe$p.value,
    bp_test$p.value
  ), digits = 3, eps = 1e-4),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

salva_tabella_tex_03(
  df_tab    = tabella_test_diagnostici,
  nome_file = "tab_test_diagnostici.tex",
  caption   = "Test formali di specificazione panel e diagnostica dei residui",
  label     = "test_diagnostici",
  fit_width = TRUE
)

vif_tw_ord <- sort(vif_tw, decreasing = TRUE)
tabella_vif_tw <- data.frame(
  Variabile            = names(vif_tw_ord),
  `VIF Two-Way Within` = as.numeric(vif_tw_ord),
  row.names            = NULL,
  check.names          = FALSE,
  stringsAsFactors     = FALSE
)

salva_tabella_tex_03(
  df_tab    = tabella_vif_tw,
  nome_file = "tab_vif_twoway.tex",
  caption   = sprintf("Variance Inflation Factor (VIF) nella trasformazione Two-Way Within sui %d regressori validati", k_reg),
  label     = "vif_twoway"
)

tab_mod_export <- tabella_modelli %>%
  rename(
    `Pooled OLS`     = Pooled_OLS,
    `One-Way FE`     = FE_OneWay,
    `Random Effects` = Random_Eff,
    `Two-Way FE`     = TWFE
  )

salva_tabella_tex_03(
  df_tab    = tab_mod_export,
  nome_file = "tab_confronto_4_modelli.tex",
  caption   = "Stime dei quattro modelli econometrici panel statici su \\texttt{tfr\\_tot} (errori standard robusti clusterizzati per Paese tra parentesi; \\texttt{reddito\\_mediano\\_pps} in migliaia PPS, \\texttt{densita\\_popolazione} e \\texttt{spesa\\_famiglia\\_pps\\_hab} divise per 100)",
  label     = "confronto_4_modelli",
  fit_width = TRUE
)

fit_stats_export <- fit_stats %>%
  rename(`R2 Within/Tot` = R2, `Adj. R2` = Adj_R2, `Oss.` = N_Oss)

salva_tabella_tex_03(
  df_tab    = fit_stats_export,
  nome_file = "tab_fit_4_modelli.tex",
  caption   = "Statistiche di adattamento dei quattro modelli panel statici",
  label     = "fit_4_modelli"
)

tab_lag_export <- tabella_lag %>%
  rename(
    `TWFE Contemp. (t)`    = TWFE_Contemp_t,
    `TWFE Ritardato (t-1)` = TWFE_Ritardato_t1,
    `TWFE Ritardato (t-2)` = TWFE_Ritardato_t2
  )

salva_tabella_tex_03(
  df_tab    = tab_lag_export,
  nome_file = "tab_confronto_lag.tex",
  caption   = "Stime TWFE con specificazione contemporanea ($t$) e ritardata ($t-1$ e $t-2$) su \\texttt{tfr\\_tot} (SE robusti Arellano; stesse scale di Tabella~\\ref{tab:confronto_4_modelli})",
  label     = "confronto_lag",
  fit_width = TRUE
)

salva_tabella_tex_03(
  df_tab    = fit_lag,
  nome_file = "tab_fit_lag.tex",
  caption   = "Statistiche di adattamento del modello TWFE al variare del ritardo temporale",
  label     = "fit_lag"
)

tab_ord_export <- tabella_ordini %>%
  rename(
    `TFR Totale`            = TFR_Totale,
    `Primo Figlio`          = TFR_Primo_Figlio,
    `Secondo Figlio`        = TFR_Secondo_Figlio,
    `Diff. (tfr_1 - tfr_2)` = Diff_1_vs_2
  )

salva_tabella_tex_03(
  df_tab    = tab_ord_export,
  nome_file = "tab_confronto_ordini.tex",
  caption   = "Stime TWFE disaggregate per ordine di nascita (\\texttt{tfr\\_tot}, \\texttt{tfr\\_1}, \\texttt{tfr\\_2}) e test formale di uguaglianza dei coefficienti ($H_0: \\beta^{(1)} = \\beta^{(2)}$ tramite regressione TWFE su \\texttt{tfr\\_1 - tfr\\_2}, $N = 400$)",
  label     = "confronto_ordini",
  fit_width = TRUE
)

salva_tabella_tex_03(
  df_tab    = fit_ordini,
  nome_file = "tab_fit_ordini.tex",
  caption   = "Statistiche di adattamento delle stime TWFE per ordine di nascita",
  label     = "fit_ordini"
)

tab_bh_export <- tabella_bh %>%
  rename(
    `Stima TWFE`     = Stima_TWFE,
    `SE Arellano`    = SE_Arellano,
    `p grezzo`       = p_grezzo,
    `p BH (modello)` = p_BH_modello,
    `p BH (Cap. 2)`  = p_BH_capitolo
  )

salva_tabella_tex_03(
  df_tab    = tab_bh_export,
  nome_file = "tab_robustezza_bh.tex",
  caption   = sprintf("Verifica di robustezza ai test multipli (Benjamini-Hochberg) sulle stime TWFE statiche: correzione sui %d regressori del modello e su tutti i %d coefficienti TWFE stimati nel Capitolo 2",
                      k_reg, length(p_all_twfe)),
  label     = "robustezza_bh",
  fit_width = TRUE
)

if (!is.null(tabella_hpi_export)) {
  salva_tabella_tex_03(
    df_tab         = tabella_hpi_export,
    nome_file      = "tab_robustezza_hpi.tex",
    caption        = "Verifica di robustezza su 28 Paesi (esclusa Grecia) con inclusione della variazione annua dei prezzi delle abitazioni (\\texttt{prezzi\\_case\\_var}, tabella Eurostat \\texttt{prc\\_hpi\\_a}; SE robusti Arellano)",
    label          = "robustezza_hpi",
    fit_width      = TRUE,
    midrule_before = "R2 Within"
  )
}

# --- 10.2 Grafici PDF vettoriali (16 cm di larghezza per pagina A4) ---

salva_pdf_03(g1_ef_anni,  "ef_anni_twfe.pdf",                                      width_cm = 16, height_cm = 9.5)
salva_pdf_03(g2_ordini,   "confronto_ordini_ci.pdf",                               width_cm = 16, height_cm = 11.0)
salva_pdf_03(g3_4mod,     "confronto_4_modelli_ci.pdf",                            width_cm = 16, height_cm = 11.5)
salva_pdf_03(g4_ef_paesi, "ef_paesi_twfe.pdf",                                     width_cm = 16, height_cm = 16.5)
salva_pdf_03(g5_lag_all,  sprintf("confronto_dinamico_%d_lag.pdf", k_reg),         width_cm = 16, height_cm = 22.0)
salva_pdf_03(g6_traj,     "traiettoria_dinamica_focus.pdf",                        width_cm = 16, height_cm = 14.5)
salva_pdf_03(g7_fit,      "osservati_vs_predetti_twfe.pdf",                        width_cm = 16, height_cm = 11.5)

n_tab_salvate <- if (is.null(tabella_hpi_export)) 9L else 10L
cat("\n==============================================================================\n")
cat("ESPORTAZIONE COMPLETATA (TABELLE .tex E GRAFICI PDF VETTORIALI 16 cm):\n")
cat(sprintf(" - %d tabelle .tex salvate in: %s\n", n_tab_salvate, normalizePath(dir_tab_03, mustWork = FALSE)))
cat(" - 7 grafici .pdf salvati in:", normalizePath(dir_gfx_03, mustWork = FALSE), "\n")
cat("==============================================================================\n")