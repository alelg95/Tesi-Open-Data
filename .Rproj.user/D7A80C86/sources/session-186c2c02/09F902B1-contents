# ==============================================================================
# SCRIPT 3: ANALISI ECONOMETRICA PANEL (STATICA, DINAMICA E PER ORDINE DI NASCITA)
# Input:  panel_tesi_0NA_definitivo.csv (N = 29 Paesi, 2010-2023, NT = 406)
# Output: Stampe diagnostiche complete su console R e 7 grafici in RStudio Plots
#         8 tabelle LaTeX in 10_images/tables/03_Modelli_Panel/
#         7 grafici PNG in 10_images/graphics/03_Modelli_Panel/
# ==============================================================================

library(dplyr)
library(plm)
library(lmtest)
library(sandwich)
library(car)
library(ggplot2)
library(knitr)

# 1. Caricamento dataset e dichiarazione struttura Panel (N = 29, T = 14)
df <- read.csv("panel_tesi_0NA_definitivo.csv") %>%
  arrange(geo, year)

pdata <- pdata.frame(df, index = c("geo", "year"))

target <- "tfr_tot"
escludi <- c("geo", "year", target, "tfr_1", "tfr_2",
             "quota_primo_figlio", "quota_secondo_figlio", "disocc_giovanile")
regressori_sel <- setdiff(names(df), escludi) # 21 regressori validati (mantenuta disocc_femm)

form_panel <- as.formula(paste(target, "~", paste(regressori_sel, collapse = " + ")))

# Funzione helper per formattare coefficiente + stelle di significatività + (SE robusto Arellano)
format_coef <- function(ct_obj, vars) {
  sapply(vars, function(v) {
    if (!v %in% rownames(ct_obj)) return("")
    b  <- ct_obj[v, "Estimate"]
    se <- ct_obj[v, "Std. Error"]
    p  <- ct_obj[v, "Pr(>|t|)"]
    stars <- ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.10, "*", "")))
    sprintf("%.4f%s (%.4f)", b, stars, se)
  })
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

cat("\n=== 1. TEST F PER EFFETTI FISSI INDIVIDUALI (FE vs POOLED OLS) ===\n")
print(pFtest(mod_fe, mod_pooled))

cat("\n=== 2. TEST F PER EFFETTI FISSI TEMPORALI (TWFE vs ONE-WAY FE) ===\n")
print(pFtest(mod_twfe, mod_fe))

cat("\n=== 3. TEST DI HAUSMAN (ONE-WAY FE vs RANDOM EFFECTS) ===\n")
print(phtest(mod_fe, mod_re))

# Verifica VIF Two-Way Within (depurando sia da medie Paese che da medie Anno)
df_tw_within <- df %>%
  group_by(geo) %>%
  mutate(across(all_of(c(target, regressori_sel)), ~ .x - mean(.x))) %>%
  group_by(year) %>%
  mutate(across(all_of(c(target, regressori_sel)), ~ .x - mean(.x))) %>%
  ungroup()

vif_tw <- round(vif(lm(form_panel, data = df_tw_within))[regressori_sel], 2)
cat("\n=== VIF TWO-WAY WITHIN (21 REGRESSORI DEPURATI DA PAESE E ANNO) ===\n")
print(sort(vif_tw, decreasing = TRUE))

# ==============================================================================
# 4. DIAGNOSTICA DEI RESIDUI (AUTOCORRELAZIONE, DIPENDENZA TRASVERSALE, ETEROSCH.)
# ==============================================================================

cat("\n=== 4A. TEST DI CORRELAZIONE SERIALE DI BREUSCH-GODFREY / WOOLDRIDGE (TWFE) ===\n")
print(pbgtest(mod_twfe))

cat("\n=== 4B. TEST DI DIPENDENZA TRASVERSALE DI PESARAN CD (FE vs TWFE) ===\n")
cat("--- Su One-Way FE ---\n")
print(pcdtest(mod_fe, test = "cd"))
cat("--- Su Two-Way FE ---\n")
print(pcdtest(mod_twfe, test = "cd"))

cat("\n=== 4C. TEST DI ETEROSCHEDASTICITÀ DI BREUSCH-PAGAN ===\n")
print(bptest(form_panel, data = df, studentize = TRUE))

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
  row.names  = NULL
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
  N_Oss   = c(nobs(mod_pooled), nobs(mod_fe), nobs(mod_re), nobs(mod_twfe))
)
print(fit_stats, row.names = FALSE)

# ==============================================================================
# 6. GRAFICO 1: EFFETTI FISSI TEMPORALI (TWFE: SHOCK COMUNI EUROPEI 2010-2023)
# ==============================================================================

ef_anni <- fixef(mod_twfe, effect = "time")
df_ef_anni <- data.frame(
  Anno = as.numeric(names(ef_anni)),
  Effetto_Tempo = as.numeric(ef_anni) - as.numeric(ef_anni)[1]
)

print(
  ggplot(df_ef_anni, aes(x = Anno, y = Effetto_Tempo)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_line(color = "#B2182B", linewidth = 1.1) +
    geom_point(color = "#B2182B", size = 3) +
    geom_text(aes(label = round(Effetto_Tempo, 3)), vjust = -0.8, size = 3) +
    scale_x_continuous(breaks = 2010:2023) +
    labs(
      title = "Effetti Fissi Temporali Stimati nel Modello TWFE (Base: 2010 = 0)",
      subtitle = "Variazione media comune del TFR europeo al netto dei 21 regressori e degli effetti Paese",
      x = "Anno",
      y = "Effetto Fisso Temporale (Delta TFR vs 2010)"
    ) +
    theme_minimal()
)

# ==============================================================================
# 7. ESTENSIONE A: TWFE CONTEMPORANEO (t) VS RITARDATI (t - 1 E t - 2)
# ==============================================================================

# Ritardo t - 1
regressori_lag1 <- paste0("lag(", regressori_sel, ", 1)")
form_lag1 <- as.formula(paste("tfr_tot ~", paste(regressori_lag1, collapse = " + ")))
mod_twfe_lag1 <- plm(form_lag1, data = pdata, model = "within", effect = "twoways")
rob_twfe_lag1 <- coeftest(mod_twfe_lag1, vcov = vcovHC(mod_twfe_lag1, method = "arellano", type = "HC1", cluster = "group"))
rownames(rob_twfe_lag1) <- regressori_sel

# Ritardo t - 2
regressori_lag2 <- paste0("lag(", regressori_sel, ", 2)")
form_lag2 <- as.formula(paste("tfr_tot ~", paste(regressori_lag2, collapse = " + ")))
mod_twfe_lag2 <- plm(form_lag2, data = pdata, model = "within", effect = "twoways")
rob_twfe_lag2 <- coeftest(mod_twfe_lag2, vcov = vcovHC(mod_twfe_lag2, method = "arellano", type = "HC1", cluster = "group"))
rownames(rob_twfe_lag2) <- regressori_sel

tabella_lag <- data.frame(
  Variabile         = regressori_sel,
  TWFE_Contemp_t    = format_coef(rob_twfe,      regressori_sel),
  TWFE_Ritardato_t1 = format_coef(rob_twfe_lag1, regressori_sel),
  TWFE_Ritardato_t2 = format_coef(rob_twfe_lag2, regressori_sel),
  row.names         = NULL
)

cat("\n=== CONFRONTO TWFE CONTEMPORANEO (t, N=406) VS RITARDATI (t-1, N=377 E t-2, N=348) ===\n")
print(tabella_lag, row.names = FALSE)

cat("\n--- Statistiche di adattamento (t vs t-1 vs t-2) ---\n")
print(data.frame(
  Specificazione = c("TWFE Contemporaneo (t)", "TWFE Ritardato (t-1)", "TWFE Ritardato (t-2)"),
  R2_Within      = round(c(summary(mod_twfe)$r.squared["rsq"],
                           summary(mod_twfe_lag1)$r.squared["rsq"],
                           summary(mod_twfe_lag2)$r.squared["rsq"]), 4),
  Adj_R2         = round(c(summary(mod_twfe)$r.squared["adjrsq"],
                           summary(mod_twfe_lag1)$r.squared["adjrsq"],
                           summary(mod_twfe_lag2)$r.squared["adjrsq"]), 4),
  Osservazioni   = c(nobs(mod_twfe), nobs(mod_twfe_lag1), nobs(mod_twfe_lag2))
), row.names = FALSE)

# ==============================================================================
# 8. ESTENSIONE B: SCOMPOSIZIONE PER ORDINE DI NASCITA (TFR_TOT vs TFR_1 vs TFR_2)
# ==============================================================================

form_tfr1 <- as.formula(paste("tfr_1 ~", paste(regressori_sel, collapse = " + ")))
form_tfr2 <- as.formula(paste("tfr_2 ~", paste(regressori_sel, collapse = " + ")))

mod_twfe_1 <- plm(form_tfr1, data = pdata, model = "within", effect = "twoways")
mod_twfe_2 <- plm(form_tfr2, data = pdata, model = "within", effect = "twoways")

rob_twfe_1 <- coeftest(mod_twfe_1, vcov = vcovHC(mod_twfe_1, method = "arellano", type = "HC1", cluster = "group"))
rob_twfe_2 <- coeftest(mod_twfe_2, vcov = vcovHC(mod_twfe_2, method = "arellano", type = "HC1", cluster = "group"))

tabella_ordini <- data.frame(
  Variabile          = regressori_sel,
  TFR_Totale         = format_coef(rob_twfe,   regressori_sel),
  TFR_Primo_Figlio   = format_coef(rob_twfe_1, regressori_sel),
  TFR_Secondo_Figlio = format_coef(rob_twfe_2, regressori_sel),
  row.names          = NULL
)

cat("\n=== CONFRONTO TWFE PER ORDINE DI NASCITA: TFR_TOT vs TFR_1 vs TFR_2 ===\n")
print(tabella_ordini, row.names = FALSE)

cat("\n--- Statistiche di adattamento per Ordine di Nascita ---\n")
print(data.frame(
  Variabile_Dipendente = c("tfr_tot (Totale)", "tfr_1 (Primo figlio)", "tfr_2 (Secondo figlio)"),
  R2_Within            = round(c(summary(mod_twfe)$r.squared["rsq"],
                                 summary(mod_twfe_1)$r.squared["rsq"],
                                 summary(mod_twfe_2)$r.squared["rsq"]), 4),
  Adj_R2               = round(c(summary(mod_twfe)$r.squared["adjrsq"],
                                 summary(mod_twfe_1)$r.squared["adjrsq"],
                                 summary(mod_twfe_2)$r.squared["adjrsq"]), 4),
  Osservazioni         = c(nobs(mod_twfe), nobs(mod_twfe_1), nobs(mod_twfe_2))
), row.names = FALSE)

# --- GRAFICO 2: Intervalli di confidenza al 95% per ordine di nascita (tfr_1 vs tfr_2) ---
vars_focus <- c("eta_primo_figlio", "sovraffollamento_abitativo", "disocc_femm",
                "tasso_divorzi", "istruzione_terz_f", "spesa_famiglia_pil",
                "asili_nido_0_2", "contratti_termine_giovani")

estrai_ci <- function(ct_obj, label_mod) {
  sub_ct <- ct_obj[vars_focus, ]
  data.frame(
    Modello   = label_mod,
    Variabile = rownames(sub_ct),
    Stima     = sub_ct[, "Estimate"],
    SE        = sub_ct[, "Std. Error"],
    CI_low    = sub_ct[, "Estimate"] - 1.96 * sub_ct[, "Std. Error"],
    CI_high   = sub_ct[, "Estimate"] + 1.96 * sub_ct[, "Std. Error"]
  )
}

df_plot_ordini <- rbind(
  estrai_ci(rob_twfe_1, "TFR Primo Figlio (tfr_1)"),
  estrai_ci(rob_twfe_2, "TFR Secondo Figlio (tfr_2)")
)

print(
  ggplot(df_plot_ordini, aes(x = Stima, y = reorder(Variabile, abs(Stima)), color = Modello)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.22,
                  orientation = "y", position = position_dodge(width = 0.5), linewidth = 0.8) +
    geom_point(position = position_dodge(width = 0.5), size = 2.8) +
    scale_color_manual(values = c("TFR Primo Figlio (tfr_1)" = "#2166AC",
                                  "TFR Secondo Figlio (tfr_2)" = "#B2182B")) +
    labs(
      title = "Determinanti della Fecondità per Ordine di Nascita (TWFE, IC 95%)",
      subtitle = "Confronto tra passaggio al primo figlio (tfr_1) e al secondo figlio (tfr_2)",
      x = "Coefficiente Stimato (con Intervallo di Confidenza al 95%)",
      y = ""
    ) +
    theme_minimal() +
    theme(legend.position = "bottom")
)

# ==============================================================================
# 9. GRAFICI AGGIUNTIVI PER IL CAPITOLO ECONOMETRICO
# ==============================================================================

vars_confronto_mod <- c("eta_primo_figlio", "sovraffollamento_abitativo", "disocc_femm",
                        "tasso_divorzi", "istruzione_terz_f", "spesa_famiglia_pil",
                        "inflazione_hicp")

estrai_mod_plot <- function(ct_obj, nome_mod) {
  sub <- ct_obj[vars_confronto_mod, ]
  data.frame(
    Modello   = nome_mod,
    Variabile = rownames(sub),
    Stima     = sub[, "Estimate"],
    CI_low    = sub[, "Estimate"] - 1.96 * sub[, "Std. Error"],
    CI_high   = sub[, "Estimate"] + 1.96 * sub[, "Std. Error"]
  )
}

# --- GRAFICO 3: Confronto Coefficienti tra i 4 Modelli Panel (Pooled, FE, RE, TWFE) ---
df_plot_4mod <- rbind(
  estrai_mod_plot(rob_pooled, "1. Pooled OLS"),
  estrai_mod_plot(rob_fe,     "2. One-Way FE"),
  estrai_mod_plot(rob_re,     "3. Random Effects"),
  estrai_mod_plot(rob_twfe,   "4. Two-Way FE (TWFE)")
)

print(
  ggplot(df_plot_4mod, aes(x = Stima, y = Variabile, color = Modello)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.25,
                  orientation = "y", position = position_dodge(width = 0.6), linewidth = 0.7) +
    geom_point(position = position_dodge(width = 0.6), size = 2.4) +
    scale_color_manual(values = c(
      "1. Pooled OLS"        = "#969696",
      "2. One-Way FE"        = "#4393C3",
      "3. Random Effects"    = "#74C476",
      "4. Two-Way FE (TWFE)" = "#B2182B"
    )) +
    labs(
      title = "Confronto delle Stime tra Specificazioni Panel (IC 95% Arellano)",
      subtitle = "Sensibilità dei coefficienti all'introduzione degli effetti fissi Paese e Anno",
      x = "Coefficiente Stimato",
      y = ""
    ) +
    theme_minimal() +
    theme(legend.position = "bottom")
)

# --- GRAFICO 4: Effetti Fissi Individuali per Paese nel TWFE (Eterogeneità Strutturale) ---
ef_paesi <- fixef(mod_twfe, effect = "individual")
df_ef_paesi <- data.frame(
  Paese = names(ef_paesi),
  Effetto_Paese = as.numeric(ef_paesi) - mean(as.numeric(ef_paesi))
) %>%
  arrange(Effetto_Paese)

print(
  ggplot(df_ef_paesi, aes(x = Effetto_Paese, y = reorder(Paese, Effetto_Paese),
                          fill = Effetto_Paese > 0)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    geom_col(width = 0.72, show.legend = FALSE) +
    geom_text(aes(label = sprintf("%+.3f", Effetto_Paese),
                  hjust = ifelse(Effetto_Paese >= 0, -0.15, 1.15)), size = 2.9) +
    scale_fill_manual(values = c("TRUE" = "#2166AC", "FALSE" = "#B2182B")) +
    scale_x_continuous(expand = expansion(mult = c(0.15, 0.15))) +
    labs(
      title = "Effetti Fissi Individuali Stimati nel Modello TWFE (Scarto dalla Media UE = 0)",
      subtitle = "Componente strutturale non osservata del TFR nazionale a parità di 21 regressori",
      x = "Effetto Fisso Nazionale (Delta TFR rispetto alla media europea)",
      y = "Paese"
    ) +
    theme_minimal()
)

# --- GRAFICO 5: Confronto Dinamico Completo (Tutti i 21 Regressori: t, t - 1, t - 2) ---
estrai_tutti_lag <- function(ct_obj, nome_mod) {
  data.frame(
    Modello   = nome_mod,
    Variabile = rownames(ct_obj),
    Stima     = ct_obj[, "Estimate"],
    SE        = ct_obj[, "Std. Error"],
    CI_low    = ct_obj[, "Estimate"] - 1.96 * ct_obj[, "Std. Error"],
    CI_high   = ct_obj[, "Estimate"] + 1.96 * ct_obj[, "Std. Error"]
  )
}

df_plot_lag_all <- rbind(
  estrai_tutti_lag(rob_twfe,      "1. Contemporaneo (t)"),
  estrai_tutti_lag(rob_twfe_lag1, "2. Ritardato (t - 1)"),
  estrai_tutti_lag(rob_twfe_lag2, "3. Ritardato (t - 2)")
)

print(
  ggplot(df_plot_lag_all, aes(x = Stima, y = Modello, color = Modello)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.25,
                  orientation = "y", linewidth = 0.75) +
    geom_point(size = 2.3) +
    facet_wrap(~ Variabile, scales = "free_x", ncol = 3) +
    scale_color_manual(values = c(
      "1. Contemporaneo (t)" = "#08306B",
      "2. Ritardato (t - 1)" = "#D95F02",
      "3. Ritardato (t - 2)" = "#1B9E77"
    )) +
    labs(
      title = "Confronto Dinamico su Tutti i 21 Regressori: Lag t, t - 1 e t - 2",
      subtitle = "Stime puntualizzate e intervalli di confidenza al 95% (SE robusti Arellano, scale libere per variabile)",
      x = "Coefficiente Stimato",
      y = ""
    ) +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      axis.text.y = element_blank(),
      strip.text = element_text(size = 8.5, face = "bold")
    )
)

# --- GRAFICO 6: Traiettoria Dinamica degli Effetti (t -> t - 1 -> t - 2) ---
vars_lag_focus <- c("eta_primo_figlio", "sovraffollamento_abitativo", "disocc_femm",
                    "tasso_divorzi", "spesa_famiglia_pil", "asili_nido_0_2")

df_traj_lag <- df_plot_lag_all %>%
  filter(Variabile %in% vars_lag_focus) %>%
  mutate(Lag_Num = case_when(
    Modello == "1. Contemporaneo (t)" ~ 0,
    Modello == "2. Ritardato (t - 1)" ~ 1,
    Modello == "3. Ritardato (t - 2)" ~ 2
  ))

print(
  ggplot(df_traj_lag, aes(x = Lag_Num, y = Stima)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
    geom_ribbon(aes(ymin = CI_low, ymax = CI_high), fill = "#2166AC", alpha = 0.18) +
    geom_line(color = "#08306B", linewidth = 1) +
    geom_point(color = "#B2182B", size = 2.8) +
    facet_wrap(~ Variabile, scales = "free_y", ncol = 3) +
    scale_x_continuous(breaks = c(0, 1, 2), labels = c("t (0)", "t - 1", "t - 2")) +
    labs(
      title = "Traiettoria Dinamica degli Effetti al Variare del Ritardo (t, t - 1, t - 2)",
      subtitle = "Evoluzione del coefficiente stimato con banda di confidenza al 95% (SE Arellano)",
      x = "Ritardo Temporale del Regressore",
      y = "Coefficiente Stimato"
    ) +
    theme_minimal() +
    theme(strip.text = element_text(size = 9.5, face = "bold"))
)

# --- GRAFICO 7: Osservati vs Predetti (Bontà di Adattamento Complessiva TWFE) ---
df_fit <- data.frame(
  geo       = df$geo,
  year      = df$year,
  Osservato = as.numeric(pdata$tfr_tot),
  Predetto  = as.numeric(pdata$tfr_tot - residuals(mod_twfe))
)

print(
  ggplot(df_fit, aes(x = Predetto, y = Osservato)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#B2182B", linewidth = 0.9) +
    geom_point(alpha = 0.65, color = "#2166AC", size = 2.2) +
    labs(
      title = "Bontà di Adattamento del Modello TWFE: TFR Osservato vs Predetto",
      subtitle = "Inclusi effetti fissi Paese e Anno (N = 406 osservazioni, linea rossa: bisettrice 45°)",
      x = "TFR Predetto dal Modello TWFE",
      y = "TFR Osservato"
    ) +
    theme_minimal()
)

# ==============================================================================
# 10. ESPORTAZIONE TABELLE (.tex) E GRAFICI (.png) PER OVERLEAF
# ==============================================================================

dir_tab_03 <- file.path("10_images", "tables", "03_Modelli_Panel")
dir_gfx_03 <- file.path("10_images", "graphics", "03_Modelli_Panel")
dir.create(dir_tab_03, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gfx_03, recursive = TRUE, showWarnings = FALSE)

salva_tabella_tex_03 <- function(df, nome_file, caption, label, longtable = FALSE, fit_width = FALSE) {
  rownames(df) <- NULL
  tab_tex <- as.character(knitr::kable(
    df,
    format    = "latex",
    booktabs  = TRUE,
    longtable = longtable,
    row.names = FALSE,
    escape    = TRUE,
    caption   = caption,
    label     = label
  ))
  if (fit_width && !longtable) {
    tab_tex <- sub("\\\\begin\\{tabular\\}", "\\\\resizebox{\\\\textwidth}{!}{\\\\begin{tabular}", tab_tex)
    tab_tex <- sub("\\\\end\\{tabular\\}", "\\\\end{tabular}}", tab_tex)
  }
  writeLines(tab_tex, file.path(dir_tab_03, nome_file))
}

# --- 10.1 Tabelle LaTeX ---

# 1. Tabella test formali di specificazione e diagnostica dei residui
f_ind   <- pFtest(mod_fe, mod_pooled)
f_time  <- pFtest(mod_twfe, mod_fe)
haus    <- phtest(mod_fe, mod_re)
bg_test <- pbgtest(mod_twfe)
cd_fe   <- pcdtest(mod_fe, test = "cd")
cd_twfe <- pcdtest(mod_twfe, test = "cd")
bp_test <- bptest(form_panel, data = df, studentize = TRUE)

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
  df        = tabella_test_diagnostici,
  nome_file = "tab_test_diagnostici.tex",
  caption   = "Test formali di specificazione panel e diagnostica dei residui",
  label     = "test_diagnostici",
  fit_width = TRUE
)

# 2. Tabella VIF Two-Way Within (21 regressori)
vif_tw_ord <- sort(vif_tw, decreasing = TRUE)
tabella_vif_tw <- data.frame(
  Variabile            = names(vif_tw_ord),
  `VIF Two-Way Within` = as.numeric(vif_tw_ord),
  row.names            = NULL,
  check.names          = FALSE,
  stringsAsFactors     = FALSE
)

salva_tabella_tex_03(
  df        = tabella_vif_tw,
  nome_file = "tab_vif_twoway.tex",
  caption   = "Variance Inflation Factor (VIF) nella trasformazione Two-Way Within sui 21 regressori validati",
  label     = "vif_twoway"
)

# 3. Tabella comparata dei 4 modelli statici e statistiche di adattamento
tab_mod_export <- tabella_modelli %>%
  rename(
    `Pooled OLS`     = Pooled_OLS,
    `One-Way FE`     = FE_OneWay,
    `Random Effects` = Random_Eff,
    `Two-Way FE`     = TWFE
  )

salva_tabella_tex_03(
  df        = tab_mod_export,
  nome_file = "tab_confronto_4_modelli.tex",
  caption   = "Stime dei quattro modelli econometrici panel statici su \\texttt{tfr\\_tot} (errori standard robusti clusterizzati per Paese tra parentesi)",
  label     = "confronto_4_modelli",
  fit_width = TRUE
)

fit_stats_export <- fit_stats %>%
  rename(`R2 Within/Tot` = R2, `Adj. R2` = Adj_R2, `Oss.` = N_Oss)

salva_tabella_tex_03(
  df        = fit_stats_export,
  nome_file = "tab_fit_4_modelli.tex",
  caption   = "Statistiche di adattamento dei quattro modelli panel statici",
  label     = "fit_4_modelli"
)

# 4. Tabella confronto dinamico (t, t-1, t-2) e statistiche di adattamento
tab_lag_export <- tabella_lag %>%
  rename(
    `TWFE Contemp. (t)`    = TWFE_Contemp_t,
    `TWFE Ritardato (t-1)` = TWFE_Ritardato_t1,
    `TWFE Ritardato (t-2)` = TWFE_Ritardato_t2
  )

salva_tabella_tex_03(
  df        = tab_lag_export,
  nome_file = "tab_confronto_lag.tex",
  caption   = "Stime TWFE con specificazione contemporanea ($t$) e ritardata ($t-1$ e $t-2$) su \\texttt{tfr\\_tot}",
  label     = "confronto_lag",
  fit_width = TRUE
)

fit_lag <- data.frame(
  Specificazione = c("TWFE Contemporaneo (t)", "TWFE Ritardato (t-1)", "TWFE Ritardato (t-2)"),
  `R2 Within`    = round(c(summary(mod_twfe)$r.squared["rsq"],
                           summary(mod_twfe_lag1)$r.squared["rsq"],
                           summary(mod_twfe_lag2)$r.squared["rsq"]), 4),
  `Adj. R2`      = round(c(summary(mod_twfe)$r.squared["adjrsq"],
                           summary(mod_twfe_lag1)$r.squared["adjrsq"],
                           summary(mod_twfe_lag2)$r.squared["adjrsq"]), 4),
  Osservazioni   = c(nobs(mod_twfe), nobs(mod_twfe_lag1), nobs(mod_twfe_lag2)),
  check.names    = FALSE
)

salva_tabella_tex_03(
  df        = fit_lag,
  nome_file = "tab_fit_lag.tex",
  caption   = "Statistiche di adattamento del modello TWFE al variare del ritardo temporale",
  label     = "fit_lag"
)

# 5. Tabella scomposizione per ordine di nascita (tfr_tot, tfr_1, tfr_2) e adattamento
tab_ord_export <- tabella_ordini %>%
  rename(
    `TFR Totale`         = TFR_Totale,
    `TFR Primo Figlio`   = TFR_Primo_Figlio,
    `TFR Secondo Figlio` = TFR_Secondo_Figlio
  )

salva_tabella_tex_03(
  df        = tab_ord_export,
  nome_file = "tab_confronto_ordini.tex",
  caption   = "Stime TWFE disaggregate per ordine di nascita: fecondità totale (\\texttt{tfr\\_tot}), primo figlio (\\texttt{tfr\\_1}) e secondo figlio (\\texttt{tfr\\_2})",
  label     = "confronto_ordini",
  fit_width = TRUE
)

fit_ordini <- data.frame(
  `Variabile Dipendente` = c("tfr_tot (Totale)", "tfr_1 (Primo figlio)", "tfr_2 (Secondo figlio)"),
  `R2 Within`            = round(c(summary(mod_twfe)$r.squared["rsq"],
                                   summary(mod_twfe_1)$r.squared["rsq"],
                                   summary(mod_twfe_2)$r.squared["rsq"]), 4),
  `Adj. R2`              = round(c(summary(mod_twfe)$r.squared["adjrsq"],
                                   summary(mod_twfe_1)$r.squared["adjrsq"],
                                   summary(mod_twfe_2)$r.squared["adjrsq"]), 4),
  Osservazioni           = c(nobs(mod_twfe), nobs(mod_twfe_1), nobs(mod_twfe_2)),
  check.names            = FALSE
)

salva_tabella_tex_03(
  df        = fit_ordini,
  nome_file = "tab_fit_ordini.tex",
  caption   = "Statistiche di adattamento delle stime TWFE per ordine di nascita",
  label     = "fit_ordini"
)

# --- 10.2 Grafici PNG (300 dpi) ---

# Grafico 1: Effetti fissi temporali TWFE
g1_ef_anni <- ggplot(df_ef_anni, aes(x = Anno, y = Effetto_Tempo)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_line(color = "#B2182B", linewidth = 1.1) +
  geom_point(color = "#B2182B", size = 3) +
  geom_text(aes(label = round(Effetto_Tempo, 3)), vjust = -0.8, size = 3) +
  scale_x_continuous(breaks = 2010:2023) +
  labs(
    title = "Effetti Fissi Temporali Stimati nel Modello TWFE (Base: 2010 = 0)",
    subtitle = "Variazione media comune del TFR europeo al netto dei 21 regressori e degli effetti Paese",
    x = "Anno",
    y = "Effetto Fisso Temporale (Delta TFR vs 2010)"
  ) +
  theme_minimal()

ggsave(file.path(dir_gfx_03, "ef_anni_twfe.png"), plot = g1_ef_anni, width = 10, height = 5.5, dpi = 300, bg = "white")

# Grafico 2: Intervalli di confidenza per ordine di nascita (tfr_1 vs tfr_2)
g2_ordini <- ggplot(df_plot_ordini, aes(x = Stima, y = reorder(Variabile, abs(Stima)), color = Modello)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.22,
                orientation = "y", position = position_dodge(width = 0.5), linewidth = 0.8) +
  geom_point(position = position_dodge(width = 0.5), size = 2.8) +
  scale_color_manual(values = c("TFR Primo Figlio (tfr_1)" = "#2166AC",
                                "TFR Secondo Figlio (tfr_2)" = "#B2182B")) +
  labs(
    title = "Determinanti della Fecondità per Ordine di Nascita (TWFE, IC 95%)",
    subtitle = "Confronto tra passaggio al primo figlio (tfr_1) e al secondo figlio (tfr_2)",
    x = "Coefficiente Stimato (con Intervallo di Confidenza al 95%)",
    y = ""
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(file.path(dir_gfx_03, "confronto_ordini_ci.png"), plot = g2_ordini, width = 10, height = 6, dpi = 300, bg = "white")

# Grafico 3: Confronto Coefficienti tra i 4 Modelli Panel
g3_4mod <- ggplot(df_plot_4mod, aes(x = Stima, y = Variabile, color = Modello)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.25,
                orientation = "y", position = position_dodge(width = 0.6), linewidth = 0.7) +
  geom_point(position = position_dodge(width = 0.6), size = 2.4) +
  scale_color_manual(values = c(
    "1. Pooled OLS"        = "#969696",
    "2. One-Way FE"        = "#4393C3",
    "3. Random Effects"    = "#74C476",
    "4. Two-Way FE (TWFE)" = "#B2182B"
  )) +
  labs(
    title = "Confronto delle Stime tra Specificazioni Panel (IC 95% Arellano)",
    subtitle = "Sensibilità dei coefficienti all'introduzione degli effetti fissi Paese e Anno",
    x = "Coefficiente Stimato",
    y = ""
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(file.path(dir_gfx_03, "confronto_4_modelli_ci.png"), plot = g3_4mod, width = 10, height = 6.5, dpi = 300, bg = "white")

# Grafico 4: Effetti Fissi Individuali per Paese nel TWFE
g4_ef_paesi <- ggplot(df_ef_paesi, aes(x = Effetto_Paese, y = reorder(Paese, Effetto_Paese),
                                       fill = Effetto_Paese > 0)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.72, show.legend = FALSE) +
  geom_text(aes(label = sprintf("%+.3f", Effetto_Paese),
                hjust = ifelse(Effetto_Paese >= 0, -0.15, 1.15)), size = 2.9) +
  scale_fill_manual(values = c("TRUE" = "#2166AC", "FALSE" = "#B2182B")) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.15))) +
  labs(
    title = "Effetti Fissi Individuali Stimati nel Modello TWFE (Scarto dalla Media UE = 0)",
    subtitle = "Componente strutturale non osservata del TFR nazionale a parità di 21 regressori",
    x = "Effetto Fisso Nazionale (Delta TFR rispetto alla media europea)",
    y = "Paese"
  ) +
  theme_minimal()

ggsave(file.path(dir_gfx_03, "ef_paesi_twfe.png"), plot = g4_ef_paesi, width = 9.5, height = 7.5, dpi = 300, bg = "white")

# Grafico 5: Confronto Dinamico Completo (Tutti i 21 Regressori)
g5_lag_all <- ggplot(df_plot_lag_all, aes(x = Stima, y = Modello, color = Modello)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.25,
                orientation = "y", linewidth = 0.75) +
  geom_point(size = 2.3) +
  facet_wrap(~ Variabile, scales = "free_x", ncol = 3) +
  scale_color_manual(values = c(
    "1. Contemporaneo (t)" = "#08306B",
    "2. Ritardato (t - 1)" = "#D95F02",
    "3. Ritardato (t - 2)" = "#1B9E77"
  )) +
  labs(
    title = "Confronto Dinamico su Tutti i 21 Regressori: Lag t, t - 1 e t - 2",
    subtitle = "Stime puntualizzate e intervalli di confidenza al 95% (SE robusti Arellano, scale libere per variabile)",
    x = "Coefficiente Stimato",
    y = ""
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    axis.text.y = element_blank(),
    strip.text = element_text(size = 8.5, face = "bold")
  )

ggsave(file.path(dir_gfx_03, "confronto_dinamico_21_lag.png"), plot = g5_lag_all, width = 11, height = 13, dpi = 300, bg = "white")

# Grafico 6: Traiettoria Dinamica degli Effetti (t -> t - 1 -> t - 2)
g6_traj <- ggplot(df_traj_lag, aes(x = Lag_Num, y = Stima)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_ribbon(aes(ymin = CI_low, ymax = CI_high), fill = "#2166AC", alpha = 0.18) +
  geom_line(color = "#08306B", linewidth = 1) +
  geom_point(color = "#B2182B", size = 2.8) +
  facet_wrap(~ Variabile, scales = "free_y", ncol = 3) +
  scale_x_continuous(breaks = c(0, 1, 2), labels = c("t (0)", "t - 1", "t - 2")) +
  labs(
    title = "Traiettoria Dinamica degli Effetti al Variare del Ritardo (t, t - 1, t - 2)",
    subtitle = "Evoluzione del coefficiente stimato con banda di confidenza al 95% (SE Arellano)",
    x = "Ritardo Temporale del Regressore",
    y = "Coefficiente Stimato"
  ) +
  theme_minimal() +
  theme(strip.text = element_text(size = 9.5, face = "bold"))

ggsave(file.path(dir_gfx_03, "traiettoria_dinamica_focus.png"), plot = g6_traj, width = 10.5, height = 6, dpi = 300, bg = "white")

# Grafico 7: Osservati vs Predetti TWFE
g7_fit <- ggplot(df_fit, aes(x = Predetto, y = Osservato)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#B2182B", linewidth = 0.9) +
  geom_point(alpha = 0.65, color = "#2166AC", size = 2.2) +
  labs(
    title = "Bontà di Adattamento del Modello TWFE: TFR Osservato vs Predetto",
    subtitle = "Inclusi effetti fissi Paese e Anno (N = 406 osservazioni, linea rossa: bisettrice 45°)",
    x = "TFR Predetto dal Modello TWFE",
    y = "TFR Osservato"
  ) +
  theme_minimal()

ggsave(file.path(dir_gfx_03, "osservati_vs_predetti_twfe.png"), plot = g7_fit, width = 8.5, height = 6, dpi = 300, bg = "white")

cat("\n==============================================================================\n")
cat("ESPORTAZIONE COMPLETATA:\n")
cat(" - 8 tabelle .tex salvate in:", normalizePath(dir_tab_03), "\n")
cat(" - 7 grafici .png salvati in:", normalizePath(dir_gfx_03), "\n")
cat("==============================================================================\n")