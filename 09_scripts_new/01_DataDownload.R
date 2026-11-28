library(eurostat)
library(dplyr)
library(purrr)
library(zoo)
library(missForest)

# 1. Perimetro definitivo: 29 Paesi (UE-27 + NO + CH) x 14 anni consolidati (2010-2023)
paesi_29 <- c(
  "AT", "BE", "BG", "CY", "CZ", "DE", "DK", "EE", "EL", "ES", "FI", "FR",
  "HR", "HU", "IE", "IT", "LT", "LU", "LV", "MT", "NL", "PL", "PT", "RO",
  "SE", "SI", "SK",
  "NO", "CH"
)

anni_panel <- 2010:2023

griglia_base <- expand.grid(
  geo = paesi_29,
  year = anni_panel,
  stringsAsFactors = FALSE
) %>% arrange(geo, year)

estrai_eurostat <- function(code, filtri, nome_valore) {
  message("Scaricamento: ", nome_valore, " (", code, ")...")
  tryCatch({
    df <- get_eurostat(code, time_format = "num", cache = FALSE)
    
    for (col in names(filtri)) {
      if (col %in% names(df)) {
        val_filtro <- filtri[[col]]
        df <- df[df[[col]] %in% val_filtro, ]
      }
    }
    
    time_col <- intersect(c("TIME_PERIOD", "time"), names(df))[1]
    out <- df[df$geo %in% paesi_29 & df[[time_col]] %in% anni_panel, ]
    
    out %>%
      transmute(
        geo = as.character(geo),
        year = as.integer(.data[[time_col]]),
        val = values
      ) %>%
      filter(!is.na(val)) %>%
      group_by(geo, year) %>%
      summarise(!!nome_valore := first(val), .groups = "drop")
  }, error = function(e) {
    warning("Errore scaricamento ", nome_valore, ": ", e$message)
    tibble(geo = character(), year = integer(), !!nome_valore := numeric())
  })
}

# ==============================================================================
# ESTRAZIONE VARIABILI ORIGINALI (23 serie)
# ==============================================================================

# --- BLOCCO 1: DEMOGRAFIA, PARITY, TIMING E STRUTTURA ---
tfr      <- estrai_eurostat("demo_find",     list(indic_de = "TOTFERRT"),   "tfr_tot")
pct_1    <- estrai_eurostat("demo_find",     list(indic_de = "LBIRTHR1PC"), "quota_primo_figlio")
pct_2    <- estrai_eurostat("demo_find",     list(indic_de = "LBIRTHR2PC"), "quota_secondo_figlio")
age1     <- estrai_eurostat("demo_find",     list(indic_de = "AGEMOTH1"),   "eta_primo_figlio")
old_dep  <- estrai_eurostat("demo_pjanind",  list(indic_de = "OLDDEP1"),    "indice_dipendenza_anziani")
net_mig  <- estrai_eurostat("demo_gind",     list(indic_de = "CNMIGRATRT"), "saldo_migratorio_tasso")
pop_dens <- estrai_eurostat("demo_r_d3dens", list(unit = "PER_KM2"),        "densita_popolazione")

# --- BLOCCO 2: REDDITO, DISUGUAGLIANZA, ABITAZIONE E PREZZI ---
gini         <- estrai_eurostat("ilc_di12",      list(age = "TOTAL"), "gini")
med_inc      <- estrai_eurostat("ilc_di03",      list(age = "TOTAL", sex = "T", indic_il = "MED_E", unit = "PPS"), "reddito_mediano_pps")
overburden   <- estrai_eurostat("ilc_lvho07a",   list(incgrp = "TOTAL", sex = "T", age = "TOTAL", unit = "PC"), "housing_overburden")
renters      <- estrai_eurostat("ilc_lvho02",    list(incgrp = "TOTAL", hhtyp = "TOTAL", tenure = "RENT", unit = "PC"), "quota_affitto")
overcrowding <- estrai_eurostat("ilc_lvho05a",   list(incgrp = "TOTAL", sex = "T", age = "TOTAL", unit = "PC"), "sovraffollamento_abitativo")
hicp_tot     <- estrai_eurostat("prc_hicp_aind", list(coicop = "CP00", unit = "RCH_A_AVG"), "inflazione_hicp")
hicp_rent    <- estrai_eurostat("prc_hicp_aind", list(coicop = "CP041", unit = "RCH_A_AVG"), "inflazione_affitti")

# --- BLOCCO 3: MERCATO DEL LAVORO, PRECARIETÀ E SETTORI ---
unemp_f    <- estrai_eurostat("une_rt_a",      list(sex = "F", age = "Y25-74", unit = "PC_ACT"), "disocc_femm")
unemp_y    <- estrai_eurostat("une_rt_a",      list(sex = "T", age = "Y15-29", unit = "PC_ACT"), "disocc_giovanile")
emp_f      <- estrai_eurostat("lfsa_ergan",    list(sex = "F", age = "Y25-49", citizen = "TOTAL", unit = "PC"), "occupazione_femm_25_49")
temp_emp_y <- estrai_eurostat("lfsa_etpgan",   list(sex = "T", age = "Y15-29", citizen = "TOTAL", unit = "PC"), "contratti_termine_giovani")
gpg        <- estrai_eurostat("earn_gr_gpgr2", list(nace_r2 = "B-S_X_O", unit = "PC"), "gender_pay_gap")
hightech   <- estrai_eurostat("htec_emp_nat2", list(sex = "T", nace_r2 = "HTC", unit = "PC_EMP"), "occupati_hightech_pct")

# --- BLOCCO 4: CAPITALE UMANO E WELFARE ---
tert_edu  <- estrai_eurostat("edat_lfse_03", list(sex = "F", age = "Y25-34", isced11 = "ED5-8", unit = "PC"), "istruzione_terz_f")
fam_spend <- estrai_eurostat("gov_10a_exp",  list(cofog99 = "GF1004", sector = "S13", na_item = "TE", unit = "PC_GDP"), "spesa_famiglia_pil")

df_nidi_raw <- get_eurostat("ilc_caindformal", time_format = "num", cache = FALSE)
time_col_nidi <- intersect(c("TIME_PERIOD", "time"), names(df_nidi_raw))[1]

childcare <- df_nidi_raw %>%
  filter(
    geo %in% paesi_29,
    age == "Y_LT3",
    duration %in% c("H1-29", "H_GE30"),
    unit == "PC",
    .data[[time_col_nidi]] %in% anni_panel
  ) %>%
  transmute(
    geo = as.character(geo),
    year = as.integer(.data[[time_col_nidi]]),
    val = values
  ) %>%
  filter(!is.na(val)) %>%
  group_by(geo, year) %>%
  summarise(asili_nido_0_2 = sum(val), .groups = "drop")

# ==============================================================================
# ESTRAZIONE NUOVE VARIABILI DALLA RASSEGNA DELLA LETTERATURA (5 serie)
# (Nota: prezzi_case_var esclusa a monte per assenza serie storica Grecia)
# ==============================================================================

# 1. Quota % di donne in età fertile (15-49 anni) sulla popolazione femminile totale
fem_15_49    <- estrai_eurostat("demo_pjanind", list(indic_de = "PC_FM_Y15-49"), "quota_donne_15_49")

# 2. Tasso grezzo di divorzialità (per 1.000 abitanti)
divorce_rate <- estrai_eurostat("demo_ndivind", list(indic_de = "GDIVRT"), "tasso_divorzi")

# 3. Quota % di nati vivi fuori dal matrimonio
out_wedlock  <- estrai_eurostat("demo_find",    list(indic_de = "OMARPC"), "nati_fuori_matrimonio")

# 4. Spesa protezione sociale famiglia/figli pro capite in PPS (ESSPROS)
fam_pps_hab  <- estrai_eurostat("spr_exp_ffa",  list(spdeps = "SPB", unit = "PPS_HAB"), "spesa_famiglia_pps_hab")

# 5. Tasso di deprivazione materiale e sociale severa (% popolazione - Europa 2030)
mat_depriv   <- estrai_eurostat("ilc_mdsd11",   list(age = "TOTAL", sex = "T", unit = "PC"), "deprivazione_materiale")

# ==============================================================================
# 2. UNIONE DEI DATAFRAME E DIAGNOSTICA GREZZA COMPLETA
# ==============================================================================

lista_df <- list(
  griglia_base,
  # Originali
  tfr, pct_1, pct_2, age1, old_dep, net_mig, pop_dens,
  gini, med_inc, overburden, renters, overcrowding, hicp_tot, hicp_rent,
  unemp_f, unemp_y, emp_f, temp_emp_y, gpg, hightech,
  tert_edu, childcare, fam_spend,
  # Nuove candidate
  fem_15_49, divorce_rate, out_wedlock, fam_pps_hab, mat_depriv
)

panel_raw <- reduce(lista_df, left_join, by = c("geo", "year")) %>%
  arrange(geo, year)

# Controllo dettagliato NA grezzi e Paesi completamente vuoti per variabile
report_na_grezzi <- data.frame(
  variabile = setdiff(names(panel_raw), c("geo", "year")),
  na_count = colSums(is.na(panel_raw[, setdiff(names(panel_raw), c("geo", "year"))])),
  na_pct = round(colMeans(is.na(panel_raw[, setdiff(names(panel_raw), c("geo", "year"))])) * 100, 2),
  paesi_completamente_vuoti = sapply(
    setdiff(names(panel_raw), c("geo", "year")),
    function(v) {
      vuoti <- panel_raw %>%
        group_by(geo) %>%
        summarise(all_na = all(is.na(.data[[v]])), .groups = "drop") %>%
        filter(all_na) %>%
        pull(geo)
      if (length(vuoti) == 0) "Nessuno" else paste(vuoti, collapse = ", ")
    }
  ),
  row.names = NULL
)

cat("\n=== REPORT VALORI MANCANTI GREZZI (PRE-FILTRO) ===\n")
print(report_na_grezzi)

# ==============================================================================
# 3. FILTRO QUALITÀ: SCARTO AUTOMATICO VARIABILI CON >15% NA O PAESI VUOTI
# ==============================================================================

variabili_da_scartare <- report_na_grezzi %>%
  filter(na_pct > 15 | paesi_completamente_vuoti != "Nessuno") %>%
  pull(variabile)

if (length(variabili_da_scartare) > 0) {
  cat("\n[ATTENZIONE] Scarto automatico delle seguenti variabili per lacune strutturali:\n")
  print(report_na_grezzi %>% filter(variabile %in% variabili_da_scartare))
  panel_clean <- panel_raw %>% select(-all_of(variabili_da_scartare))
} else {
  cat("\n[OK] Tutte le variabili superano il controllo di copertura (<= 15% NA e 0 Paesi vuoti).\n")
  panel_clean <- panel_raw
}

na_grezzi_tenute <- colSums(is.na(panel_clean))

# ==============================================================================
# 4. STADIO 1: INTERPOLAZIONE LINEARE INTRA-PAESE (maxgap = 2, rule = 1)
# ==============================================================================

vars_num <- setdiff(names(panel_clean), c("geo", "year"))

panel_interp <- panel_clean %>%
  arrange(geo, year) %>%
  group_by(geo) %>%
  mutate(across(
    all_of(vars_num),
    ~ if (sum(!is.na(.x)) >= 2) na.approx(.x, x = year, maxgap = 2, na.rm = FALSE, rule = 1) else .x
  )) %>%
  ungroup()

na_post_interp <- colSums(is.na(panel_interp))

# ==============================================================================
# 5. STADIO 2: IMPUTAZIONE RANDOM FOREST (missForest)
# ==============================================================================

df_per_rf <- panel_interp %>%
  mutate(geo = as.factor(geo)) %>%
  as.data.frame()

set.seed(42)
rf_out <- missForest(df_per_rf, verbose = FALSE)

# ==============================================================================
# 6. RICOMPOSIZIONE FINALE, CALCOLO TASSI PARITY-SPECIFICI E CONTROLLO 0 NA
# ==============================================================================

panel_0na <- rf_out$ximp %>%
  mutate(
    geo = as.character(geo),
    year = as.integer(year),
    tfr_1 = round(tfr_tot * (quota_primo_figlio / 100), 3),
    tfr_2 = round(tfr_tot * (quota_secondo_figlio / 100), 3)
  ) %>%
  arrange(geo, year)

stopifnot(sum(is.na(panel_0na)) == 0)

# Report comparativo finale sui 3 stadi
report_imputazione <- data.frame(
  variabile = names(na_grezzi_tenute),
  na_grezzi = as.integer(na_grezzi_tenute),
  na_post_interp = as.integer(na_post_interp),
  na_finali = as.integer(colSums(is.na(panel_0na[, names(na_grezzi_tenute)])))
)

cat("\n=== REPORT IMPUTAZIONE A DUE STADI ===\n")
print(report_imputazione)
cat("\nErrore Out-Of-Bag (NRMSE) missForest:", round(rf_out$OOBerror[1], 4), "\n")
cat("Dimensioni finali panel_0na:", nrow(panel_0na), "righe x", ncol(panel_0na), "colonne (0 NA)\n")

# Salvataggio dataset definitivo
write.csv(panel_0na, "panel_tesi_0NA_definitivo.csv", row.names = FALSE)

library(dplyr)
library(knitr)

dir_tab_01 <- file.path("10_images", "tables", "01_DataDownload")
dir_gfx_01 <- file.path("10_images", "graphics", "01_DataDownload")
dir.create(dir_tab_01, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gfx_01, recursive = TRUE, showWarnings = FALSE)

salva_tabella_tex <- function(df, nome_file, caption, label, longtable = FALSE) {
  tab_tex <- knitr::kable(
    df,
    format = "latex",
    booktabs = TRUE,
    longtable = longtable,
    escape = TRUE,
    caption = caption,
    label = label
  )
  writeLines(as.character(tab_tex), file.path(dir_tab_01, nome_file))
}

# 1. Tabella metadati SDMX
tab1_sdmx <- data.frame(
  Variabile = c(
    "tfr_tot", "quota_primo_figlio", "quota_secondo_figlio", "tfr_1", "tfr_2",
    "eta_primo_figlio", "tasso_divorzi", "indice_dipendenza_anziani",
    "saldo_migratorio_tasso", "densita_popolazione", "gini", "reddito_mediano_pps",
    "housing_overburden", "quota_affitto", "sovraffollamento_abitativo",
    "inflazione_hicp", "inflazione_affitti", "disocc_femm", "disocc_giovanile",
    "occupazione_femm_25_49", "contratti_termine_giovani", "gender_pay_gap",
    "occupati_hightech_pct", "istruzione_terz_f", "asili_nido_0_2",
    "spesa_famiglia_pil", "spesa_famiglia_pps_hab"
  ),
  Dominio = c(
    rep("Demografia", 10), rep("Reddito", 2), rep("Abitazione", 3),
    rep("Prezzi", 2), rep("Lavoro", 6), "Capitale Umano", rep("Welfare", 3)
  ),
  Tabella = c(
    "demo_find", "demo_find", "demo_find", "Derivata", "Derivata",
    "demo_find", "demo_ndivind", "demo_pjanind", "demo_gind", "demo_r_d3dens",
    "ilc_di12", "ilc_di03", "ilc_lvho07a", "ilc_lvho02", "ilc_lvho05a",
    "prc_hicp_aind", "prc_hicp_aind", "une_rt_a", "une_rt_a",
    "lfsa_ergan", "lfsa_etpgan", "earn_gr_gpgr2", "htec_emp_nat2",
    "edat_lfse_03", "ilc_caindformal", "gov_10a_exp", "spr_exp_ffa"
  ),
  Filtro_SDMX = c(
    "TOTFERRT", "LBIRTHR1PC", "LBIRTHR2PC", "tfr_tot * pct_1", "tfr_tot * pct_2",
    "AGEMOTH1", "GDIVRT", "OLDDEP1", "CNMIGRATRT", "PER_KM2",
    "age=TOTAL", "MED_E, PPS", "TOTAL, PC", "RENT, PC", "TOTAL, PC",
    "CP00, RCH_A_AVG", "CP041, RCH_A_AVG", "F, Y25-74", "T, Y15-29",
    "F, Y25-49", "T, Y15-29, PC", "B-S_X_O, PC", "HTC, PC_EMP",
    "F, Y25-34, ED5-8", "Y_LT3, H1-29+GE30", "GF1004, S13, PC_GDP", "SPB, PPS_HAB"
  ),
  stringsAsFactors = FALSE
)

# 2. Tabella variabili escluse
tab2_escluse <- data.frame(
  Variabile = c("prezzi_case_var", "quota_donne_15_49", "nati_fuori_matrimonio", "deprivazione_materiale"),
  NA_Grezzi = c(25, 406, 406, 146),
  Perc_NA = c(6.16, 100.00, 100.00, 35.96),
  Paesi_Vuoti = c("EL", "Tutti i 29 Paesi", "Tutti i 29 Paesi", "Nessuno"),
  stringsAsFactors = FALSE
)

# 3. Tabella tracciamento valori mancanti
tab3_na <- data.frame(
  Variabile = c(
    "geo", "year", "tfr_tot", "quota_primo_figlio", "quota_secondo_figlio",
    "eta_primo_figlio", "tasso_divorzi", "indice_dipendenza_anziani",
    "saldo_migratorio_tasso", "densita_popolazione", "gini", "reddito_mediano_pps",
    "housing_overburden", "quota_affitto", "sovraffollamento_abitativo",
    "inflazione_hicp", "inflazione_affitti", "disocc_femm", "disocc_giovanile",
    "occupazione_femm_25_49", "contratti_termine_giovani", "gender_pay_gap",
    "occupati_hightech_pct", "istruzione_terz_f", "asili_nido_0_2",
    "spesa_famiglia_pil", "spesa_famiglia_pps_hab", "tfr_1", "tfr_2"
  ),
  NA_Grezzi = c(0, 0, 0, 6, 6, 5, 31, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 12, 0, 0, 8, 0, 0, 6, 6),
  NA_Post_Interp = c(0, 0, 0, 5, 5, 5, 31, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 9, 0, 0, 4, 0, 0, 5, 5),
  NA_Finali = rep(0, 29),
  Copertura_Finale_Pct = rep(100, 29),
  stringsAsFactors = FALSE
)

# 4. Tabella statistiche descrittive calcolata dal dataset definitivo
df_panel <- read.csv("panel_tesi_0NA_definitivo.csv")
vars_num <- setdiff(names(df_panel), c("geo", "year"))

tab4_desc <- data.frame(
  Variabile = vars_num,
  Media = round(sapply(df_panel[vars_num], mean), 2),
  SD = round(sapply(df_panel[vars_num], sd), 2),
  Mediana = round(sapply(df_panel[vars_num], median), 2),
  Min = round(sapply(df_panel[vars_num], min), 2),
  Max = round(sapply(df_panel[vars_num], max), 2),
  row.names = NULL,
  stringsAsFactors = FALSE
)

salva_tabella_tex(tab1_sdmx, "tab_metadati_sdmx.tex",
                  "Riepilogo dei codici tabella e dei filtri SDMX Eurostat delle 27 variabili definitive",
                  "metadati_sdmx", longtable = TRUE)

salva_tabella_tex(tab2_escluse, "tab_escluse.tex",
                  "Variabili candidate escluse per lacune strutturali (> 15\\% NA o Paesi interamente mancanti)",
                  "escluse", longtable = FALSE)

salva_tabella_tex(tab3_na, "tab_tracciamento_na.tex",
                  "Riepilogo dei valori mancanti nei tre stadi della pulizia (NT = 406 osservazioni)",
                  "tracciamento_na", longtable = TRUE)

salva_tabella_tex(tab4_desc, "tab_descrittive.tex",
                  "Statistiche descrittive delle variabili nel panel definitivo (N = 29 Paesi, 2010-2023)",
                  "descrittive", longtable = TRUE)