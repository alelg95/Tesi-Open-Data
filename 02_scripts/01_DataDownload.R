# ==============================================================================
# 01_DataDownload.R
# Estrazione riproducibile da Eurostat, congelamento grezzi + flag, verifica
# anti-silenziosa dei filtri SDMX, pulizia, imputazione senza leakage dal target
# ed esportazione tabelle LaTeX per il Capitolo 1.
# ==============================================================================

library(eurostat)
library(dplyr)
library(purrr)
library(zoo)
library(missForest)
library(knitr)

# --- Parametri generali ---
FORCE_DOWNLOAD <- FALSE  # TRUE solo se vuoi riscaricare tutto sovrascrivendo 01_data/raw/

paesi_29 <- c(
  "AT", "BE", "BG", "CY", "CZ", "DE", "DK", "EE", "EL", "ES", "FI", "FR",
  "HR", "HU", "IE", "IT", "LT", "LU", "LV", "MT", "NL", "PL", "PT", "RO",
  "SE", "SI", "SK",
  "NO", "CH"
)
anni_panel <- 2010:2023
age_15_49  <- c("Y15-19", "Y20-24", "Y25-29", "Y30-34", "Y35-39", "Y40-44", "Y45-49")

# --- Percorsi nuova struttura ---
dir_raw    <- file.path("01_data", "raw")
path_final <- file.path("01_data", "panel_tesi_0NA_definitivo.csv")
dir_tab_01 <- file.path("03_outputs", "tables", "01_DataDownload")
dir_gfx_01 <- file.path("03_outputs", "graphics", "01_DataDownload")

dir.create(dir_raw,    recursive = TRUE, showWarnings = FALSE)
dir.create(dir_tab_01, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gfx_01, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 1. SPECIFICHE DI ESTRAZIONE (27 serie dirette + 1 calcolata da demo_pjangroup)
# ==============================================================================

specs <- list(
  # --- Blocco 1: Demografia, parity, timing e struttura ---
  list(var = "tfr_tot",                   dominio = "Demografia",     code = "demo_find",       ruolo = "target",
       filtri = list(indic_de = "TOTFERRT")),
  list(var = "quota_primo_figlio",        dominio = "Demografia",     code = "demo_find",       ruolo = "target_aux",
       filtri = list(indic_de = "LBIRTHR1PC")),
  list(var = "quota_secondo_figlio",      dominio = "Demografia",     code = "demo_find",       ruolo = "target_aux",
       filtri = list(indic_de = "LBIRTHR2PC")),
  list(var = "eta_primo_figlio",          dominio = "Demografia",     code = "demo_find",       ruolo = "regressore",
       filtri = list(indic_de = "AGEMOTH1")),
  list(var = "indice_dipendenza_anziani", dominio = "Demografia",     code = "demo_pjanind",    ruolo = "regressore",
       filtri = list(indic_de = "OLDDEP1")),
  list(var = "saldo_migratorio_tasso",    dominio = "Demografia",     code = "demo_gind",       ruolo = "regressore",
       filtri = list(indic_de = "CNMIGRATRT")),
  list(var = "densita_popolazione",       dominio = "Demografia",     code = "demo_r_d3dens",   ruolo = "regressore",
       filtri = list(unit = "PER_KM2")),
  
  # --- Blocco 2: Reddito, disuguaglianza, abitazione e prezzi ---
  list(var = "gini",                      dominio = "Reddito",        code = "ilc_di12",        ruolo = "regressore",
       filtri = list(age = "TOTAL", statinfo = "GINI_HND")),
  list(var = "reddito_mediano_pps",       dominio = "Reddito",        code = "ilc_di03",        ruolo = "regressore",
       filtri = list(age = "TOTAL", sex = "T", statinfo = "MED_EI", unit = "PPS")),
  list(var = "housing_overburden",        dominio = "Abitazione",     code = "ilc_lvho07a",     ruolo = "regressore",
       filtri = list(rskpovth = "TOTAL", sex = "T", age = "TOTAL", unit = "PC")),
  list(var = "quota_affitto",             dominio = "Abitazione",     code = "ilc_lvho02",      ruolo = "regressore",
       filtri = list(rskpovth = "TOTAL", hhcomp = "TOTAL", tenure = "RENT", unit = "PC")),
  list(var = "sovraffollamento_abitativo",dominio = "Abitazione",     code = "ilc_lvho05a",     ruolo = "regressore",
       filtri = list(rskpovth = "TOTAL", sex = "T", age = "TOTAL", unit = "PC")),
  list(var = "inflazione_hicp",           dominio = "Prezzi",         code = "prc_hicp_aind",   ruolo = "regressore",
       filtri = list(coicop = "CP00", unit = "RCH_A_AVG")),
  list(var = "inflazione_affitti",        dominio = "Prezzi",         code = "prc_hicp_aind",   ruolo = "regressore",
       filtri = list(coicop = "CP041", unit = "RCH_A_AVG")),
  
  # --- Blocco 3: Mercato del lavoro, precarieta e settori ---
  list(var = "disocc_femm",               dominio = "Lavoro",         code = "une_rt_a",        ruolo = "regressore",
       filtri = list(sex = "F", age = "Y25-74", unit = "PC_ACT")),
  list(var = "disocc_giovanile",          dominio = "Lavoro",         code = "une_rt_a",        ruolo = "regressore",
       filtri = list(sex = "T", age = "Y15-29", unit = "PC_ACT")),
  list(var = "occupazione_femm_25_49",    dominio = "Lavoro",         code = "lfsa_ergan",      ruolo = "regressore",
       filtri = list(sex = "F", age = "Y25-49", citizen = "TOTAL", unit = "PC")),
  list(var = "contratti_termine_giovani", dominio = "Lavoro",         code = "lfsa_etpgan",     ruolo = "regressore",
       filtri = list(sex = "T", age = "Y15-29", citizen = "TOTAL", unit = "PC")),
  list(var = "gender_pay_gap",            dominio = "Lavoro",         code = "earn_gr_gpgr2",   ruolo = "regressore",
       filtri = list(nace_r2 = "B-S_X_O", unit = "PC")),
  list(var = "occupati_hightech_pct",     dominio = "Lavoro",         code = "htec_emp_nat2",   ruolo = "regressore",
       filtri = list(sex = "T", nace_r2 = "HTC", unit = "PC_EMP")),
  
  # --- Blocco 4: Capitale umano e welfare ---
  list(var = "istruzione_terz_f",         dominio = "Capitale Umano", code = "edat_lfse_03",    ruolo = "regressore",
       filtri = list(sex = "F", age = "Y25-34", isced11 = "ED5-8", unit = "PC")),
  list(var = "spesa_famiglia_pil",        dominio = "Welfare",        code = "gov_10a_exp",     ruolo = "regressore",
       filtri = list(cofog99 = "GF1004", sector = "S13", na_item = "TE", unit = "PC_GDP")),
  list(var = "asili_nido_0_2",            dominio = "Welfare",        code = "ilc_caindformal", ruolo = "regressore",
       filtri = list(age = "Y_LT3", duration = c("H1-29", "H_GE30"), unit = "PC"), agg = "sum"),
  
  # --- Blocco 5: Candidate aggiuntive dalla letteratura ---
  list(var = "tasso_divorzi",             dominio = "Demografia",     code = "demo_ndivind",    ruolo = "regressore",
       filtri = list(indic_de = "GDIVRT")),
  list(var = "nati_fuori_matrimonio",     dominio = "Demografia",     code = "demo_find",       ruolo = "regressore",
       filtri = list(indic_de = "NMARPCT")),
  list(var = "spesa_famiglia_pps_hab",    dominio = "Welfare",        code = "spr_exp_ffa",     ruolo = "regressore",
       filtri = list(spdep = "SPR", spscheme = "TOTAL", spdepm = "TOTAL", unit = "PPS_HAB")),
  list(var = "deprivazione_materiale",    dominio = "Reddito",        code = "ilc_mdsd11",      ruolo = "regressore",
       filtri = list(age = "TOTAL", sex = "T", unit = "PC"))
)

extra_codes <- c("demo_pjangroup", "prc_hpi_a", "spr_exp_func")
all_codes   <- unique(c(vapply(specs, `[[`, character(1), "code"), extra_codes))

# ==============================================================================
# 2. DOWNLOAD UNICO E CONGELAMENTO DEI DATI GREZZI (01_data/raw/*.rds)
# ==============================================================================

carica_o_scarica <- function(code, force = FALSE) {
  fpath <- file.path(dir_raw, paste0(code, ".rds"))
  if (file.exists(fpath) && !force) {
    message("Caricamento snapshot locale: ", code)
    return(readRDS(fpath))
  }
  message("Download da Eurostat (con flag): ", code, " ...")
  df <- tryCatch(
    get_eurostat(code, time_format = "num", cache = FALSE, keepFlags = TRUE),
    error = function(e) {
      warning("Errore download ", code, ": ", e$message)
      NULL
    }
  )
  if (!is.null(df)) {
    attr(df, "extraction_timestamp") <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
    attr(df, "eurostat_code") <- code
    attr(df, "doi") <- paste0("https://doi.org/10.2908/", code)
    attr(df, "eurostat_pkg_version") <- as.character(packageVersion("eurostat"))
    saveRDS(df, fpath)
  }
  df
}

raw_cache <- set_names(lapply(all_codes, carica_o_scarica, force = FORCE_DOWNLOAD), all_codes)

# Manifest di tracciabilità
manifest <- purrr::map_dfr(all_codes, function(cd) {
  df <- raw_cache[[cd]]
  if (is.null(df)) {
    return(data.frame(
      codice_eurostat = cd,
      doi = paste0("https://doi.org/10.2908/", cd),
      data_estrazione = NA_character_,
      righe_raw = NA_integer_,
      colonne = NA_character_,
      ha_flag = FALSE,
      stringsAsFactors = FALSE
    ))
  }
  fcol <- intersect(c("flags", "OBS_FLAG"), names(df))
  data.frame(
    codice_eurostat = cd,
    doi = attr(df, "doi"),
    data_estrazione = attr(df, "extraction_timestamp"),
    righe_raw = nrow(df),
    colonne = paste(names(df), collapse = ", "),
    ha_flag = length(fcol) > 0,
    stringsAsFactors = FALSE
  )
})
write.csv(manifest, file.path(dir_tab_01, "manifest_estrazione.csv"), row.names = FALSE)

# ==============================================================================
# 3. AUDIT ANTI-SILENZIOSO DI TUTTI I FILTRI, DUPLICATI E FLAG
# ==============================================================================

riassumi_flag_osservazione <- function(fl_vec) {
  fl_clean <- unique(fl_vec[!is.na(fl_vec) & nzchar(fl_vec) & fl_vec != "none"])
  if (length(fl_clean) == 0) "none" else paste(sort(fl_clean), collapse = "+")
}

applica_e_verifica <- function(s, raw_df) {
  empty_flags <- tibble(variabile = character(), geo = character(), year = integer(), flag = character())
  if (is.null(raw_df)) {
    return(list(
      audit = data.frame(
        var = s$var, code = s$code, stato = "ERRORE_DL",
        col_mancanti = NA_character_, n_dup = NA_integer_, dup_cols = NA_character_,
        n_obs = 0L, na_raw = length(paesi_29) * length(anni_panel),
        min = NA_real_, med = NA_real_, mean = NA_real_, max = NA_real_,
        flags = NA_character_, stringsAsFactors = FALSE
      ),
      data = tibble(geo = character(), year = integer(), !!s$var := numeric()),
      flags_df = empty_flags
    ))
  }
  
  df <- as.data.frame(raw_df)
  tcol <- intersect(c("TIME_PERIOD", "time"), names(df))[1]
  fcol <- intersect(c("flags", "OBS_FLAG"), names(df))[1]
  if (is.na(tcol)) stop("Colonna temporale non trovata in ", s$code)
  
  if ("freq" %in% names(df) && !("freq" %in% names(s$filtri)) && "A" %in% unique(df$freq)) {
    df <- df[df$freq == "A", , drop = FALSE]
  }
  
  col_miss <- setdiff(names(s$filtri), names(df))
  for (cn in intersect(names(s$filtri), names(df))) {
    df <- df[df[[cn]] %in% s$filtri[[cn]], , drop = FALSE]
  }
  
  df$year_num <- as.integer(round(as.numeric(as.character(df[[tcol]]))))
  df <- df[df$geo %in% paesi_29 & df$year_num %in% anni_panel & !is.na(df$values), , drop = FALSE]
  
  is_sum_agg <- identical(s$agg, "sum")
  key_cols <- if (is_sum_agg && "duration" %in% names(df)) c("geo", "year_num", "duration") else c("geo", "year_num")
  n_dup <- if (nrow(df) > 0) sum((df %>% count(across(all_of(key_cols))))$n > 1) else 0L
  
  dup_cols_str <- "-"
  if (n_dup > 0) {
    other_cols <- setdiff(names(df), c("geo", tcol, "year_num", "values", fcol, "freq"))
    bad_cols <- other_cols[vapply(other_cols, function(cc) length(unique(df[[cc]])) > 1, logical(1))]
    dup_cols_str <- if (length(bad_cols) > 0) paste(bad_cols, collapse = ",") else "verifica_chiave"
  }
  
  stato <- dplyr::case_when(
    length(col_miss) > 0 ~ "COL_MANCANTE",
    nrow(df) == 0        ~ "FILTRO_VUOTO",
    n_dup > 0            ~ "DUPLICATI",
    TRUE                 ~ "OK"
  )
  
  if (!is.na(fcol) && nrow(df) > 0) {
    fl_raw <- as.character(df[[fcol]])
    fl_raw[is.na(fl_raw) | trimws(fl_raw) == ""] <- "none"
    flags_df <- tibble(
      variabile = s$var,
      geo = as.character(df$geo),
      year = df$year_num,
      flag = fl_raw
    ) %>%
      group_by(variabile, geo, year) %>%
      summarise(flag = riassumi_flag_osservazione(flag), .groups = "drop")
    
    tb <- sort(table(flags_df$flag), decreasing = TRUE)
    flag_str <- paste(names(tb), as.integer(tb), sep = ":", collapse = ",")
  } else {
    flag_str <- ""
    flags_df <- empty_flags
  }
  
  out_tbl <- if (nrow(df) > 0 && stato == "OK") {
    if (is_sum_agg) {
      df %>%
        transmute(geo = as.character(geo), year = year_num, val = as.numeric(values)) %>%
        group_by(geo, year) %>%
        summarise(!!s$var := sum(val), .groups = "drop")
    } else {
      df %>%
        transmute(geo = as.character(geo), year = year_num, !!s$var := as.numeric(values))
    }
  } else {
    tibble(geo = character(), year = integer(), !!s$var := numeric())
  }
  
  vals_stat <- if (nrow(out_tbl) > 0) out_tbl[[s$var]] else as.numeric(df$values)
  
  list(
    audit = data.frame(
      var = s$var, code = s$code, stato = stato,
      col_mancanti = if (length(col_miss) == 0) "-" else paste(col_miss, collapse = ","),
      n_dup = as.integer(n_dup), dup_cols = dup_cols_str,
      n_obs = nrow(out_tbl),
      na_raw = length(paesi_29) * length(anni_panel) - nrow(out_tbl),
      min = if (length(vals_stat) == 0) NA_real_ else round(min(vals_stat), 2),
      med = if (length(vals_stat) == 0) NA_real_ else round(median(vals_stat), 2),
      mean = if (length(vals_stat) == 0) NA_real_ else round(mean(vals_stat), 2),
      max = if (length(vals_stat) == 0) NA_real_ else round(max(vals_stat), 2),
      flags = flag_str, stringsAsFactors = FALSE
    ),
    data = out_tbl,
    flags_df = flags_df
  )
}

# Costruzione verificata di quota_donne_15_49 da demo_pjangroup (pop. femminile 15-49 / totale F * 100)
costruisci_quota_donne_15_49 <- function(raw_df) {
  vname <- "quota_donne_15_49"
  empty_flags <- tibble(variabile = character(), geo = character(), year = integer(), flag = character())
  if (is.null(raw_df)) {
    return(list(
      audit = data.frame(
        var = vname, code = "demo_pjangroup", stato = "ERRORE_DL",
        col_mancanti = NA_character_, n_dup = NA_integer_, dup_cols = NA_character_,
        n_obs = 0L, na_raw = length(paesi_29) * length(anni_panel),
        min = NA_real_, med = NA_real_, mean = NA_real_, max = NA_real_,
        flags = NA_character_, stringsAsFactors = FALSE
      ),
      data = tibble(geo = character(), year = integer(), !!vname := numeric()),
      flags_df = empty_flags
    ))
  }
  
  df <- as.data.frame(raw_df)
  tcol <- intersect(c("TIME_PERIOD", "time"), names(df))[1]
  fcol <- intersect(c("flags", "OBS_FLAG"), names(df))[1]
  req_cols <- c("geo", "sex", "age", "values")
  col_miss <- setdiff(req_cols, names(df))
  
  if (length(col_miss) > 0 || is.na(tcol)) {
    return(list(
      audit = data.frame(
        var = vname, code = "demo_pjangroup", stato = "COL_MANCANTE",
        col_mancanti = paste(col_miss, collapse = ","), n_dup = 0L, dup_cols = "-",
        n_obs = 0L, na_raw = length(paesi_29) * length(anni_panel),
        min = NA_real_, med = NA_real_, mean = NA_real_, max = NA_real_,
        flags = "", stringsAsFactors = FALSE
      ),
      data = tibble(geo = character(), year = integer(), !!vname := numeric()),
      flags_df = empty_flags
    ))
  }
  
  if ("freq" %in% names(df) && "A" %in% unique(df$freq)) df <- df[df$freq == "A", , drop = FALSE]
  if ("unit" %in% names(df) && "NR" %in% unique(df$unit)) df <- df[df$unit == "NR", , drop = FALSE]
  
  df$year_num <- as.integer(round(as.numeric(as.character(df[[tcol]]))))
  df_sub <- df[
    df$geo %in% paesi_29 &
      df$year_num %in% anni_panel &
      df$sex == "F" &
      df$age %in% c(age_15_49, "TOTAL") &
      !is.na(df$values),
    , drop = FALSE
  ]
  
  n_dup <- if (nrow(df_sub) > 0) sum((df_sub %>% count(geo, year_num, age))$n > 1) else 0L
  dup_cols_str <- "-"
  if (n_dup > 0) {
    other_cols <- setdiff(names(df_sub), c("geo", tcol, "year_num", "age", "values", fcol, "freq"))
    bad_cols <- other_cols[vapply(other_cols, function(cc) length(unique(df_sub[[cc]])) > 1, logical(1))]
    dup_cols_str <- if (length(bad_cols) > 0) paste(bad_cols, collapse = ",") else "verifica_chiave"
  }
  
  stato <- dplyr::case_when(
    nrow(df_sub) == 0 ~ "FILTRO_VUOTO",
    n_dup > 0         ~ "DUPLICATI",
    TRUE              ~ "OK"
  )
  
  if (stato == "OK") {
    num_df <- df_sub %>%
      filter(age %in% age_15_49) %>%
      group_by(geo, year_num) %>%
      summarise(n_classi = n(), pop_f_15_49 = sum(as.numeric(values)), .groups = "drop") %>%
      filter(n_classi == length(age_15_49))
    
    den_df <- df_sub %>%
      filter(age == "TOTAL") %>%
      transmute(geo = as.character(geo), year_num = year_num, pop_f_tot = as.numeric(values))
    
    out_tbl <- num_df %>%
      mutate(geo = as.character(geo)) %>%
      inner_join(den_df, by = c("geo", "year_num")) %>%
      transmute(geo, year = year_num, !!vname := round(100 * pop_f_15_49 / pop_f_tot, 4))
    
    if (!is.na(fcol)) {
      fl_raw <- as.character(df_sub[[fcol]])
      fl_raw[is.na(fl_raw) | trimws(fl_raw) == ""] <- "none"
      flags_df <- tibble(
        variabile = vname,
        geo = as.character(df_sub$geo),
        year = df_sub$year_num,
        flag = fl_raw
      ) %>%
        inner_join(out_tbl %>% select(geo, year), by = c("geo", "year")) %>%
        group_by(variabile, geo, year) %>%
        summarise(flag = riassumi_flag_osservazione(flag), .groups = "drop")
      
      tb <- sort(table(flags_df$flag), decreasing = TRUE)
      flag_str <- paste(names(tb), as.integer(tb), sep = ":", collapse = ",")
    } else {
      flag_str <- ""
      flags_df <- empty_flags
    }
  } else {
    out_tbl <- tibble(geo = character(), year = integer(), !!vname := numeric())
    flag_str <- ""
    flags_df <- empty_flags
  }
  
  vals_stat <- out_tbl[[vname]]
  
  list(
    audit = data.frame(
      var = vname, code = "demo_pjangroup", stato = stato,
      col_mancanti = "-", n_dup = as.integer(n_dup), dup_cols = dup_cols_str,
      n_obs = nrow(out_tbl),
      na_raw = length(paesi_29) * length(anni_panel) - nrow(out_tbl),
      min = if (length(vals_stat) == 0) NA_real_ else round(min(vals_stat), 2),
      med = if (length(vals_stat) == 0) NA_real_ else round(median(vals_stat), 2),
      mean = if (length(vals_stat) == 0) NA_real_ else round(mean(vals_stat), 2),
      max = if (length(vals_stat) == 0) NA_real_ else round(max(vals_stat), 2),
      flags = flag_str, stringsAsFactors = FALSE
    ),
    data = out_tbl,
    flags_df = flags_df
  )
}

res_list <- c(
  lapply(specs, function(s) applica_e_verifica(s, raw_cache[[s$code]])),
  list(costruisci_quota_donne_15_49(raw_cache[["demo_pjangroup"]]))
)

audit_df <- bind_rows(lapply(res_list, `[[`, "audit"))

options(width = 220)
cat("\n=== AUDIT COMPLETO 28 VARIABILI (data:", as.character(Sys.Date()), ") ===\n")
print(audit_df, row.names = FALSE)

# ==============================================================================
# CONTROLLI DIAGNOSTICI EXTRA (safe in base R)
# ==============================================================================
cat("\n=== CONTROLLI DIAGNOSTICI EXTRA ===\n")

if (!is.null(raw_cache[["prc_hpi_a"]])) {
  hpi <- as.data.frame(raw_cache[["prc_hpi_a"]])
  tcol <- intersect(c("TIME_PERIOD", "time"), names(hpi))[1]
  hpi_yr <- as.integer(round(as.numeric(as.character(hpi[[tcol]]))))
  hpi_sub <- hpi[
    hpi$geo %in% paesi_29 &
      hpi_yr %in% anni_panel &
      hpi$purchase == "TOTAL" &
      hpi$unit == "RCH_A_AVG" &
      !is.na(hpi$values),
    , drop = FALSE
  ]
  paesi_hpi_vuoti <- setdiff(paesi_29, unique(as.character(hpi_sub$geo)))
  anni_mancanti_hpi <- expand.grid(geo = paesi_29, year = anni_panel, stringsAsFactors = FALSE) %>%
    anti_join(
      data.frame(
        geo = as.character(hpi_sub$geo),
        year = as.integer(round(as.numeric(as.character(hpi_sub[[tcol]])))),
        stringsAsFactors = FALSE
      ),
      by = c("geo", "year")
    ) %>%
    group_by(geo) %>%
    summarise(anni_na = paste(sort(year), collapse = ","), n_na = n(), .groups = "drop")
  cat("[prc_hpi_a] righe valide:", nrow(hpi_sub),
      "| NA:", length(paesi_29) * length(anni_panel) - nrow(hpi_sub),
      "| Paesi interamente vuoti:", if (length(paesi_hpi_vuoti) == 0) "Nessuno" else paste(paesi_hpi_vuoti, collapse = ", "), "\n")
  if (nrow(anni_mancanti_hpi) > 0) print(as.data.frame(anni_mancanti_hpi), row.names = FALSE)
}

if (!is.null(raw_cache[["spr_exp_func"]])) {
  sf <- as.data.frame(raw_cache[["spr_exp_func"]])
  cat("[spr_exp_func] colonne:", paste(names(sf), collapse = ", "), "\n")
  tcol <- intersect(c("TIME_PERIOD", "time"), names(sf))[1]
  sf_yr <- as.integer(round(as.numeric(as.character(sf[[tcol]]))))
  sf_sub <- sf[sf$geo %in% paesi_29 & sf_yr %in% anni_panel & !is.na(sf$values), , drop = FALSE]
  if ("freq" %in% names(sf_sub) && "A" %in% unique(sf_sub$freq)) sf_sub <- sf_sub[sf_sub$freq == "A", , drop = FALSE]
  if ("unit" %in% names(sf_sub) && "PPS_HAB" %in% unique(sf_sub$unit)) sf_sub <- sf_sub[sf_sub$unit == "PPS_HAB", , drop = FALSE]
  if ("spscheme" %in% names(sf_sub) && "TOTAL" %in% unique(sf_sub$spscheme)) sf_sub <- sf_sub[sf_sub$spscheme == "TOTAL", , drop = FALSE]
  if ("spdepm" %in% names(sf_sub) && "TOTAL" %in% unique(sf_sub$spdepm)) sf_sub <- sf_sub[sf_sub$spdepm == "TOTAL", , drop = FALSE]
  if ("spfunc" %in% names(sf_sub) && "FAM" %in% unique(sf_sub$spfunc)) sf_sub <- sf_sub[sf_sub$spfunc == "FAM", , drop = FALSE]
  if ("spdeps" %in% names(sf_sub)) {
    cod_spr <- intersect(c("SPR", "TOTAL", "SPB"), unique(as.character(sf_sub$spdeps)))
    cat("  valori spdeps:", paste(sort(unique(as.character(sf_sub$spdeps))), collapse = ", "), "\n")
    if (length(cod_spr) > 0) sf_sub <- sf_sub[sf_sub$spdeps == cod_spr[1], , drop = FALSE]
  }
  if ("spdep" %in% names(sf_sub)) {
    cat("  valori spdep:", paste(sort(unique(as.character(sf_sub$spdep))), collapse = ", "), "\n")
    if ("SPR" %in% unique(sf_sub$spdep)) sf_sub <- sf_sub[sf_sub$spdep == "SPR", , drop = FALSE]
  }
  if (nrow(sf_sub) > 0) {
    cat("[spr_exp_func PPS_HAB check] n:", nrow(sf_sub),
        "| min:", round(min(sf_sub$values), 2),
        "| med:", round(median(sf_sub$values), 2),
        "| mean:", round(mean(sf_sub$values), 2),
        "| max:", round(max(sf_sub$values), 2), "\n")
    ffa_tbl <- res_list[[which(vapply(res_list, function(x) x$audit$var == "spesa_famiglia_pps_hab", logical(1)))]]$data
    if (nrow(ffa_tbl) > 0 && nrow(sf_sub) == nrow(ffa_tbl)) {
      chk_df <- sf_sub %>%
        transmute(geo = as.character(geo), year = as.integer(round(as.numeric(as.character(.data[[tcol]])))), val_func = as.numeric(values)) %>%
        inner_join(ffa_tbl, by = c("geo", "year"))
      if (nrow(chk_df) > 0) {
        diff_abs <- abs(chk_df$val_func - chk_df$spesa_famiglia_pps_hab)
        cat("  confronto spr_exp_ffa vs spr_exp_func: max|diff| =", round(max(diff_abs), 4),
            "| mean|diff| =", round(mean(diff_abs), 4), "\n")
      }
    }
  } else {
    cat("[spr_exp_func] nessuna riga dopo i filtri.\n")
  }
}

if (!is.null(raw_cache[["ilc_caindformal"]])) {
  ci <- as.data.frame(raw_cache[["ilc_caindformal"]])
  cat("[ilc_caindformal] valori duration disponibili:",
      paste(sort(unique(as.character(ci$duration))), collapse = ", "), "\n")
}

# Stop di sicurezza se qualsiasi filtro/duplicato non e OK
problemi <- audit_df %>% filter(stato != "OK")
if (nrow(problemi) > 0) {
  cat("\n=== [STOP DI SICUREZZA] SCHEMA REALE DEI DATASET CON PROBLEMI ===\n")
  for (cd in unique(problemi$code)) {
    df <- as.data.frame(raw_cache[[cd]])
    cat("\n---", cd, "---\n")
    for (cn in setdiff(names(df), c("geo", "TIME_PERIOD", "time", "values", "flags", "OBS_FLAG"))) {
      vals <- sort(unique(as.character(df[[cn]])))
      cat("  ", cn, "(", length(vals), "):", paste(head(vals, 40), collapse = ", "),
          if (length(vals) > 40) " ..." else "", "\n")
    }
  }
  stop("Rilevati ", nrow(problemi), " problemi di filtro/duplicati. Nessun file finale sovrascritto.")
}

# ==============================================================================
# 4. UNIONE PANEL GREZZO E CONTROLLO COPERTURA (> 15% NA O PAESI VUOTI)
# ==============================================================================

griglia_base <- expand.grid(geo = paesi_29, year = anni_panel, stringsAsFactors = FALSE) %>%
  arrange(geo, year)

lista_df  <- c(list(griglia_base), lapply(res_list, `[[`, "data"))
panel_raw <- reduce(lista_df, left_join, by = c("geo", "year")) %>%
  arrange(geo, year)

vars_estr <- setdiff(names(panel_raw), c("geo", "year"))

report_na_grezzi <- data.frame(
  Variabile = vars_estr,
  NA_Grezzi = as.integer(colSums(is.na(panel_raw[, vars_estr]))),
  Perc_NA = round(colMeans(is.na(panel_raw[, vars_estr])) * 100, 2),
  Paesi_Vuoti = vapply(vars_estr, function(v) {
    vuoti <- panel_raw %>%
      group_by(geo) %>%
      summarise(all_na = all(is.na(.data[[v]])), .groups = "drop") %>%
      filter(all_na) %>%
      pull(geo)
    if (length(vuoti) == 0) "Nessuno" else paste(vuoti, collapse = ", ")
  }, character(1)),
  row.names = NULL,
  stringsAsFactors = FALSE
)

cat("\n=== REPORT NA GREZZI (PRE-FILTRO) ===\n")
print(report_na_grezzi, row.names = FALSE)

variabili_da_scartare <- report_na_grezzi %>%
  filter(Perc_NA > 15 | Paesi_Vuoti != "Nessuno") %>%
  pull(Variabile)

panel_clean <- if (length(variabili_da_scartare) > 0) {
  panel_raw %>% select(-all_of(variabili_da_scartare))
} else {
  panel_raw
}

# Dettaglio Paese/anni mancanti per ogni variabile mantenuta con NA > 0
vars_con_na <- report_na_grezzi %>%
  filter(NA_Grezzi > 0, !(Variabile %in% variabili_da_scartare)) %>%
  pull(Variabile)

if (length(vars_con_na) > 0) {
  cat("\n=== DETTAGLIO NA PER PAESE (variabili mantenute) ===\n")
  for (v in vars_con_na) {
    det <- panel_clean %>%
      filter(is.na(.data[[v]])) %>%
      group_by(geo) %>%
      summarise(n_na = n(), anni = paste(sort(year), collapse = ","), .groups = "drop") %>%
      as.data.frame()
    cat("\n[", v, "] totale NA =", sum(det$n_na), "\n")
    print(det, row.names = FALSE)
  }
}

# Tabella dinamica delle variabili escluse (inclusa prezzi_case_var da prc_hpi_a)
tab2_escluse <- report_na_grezzi %>% filter(Variabile %in% variabili_da_scartare)
if (!is.null(raw_cache[["prc_hpi_a"]])) {
  hpi <- as.data.frame(raw_cache[["prc_hpi_a"]])
  tcol <- intersect(c("TIME_PERIOD", "time"), names(hpi))[1]
  hpi_yr <- as.integer(round(as.numeric(as.character(hpi[[tcol]]))))
  hpi_sub <- hpi[
    hpi$geo %in% paesi_29 &
      hpi_yr %in% anni_panel &
      hpi$purchase == "TOTAL" &
      hpi$unit == "RCH_A_AVG" &
      !is.na(hpi$values),
    , drop = FALSE
  ]
  na_hpi <- length(paesi_29) * length(anni_panel) - nrow(hpi_sub)
  vuoti_hpi <- setdiff(paesi_29, unique(as.character(hpi_sub$geo)))
  tab2_escluse <- bind_rows(
    data.frame(
      Variabile = "prezzi_case_var",
      NA_Grezzi = as.integer(na_hpi),
      Perc_NA = round(na_hpi / (length(paesi_29) * length(anni_panel)) * 100, 2),
      Paesi_Vuoti = if (length(vuoti_hpi) == 0) "Nessuno" else paste(vuoti_hpi, collapse = ", "),
      stringsAsFactors = FALSE
    ),
    tab2_escluse
  )
}

# ==============================================================================
# 5. IMPUTAZIONE SENZA LEAKAGE DAL TARGET (solo sui regressori esogeni)
# ==============================================================================

vars_target <- intersect(c("tfr_tot", "quota_primo_figlio", "quota_secondo_figlio"), names(panel_clean))
vars_exog   <- setdiff(names(panel_clean), c("geo", "year", vars_target))

if (sum(is.na(panel_clean$tfr_tot)) > 0) {
  stop("tfr_tot presenta ", sum(is.na(panel_clean$tfr_tot)), " NA: verificare prima di procedere.")
}

# Stadio 1: interpolazione lineare intra-Paese (maxgap = 2, rule = 1) solo sui regressori
panel_interp <- panel_clean %>%
  arrange(geo, year) %>%
  group_by(geo) %>%
  mutate(across(
    all_of(vars_exog),
    ~ if (sum(!is.na(.x)) >= 2) na.approx(.x, x = year, maxgap = 2, na.rm = FALSE, rule = 1) else .x
  )) %>%
  ungroup()

# Stadio 2: missForest solo sui regressori esogeni (esclusi tfr_tot e quote parity!)
df_per_rf <- panel_interp %>%
  select(geo, year, all_of(vars_exog)) %>%
  mutate(geo = as.factor(geo)) %>%
  as.data.frame()

tab_oob <- data.frame(
  Variabile = character(),
  NA_Imputati_RF = integer(),
  MSE_OOB = numeric(),
  SD_Oss = numeric(),
  NRMSE_Var = numeric(),
  stringsAsFactors = FALSE
)
nrmse_pooled_nonstd <- NA_real_

if (sum(is.na(df_per_rf)) > 0) {
  set.seed(42)
  rf_out <- missForest(df_per_rf, variablewise = TRUE, verbose = FALSE)
  df_exog_imp <- rf_out$ximp
  
  oob_vec <- as.numeric(rf_out$OOBerror)
  if (length(oob_vec) == ncol(df_per_rf)) {
    names(oob_vec) <- names(df_per_rf)
    num_cols_rf    <- names(df_per_rf)[vapply(df_per_rf, is.numeric, logical(1))]
    cols_con_na_rf <- num_cols_rf[vapply(num_cols_rf, function(cc) sum(is.na(df_per_rf[[cc]])) > 0, logical(1))]
    
    tab_oob <- purrr::map_dfr(cols_con_na_rf, function(cc) {
      mse_j <- oob_vec[[cc]]
      sd_j  <- sd(df_per_rf[[cc]], na.rm = TRUE)
      data.frame(
        Variabile = cc,
        NA_Imputati_RF = as.integer(sum(is.na(df_per_rf[[cc]]))),
        MSE_OOB = round(mse_j, 4),
        SD_Oss = round(sd_j, 4),
        NRMSE_Var = round(sqrt(mse_j) / sd_j, 4),
        stringsAsFactors = FALSE
      )
    })
    
    if (length(cols_con_na_rf) > 0) {
      mat_num <- as.matrix(df_per_rf[, num_cols_rf, drop = FALSE])
      nrmse_pooled_nonstd <- sqrt(
        mean(oob_vec[cols_con_na_rf], na.rm = TRUE) / var(as.vector(mat_num), na.rm = TRUE)
      )
    }
  } else {
    warning("Lunghezza OOBerror inattesa (", length(oob_vec), " vs ", ncol(df_per_rf), " colonne).")
  }
} else {
  df_exog_imp <- df_per_rf
}

# Ricomposizione finale: target e quote parity restano NON imputati
panel_final <- df_exog_imp %>%
  mutate(geo = as.character(geo), year = as.integer(year)) %>%
  left_join(panel_clean %>% select(geo, year, all_of(vars_target)), by = c("geo", "year")) %>%
  mutate(
    tfr_1 = if ("quota_primo_figlio" %in% names(.)) round(tfr_tot * (quota_primo_figlio / 100), 3) else NA_real_,
    tfr_2 = if ("quota_secondo_figlio" %in% names(.)) round(tfr_tot * (quota_secondo_figlio / 100), 3) else NA_real_
  ) %>%
  arrange(geo, year)

stopifnot(sum(is.na(panel_final[, c("geo", "year", "tfr_tot", vars_exog)])) == 0)

write.csv(panel_final, path_final, row.names = FALSE)
cat("\n[OK] Salvato dataset finale in:", path_final,
    "(", nrow(panel_final), "righe x", ncol(panel_final), "colonne )\n")
cat("[INFO] NRMSE pooled non standardizzato (solo confronto con vecchio 3e-4):",
    format(signif(nrmse_pooled_nonstd, 3), scientific = TRUE), "\n")
if (nrow(tab_oob) > 0) {
  cat("\n=== ERRORI OOB PER VARIABILE (missForest, solo regressori esogeni) ===\n")
  print(tab_oob, row.names = FALSE)
  cat("[INFO] Media NRMSE_Var (colonne imputate):", round(mean(tab_oob$NRMSE_Var, na.rm = TRUE), 4), "\n")
}

# ==============================================================================
# 6. ESPORTAZIONE TABELLE LaTeX DINAMICHE (03_outputs/tables/01_DataDownload/)
# ==============================================================================

# Data (o intervallo) di estrazione esportata automaticamente per LaTeX
date_uniche <- sort(unique(na.omit(substr(manifest$data_estrazione, 1, 10))))
date_fmt    <- format(as.Date(date_uniche), "%d/%m/%Y")
txt_data    <- if (length(date_fmt) == 1) date_fmt else paste0(date_fmt[1], "--", tail(date_fmt, 1))
writeLines(paste0(txt_data, "%"), file.path(dir_tab_01, "data_estrazione.tex"))

salva_tabella_tex <- function(df, nome_file, caption, label, longtable = FALSE, col_spec = NULL) {
  tab_tex <- knitr::kable(
    df,
    format    = "latex",
    booktabs  = TRUE,
    longtable = longtable,
    escape    = TRUE,
    caption   = caption,
    label     = label
  )
  lines <- unlist(strsplit(as.character(tab_tex), "\n", fixed = TRUE))
  
  if (!is.null(col_spec)) {
    idx_lt <- grep("\\\\begin\\{(longtable|tabular)\\}", lines)[1]
    if (!is.na(idx_lt)) {
      lines[idx_lt] <- sub("\\{[^}]+\\}$", paste0("{", col_spec, "}"), lines[idx_lt])
    }
  }
  
  if (longtable) {
    idx_top <- which(trimws(lines) == "\\toprule")[1]
    idx_mid <- which(trimws(lines) == "\\midrule")[1]
    if (!is.na(idx_top) && !is.na(idx_mid) && idx_mid > idx_top) {
      hdr <- lines[(idx_top + 1):(idx_mid - 1)]
      lines <- append(lines, c("\\endfirsthead", "\\toprule", hdr, "\\midrule", "\\endhead"), after = idx_mid)
    }
  }
  
  writeLines(lines, file.path(dir_tab_01, nome_file))
}

tab1_sdmx <- bind_rows(
  purrr::map_dfr(specs, function(s) {
    if (!(s$var %in% names(panel_final))) return(NULL)
    filt_str <- paste(vapply(s$filtri, paste, character(1), collapse = "+"), collapse = ", ")
    data.frame(
      Variabile     = s$var,
      Dominio       = s$dominio,
      Tabella       = s$code,
      `Filtro SDMX` = filt_str,
      check.names   = FALSE,
      stringsAsFactors = FALSE
    )
  }),
  if ("quota_donne_15_49" %in% names(panel_final)) {
    data.frame(
      Variabile     = "quota_donne_15_49",
      Dominio       = "Demografia",
      Tabella       = "demo_pjangroup",
      `Filtro SDMX` = "F, NR, 15-49/TOT",
      check.names   = FALSE,
      stringsAsFactors = FALSE
    )
  },
  data.frame(
    Variabile     = c("tfr_1", "tfr_2"),
    Dominio       = c("Demografia", "Demografia"),
    Tabella       = c("Derivata", "Derivata"),
    `Filtro SDMX` = c("tfr_tot * pct_1", "tfr_tot * pct_2"),
    check.names   = FALSE,
    stringsAsFactors = FALSE
  )
)

vars_track <- names(panel_final)
na_grezzi_all <- vapply(vars_track, function(v) {
  if (v %in% names(panel_clean)) sum(is.na(panel_clean[[v]]))
  else if (v == "tfr_1") sum(is.na(panel_clean$tfr_tot * panel_clean$quota_primo_figlio))
  else if (v == "tfr_2") sum(is.na(panel_clean$tfr_tot * panel_clean$quota_secondo_figlio))
  else 0L
}, integer(1))

na_post_all <- vapply(vars_track, function(v) {
  if (v %in% names(panel_interp)) sum(is.na(panel_interp[[v]]))
  else na_grezzi_all[[v]]
}, integer(1))

na_final_all <- vapply(vars_track, function(v) sum(is.na(panel_final[[v]])), integer(1))

tab3_na <- data.frame(
  Variabile      = vars_track,
  `NA grezzi`    = na_grezzi_all,
  `Post-interp.` = na_post_all,
  `NA finali`    = na_final_all,
  `Copert. (%)`  = round((1 - na_final_all / nrow(panel_final)) * 100, 1),
  check.names    = FALSE,
  row.names      = NULL,
  stringsAsFactors = FALSE
)

vars_num_fin <- setdiff(names(panel_final), c("geo", "year"))
tab4_desc <- data.frame(
  Variabile = vars_num_fin,
  N         = vapply(panel_final[vars_num_fin], function(x) sum(!is.na(x)), integer(1)),
  Media     = round(vapply(panel_final[vars_num_fin], mean, numeric(1), na.rm = TRUE), 2),
  SD        = round(vapply(panel_final[vars_num_fin], sd, numeric(1), na.rm = TRUE), 2),
  Mediana   = round(vapply(panel_final[vars_num_fin], median, numeric(1), na.rm = TRUE), 2),
  Min       = round(vapply(panel_final[vars_num_fin], min, numeric(1), na.rm = TRUE), 2),
  Max       = round(vapply(panel_final[vars_num_fin], max, numeric(1), na.rm = TRUE), 2),
  row.names = NULL,
  stringsAsFactors = FALSE
)

tab5_flags <- bind_rows(lapply(res_list, `[[`, "flags_df")) %>%
  filter(variabile %in% names(panel_final)) %>%
  group_by(variabile, flag) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(variabile) %>%
  summarise(
    `Oss.`             = sum(n),
    `Distribuzione flag` = paste(flag, n, sep = "=", collapse = ", "),
    `% con flag`       = round(sum(n[flag != "none"]) / sum(n) * 100, 2),
    .groups            = "drop"
  ) %>%
  rename(Variabile = variabile) %>%
  as.data.frame()

salva_tabella_tex(
  tab1_sdmx, "tab_metadati_sdmx.tex",
  paste0("Codici tabella e filtri SDMX Eurostat (estrazione: ", txt_data, "; prefisso DOI permanente: 10.2908/)"),
  "metadati_sdmx", longtable = TRUE, col_spec = "lllp{4.2cm}"
)
salva_tabella_tex(
  tab2_escluse %>% rename(`NA grezzi` = NA_Grezzi, `% NA` = Perc_NA, `Paesi vuoti` = Paesi_Vuoti),
  "tab_escluse.tex",
  "Variabili candidate escluse per lacune strutturali (> 15\\% NA o Paesi interamente mancanti)",
  "escluse", longtable = FALSE
)
salva_tabella_tex(
  tab3_na, "tab_tracciamento_na.tex",
  "Valori mancanti nei tre stadi della pulizia (NT = 406; quote parity e TFR derivati non imputati)",
  "tracciamento_na", longtable = TRUE
)
salva_tabella_tex(
  tab4_desc, "tab_descrittive.tex",
  "Statistiche descrittive delle variabili nel panel definitivo (N = 29 Paesi, 2010-2023)",
  "descrittive", longtable = TRUE
)
salva_tabella_tex(
  tab5_flags, "tab_flag_qualita.tex",
  "Flag di qualità Eurostat riassunti per osservazione Paese-anno",
  "flag_qualita", longtable = TRUE, col_spec = "lrp{5.5cm}r"
)
if (nrow(tab_oob) > 0) {
  salva_tabella_tex(
    tab_oob %>% rename(`NA imputati` = NA_Imputati_RF, `MSE OOB` = MSE_OOB, `SD oss.` = SD_Oss, `NRMSE` = NRMSE_Var),
    "tab_imputazione_oob.tex",
    "Errore out-of-bag per variabile dell'imputazione missForest (solo regressori esogeni)",
    "imputazione_oob", longtable = FALSE
  )
}

cat("\n=== STATISTICHE DESCRITTIVE DEFINITIVE ===\n")
print(tab4_desc, row.names = FALSE)
cat("\n[FINE] Tabelle salvate in:", dir_tab_01, "\n")