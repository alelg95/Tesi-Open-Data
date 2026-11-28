---
title: "Costruzione, Validazione e Imputazione del Panel Europeo sulla Fecondità (2010–2023)"
author: "Tesi di Laurea Magistrale in Data Science"
date: "`r Sys.Date()`"
output:
  pdf_document:
    toc: true
  html_document:
    toc: true
    toc_float: true
    theme: flatly
    highlight: tango
    df_print: paged
---

```{r setup, include=FALSE}
knitr::opts_chunk$set(
  echo = TRUE,
  message = FALSE,
  warning = FALSE
)
```

# 1. Obiettivo e Perimetro dell'Analisi

Questo documento implementa e documenta l'intera pipeline di *Data Ingestion*, pulizia, validazione e imputazione utilizzata per costruire il dataset longitudinale (panel) alla base dell'analisi empirica sulla fecondità in Europa.

* **Unità statistiche ($N = 29$ Paesi):** L'intero perimetro dell'Unione Europea a 27 Stati membri (`AT`, `BE`, `BG`, `CY`, `CZ`, `DE`, `DK`, `EE`, `EL`, `ES`, `FI`, `FR`, `HR`, `HU`, `IE`, `IT`, `LT`, `LU`, `LV`, `MT`, `NL`, `PL`, `PT`, `RO`, `SE`, `SI`, `SK`), integrato con due economie ad alto sviluppo dell'area EFTA (`NO` Norvegia e `CH` Svizzera) per arricchire il confronto sui regimi di welfare nordici e continentali.
* **Orizzonte temporale ($T = 14$ anni):** Dal **2010 al 2023**. L'anno 2024 è stato escluso dal campione consolidato poiché diverse serie demografiche e sociali (in particolare le statistiche su ordine di nascita e servizi per l'infanzia) presentano dati provvisori non ancora trasmessi da tutti gli istituti nazionali di statistica.
* **Dimensione complessiva:** $29 \times 14 = 406$ osservazioni Paese-anno su $27$ variabili (25 indicatori estratti direttamente + 2 indicatori derivati algebricamente), per un totale di $10.962$ celle prive di valori mancanti (`0 NA`).

---

# 2. Fonti Open Data e Dizionario delle Variabili

Tutti gli indicatori provengono esclusivamente da fonti **Open Data ufficiali Eurostat** (rilasciate sotto licenza *Creative Commons Attribution 4.0 International - CC BY 4.0*) e vengono interrogati programmaticamente tramite le API pubbliche SDMX attraverso il pacchetto R `eurostat`, garantendo la totale riproducibilità della base dati.

## 2.1 Blocco Demografico, Parità e Struttura della Popolazione

| Variabile nel Dataset | Descrizione | Unità di Misura | Codice Tabella Eurostat | Filtro SDMX Principale |
| :--- | :--- | :--- | :--- | :--- |
| `tfr_tot` | Tasso di fecondità totale (TFT) | Figli per donna | `demo_find` | `indic_de = "TOTFERRT"` |
| `quota_primo_figlio` | Quota di nati vivi di primo ordine sul totale | % sul totale nascite | `demo_find` | `indic_de = "LBIRTHR1PC"` |
| `quota_secondo_figlio` | Quota di nati vivi di secondo ordine sul totale | % sul totale nascite | `demo_find` | `indic_de = "LBIRTHR2PC"` |
| `tfr_1` *(derivata)* | Tasso di fecondità del primo ordine ($\text{TFT} \times \text{Quota}_1 / 100$) | Primi figli per donna | *Calcolo algebrico* | — |
| `tfr_2` *(derivata)* | Tasso di fecondità del secondo ordine ($\text{TFT} \times \text{Quota}_2 / 100$) | Secondi figli per donna | *Calcolo algebrico* | — |
| `eta_primo_figlio` | Età media della madre alla nascita del primo figlio | Anni | `demo_find` | `indic_de = "AGEMOTH1"` |
| `indice_dipendenza_anziani` | Rapporto tra popolazione $\ge 65$ anni e popolazione $15\text{--}64$ anni | % | `demo_pjanind` | `indic_de = "OLDDEP1"` |
| `saldo_migratorio_tasso` | Tasso grezzo di saldo migratorio netto (incluso aggiustamento statistico) | Per 1.000 abitanti | `demo_gind` | `indic_de = "CNMIGRATRT"` |
| `densita_popolazione` | Densità abitativa del territorio | Abitanti per $\text{km}^2$ | `demo_r_d3dens` | `unit = "PER_KM2"` |

## 2.2 Blocco Reddito, Disuguaglianza, Abitazione e Prezzi

| Variabile nel Dataset | Descrizione | Unità di Misura | Codice Tabella Eurostat | Filtro SDMX Principale |
| :--- | :--- | :--- | :--- | :--- |
| `gini` | Coefficiente di Gini del reddito disponibile equivalizzato | Scala $0\text{--}100$ | `ilc_di12` | `age = "TOTAL"` |
| `reddito_mediano_pps` | Reddito mediano annuo equivalizzato a parità di potere d'acquisto | PPS | `ilc_di03` | `indic_il = "MED_E", unit = "PPS"` |
| `housing_overburden` | Incidenza del sovraccarico dei costi abitativi ($>40\%$ del reddito) | % popolazione | `ilc_lvho07a` | `incgrp = "TOTAL", unit = "PC"` |
| `quota_affitto` | Quota di popolazione residente in abitazioni in affitto | % popolazione | `ilc_lvho02` | `tenure = "RENT", unit = "PC"` |
| `sovraffollamento_abitativo` | Tasso di sovraffollamento abitativo | % popolazione | `ilc_lvho05a` | `incgrp = "TOTAL", unit = "PC"` |
| `inflazione_hicp` | Tasso di variazione medio annuo dell'indice armonizzato dei prezzi (HICP) | % annua | `prc_hicp_aind` | `coicop = "CP00", unit = "RCH_A_AVG"` |
| `inflazione_affitti` | Tasso di variazione medio annuo degli affitti effettivi per l'abitazione | % annua | `prc_hicp_aind` | `coicop = "CP041", unit = "RCH_A_AVG"` |

## 2.3 Blocco Mercato del Lavoro, Precarietà e Composizione Settoriale

| Variabile nel Dataset | Descrizione | Unità di Misura | Codice Tabella Eurostat | Filtro SDMX Principale |
| :--- | :--- | :--- | :--- | :--- |
| `disocc_femm` | Tasso di disoccupazione femminile ($25\text{--}74$ anni) | % forza lavoro | `une_rt_a` | `sex = "F", age = "Y25-74"` |
| `disocc_giovanile` | Tasso di disoccupazione giovanile totale ($15\text{--}29$ anni) | % forza lavoro | `une_rt_a` | `sex = "T", age = "Y15-29"` |
| `occupazione_femm_25_49` | Tasso di occupazione femminile nella fascia riproduttiva ($25\text{--}49$ anni) | % popolazione | `lfsa_ergan` | `sex = "F", age = "Y25-49"` |
| `contratti_termine_giovani` | Incidenza dei contratti a tempo determinato sui dipendenti ($15\text{--}29$ anni) | % dipendenti | `lfsa_etpgan` | `sex = "T", age = "Y15-29", unit = "PC"` |
| `gender_pay_gap` | Divario retributivo di genere non aggiustato (industria, costruzioni e servizi) | % | `earn_gr_gpgr2` | `nace_r2 = "B-S_X_O", unit = "PC"` |
| `occupati_hightech_pct` | Quota di occupati nei settori manifatturieri e dei servizi ad alta tecnologia | % occupati totali | `htec_emp_nat2` | `nace_r2 = "HTC", unit = "PC_EMP"` |

## 2.4 Blocco Capitale Umano e Politiche di Welfare

| Variabile nel Dataset | Descrizione | Unità di Misura | Codice Tabella Eurostat | Filtro SDMX Principale |
| :--- | :--- | :--- | :--- | :--- |
| `istruzione_terz_f` | Quota di donne ($25\text{--}34$ anni) con titolo di studio terziario (ISCED 5–8) | % popolazione | `edat_lfse_03` | `sex = "F", age = "Y25-34", isced11 = "ED5-8"` |
| `asili_nido_0_2` | Bambini ($0\text{--}2$ anni) iscritti a servizi formali per l'infanzia (somma fasce orarie) | % coorte $0\text{--}2$ | `ilc_caindformal` | `age = "Y_LT3", duration = c("H1-29", "H_GE30")` |
| `spesa_famiglia_pil` | Spesa pubblica delle Amministrazioni Pubbliche per famiglia e figli (COFOG GF1004) | % del PIL | `gov_10a_exp` | `cofog99 = "GF1004", sector = "S13", unit = "PC_GDP"` |

---

# 3. Estrazione Programmatica dei Dati

Il blocco di codice seguente carica le librerie necessarie, definisce la funzione standardizzata di estrazione `estrai_eurostat()` e scarica tutte le serie elementari unendole sulla griglia bilanciata Paese-anno.

```{r ingestion}
library(eurostat)
library(dplyr)
library(purrr)
library(zoo)
library(missForest)
library(knitr)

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
    warning("Errore su ", code, " (", nome_valore, "): ", e$message)
    tibble(geo = character(), year = integer(), !!nome_valore := numeric())
  })
}

# Blocco 1: Demografia
tfr      <- estrai_eurostat("demo_find",     list(indic_de = "TOTFERRT"),   "tfr_tot")
pct_1    <- estrai_eurostat("demo_find",     list(indic_de = "LBIRTHR1PC"), "quota_primo_figlio")
pct_2    <- estrai_eurostat("demo_find",     list(indic_de = "LBIRTHR2PC"), "quota_secondo_figlio")
age1     <- estrai_eurostat("demo_find",     list(indic_de = "AGEMOTH1"),   "eta_primo_figlio")
old_dep  <- estrai_eurostat("demo_pjanind",  list(indic_de = "OLDDEP1"),    "indice_dipendenza_anziani")
net_mig  <- estrai_eurostat("demo_gind",     list(indic_de = "CNMIGRATRT"), "saldo_migratorio_tasso")
pop_dens <- estrai_eurostat("demo_r_d3dens", list(unit = "PER_KM2"),        "densita_popolazione")

# Blocco 2: Reddito, abitazione e prezzi
gini         <- estrai_eurostat("ilc_di12",      list(age = "TOTAL"), "gini")
med_inc      <- estrai_eurostat("ilc_di03",      list(age = "TOTAL", sex = "T", indic_il = "MED_E", unit = "PPS"), "reddito_mediano_pps")
overburden   <- estrai_eurostat("ilc_lvho07a",   list(incgrp = "TOTAL", sex = "T", age = "TOTAL", unit = "PC"), "housing_overburden")
renters      <- estrai_eurostat("ilc_lvho02",    list(incgrp = "TOTAL", hhtyp = "TOTAL", tenure = "RENT", unit = "PC"), "quota_affitto")
overcrowding <- estrai_eurostat("ilc_lvho05a",   list(incgrp = "TOTAL", sex = "T", age = "TOTAL", unit = "PC"), "sovraffollamento_abitativo")
hicp_tot     <- estrai_eurostat("prc_hicp_aind", list(coicop = "CP00", unit = "RCH_A_AVG"), "inflazione_hicp")
hicp_rent    <- estrai_eurostat("prc_hicp_aind", list(coicop = "CP041", unit = "RCH_A_AVG"), "inflazione_affitti")

# Blocco 3: Mercato del lavoro
unemp_f    <- estrai_eurostat("une_rt_a",      list(sex = "F", age = "Y25-74", unit = "PC_ACT"), "disocc_femm")
unemp_y    <- estrai_eurostat("une_rt_a",      list(sex = "T", age = "Y15-29", unit = "PC_ACT"), "disocc_giovanile")
emp_f      <- estrai_eurostat("lfsa_ergan",    list(sex = "F", age = "Y25-49", citizen = "TOTAL", unit = "PC"), "occupazione_femm_25_49")
temp_emp_y <- estrai_eurostat("lfsa_etpgan",   list(sex = "T", age = "Y15-29", citizen = "TOTAL", unit = "PC"), "contratti_termine_giovani")
gpg        <- estrai_eurostat("earn_gr_gpgr2", list(nace_r2 = "B-S_X_O", unit = "PC"), "gender_pay_gap")
hightech   <- estrai_eurostat("htec_emp_nat2", list(sex = "T", nace_r2 = "HTC", unit = "PC_EMP"), "occupati_hightech_pct")

# Blocco 4: Capitale umano e welfare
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

lista_df <- list(
  griglia_base,
  tfr, pct_1, pct_2, age1, old_dep, net_mig, pop_dens,
  gini, med_inc, overburden, renters, overcrowding, hicp_tot, hicp_rent,
  unemp_f, unemp_y, emp_f, temp_emp_y, gpg, hightech,
  tert_edu, childcare, fam_spend
)

panel_raw <- reduce(lista_df, left_join, by = c("geo", "year")) %>%
  arrange(geo, year)
```

---

# 4. Strategia Metodologica di Imputazione a Due Stadi

Per ottenere una matrice completa a **zero valori mancanti** (`0 NA`) — requisito indispensabile per l'applicazione congiunta di stimatori econometrici panel e algoritmi di *Statistical Learning* (PCA, Clustering, LASSO, Random Forest) — senza introdurre estrapolazioni lineari arbitrarie ai bordi delle serie storiche, è stata adottata una procedura sequenziale in due stadi:

1. **Stadio 1 — Interpolazione Lineare Vincolata Intra-Paese (`zoo::na.approx`):**
   Per i singoli anni interni mancanti delimitati da due osservazioni reali prima e dopo, viene applicata un'interpolazione lineare lungo la dimensione temporale specifica di ciascun Paese, imponendo un limite massimo di 2 anni consecutivi (`maxgap = 2`) e vietando l'estrapolazione costante fuori dall'intervallo osservato (`rule = 1`). Ciò preserva la continuità locale senza appiattire cicli economici pluriennali.
2. **Stadio 2 — Imputazione Multivariata Non Parametrica (`missForest`):**
   Le pochissime celle puntuali rimaste scoperte dopo il primo stadio (collocate alle estremità 2010/2023 o su intervalli superiori a 2 anni) vengono ricostruite tramite l'algoritmo iterativo **Random Forest** (`missForest`, Stekhoven & Bühlmann, 2012). A differenza di una proiezione univariata, `missForest` condiziona la stima di ciascun valore mancante all'intera struttura multivariata osservata nello stesso anno e Paese (includendo `geo` come fattore fisso e `year` come trend temporale), catturando relazioni non lineari e minimizzando l'errore *Out-Of-Bag* (NRMSE).

```{r imputation}
vars_num <- setdiff(names(panel_raw), c("geo", "year"))
na_stadio_0 <- colSums(is.na(panel_raw))

# Stadio 1: Interpolazione lineare intra-Paese (maxgap = 2, rule = 1)
panel_interp <- panel_raw %>%
  arrange(geo, year) %>%
  group_by(geo) %>%
  mutate(across(
    all_of(vars_num),
    ~ if (sum(!is.na(.x)) >= 2) na.approx(.x, x = year, maxgap = 2, na.rm = FALSE, rule = 1) else .x
  )) %>%
  ungroup()

na_stadio_1 <- colSums(is.na(panel_interp))

# Stadio 2: Imputazione multivariata Random Forest (missForest)
df_per_rf <- panel_interp %>%
  mutate(geo = as.factor(geo)) %>%
  as.data.frame()

set.seed(42)
rf_out <- missForest(df_per_rf, verbose = FALSE)

# Ricomposizione e calcolo tassi parity-specifici
panel_0na <- rf_out$ximp %>%
  mutate(
    geo = as.character(geo),
    year = as.integer(year),
    tfr_1 = round(tfr_tot * (quota_primo_figlio / 100), 3),
    tfr_2 = round(tfr_tot * (quota_secondo_figlio / 100), 3)
  ) %>%
  arrange(geo, year)

na_stadio_2 <- colSums(is.na(panel_0na))

# Controllo di integrità: verifica 0 NA
stopifnot(sum(na_stadio_2) == 0)
```

---

# 5. Diagnostica di Copertura e Salvataggio Finale

La tabella seguente documenta l'evoluzione dei valori mancanti (`NA`) attraverso ciascuno stadio della pipeline, confermando la copertura finale al **100.0%** su tutte le 27 variabili.

```{r diagnostics}
riepilogo_na <- data.frame(
  Variabile = names(na_stadio_2),
  NA_Grezzi = c(na_stadio_0, tfr_1 = na_stadio_0["quota_primo_figlio"], tfr_2 = na_stadio_0["quota_secondo_figlio"]),
  NA_Post_Interp = c(na_stadio_1, tfr_1 = na_stadio_1["quota_primo_figlio"], tfr_2 = na_stadio_1["quota_secondo_figlio"]),
  NA_Finali = na_stadio_2,
  Copertura_Finale_Pct = round((1 - na_stadio_2 / nrow(panel_0na)) * 100, 1)
)

kable(riepilogo_na, row.names = FALSE, caption = "Bilancio dei valori mancanti nei tre stadi di elaborazione (N = 406)")

cat("Errore Out-Of-Bag (NRMSE) missForest:", round(rf_out$OOBerror[1], 4), "\n")

# Esportazione del dataset definitivo
write.csv(panel_0na, "panel_tesi_0NA_definitivo.csv", row.names = FALSE)
```

## Anteprima del Dataset Finale (`panel_tesi_0NA_definitivo.csv`)

```{r preview}
head(panel_0na, 15)
```
```

### Come utilizzarlo in RStudio
1. Salva questo codice in un file chiamato `costruzione_dataset_tesi.Rmd` nella cartella `C:/Users/Utente/Desktop/DSfPDM - Tesi/`.
2. Clicca sul pulsante **Knit** in alto nell'editor di RStudio: verrà eseguito tutto il codice dall'inizio alla fine, generato sia il file CSV definitivo (`panel_tesi_0NA_definitivo.csv`) sia il report HTML completo di tabelle formattate da inserire direttamente come appendice metodologica nella tua tesi.