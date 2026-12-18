# ==============================================================================
# DASHBOARD INTERATTIVA SHINY - SIMULATORE WHAT-IF & BENCHMARK MODELLI ML (TFR)
# Percorso: 04_shiny_app/app.R
# Dipendenze: shiny, dplyr, ggplot2, ranger, glmnet (nessun pacchetto extra)
# ==============================================================================

library(shiny)
library(dplyr)
library(ggplot2)
library(ranger)
library(glmnet)

# ------------------------------------------------------------------------------
# 1. CARICAMENTO DATI E MODELLI PRE-ADDESTRATI
# ------------------------------------------------------------------------------
path_rds <- if (file.exists("modelli_shiny_tesi.rds")) {
  "modelli_shiny_tesi.rds"
} else {
  file.path("04_shiny_app", "modelli_shiny_tesi.rds")
}

if (!file.exists(path_rds)) {
  stop("File 'modelli_shiny_tesi.rds' non trovato. Eseguire prima lo Script 4.")
}

bundle         <- readRDS(path_rds)
df             <- bundle$df
idx_train      <- bundle$idx_train
regressori_sel <- if (!is.null(bundle$regressori_sel)) bundle$regressori_sel else bundle$regressori_21
medie_tr       <- bundle$medie_tr
sd_tr          <- bundle$sd_tr
lista_vars_set <- bundle$lista_vars_set
tabella_finale <- bundle$tabella_finale
tab_mlp_prof   <- bundle$tab_mlp_prof
modelli        <- bundle$modelli

n_tot   <- nrow(df)
n_train <- length(idx_train)
n_test  <- n_tot - n_train
k_reg   <- length(regressori_sel)

set_default <- names(lista_vars_set)[1]
mod_choices <- unique(tabella_finale$Modello)
mod_default <- if ("3. Random Forest" %in% mod_choices) "3. Random Forest" else mod_choices[1]

lbl_test_opt <- sprintf("Solo Test Set Out-of-Sample (n = %d)", n_test)
lbl_all_opt  <- sprintf("Intero Panel Europeo (NT = %d)", n_tot)

df$Campione <- ifelse(
  seq_len(n_tot) %in% idx_train,
  "Training Set",
  "Test Set (Out-of-Sample)"
)

# Dizionario completo etichette e domini per tutte le 23 variabili
var_catalog <- data.frame(
  var = c(
    "eta_primo_figlio", "tasso_divorzi", "nati_fuori_matrimonio",
    "quota_donne_15_49", "indice_dipendenza_anziani", "saldo_migratorio_tasso", "densita_popolazione",
    "sovraffollamento_abitativo", "quota_affitto", "housing_overburden",
    "inflazione_hicp", "inflazione_affitti",
    "disocc_femm", "occupazione_femm_25_49", "contratti_termine_giovani",
    "gender_pay_gap", "occupati_hightech_pct", "istruzione_terz_f",
    "reddito_mediano_pps", "gini", "spesa_famiglia_pil",
    "spesa_famiglia_pps_hab", "asili_nido_0_2"
  ),
  label = c(
    "Età media al primo figlio (anni)",
    "Tasso di divorzialità (per 1.000 ab.)",
    "Nati fuori dal matrimonio (%)",
    "Quota donne 15–49 anni (%)",
    "Indice di dipendenza anziani (%)",
    "Saldo migratorio (per 1.000 ab.)",
    "Densità di popolazione (ab./km²)",
    "Sovraffollamento abitativo (%)",
    "Popolazione in affitto (%)",
    "Sovraccarico spese abitative (%)",
    "Inflazione generale HICP (%)",
    "Inflazione affitti (%)",
    "Disoccupazione femminile (%)",
    "Occupazione femminile 25–49 (%)",
    "Contratti a termine giovani 15–29 (%)",
    "Gender Pay Gap (%)",
    "Occupati settori high-tech (%)",
    "Istruzione terziaria femminile (%)",
    "Reddito mediano equivalente (PPS)",
    "Indice di Gini (disuguaglianza)",
    "Spesa pubblica famiglia (% PIL)",
    "Spesa famiglia pro capite (PPS/ab.)",
    "Copertura asili nido 0–2 anni (%)"
  ),
  dominio = c(
    rep("Demografia", 7),
    rep("Abitazione & Prezzi", 5),
    rep("Mercato del Lavoro & Capitale Umano", 6),
    rep("Reddito & Welfare", 5)
  ),
  stringsAsFactors = FALSE
)

ord_domini <- c(
  "Demografia",
  "Abitazione & Prezzi",
  "Mercato del Lavoro & Capitale Umano",
  "Reddito & Welfare"
)

# Funzione universale di predizione (OLS, Ridge, Random Forest, Rete Neurale MLP)
predici_tfr <- function(newdata_df, nome_set, nome_modello) {
  pack <- modelli[[nome_set]]
  vars <- pack$vars
  
  X_raw <- as.matrix(newdata_df[, regressori_sel, drop = FALSE])
  X_std <- scale(X_raw, center = medie_tr, scale = sd_tr)
  X_sub <- X_std[, vars, drop = FALSE]
  
  if (nome_modello == "1. Regressione Lineare (OLS)") {
    return(as.numeric(predict(pack$ols, newdata = as.data.frame(X_sub))))
  } else if (nome_modello == "2. Ridge Regression (L2)") {
    return(as.numeric(predict(pack$ridge, newx = as.matrix(X_sub), s = "lambda.min")))
  } else if (nome_modello == "3. Random Forest") {
    return(as.numeric(predict(pack$rf, data = as.data.frame(X_sub))$predictions))
  } else {
    m   <- pack$mlp
    X_s <- scale(as.matrix(X_sub), center = m$mu_x, scale = m$sd_x)
    h1  <- tanh(sweep(X_s %*% t(m$W1), 2, m$b1, "+"))
    h2  <- tanh(sweep(h1  %*% t(m$W2), 2, m$b2, "+"))
    h3  <- tanh(sweep(h2  %*% t(m$W3), 2, m$b3, "+"))
    out <- as.numeric(sweep(h3 %*% t(m$W4), 2, m$b4, "+"))
    return(out * m$sd_y + m$mu_y)
  }
}

# Tema ggplot2 editoriale coerente con la UI
tema_app <- function(base_size = 12) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title       = element_text(face = "bold", color = "#0F2942", size = base_size + 1.5, margin = margin(b = 4)),
      plot.subtitle    = element_text(color = "#64748B", size = base_size - 1.5, margin = margin(b = 12)),
      axis.title       = element_text(face = "bold", color = "#334155", size = base_size - 0.5),
      axis.text        = element_text(color = "#475569", size = base_size - 1.2),
      legend.position  = "bottom",
      legend.text      = element_text(color = "#334155", size = base_size - 1),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "#EDF2F7", linewidth = 0.5),
      plot.background  = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      plot.margin      = margin(t = 8, r = 12, b = 8, l = 8)
    )
}

# ------------------------------------------------------------------------------
# 2. CSS PERSONALIZZATO (STILE EDITORIALE MODERNO)
# ------------------------------------------------------------------------------
css_custom <- "
  body {
    background-color: #F3F5F9;
    font-family: 'Plus Jakarta Sans', 'Inter', 'Segoe UI', -apple-system, sans-serif;
    color: #1E293B;
  }
  .navbar-default {
    background: linear-gradient(135deg, #0F2942 0%, #16425B 60%, #1D5B79 100%);
    border: none;
    box-shadow: 0 4px 16px rgba(15, 41, 66, 0.18);
    margin-bottom: 22px;
    padding: 4px 10px;
  }
  .navbar-default .navbar-brand {
    color: #FFFFFF !important;
    font-weight: 700;
    font-size: 16.5px;
    letter-spacing: -0.2px;
  }
  .navbar-default .navbar-nav > li > a {
    color: #CBD5E1 !important;
    font-weight: 500;
    border-radius: 6px;
    margin: 4px 4px;
    padding: 10px 14px;
    transition: all 0.2s ease;
  }
  .navbar-default .navbar-nav > li > a:hover {
    color: #FFFFFF !important;
    background-color: rgba(255, 255, 255, 0.10) !important;
  }
  .navbar-default .navbar-nav > .active > a,
  .navbar-default .navbar-nav > .active > a:hover,
  .navbar-default .navbar-nav > .active > a:focus {
    background-color: rgba(255, 255, 255, 0.18) !important;
    color: #FFFFFF !important;
    font-weight: 600;
    box-shadow: inset 0 -3px 0 #38BDF8;
  }
  .well {
    background-color: #FFFFFF;
    border: 1px solid #E2E8F0;
    border-radius: 14px;
    box-shadow: 0 4px 14px rgba(15, 41, 66, 0.05);
    padding: 20px;
  }
  .hero-strip {
    background: linear-gradient(120deg, #0F2942 0%, #1B4965 65%, #0D7377 100%);
    color: #FFFFFF;
    border-radius: 14px;
    padding: 18px 22px;
    margin-bottom: 18px;
    box-shadow: 0 6px 18px rgba(15, 41, 66, 0.12);
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 10px;
  }
  .hero-title {
    font-size: 18px;
    font-weight: 700;
    margin: 0 0 3px 0;
    letter-spacing: -0.2px;
  }
  .hero-sub {
    font-size: 12.5px;
    color: #CFE4F0;
    margin: 0;
  }
  .hero-pill {
    background-color: rgba(255, 255, 255, 0.16);
    border: 1px solid rgba(255, 255, 255, 0.25);
    color: #FFFFFF;
    padding: 6px 13px;
    border-radius: 999px;
    font-size: 12px;
    font-weight: 600;
    white-space: nowrap;
  }
  .card-box {
    background-color: #FFFFFF;
    border: 1px solid #E2E8F0;
    border-radius: 14px;
    box-shadow: 0 4px 14px rgba(15, 41, 66, 0.04);
    padding: 18px 20px;
    margin-bottom: 18px;
  }
  .kpi-card {
    background-color: #FFFFFF;
    border: 1px solid #E2E8F0;
    border-top: 4px solid #0D7377;
    border-radius: 12px;
    padding: 14px 16px;
    box-shadow: 0 3px 10px rgba(15, 41, 66, 0.04);
    margin-bottom: 16px;
    min-height: 92px;
  }
  .kpi-label {
    font-size: 11px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.55px;
    color: #64748B;
    margin-bottom: 6px;
  }
  .kpi-value {
    font-size: 26px;
    font-weight: 800;
    color: #0F2942;
    line-height: 1.15;
    letter-spacing: -0.5px;
  }
  .delta-pill {
    display: inline-block;
    padding: 3px 9px;
    border-radius: 999px;
    font-size: 12px;
    font-weight: 700;
    margin-top: 4px;
  }
  .method-alert {
    background-color: #FFFBEB;
    border: 1px solid #FDE68A;
    border-left: 4px solid #D97706;
    border-radius: 10px;
    padding: 11px 15px;
    margin-bottom: 16px;
    font-size: 12.2px;
    color: #78350F;
    line-height: 1.5;
  }
  .section-title {
    font-size: 14px;
    font-weight: 700;
    color: #0F2942;
    margin-top: 0;
    margin-bottom: 12px;
    padding-bottom: 7px;
    border-bottom: 2px solid #F1F5F9;
    display: flex;
    justify-content: space-between;
    align-items: center;
  }
  .count-badge {
    background-color: #E0F2FE;
    color: #0369A1;
    font-size: 11px;
    font-weight: 700;
    padding: 2px 9px;
    border-radius: 999px;
  }
  .domain-header {
    font-size: 11px;
    font-weight: 800;
    text-transform: uppercase;
    letter-spacing: 0.6px;
    color: #0D7377;
    background-color: #F0FDFA;
    border-left: 3px solid #0D7377;
    padding: 5px 10px;
    border-radius: 4px;
    margin: 14px 0 10px 0;
  }
  .btn-reset {
    background: linear-gradient(135deg, #0F2942 0%, #0D7377 100%);
    color: #FFFFFF;
    border: none;
    border-radius: 8px;
    font-weight: 600;
    padding: 9px 14px;
    margin-top: 4px;
    transition: opacity 0.2s ease;
  }
  .btn-reset:hover, .btn-reset:focus {
    opacity: 0.92;
    color: #FFFFFF;
  }
  .sliders-scroll {
    max-height: 580px;
    overflow-y: auto;
    padding-right: 10px;
  }
  .sliders-scroll::-webkit-scrollbar {
    width: 6px;
  }
  .sliders-scroll::-webkit-scrollbar-thumb {
    background-color: #CBD5E1;
    border-radius: 999px;
  }
  .form-group {
    margin-bottom: 13px;
  }
  .control-label {
    font-size: 12.2px;
    font-weight: 600;
    color: #334155;
  }
  .irs--shiny .irs-bar {
    background: linear-gradient(90deg, #0D7377, #1D5B79);
    border: none;
    height: 6px;
  }
  .irs--shiny .irs-line {
    background: #E2E8F0;
    border: none;
    height: 6px;
  }
  .irs--shiny .irs-from, .irs--shiny .irs-to, .irs--shiny .irs-single {
    background-color: #0F2942;
    font-size: 10.5px;
    border-radius: 4px;
  }
  .irs--shiny .irs-handle {
    border: 2px solid #0D7377;
    background-color: #FFFFFF;
    box-shadow: 0 1px 4px rgba(0, 0, 0, 0.18);
  }
  table.table {
    font-size: 12.5px;
    margin-bottom: 0;
  }
  table.table thead th {
    background-color: #F8FAFC;
    color: #0F2942;
    font-weight: 700;
    border-bottom: 2px solid #CBD5E1;
    padding: 9px 10px;
  }
  table.table tbody td {
    padding: 8px 10px;
    vertical-align: middle;
  }
  pre.shiny-text-output {
    background-color: #F8FAFC;
    border: 1px solid #E2E8F0;
    border-radius: 8px;
    font-size: 11.5px;
    color: #334155;
    max-height: 300px;
    overflow-y: auto;
  }
"

# ------------------------------------------------------------------------------
# 3. INTERFACCIA UTENTE (UI)
# ------------------------------------------------------------------------------
ui <- navbarPage(
  title = "Denatalità in Europa — Simulatore What-If & Benchmark ML",
  header = tags$head(
    tags$link(
      rel = "stylesheet",
      href = "https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&family=Plus+Jakarta+Sans:wght@600;700;800&display=swap"
    ),
    tags$style(HTML(css_custom))
  ),
  
  # ----------------------------------------------------------------------------
  # SCHERMATA 1: SIMULATORE WHAT-IF
  # ----------------------------------------------------------------------------
  tabPanel(
    "1. Simulatore What-If",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        div(class = "section-title", "Contesto e Modello Predittivo"),
        fluidRow(
          column(6, selectInput("sim_paese", "Paese:", choices = sort(unique(df$geo)), selected = "IT")),
          column(6, selectInput("sim_anno",  "Anno:",  choices = sort(unique(df$year), decreasing = TRUE), selected = max(df$year)))
        ),
        selectInput(
          "sim_set", "Set di variabili:",
          choices = names(lista_vars_set), selected = set_default
        ),
        selectInput(
          "sim_mod", "Algoritmo predittivo:",
          choices = mod_choices, selected = mod_default
        ),
        actionButton("reset_sliders", "Ripristina valori reali del Paese", class = "btn-reset", width = "100%"),
        hr(style = "margin: 16px 0; border-color: #E2E8F0;"),
        uiOutput("sliders_header"),
        p(style = "font-size: 11.8px; color: #64748B; margin-bottom: 10px;",
          "Sono mostrati tutti e soli i regressori inclusi nel set selezionato. Modifica i cursori per simulare scenari alternativi."),
        div(class = "sliders-scroll", uiOutput("sliders_ui"))
      ),
      
      mainPanel(
        width = 8,
        uiOutput("hero_whatif"),
        div(
          class = "method-alert",
          strong("Nota: "),
          "i risultati del simulatore sono previsioni statistiche basate sui dati europei 2010–2023, ",
          "non stime di effetti causali. Spostare molti indicatori lontano dai profili reali può produrre scenari poco realistici."
        ),
        uiOutput("kpi_whatif"),
        div(
          class = "card-box",
          plotOutput("plot_whatif_bar", height = "300px")
        ),
        div(
          class = "card-box",
          plotOutput("plot_whatif_eu", height = "480px")
        )
      )
    )
  ),
  
  # ----------------------------------------------------------------------------
  # SCHERMATA 2: BENCHMARK MODELLI E FEATURE SELECTION
  # ----------------------------------------------------------------------------
  tabPanel(
    "2. Benchmark Modelli & Feature Selection",
    sidebarLayout(
      sidebarPanel(
        width = 3,
        div(class = "section-title", "Configurazione Griglia 4 × 4"),
        selectInput(
          "bm_set", "Criterio di selezione variabili:",
          choices = names(lista_vars_set), selected = set_default
        ),
        selectInput(
          "bm_mod", "Algoritmo:",
          choices = mod_choices, selected = mod_default
        ),
        radioButtons(
          "bm_campione", "Campione visualizzato:",
          choices = c(lbl_test_opt, lbl_all_opt),
          selected = lbl_test_opt
        ),
        selectInput(
          "bm_paese_focus", "Focus traiettoria temporale:",
          choices = sort(unique(df$geo)), selected = "IT"
        ),
        hr(style = "margin: 16px 0; border-color: #E2E8F0;"),
        uiOutput("bm_vars_header"),
        verbatimTextOutput("lista_vars_attive")
      ),
      
      mainPanel(
        width = 9,
        uiOutput("hero_benchmark"),
        fluidRow(
          column(7, div(class = "card-box", plotOutput("plot_bm_paesi", height = "350px"))),
          column(5, div(class = "card-box", plotOutput("plot_bm_rmse",  height = "350px")))
        ),
        div(
          class = "card-box",
          plotOutput("plot_bm_serie", height = "290px")
        ),
        div(
          class = "card-box",
          div(class = "section-title",
              span("Tabella Comparativa Completa (16 Combinazioni)"),
              span(class = "count-badge", "Ordinata per RMSE Test")),
          tableOutput("tabella_bm")
        ),
        if (!is.null(tab_mlp_prof)) {
          div(
            class = "card-box",
            div(class = "section-title",
                span(sprintf("Sensibilità Profondità Rete Neurale MLP (Set Completo, %d Variabili)", k_reg)),
                span(class = "count-badge", "3 vs 5 strati")),
            tableOutput("tabella_mlp_prof")
          )
        }
      )
    )
  )
)

# ------------------------------------------------------------------------------
# 4. LOGICA SERVER
# ------------------------------------------------------------------------------
server <- function(input, output, session) {
  
  # Riga reale di riferimento (Paese + Anno selezionati)
  riga_base <- reactive({
    df %>% filter(geo == input$sim_paese, year == as.integer(input$sim_anno))
  })
  
  # Variabili attive nel set scelto nella Schermata 1
  vars_sim_attive <- reactive({
    lista_vars_set[[input$sim_set]]
  })
  
  # Header dinamico del blocco slider
  output$sliders_header <- renderUI({
    n_v <- length(vars_sim_attive())
    div(
      class = "section-title",
      span("Leve del Set Selezionato"),
      span(class = "count-badge", sprintf("%d variabili attive", n_v))
    )
  })
  
  # Generazione dinamica di TUTTI E SOLI gli slider del set selezionato, raggruppati per dominio
  output$sliders_ui <- renderUI({
    base <- riga_base()
    vars_attive <- vars_sim_attive()
    req(nrow(base) == 1, length(vars_attive) >= 1)
    
    meta_attive <- data.frame(var = vars_attive, stringsAsFactors = FALSE) %>%
      left_join(var_catalog, by = "var") %>%
      mutate(
        label   = ifelse(is.na(label), var, label),
        dominio = ifelse(is.na(dominio), "Altre Variabili", dominio),
        dominio = factor(dominio, levels = c(ord_domini, "Altre Variabili"))
      ) %>%
      arrange(dominio, label)
    
    blocchi <- lapply(unique(as.character(meta_attive$dominio)), function(dom) {
      sub_m <- meta_attive %>% filter(as.character(dominio) == dom)
      sliders_dom <- lapply(seq_len(nrow(sub_m)), function(i) {
        v     <- sub_m$var[i]
        lbl   <- sub_m$label[i]
        v_min <- floor(min(df[[v]], na.rm = TRUE) * 10) / 10
        v_max <- ceiling(max(df[[v]], na.rm = TRUE) * 10) / 10
        v_val <- round(base[[v]], 2)
        rng   <- v_max - v_min
        step_val <- if (rng >= 1000) 10 else if (rng >= 100) 1 else if (rng >= 20) 0.2 else 0.05
        
        sliderInput(
          inputId = paste0("sl_", v),
          label   = lbl,
          min     = v_min,
          max     = v_max,
          value   = v_val,
          step    = step_val
        )
      })
      tagList(div(class = "domain-header", dom), sliders_dom)
    })
    
    tagList(blocchi)
  })
  
  # Reset ai valori reali solo sugli slider attualmente esistenti
  observeEvent(input$reset_sliders, {
    base <- riga_base()
    vars_attive <- vars_sim_attive()
    req(nrow(base) == 1)
    for (v in vars_attive) {
      updateSliderInput(session, paste0("sl_", v), value = round(base[[v]], 2))
    }
  })
  
  # Vettore di scenario con i valori correnti degli slider del set attivo
  riga_simulata <- reactive({
    sim <- riga_base()
    vars_attive <- vars_sim_attive()
    req(nrow(sim) == 1)
    for (v in vars_attive) {
      val_in <- input[[paste0("sl_", v)]]
      if (!is.null(val_in) && is.numeric(val_in) && length(val_in) == 1) {
        sim[[v]] <- val_in
      }
    }
    sim
  })
  
  # Calcolo predizioni baseline e scenario
  risultati_whatif <- reactive({
    base <- riga_base()
    sim  <- riga_simulata()
    req(nrow(base) == 1, nrow(sim) == 1)
    
    tfr_obs  <- base$tfr_tot
    tfr_base <- predici_tfr(base, input$sim_set, input$sim_mod)
    tfr_sim  <- predici_tfr(sim,  input$sim_set, input$sim_mod)
    delta    <- tfr_sim - tfr_base
    delta_pc <- 100 * delta / tfr_base
    
    list(
      obs = tfr_obs, base = tfr_base, sim = tfr_sim,
      delta = delta, delta_pc = delta_pc
    )
  })
  
  output$hero_whatif <- renderUI({
    div(
      class = "hero-strip",
      div(
        p(class = "hero-title", sprintf("Scenario What-If — %s (%s)", input$sim_paese, input$sim_anno)),
        p(class = "hero-sub", sprintf("Modello attivo: %s  •  Set: %s", input$sim_mod, input$sim_set))
      ),
      span(class = "hero-pill", sprintf("%d regressori attivi", length(vars_sim_attive())))
    )
  })
  
  output$kpi_whatif <- renderUI({
    r <- risultati_whatif()
    is_pos <- r$delta >= 0
    col_delta <- ifelse(is_pos, "#15803D", "#C2410C")
    bg_pill   <- ifelse(is_pos, "#DCFCE7", "#FFEDD5")
    segno     <- ifelse(is_pos, "+", "")
    
    fluidRow(
      column(3, div(class = "kpi-card", style = "border-top-color: #64748B;",
                    div(class = "kpi-label", "TFR Osservato"),
                    div(class = "kpi-value", sprintf("%.3f", r$obs)))),
      column(3, div(class = "kpi-card", style = "border-top-color: #38BDF8;",
                    div(class = "kpi-label", "Baseline Modello"),
                    div(class = "kpi-value", sprintf("%.3f", r$base)))),
      column(3, div(class = "kpi-card", style = "border-top-color: #0D7377;",
                    div(class = "kpi-label", "Scenario What-If"),
                    div(class = "kpi-value", style = "color: #0D7377;", sprintf("%.3f", r$sim)))),
      column(3, div(class = "kpi-card", style = sprintf("border-top-color: %s;", col_delta),
                    div(class = "kpi-label", "Variazione Simulata"),
                    div(class = "kpi-value", style = sprintf("color: %s; font-size: 22px;", col_delta),
                        sprintf("%s%.3f", segno, r$delta)),
                    span(class = "delta-pill",
                         style = sprintf("background-color: %s; color: %s;", bg_pill, col_delta),
                         sprintf("%s%.1f%% vs baseline", segno, r$delta_pc))))
    )
  })
  
  output$plot_whatif_bar <- renderPlot({
    r <- risultati_whatif()
    df_bar <- data.frame(
      Categoria = factor(
        c("TFR Reale\nOsservato", "Predizione\nBaseline", "Scenario\nWhat-If"),
        levels = c("TFR Reale\nOsservato", "Predizione\nBaseline", "Scenario\nWhat-If")
      ),
      Valore = c(r$obs, r$base, r$sim)
    )
    
    ggplot(df_bar, aes(x = Categoria, y = Valore, fill = Categoria)) +
      geom_col(width = 0.45, show.legend = FALSE) +
      geom_text(aes(label = sprintf("%.3f", Valore)), vjust = -0.6, fontface = "bold", size = 4.6, color = "#0F2942") +
      scale_fill_manual(values = c("#64748B", "#38BDF8", "#0D7377")) +
      scale_y_continuous(limits = c(0, max(df_bar$Valore) * 1.25), expand = expansion(mult = c(0, 0.02))) +
      labs(
        title    = sprintf("Confronto TFR: Reale vs Baseline vs Scenario (%s, %s)", input$sim_paese, input$sim_anno),
        subtitle = sprintf("%s  |  %s", input$sim_mod, input$sim_set),
        x        = NULL,
        y        = "Tasso di Fecondità Totale (figli per donna)"
      ) +
      tema_app(base_size = 12)
  })
  
  output$plot_whatif_eu <- renderPlot({
    r <- risultati_whatif()
    df_anno <- df %>%
      filter(year == as.integer(input$sim_anno)) %>%
      select(geo, tfr_tot) %>%
      mutate(Tipo = ifelse(geo == input$sim_paese, "Paese Selezionato (Reale)", "Altri Paesi Europei"))
    
    riga_extra <- data.frame(
      geo     = paste0(input$sim_paese, " (Sim.)"),
      tfr_tot = r$sim,
      Tipo    = "Scenario Simulato (What-If)"
    )
    
    df_rank <- bind_rows(df_anno, riga_extra) %>%
      mutate(lbl_hi = ifelse(Tipo != "Altri Paesi Europei", sprintf("%.2f", tfr_tot), ""))
    
    ggplot(df_rank, aes(x = reorder(geo, tfr_tot), y = tfr_tot, fill = Tipo)) +
      geom_col(width = 0.72) +
      geom_text(aes(label = lbl_hi), hjust = -0.18, fontface = "bold", size = 3.4, color = "#0F2942") +
      coord_flip() +
      scale_fill_manual(values = c(
        "Altri Paesi Europei"         = "#CBD5E1",
        "Paese Selezionato (Reale)"   = "#D95D39",
        "Scenario Simulato (What-If)" = "#0D7377"
      )) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
      labs(
        title    = sprintf("Posizionamento Europeo nell'Anno %s", input$sim_anno),
        subtitle = "Confronto tra livello reale osservato (terracotta) e scenario simulato (ottanio)",
        x        = NULL,
        y        = "TFR (figli per donna)",
        fill     = NULL
      ) +
      tema_app(base_size = 11.5)
  })
  
  # ----------------------------------------------------------------------------
  # LOGICA SCHERMATA 2: BENCHMARK MODELLI
  # ----------------------------------------------------------------------------
  output$bm_vars_header <- renderUI({
    n_v <- length(lista_vars_set[[input$bm_set]])
    div(
      class = "section-title",
      span("Variabili nel Set"),
      span(class = "count-badge", sprintf("%d", n_v))
    )
  })
  
  output$lista_vars_attive <- renderText({
    paste(lista_vars_set[[input$bm_set]], collapse = "\n")
  })
  
  output$hero_benchmark <- renderUI({
    riga_m <- tabella_finale %>%
      filter(Set_Variabili == input$bm_set, Modello == input$bm_mod)
    r2_txt   <- if (nrow(riga_m) == 1) sprintf("R² Test = %.4f", riga_m$R2_Test[1]) else ""
    rmse_txt <- if (nrow(riga_m) == 1) sprintf("RMSE Test = %.4f", riga_m$RMSE_Test[1]) else ""
    
    div(
      class = "hero-strip",
      div(
        p(class = "hero-title", sprintf("Benchmark Predittivo — %s", input$bm_mod)),
        p(class = "hero-sub", sprintf("Set selezionato: %s  •  %s", input$bm_set, input$bm_campione))
      ),
      div(
        span(class = "hero-pill", style = "margin-right: 6px;", rmse_txt),
        span(class = "hero-pill", r2_txt)
      )
    )
  })
  
  df_pred_corrente <- reactive({
    d_sub <- if (input$bm_campione == lbl_test_opt) {
      df[-idx_train, ]
    } else {
      df
    }
    d_sub$Predetto <- predici_tfr(d_sub, input$bm_set, input$bm_mod)
    d_sub
  })
  
  output$plot_bm_paesi <- renderPlot({
    d_agg <- df_pred_corrente() %>%
      group_by(geo) %>%
      summarise(
        Osservato = mean(tfr_tot),
        Predetto  = mean(Predetto),
        .groups   = "drop"
      )
    
    d_long <- rbind(
      data.frame(geo = d_agg$geo, Serie = "Osservato", Valore = d_agg$Osservato),
      data.frame(geo = d_agg$geo, Serie = "Predetto",  Valore = d_agg$Predetto)
    )
    
    ggplot(d_long, aes(x = geo, y = Valore, fill = Serie)) +
      geom_col(position = position_dodge(width = 0.76), width = 0.68) +
      scale_fill_manual(values = c("Osservato" = "#64748B", "Predetto" = "#0D7377")) +
      labs(
        title    = "TFR Medio per Paese: Osservato vs Predetto",
        subtitle = sprintf("%s  |  %s", input$bm_mod, input$bm_campione),
        x        = "Paese",
        y        = "TFR Medio",
        fill     = NULL
      ) +
      tema_app(base_size = 11.5) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })
  
  output$plot_bm_rmse <- renderPlot({
    sub_tab <- tabella_finale %>%
      filter(Set_Variabili == input$bm_set) %>%
      mutate(Selezionato = ifelse(Modello == input$bm_mod, "Modello Selezionato", "Altri Algoritmi"))
    
    ggplot(sub_tab, aes(x = reorder(Modello, RMSE_Test), y = RMSE_Test, fill = Selezionato)) +
      geom_col(width = 0.54, show.legend = FALSE) +
      geom_text(aes(label = sprintf("%.4f", RMSE_Test)), hjust = -0.15, fontface = "bold", size = 3.6, color = "#0F2942") +
      coord_flip() +
      scale_fill_manual(values = c("Modello Selezionato" = "#D95D39", "Altri Algoritmi" = "#7CC6D4")) +
      scale_y_continuous(limits = c(0, max(sub_tab$RMSE_Test) * 1.30)) +
      labs(
        title    = "Errore RMSE Out-of-Sample",
        subtitle = input$bm_set,
        x        = NULL,
        y        = "RMSE Test (più basso = migliore)"
      ) +
      tema_app(base_size = 11.5)
  })
  
  output$plot_bm_serie <- renderPlot({
    d_p <- df %>% filter(geo == input$bm_paese_focus)
    d_p$Predetto <- predici_tfr(d_p, input$bm_set, input$bm_mod)
    
    ggplot(d_p, aes(x = year)) +
      geom_line(aes(y = tfr_tot, color = "TFR Osservato"), linewidth = 1.15) +
      geom_line(aes(y = Predetto, color = "TFR Predetto"), linetype = "dashed", linewidth = 1.15) +
      geom_point(aes(y = tfr_tot, color = "TFR Osservato", shape = Campione), size = 3.0) +
      geom_point(aes(y = Predetto, color = "TFR Predetto", shape = Campione), size = 3.0) +
      scale_color_manual(values = c("TFR Osservato" = "#0F2942", "TFR Predetto" = "#D95D39")) +
      scale_shape_manual(values = c("Training Set" = 16, "Test Set (Out-of-Sample)" = 17)) +
      scale_x_continuous(breaks = min(df$year):max(df$year)) +
      labs(
        title    = sprintf("Serie Storica %d–%d per %s", min(df$year), max(df$year), input$bm_paese_focus),
        subtitle = sprintf("%s  |  %s  (triangoli = osservazioni nel Test Set out-of-sample)", input$bm_mod, input$bm_set),
        x        = "Anno",
        y        = "TFR",
        color    = NULL,
        shape    = NULL
      ) +
      tema_app(base_size = 11.5)
  })
  
  output$tabella_bm <- renderTable({
    tabella_finale %>%
      arrange(RMSE_Test) %>%
      rename(
        `Set Variabili` = Set_Variabili,
        `N. Var`        = N_Feature,
        `RMSE Train`    = RMSE_Train,
        `R2 Train`      = R2_Train,
        `RMSE Test`     = RMSE_Test,
        `MAE Test`      = MAE_Test,
        `R2 Test`       = R2_Test
      )
  }, digits = 4, striped = TRUE, hover = TRUE, bordered = TRUE, width = "100%")
  
  if (!is.null(tab_mlp_prof)) {
    output$tabella_mlp_prof <- renderTable({
      tab_mlp_prof %>%
        rename(
          `Epoca Best` = Epoca_Best,
          `RMSE Train` = RMSE_Train,
          `R2 Train`   = R2_Train,
          `RMSE Test`  = RMSE_Test,
          `MAE Test`   = MAE_Test,
          `R2 Test`    = R2_Test
        )
    }, digits = 4, striped = TRUE, hover = TRUE, bordered = TRUE, width = "100%")
  }
}

shinyApp(ui = ui, server = server)