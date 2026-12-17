# ==============================================================================
# DASHBOARD INTERATTIVA SHINY - SIMULATORE WHAT-IF & BENCHMARK MODELLI ML (TFR)
# ==============================================================================

library(shiny)
library(dplyr)
library(ggplot2)
library(ranger)
library(glmnet)

# 1. Caricamento dati e modelli pre-addestrati
bundle         <- readRDS("modelli_shiny_tesi.rds")
df             <- bundle$df
idx_train      <- bundle$idx_train
regressori_21  <- bundle$regressori_21
medie_tr       <- bundle$medie_tr
sd_tr          <- bundle$sd_tr
lista_vars_set <- bundle$lista_vars_set
tabella_finale <- bundle$tabella_finale
modelli        <- bundle$modelli

df$Campione <- ifelse(seq_len(nrow(df)) %in% idx_train, "Training Set (n = 324)", "Test Set Out-of-Sample (n = 82)")

# Funzione universale di predizione (OLS, Ridge, Random Forest, MLP)
predici_tfr <- function(newdata_df, nome_set, nome_modello) {
  pack <- modelli[[nome_set]]
  vars <- pack$vars
  
  X_raw <- as.matrix(newdata_df[, regressori_21, drop = FALSE])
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

# Definizione delle 10 variabili controllate dagli slider nella schermata What-If
slider_specs <- list(
  list(var = "disocc_femm",                label = "Disoccupazione femminile (%)"),
  list(var = "occupazione_femm_25_49",     label = "Occupazione femminile 25-49 anni (%)"),
  list(var = "eta_primo_figlio",           label = "Età media al primo figlio (anni)"),
  list(var = "sovraffollamento_abitativo", label = "Sovraffollamento abitativo (%)"),
  list(var = "quota_affitto",              label = "Popolazione in affitto (%)"),
  list(var = "housing_overburden",         label = "Sovraccarico spese abitative (%)"),
  list(var = "istruzione_terz_f",          label = "Istruzione terziaria femminile (%)"),
  list(var = "asili_nido_0_2",             label = "Copertura asili nido 0-2 anni (%)"),
  list(var = "spesa_famiglia_pil",         label = "Spesa pubblica famiglia (% PIL)"),
  list(var = "tasso_divorzi",              label = "Tasso di divorzialità (per 1.000 ab.)")
)

# ==============================================================================
# INTERFACCIA UTENTE (UI)
# ==============================================================================
ui <- navbarPage(
  title = "Denatalità in Europa — Analisi Predittiva & Simulatore What-If",
  
  # ----------------------------------------------------------------------------
  # SCHERMATA 1: SIMULATORE WHAT-IF
  # ----------------------------------------------------------------------------
  tabPanel(
    "1. Simulatore What-If (Analisi di Scenario)",
    sidebarLayout(
      sidebarPanel(
        width = 4,
        h4("Contesto e Modello"),
        fluidRow(
          column(6, selectInput("sim_paese", "Paese:", choices = sort(unique(df$geo)), selected = "IT")),
          column(6, selectInput("sim_anno",  "Anno di riferimento:", choices = sort(unique(df$year), decreasing = TRUE), selected = 2023))
        ),
        selectInput(
          "sim_set", "Set di variabili:",
          choices = names(lista_vars_set), selected = "1. Tutte (21 var.)"
        ),
        selectInput(
          "sim_mod", "Algoritmo predittivo:",
          choices = unique(tabella_finale$Modello), selected = "3. Random Forest"
        ),
        actionButton("reset_sliders", "Ripristina valori reali del Paese", class = "btn-primary btn-sm", width = "100%"),
        hr(),
        h4("Leve Socio-Economiche (10 Slider)"),
        p(style = "font-size: 12px; color: #555;",
          "Sposta i cursori per simulare variazioni strutturali a parità delle altre 11 covariate nazionali."),
        uiOutput("sliders_ui")
      ),
      
      mainPanel(
        width = 8,
        wellPanel(
          style = "background-color: #f8f9fa;",
          uiOutput("kpi_whatif")
        ),
        plotOutput("plot_whatif_bar", height = "310px"),
        br(),
        plotOutput("plot_whatif_eu", height = "430px")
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
        h4("Configurazione Griglia 4 x 4"),
        selectInput(
          "bm_set", "Criterio di selezione variabili:",
          choices = names(lista_vars_set), selected = "1. Tutte (21 var.)"
        ),
        selectInput(
          "bm_mod", "Algoritmo:",
          choices = unique(tabella_finale$Modello), selected = "3. Random Forest"
        ),
        radioButtons(
          "bm_campione", "Campione visualizzato nei grafici:",
          choices = c("Solo Test Set Out-of-Sample (n = 82)", "Intero Panel Europeo (NT = 406)"),
          selected = "Solo Test Set Out-of-Sample (n = 82)"
        ),
        selectInput(
          "bm_paese_focus", "Focus traiettoria temporale (Paese):",
          choices = sort(unique(df$geo)), selected = "IT"
        ),
        hr(),
        h5("Variabili incluse nel set selezionato:"),
        verbatimTextOutput("lista_vars_attive")
      ),
      
      mainPanel(
        width = 9,
        fluidRow(
          column(7, plotOutput("plot_bm_paesi", height = "360px")),
          column(5, plotOutput("plot_bm_rmse",  height = "360px"))
        ),
        br(),
        plotOutput("plot_bm_serie", height = "270px"),
        br(),
        h4("Tabella Comparativa Completa (16 Combinazioni)"),
        tableOutput("tabella_bm")
      )
    )
  )
)

# ==============================================================================
# LOGICA SERVER
# ==============================================================================
server <- function(input, output, session) {
  
  # Riga reale di riferimento (Paese + Anno selezionati)
  riga_base <- reactive({
    df %>% filter(geo == input$sim_paese, year == as.integer(input$sim_anno))
  })
  
  # Generazione dinamica dei 10 slider ancorati al min/max europeo
  output$sliders_ui <- renderUI({
    base <- riga_base()
    req(nrow(base) == 1)
    
    lapply(slider_specs, function(sp) {
      v <- sp$var
      v_min <- floor(min(df[[v]], na.rm = TRUE) * 10) / 10
      v_max <- ceiling(max(df[[v]], na.rm = TRUE) * 10) / 10
      v_val <- round(base[[v]], 2)
      step_val <- round((v_max - v_min) / 100, 2)
      if (step_val <= 0) step_val <- 0.1
      
      sliderInput(
        inputId = paste0("sl_", v),
        label   = sp$label,
        min     = v_min,
        max     = v_max,
        value   = v_val,
        step    = step_val
      )
    })
  })
  
  # Pulsante di reset ai valori reali
  observeEvent(input$reset_sliders, {
    base <- riga_base()
    req(nrow(base) == 1)
    for (sp in slider_specs) {
      v <- sp$var
      updateSliderInput(session, paste0("sl_", v), value = round(base[[v]], 2))
    }
  })
  
  # Costruzione vettore controfattuale con i valori degli slider
  riga_simulata <- reactive({
    sim <- riga_base()
    req(nrow(sim) == 1)
    for (sp in slider_specs) {
      v <- sp$var
      val_in <- input[[paste0("sl_", v)]]
      if (!is.null(val_in)) sim[[v]] <- val_in
    }
    sim
  })
  
  # Calcolo predizioni baseline e controfattuale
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
  
  output$kpi_whatif <- renderUI({
    r <- risultati_whatif()
    col_delta <- ifelse(r$delta >= 0, "#1B7837", "#B2182B")
    segno <- ifelse(r$delta >= 0, "+", "")
    
    fluidRow(
      column(3, strong("TFR Reale Osservato:"), h3(sprintf("%.3f", r$obs))),
      column(3, strong("TFR Baseline Modello:"), h3(sprintf("%.3f", r$base))),
      column(3, strong("TFR Scenario What-If:"), h3(style = "color: #2166AC;", sprintf("%.3f", r$sim))),
      column(3, strong("Impatto Simulato (Delta):"),
             h3(style = sprintf("color: %s;", col_delta),
                sprintf("%s%.3f (%s%.1f%%)", segno, r$delta, segno, r$delta_pc)))
    )
  })
  
  output$plot_whatif_bar <- renderPlot({
    r <- risultati_whatif()
    df_bar <- data.frame(
      Categoria = factor(
        c("1. TFR Reale Osservato", "2. Predizione Baseline", "3. Scenario Simulato (What-If)"),
        levels = c("1. TFR Reale Osservato", "2. Predizione Baseline", "3. Scenario Simulato (What-If)")
      ),
      Valore = c(r$obs, r$base, r$sim)
    )
    
    ggplot(df_bar, aes(x = Categoria, y = Valore, fill = Categoria)) +
      geom_col(width = 0.52, show.legend = FALSE) +
      geom_text(aes(label = sprintf("%.3f", Valore)), vjust = -0.5, fontface = "bold", size = 4.5) +
      scale_fill_manual(values = c("#636363", "#6BAED6", "#2166AC")) +
      scale_y_continuous(limits = c(0, max(df_bar$Valore) * 1.22)) +
      labs(
        title = sprintf("Confronto TFR per %s (%s) — %s [%s]",
                        input$sim_paese, input$sim_anno, input$sim_mod, input$sim_set),
        x = NULL, y = "Tasso di Fecondità Totale (figli per donna)"
      ) +
      theme_minimal(base_size = 13)
  })
  
  output$plot_whatif_eu <- renderPlot({
    r <- risultati_whatif()
    df_anno <- df %>%
      filter(year == as.integer(input$sim_anno)) %>%
      select(geo, tfr_tot) %>%
      mutate(Tipo = ifelse(geo == input$sim_paese, "Paese Selezionato (Reale)", "Altri Paesi Europei"))
    
    riga_extra <- data.frame(
      geo = paste0(input$sim_paese, " (Sim.)"),
      tfr_tot = r$sim,
      Tipo = "Scenario Simulato (What-If)"
    )
    
    df_rank <- bind_rows(df_anno, riga_extra)
    
    ggplot(df_rank, aes(x = reorder(geo, tfr_tot), y = tfr_tot, fill = Tipo)) +
      geom_col(width = 0.72) +
      coord_flip() +
      scale_fill_manual(values = c(
        "Altri Paesi Europei"         = "#BDBDBD",
        "Paese Selezionato (Reale)"   = "#B2182B",
        "Scenario Simulato (What-If)" = "#2166AC"
      )) +
      labs(
        title = sprintf("Posizionamento Europeo nell'Anno %s (Reale vs Scenario Simulato)", input$sim_anno),
        x = NULL, y = "TFR", fill = NULL
      ) +
      theme_minimal(base_size = 12) +
      theme(legend.position = "bottom")
  })
  
  # ----------------------------------------------------------------------------
  # LOGICA SCHERMATA 2: BENCHMARK MODELLI
  # ----------------------------------------------------------------------------
  output$lista_vars_attive <- renderText({
    paste(lista_vars_set[[input$bm_set]], collapse = "
")
  })
  
  df_pred_corrente <- reactive({
    d_sub <- if (input$bm_campione == "Solo Test Set Out-of-Sample (n = 82)") {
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
      geom_col(position = position_dodge(width = 0.75), width = 0.68) +
      scale_fill_manual(values = c("Osservato" = "#525252", "Predetto" = "#2166AC")) +
      labs(
        title = sprintf("TFR Medio per Paese: Osservato vs Predetto (%s)", input$bm_mod),
        subtitle = input$bm_campione,
        x = "Paese", y = "TFR Medio", fill = NULL
      ) +
      theme_minimal(base_size = 11.5) +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom"
      )
  })
  
  output$plot_bm_rmse <- renderPlot({
    sub_tab <- tabella_finale %>%
      filter(Set_Variabili == input$bm_set) %>%
      mutate(Selezionato = ifelse(Modello == input$bm_mod, "Modello Selezionato", "Altri Algoritmi"))
    
    ggplot(sub_tab, aes(x = reorder(Modello, RMSE_Test), y = RMSE_Test, fill = Selezionato)) +
      geom_col(width = 0.58, show.legend = FALSE) +
      geom_text(aes(label = sprintf("%.4f", RMSE_Test)), hjust = -0.15, fontface = "bold", size = 3.6) +
      coord_flip() +
      scale_fill_manual(values = c("Modello Selezionato" = "#B2182B", "Altri Algoritmi" = "#6BAED6")) +
      scale_y_continuous(limits = c(0, max(sub_tab$RMSE_Test) * 1.25)) +
      labs(
        title = "Errore RMSE Out-of-Sample",
        subtitle = input$bm_set,
        x = NULL, y = "RMSE Test (più basso = migliore)"
      ) +
      theme_minimal(base_size = 11.5)
  })
  
  output$plot_bm_serie <- renderPlot({
    d_p <- df %>% filter(geo == input$bm_paese_focus)
    d_p$Predetto <- predici_tfr(d_p, input$bm_set, input$bm_mod)
    
    ggplot(d_p, aes(x = year)) +
      geom_line(aes(y = tfr_tot, color = "TFR Osservato"), linewidth = 1.1) +
      geom_point(aes(y = tfr_tot, color = "TFR Osservato"), size = 2.6) +
      geom_line(aes(y = Predetto, color = "TFR Predetto"), linetype = "dashed", linewidth = 1.1) +
      geom_point(aes(y = Predetto, color = "TFR Predetto"), size = 2.6) +
      scale_color_manual(values = c("TFR Osservato" = "#252525", "TFR Predetto" = "#B2182B")) +
      scale_x_continuous(breaks = 2010:2023) +
      labs(
        title = sprintf("Serie Storica 2010-2023 per %s — %s (%s)",
                        input$bm_paese_focus, input$bm_mod, input$bm_set),
        x = "Anno", y = "TFR", color = NULL
      ) +
      theme_minimal(base_size = 11.5) +
      theme(legend.position = "bottom")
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
  }, digits = 4, striped = TRUE, hover = TRUE, bordered = TRUE)
}

shinyApp(ui = ui, server = server)
