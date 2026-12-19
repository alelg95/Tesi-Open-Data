# ==============================================================================
# SCRIPT 4: MODELLAZIONE PREDITTIVA E CONFRONTO MACHINE LEARNING (TFR EUROPA)
# Input:  01_data/panel_tesi_0NA_definitivo.csv (output di 01_DataDownload.R)
#         01_data/regressori_esplorativa.rds    (output di 02_analisi_esplorativa_tfr.R)
# Output: Stampe diagnostiche complete su console R e 5 grafici nel pannello Plots
#         3 tabelle LaTeX + CSV risultati in 03_outputs/tables/04_Machine_Learning/
#         5 grafici PDF vettoriali (16 cm, A4) in 03_outputs/graphics/04_Machine_Learning/
#         Bundle modelli per dashboard Shiny in 04_shiny_app/modelli_shiny_tesi.rds
# ==============================================================================

rm(list = ls())
if (length(dev.list()) > 0) graphics.off()

suppressPackageStartupMessages({
  library(dplyr)
  library(ranger)    # Random Forest
  library(glmnet)    # Lasso (1-SE) e Ridge Regression (L2)
  library(pls)       # Partial Least Squares (PLS-VIP)
  library(plm)       # Modello panel Two-Way Fixed Effects (TWFE)
  library(lmtest)    # Test sui coefficienti
  library(sandwich)  # Errori standard robusti clusterizzati (HC1)
  library(torch)     # Rete Neurale Multi-Layer Perceptron (MLP)
  library(ggplot2)   # Grafici comparativi e diagnostica residui
  library(knitr)     # Esportazione tabelle LaTeX
})

# --- Percorsi coerenti con Script 1, 2, 3 e App Shiny ---
path_input   <- file.path("01_data", "panel_tesi_0NA_definitivo.csv")
path_reg_in  <- file.path("01_data", "regressori_esplorativa.rds")
dir_tab_04   <- file.path("03_outputs", "tables", "04_Machine_Learning")
dir_gfx_04   <- file.path("03_outputs", "graphics", "04_Machine_Learning")
dir_shiny    <- "04_shiny_app"
path_shiny   <- file.path(dir_shiny, "modelli_shiny_tesi.rds")

dir.create(dir_tab_04, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gfx_04, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_shiny,  recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# 1. CARICAMENTO DATI E DEFINIZIONE DEI REGRESSORI VALIDATI (DA SCRIPT 2)
# ------------------------------------------------------------------------------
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
  escludi <- c(
    "geo", "year", target,
    "tfr_1", "tfr_2", "quota_primo_figlio", "quota_secondo_figlio",
    "disocc_giovanile"
  )
  regressori_sel <- setdiff(names(df), escludi)
}

k_reg <- length(regressori_sel)

stopifnot(
  all(c("geo", "year", target, regressori_sel) %in% names(df)),
  sum(is.na(df[, c("geo", "year", target, regressori_sel)])) == 0L
)

cat(sprintf("Osservazioni totali: %d | Regressori validati: %d\n", nrow(df), k_reg))

# ------------------------------------------------------------------------------
# 2. SPLIT TRAIN/TEST (80/20) E STANDARDIZZAZIONE SENZA DATA LEAKAGE
# ------------------------------------------------------------------------------
set.seed(42)
n <- nrow(df)
idx_train <- sample(seq_len(n), size = floor(0.80 * n))

train_df <- df[idx_train, ]
test_df  <- df[-idx_train, ]
n_train  <- nrow(train_df)
n_test   <- nrow(test_df)

y_train <- train_df[[target]]
y_test  <- test_df[[target]]

X_train_raw <- as.matrix(train_df[, regressori_sel])
X_test_raw  <- as.matrix(test_df[, regressori_sel])

medie_tr <- colMeans(X_train_raw)
sd_tr    <- apply(X_train_raw, 2, sd)

X_train_std <- scale(X_train_raw, center = medie_tr, scale = sd_tr)
X_test_std  <- scale(X_test_raw,  center = medie_tr, scale = sd_tr)

# ------------------------------------------------------------------------------
# 3. FEATURE SELECTION (ESEGUITA SOLO SUL TRAINING SET)
# ------------------------------------------------------------------------------

# A. PLS-VIP > 1 (10-fold CV + regola 1-SE)
set.seed(42)
df_pls_tr <- data.frame(tfr_tot = y_train, X_train_std)
pls_cv <- plsr(
  tfr_tot ~ .,
  data = df_pls_tr,
  ncomp = min(12, k_reg),
  scale = FALSE,
  method = "oscorespls",
  validation = "CV",
  segments = 10
)

rmsep_cv_vals <- drop(RMSEP(pls_cv, estimate = "CV")$val)
ncomp_1se <- selectNcomp(pls_cv, method = "onesigma", plot = FALSE)
ncomp_min <- which.min(rmsep_cv_vals[-1])
if (ncomp_1se < 2) ncomp_1se <- max(2, ncomp_min)

calcola_pls_vip <- function(pls_mod, y_vec, ncomp_opt) {
  W <- pls_mod$loading.weights[, 1:ncomp_opt, drop = FALSE]
  W_norm2 <- sweep(W^2, 2, colSums(W^2), "/")
  preds <- drop(predict(pls_mod, ncomp = 1:ncomp_opt))
  if (ncomp_opt == 1) preds <- matrix(preds, ncol = 1)
  r2_cum <- apply(preds, 2, function(p) cor(y_vec, p)^2)
  r2_inc <- pmax(diff(c(0, r2_cum)), 0)
  p <- nrow(W)
  vip <- sqrt(p * as.numeric(W_norm2 %*% r2_inc) / sum(r2_inc))
  names(vip) <- rownames(W)
  sort(vip, decreasing = TRUE)
}

vip_scores   <- calcola_pls_vip(pls_cv, y_train, ncomp_1se)
vars_pls_vip <- names(vip_scores)[vip_scores > 1]
if (length(vars_pls_vip) < 2) vars_pls_vip <- names(vip_scores)[1:5]

# B. Lasso con regola 1-SE (lambda.1se)
set.seed(42)
cv_lasso   <- cv.glmnet(X_train_std, y_train, alpha = 1)
coef_1se   <- coef(cv_lasso, s = "lambda.1se")
vars_lasso <- setdiff(rownames(coef_1se)[as.numeric(coef_1se) != 0], "(Intercept)")

# C. Selezione Econometrica TWFE (p < 0.05 sul training set, SE Arellano HC1)
pdata_tr  <- pdata.frame(train_df, index = c("geo", "year"))
form_twfe <- as.formula(paste(target, "~", paste(regressori_sel, collapse = " + ")))
mod_twfe  <- plm(form_twfe, data = pdata_tr, model = "within", effect = "twoways")
test_twfe <- coeftest(mod_twfe, vcov = vcovHC(mod_twfe, method = "arellano", type = "HC1", cluster = "group"))

vars_twfe <- rownames(test_twfe)[test_twfe[, 4] < 0.05]
soglia_twfe_usata <- 0.05
if (length(vars_twfe) < 2) {
  vars_twfe <- rownames(test_twfe)[test_twfe[, 4] < 0.10]
  soglia_twfe_usata <- 0.10
}

lbl_set_full <- sprintf("1. Tutte (%d var.)", k_reg)

lista_set <- list()
lista_set[[lbl_set_full]] <- list(
  tr = X_train_std,
  te = X_test_std
)
lista_set[["2. PLS-VIP > 1"]] <- list(
  tr = X_train_std[, vars_pls_vip, drop = FALSE],
  te = X_test_std[, vars_pls_vip, drop = FALSE]
)
lista_set[["3. Lasso (1-SE)"]] <- list(
  tr = X_train_std[, vars_lasso, drop = FALSE],
  te = X_test_std[, vars_lasso, drop = FALSE]
)
lista_set[["4. Econometria (TWFE)"]] <- list(
  tr = X_train_std[, vars_twfe, drop = FALSE],
  te = X_test_std[, vars_twfe, drop = FALSE]
)

cat("\n==================== RIEPILOGO SELEZIONE VARIABILI ====================\n")
cat(sprintf("Training set: n = %d | Test set: n = %d\n", n_train, n_test))
cat(sprintf("PLS Componenti ottimali (1-SE): %d comp.\n", ncomp_1se))
cat(sprintf("1. PLS-VIP > 1         (%2d var.): %s\n", length(vars_pls_vip), paste(vars_pls_vip, collapse = ", ")))
cat(sprintf("2. Lasso 1-SE          (%2d var.): %s\n", length(vars_lasso), paste(vars_lasso, collapse = ", ")))
cat(sprintf("3. TWFE p < %.2f       (%2d var.): %s\n", soglia_twfe_usata, length(vars_twfe), paste(vars_twfe, collapse = ", ")))
cat("=======================================================================\n\n")

# ------------------------------------------------------------------------------
# 4. FUNZIONI DI VALUTAZIONE E RETE NEURALE (MLP A 3 E 5 STRATI NASCOSTI)
# ------------------------------------------------------------------------------
calcola_metriche <- function(y_tr_real, y_tr_pred, y_te_real, y_te_pred) {
  rmse_tr <- sqrt(mean((y_tr_real - y_tr_pred)^2))
  r2_tr   <- 1 - sum((y_tr_real - y_tr_pred)^2) / sum((y_tr_real - mean(y_tr_real))^2)
  rmse_te <- sqrt(mean((y_te_real - y_te_pred)^2))
  mae_te  <- mean(abs(y_te_real - y_te_pred))
  r2_te   <- 1 - sum((y_te_real - y_te_pred)^2) / sum((y_te_real - mean(y_te_real))^2)
  
  c(
    RMSE_Train = round(rmse_tr, 4),
    R2_Train   = round(r2_tr, 4),
    RMSE_Test  = round(rmse_te, 4),
    MAE_Test   = round(mae_te, 4),
    R2_Test    = round(r2_te, 4)
  )
}

addestra_mlp <- function(X_tr, y_tr, X_te, arch = c("3_layers", "5_layers"), epochs = 400, lr = 0.003) {
  arch <- match.arg(arch)
  torch_manual_seed(42)
  set.seed(42)
  
  mu_x   <- colMeans(X_tr)
  sd_x   <- apply(X_tr, 2, sd)
  X_tr_s <- scale(X_tr, center = mu_x, scale = sd_x)
  X_te_s <- scale(X_te, center = mu_x, scale = sd_x)
  
  mu_y   <- mean(y_tr)
  sd_y   <- sd(y_tr)
  y_tr_s <- (y_tr - mu_y) / sd_y
  
  n_tr    <- nrow(X_tr_s)
  idx_val <- sample(seq_len(n_tr), size = floor(0.15 * n_tr))
  
  x_all_tr_t <- torch_tensor(X_tr_s, dtype = torch_float())
  x_train_t  <- torch_tensor(X_tr_s[-idx_val, , drop = FALSE], dtype = torch_float())
  y_train_t  <- torch_tensor(matrix(y_tr_s[-idx_val], ncol = 1), dtype = torch_float())
  x_val_t    <- torch_tensor(X_tr_s[idx_val, , drop = FALSE], dtype = torch_float())
  y_val_t    <- torch_tensor(matrix(y_tr_s[idx_val], ncol = 1), dtype = torch_float())
  x_test_t   <- torch_tensor(X_te_s, dtype = torch_float())
  
  p_in <- ncol(X_tr_s)
  
  if (arch == "3_layers") {
    rete <- nn_module(
      initialize = function(d_in) {
        self$fc1   <- nn_linear(d_in, 32)
        self$drop1 <- nn_dropout(p = 0.25)
        self$fc2   <- nn_linear(32, 16)
        self$drop2 <- nn_dropout(p = 0.20)
        self$fc3   <- nn_linear(16, 8)
        self$out   <- nn_linear(8, 1)
      },
      forward = function(x) {
        x <- torch_tanh(self$fc1(x))
        x <- self$drop1(x)
        x <- torch_tanh(self$fc2(x))
        x <- self$drop2(x)
        x <- torch_tanh(self$fc3(x))
        self$out(x)
      }
    )
  } else {
    rete <- nn_module(
      initialize = function(d_in) {
        self$fc1   <- nn_linear(d_in, 64)
        self$drop1 <- nn_dropout(p = 0.25)
        self$fc2   <- nn_linear(64, 32)
        self$drop2 <- nn_dropout(p = 0.20)
        self$fc3   <- nn_linear(32, 16)
        self$drop3 <- nn_dropout(p = 0.15)
        self$fc4   <- nn_linear(16, 8)
        self$fc5   <- nn_linear(8, 4)
        self$out   <- nn_linear(4, 1)
      },
      forward = function(x) {
        x <- torch_tanh(self$fc1(x))
        x <- self$drop1(x)
        x <- torch_tanh(self$fc2(x))
        x <- self$drop2(x)
        x <- torch_tanh(self$fc3(x))
        x <- self$drop3(x)
        x <- torch_tanh(self$fc4(x))
        x <- torch_tanh(self$fc5(x))
        self$out(x)
      }
    )
  }
  
  modello       <- rete(p_in)
  ottimizzatore <- optim_adam(modello$parameters, lr = lr, weight_decay = 1e-2)
  loss_fn       <- nn_mse_loss()
  
  miglior_val_loss <- Inf
  migliori_pesi    <- NULL
  pazienza         <- 0
  epoca_best       <- 0L
  
  for (ep in seq_len(epochs)) {
    modello$train()
    ottimizzatore$zero_grad()
    pred_tr <- modello(x_train_t)
    loss_tr <- loss_fn(pred_tr, y_train_t)
    loss_tr$backward()
    ottimizzatore$step()
    
    modello$eval()
    with_no_grad({
      pred_val <- modello(x_val_t)
      val_loss <- as.numeric(loss_fn(pred_val, y_val_t)$item())
    })
    
    if (val_loss < miglior_val_loss - 1e-5) {
      miglior_val_loss <- val_loss
      migliori_pesi    <- lapply(modello$state_dict(), function(t) t$clone())
      pazienza         <- 0
      epoca_best       <- ep
    } else {
      pazienza <- pazienza + 1
      if (pazienza >= 40) break
    }
  }
  
  if (!is.null(migliori_pesi)) modello$load_state_dict(migliori_pesi)
  
  modello$eval()
  with_no_grad({
    pred_tr_s <- as.numeric(modello(x_all_tr_t)$cpu())
    pred_te_s <- as.numeric(modello(x_test_t)$cpu())
  })
  
  pesi_export <- NULL
  if (arch == "3_layers") {
    pesi_export <- list(
      mu_x = mu_x, sd_x = sd_x, mu_y = mu_y, sd_y = sd_y,
      W1 = as.matrix(modello$fc1$weight$cpu()), b1 = as.numeric(modello$fc1$bias$cpu()),
      W2 = as.matrix(modello$fc2$weight$cpu()), b2 = as.numeric(modello$fc2$bias$cpu()),
      W3 = as.matrix(modello$fc3$weight$cpu()), b3 = as.numeric(modello$fc3$bias$cpu()),
      W4 = as.matrix(modello$out$weight$cpu()), b4 = as.numeric(modello$out$bias$cpu())
    )
  }
  
  list(
    train      = pred_tr_s * sd_y + mu_y,
    test       = pred_te_s * sd_y + mu_y,
    pesi       = pesi_export,
    epoca_best = epoca_best,
    n_params   = sum(vapply(modello$parameters, function(p) as.integer(p$numel()), integer(1)))
  )
}

# ------------------------------------------------------------------------------
# 5. ADDESTRAMENTO E VALUTAZIONE DELLA GRIGLIA 4 x 4 = 16 MODELLI
# ------------------------------------------------------------------------------
risultati       <- list()
residui_list    <- list()
modelli_salvati <- list()
k <- 1L

for (nome_set in names(lista_set)) {
  X_tr <- lista_set[[nome_set]]$tr
  X_te <- lista_set[[nome_set]]$te
  
  df_tr_mod <- as.data.frame(X_tr)
  df_tr_mod$tfr_tot <- y_train
  df_te_mod <- as.data.frame(X_te)
  
  # 1. Regressione Lineare (OLS)
  fit_lm     <- lm(tfr_tot ~ ., data = df_tr_mod)
  pred_lm_te <- as.numeric(predict(fit_lm, newdata = df_te_mod))
  m_lm       <- calcola_metriche(y_train, as.numeric(predict(fit_lm, newdata = df_tr_mod)), y_test, pred_lm_te)
  risultati[[k]] <- data.frame(
    Set_Variabili = nome_set, N_Feature = ncol(X_tr),
    Modello = "1. Regressione Lineare (OLS)", as.list(m_lm),
    stringsAsFactors = FALSE
  )
  residui_list[[k]] <- data.frame(
    Set_Variabili = nome_set,
    Modello       = "1. Regressione Lineare (OLS)",
    Osservato     = y_test,
    Predetto      = pred_lm_te,
    Residuo       = y_test - pred_lm_te,
    stringsAsFactors = FALSE
  )
  k <- k + 1L
  
  # 2. Ridge Regression (L2)
  set.seed(42)
  fit_ridge     <- cv.glmnet(as.matrix(X_tr), y_train, alpha = 0)
  pred_ridge_te <- as.numeric(predict(fit_ridge, newx = as.matrix(X_te), s = "lambda.min"))
  m_ridge       <- calcola_metriche(
    y_train, as.numeric(predict(fit_ridge, newx = as.matrix(X_tr), s = "lambda.min")),
    y_test,  pred_ridge_te
  )
  risultati[[k]] <- data.frame(
    Set_Variabili = nome_set, N_Feature = ncol(X_tr),
    Modello = "2. Ridge Regression (L2)", as.list(m_ridge),
    stringsAsFactors = FALSE
  )
  residui_list[[k]] <- data.frame(
    Set_Variabili = nome_set,
    Modello       = "2. Ridge Regression (L2)",
    Osservato     = y_test,
    Predetto      = pred_ridge_te,
    Residuo       = y_test - pred_ridge_te,
    stringsAsFactors = FALSE
  )
  k <- k + 1L
  
  # 3. Random Forest
  fit_rf <- ranger(
    tfr_tot ~ ., data = df_tr_mod, num.trees = 500,
    mtry = max(1L, floor(ncol(X_tr) / 3)), min.node.size = 5, seed = 42
  )
  pred_rf_te <- as.numeric(predict(fit_rf, data = df_te_mod)$predictions)
  m_rf       <- calcola_metriche(y_train, fit_rf$predictions, y_test, pred_rf_te)
  risultati[[k]] <- data.frame(
    Set_Variabili = nome_set, N_Feature = ncol(X_tr),
    Modello = "3. Random Forest", as.list(m_rf),
    stringsAsFactors = FALSE
  )
  residui_list[[k]] <- data.frame(
    Set_Variabili = nome_set,
    Modello       = "3. Random Forest",
    Osservato     = y_test,
    Predetto      = pred_rf_te,
    Residuo       = y_test - pred_rf_te,
    stringsAsFactors = FALSE
  )
  k <- k + 1L
  
  # 4. Rete Neurale (MLP, 3 strati nascosti: 32-16-8)
  out_mlp <- addestra_mlp(X_tr, y_train, X_te, arch = "3_layers")
  m_mlp   <- calcola_metriche(y_train, out_mlp$train, y_test, out_mlp$test)
  risultati[[k]] <- data.frame(
    Set_Variabili = nome_set, N_Feature = ncol(X_tr),
    Modello = "4. Rete Neurale (MLP)", as.list(m_mlp),
    stringsAsFactors = FALSE
  )
  residui_list[[k]] <- data.frame(
    Set_Variabili = nome_set,
    Modello       = "4. Rete Neurale (MLP)",
    Osservato     = y_test,
    Predetto      = out_mlp$test,
    Residuo       = y_test - out_mlp$test,
    stringsAsFactors = FALSE
  )
  k <- k + 1L
  
  # Archiviazione modelli addestrati per Shiny
  modelli_salvati[[nome_set]] <- list(
    vars  = colnames(X_tr),
    ols   = fit_lm,
    ridge = fit_ridge,
    rf    = fit_rf,
    mlp   = out_mlp$pesi
  )
}

tabella_finale <- bind_rows(risultati)
rownames(tabella_finale) <- NULL

df_residui_16 <- bind_rows(residui_list)
rownames(df_residui_16) <- NULL

cat("\n=== GRIGLIA COMPLETA 4 x 4 = 16 MODELLI ===\n")
print(tabella_finale, row.names = FALSE)
write.csv(tabella_finale, file.path(dir_tab_04, "tabella_risultati_ml_tfr.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------
# 5B. TEST DI SENSIBILITÀ SULLA PROFONDITÀ MLP (3 vs 5 STRATI, NOTA PAG. 52)
# ------------------------------------------------------------------------------
out_mlp_3 <- addestra_mlp(X_train_std, y_train, X_test_std, arch = "3_layers")
out_mlp_5 <- addestra_mlp(X_train_std, y_train, X_test_std, arch = "5_layers")

m_mlp_3 <- calcola_metriche(y_train, out_mlp_3$train, y_test, out_mlp_3$test)
m_mlp_5 <- calcola_metriche(y_train, out_mlp_5$train, y_test, out_mlp_5$test)

row_rf_full <- tabella_finale %>%
  filter(Set_Variabili == lbl_set_full, Modello == "3. Random Forest")

tab_mlp_prof <- data.frame(
  Architettura = c(
    "MLP 3 strati nascosti (32-16-8)",
    "MLP 5 strati nascosti (64-32-16-8-4)",
    "Random Forest (benchmark, 500 alberi)"
  ),
  Parametri = c(
    as.character(out_mlp_3$n_params),
    as.character(out_mlp_5$n_params),
    "-"
  ),
  Epoca_Best = c(
    as.character(out_mlp_3$epoca_best),
    as.character(out_mlp_5$epoca_best),
    "-"
  ),
  RMSE_Train = c(m_mlp_3["RMSE_Train"], m_mlp_5["RMSE_Train"], row_rf_full$RMSE_Train[1]),
  R2_Train   = c(m_mlp_3["R2_Train"],   m_mlp_5["R2_Train"],   row_rf_full$R2_Train[1]),
  RMSE_Test  = c(m_mlp_3["RMSE_Test"],  m_mlp_5["RMSE_Test"],  row_rf_full$RMSE_Test[1]),
  MAE_Test   = c(m_mlp_3["MAE_Test"],   m_mlp_5["MAE_Test"],   row_rf_full$MAE_Test[1]),
  R2_Test    = c(m_mlp_3["R2_Test"],    m_mlp_5["R2_Test"],    row_rf_full$R2_Test[1]),
  row.names  = NULL,
  stringsAsFactors = FALSE
)

cat(sprintf("\n=== TEST PROFONDITÀ RETE NEURALE MLP SUL SET COMPLETO (%d VARIABILI) ===\n", k_reg))
print(tab_mlp_prof, row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. ESPORTAZIONE TABELLE (.tex) E GRAFICI PDF VETTORIALI (A4, 16 cm)
# ------------------------------------------------------------------------------
formatta_lista_tex <- function(vettore_var) {
  paste(sprintf("\\texttt{%s}", gsub("_", "\\\\_", vettore_var)), collapse = ", ")
}

salva_pdf_04 <- function(plot_obj, nome_file, width_cm = 16, height_cm = 11) {
  percorso <- file.path(dir_gfx_04, nome_file)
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

# --- TABELLA 1: Riepilogo dei 4 insiemi di variabili ---
tab_fs_tex <- data.frame(
  Criterio = c(
    lbl_set_full,
    sprintf("2. PLS-VIP $> 1$ ($H^* = %d$)", ncomp_1se),
    "3. Lasso (Regola 1-SE)",
    sprintf("4. Econometria (TWFE, $p < %.2f$)", soglia_twfe_usata)
  ),
  p = c(
    k_reg,
    length(vars_pls_vip),
    length(vars_lasso),
    length(vars_twfe)
  ),
  Regressori = c(
    sprintf("Set completo dei %d regressori strutturali validati", k_reg),
    formatta_lista_tex(vars_pls_vip),
    formatta_lista_tex(vars_lasso),
    formatta_lista_tex(vars_twfe)
  ),
  stringsAsFactors = FALSE
)

tex_fs <- knitr::kable(
  tab_fs_tex,
  format    = "latex",
  booktabs  = TRUE,
  escape    = FALSE,
  align     = c("l", "c", "p{8.6cm}"),
  col.names = c("Criterio di Selezione", "$p$", sprintf("Regressori Inclusi (stimati su $n_{\\text{train}} = %d$)", n_train)),
  caption   = sprintf("Riepilogo dei quattro insiemi di variabili esplicative costruiti sul solo training set ($n = %d$)", n_train),
  label     = "feature_selection"
)
writeLines(as.character(tex_fs), file.path(dir_tab_04, "tab_feature_selection.tex"))

# --- TABELLA 2: Griglia completa 4 x 4 = 16 modelli ---
tab_ml_tex <- tabella_finale %>%
  group_by(Set_Variabili) %>%
  mutate(is_best = RMSE_Test == min(RMSE_Test)) %>%
  ungroup() %>%
  mutate(
    Set_tex = gsub(">", "$>$", Set_Variabili, fixed = TRUE),
    Mod_tex = ifelse(is_best, sprintf("\\textbf{%s}", Modello), Modello),
    RMSE_Tr = ifelse(is_best, sprintf("\\textbf{%.4f}", RMSE_Train), sprintf("%.4f", RMSE_Train)),
    R2_Tr   = ifelse(is_best, sprintf("\\textbf{%.4f}", R2_Train),   sprintf("%.4f", R2_Train)),
    RMSE_Te = ifelse(is_best, sprintf("\\textbf{%.4f}", RMSE_Test),  sprintf("%.4f", RMSE_Test)),
    MAE_Te  = ifelse(is_best, sprintf("\\textbf{%.4f}", MAE_Test),   sprintf("%.4f", MAE_Test)),
    R2_Te   = ifelse(is_best, sprintf("\\textbf{%.4f}", R2_Test),    sprintf("%.4f", R2_Test))
  ) %>%
  select(Set_tex, N_Feature, Mod_tex, RMSE_Tr, R2_Tr, RMSE_Te, MAE_Te, R2_Te)

tex_ml_raw <- as.character(knitr::kable(
  tab_ml_tex,
  format    = "latex",
  booktabs  = TRUE,
  escape    = FALSE,
  align     = c("l", "c", "l", "r", "r", "r", "r", "r"),
  col.names = c("Set di Variabili", "$p$", "Algoritmo", "RMSE Train", "$R^2$ Train", "RMSE Test", "MAE Test", "$R^2$ Test"),
  caption   = sprintf("Prestazioni predittive in-sample ($n_{\\text{train}} = %d$) e out-of-sample ($n_{\\text{test}} = %d$) sulla griglia $4 \\times 4$ (in grassetto il modello migliore per ciascun set)", n_train, n_test),
  label     = "risultati_ml"
))

tex_ml_fit <- sub("\\\\begin\\{tabular\\}", "\\\\resizebox{\\\\textwidth}{!}{%\n\\\\begin{tabular}", tex_ml_raw)
tex_ml_fit <- sub("\\\\end\\{tabular\\}", "\\\\end{tabular}%\n}", tex_ml_fit)
writeLines(tex_ml_fit, file.path(dir_tab_04, "tab_risultati_ml.tex"))

# --- TABELLA 3: Test profondità MLP (3 vs 5 strati nascosti) ---
tex_mlp_raw <- as.character(knitr::kable(
  tab_mlp_prof,
  format    = "latex",
  booktabs  = TRUE,
  escape    = FALSE,
  align     = c("l", "r", "r", "r", "r", "r", "r", "r"),
  col.names = c("Modello / Architettura", "Param.", "Epoca Best", "RMSE Train", "$R^2$ Train", "RMSE Test", "MAE Test", "$R^2$ Test"),
  caption   = sprintf("Sensibilità della Rete Neurale (MLP) all'aumento degli strati nascosti sul set completo (%d regressori; $n_{\\text{train}} = %d$, $n_{\\text{test}} = %d$)", k_reg, n_train, n_test),
  label     = "mlp_profondita"
))

tex_mlp_fit <- sub("\\\\begin\\{tabular\\}", "\\\\resizebox{\\\\textwidth}{!}{%\n\\\\begin{tabular}", tex_mlp_raw)
tex_mlp_fit <- sub("\\\\end\\{tabular\\}", "\\\\end{tabular}%\n}", tex_mlp_fit)
writeLines(tex_mlp_fit, file.path(dir_tab_04, "tab_mlp_profondita.tex"))

# --- GRAFICO 1: Ranking degli score PLS-VIP sul training set ---
df_vip <- data.frame(
  Variabile   = factor(names(vip_scores), levels = rev(names(vip_scores))),
  VIP         = as.numeric(vip_scores),
  Selezionata = ifelse(vip_scores > 1, "VIP > 1 (Selezionata)", "VIP <= 1 (Esclusa)"),
  stringsAsFactors = FALSE
)

g_vip <- ggplot(df_vip, aes(x = VIP, y = Variabile, fill = Selezionata)) +
  geom_col(width = 0.72) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#B2182B", linewidth = 0.85) +
  scale_fill_manual(values = c(
    "VIP > 1 (Selezionata)" = "#2166AC",
    "VIP <= 1 (Esclusa)"    = "#BDBDBD"
  )) +
  labs(
    title    = sprintf("Importanza delle Variabili tramite PLS-VIP sul Training Set (%d Componenti 1-SE)", ncomp_1se),
    subtitle = "Linea rossa tratteggiata: soglia di selezione VIP = 1",
    x        = "Punteggio VIP (Variable Importance in Projection)",
    y        = NULL,
    fill     = "Esito selezione"
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    legend.position     = "bottom",
    plot.title.position = "plot",
    plot.title          = element_text(face = "bold", size = 10.5)
  )

print(g_vip)
salva_pdf_04(g_vip, "pls_vip_scores.pdf", width_cm = 16, height_cm = 11.5)

# --- GRAFICO 2: Confronto RMSE sul Test Set ---
grafico_ml <- ggplot(tabella_finale, aes(x = Set_Variabili, y = RMSE_Test, fill = Modello)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.68) +
  geom_text(
    aes(label = sprintf("%.3f", RMSE_Test)),
    position = position_dodge(width = 0.78),
    angle = 90,
    hjust = -0.15,
    size = 2.6,
    fontface = "bold"
  ) +
  scale_fill_manual(values = c(
    "1. Regressione Lineare (OLS)" = "#BDBDBD",
    "2. Ridge Regression (L2)"     = "#525252",
    "3. Random Forest"             = "#2166AC",
    "4. Rete Neurale (MLP)"        = "#B2182B"
  )) +
  scale_y_continuous(limits = c(0, max(tabella_finale$RMSE_Test) * 1.26)) +
  labs(
    title = sprintf("Confronto Errore di Previsione (RMSE) sul Test Set (n = %d)", n_test),
    x     = "Set di Variabili in Ingresso",
    y     = "RMSE sul Test Set (più basso = migliore)",
    fill  = "Algoritmo"
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    legend.position     = "bottom",
    plot.title.position = "plot",
    plot.title          = element_text(face = "bold", size = 10.5)
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

print(grafico_ml)
salva_pdf_04(grafico_ml, "confronto_modelli_ml_tfr.pdf", width_cm = 16, height_cm = 10.0)

# --- GRAFICO 3: Diagnostica dei residui sui 16 modelli ---
grafico_residui <- ggplot(df_residui_16, aes(x = Predetto, y = Residuo, color = Modello)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.65) +
  geom_point(alpha = 0.72, size = 1.6, show.legend = FALSE) +
  facet_grid(
    Set_Variabili ~ Modello,
    labeller = labeller(
      Modello       = label_wrap_gen(width = 18),
      Set_Variabili = label_wrap_gen(width = 14)
    )
  ) +
  scale_color_manual(values = c(
    "1. Regressione Lineare (OLS)" = "#737373",
    "2. Ridge Regression (L2)"     = "#252525",
    "3. Random Forest"             = "#2166AC",
    "4. Rete Neurale (MLP)"        = "#B2182B"
  )) +
  labs(
    title = sprintf("Diagnostica dei Residui Out-of-Sample sui 16 Modelli (Test Set, n = %d)", n_test),
    x     = "TFR Predetto sul Test Set",
    y     = "Residuo (Osservato - Predetto)"
  ) +
  theme_minimal(base_size = 9.0) +
  theme(
    plot.title.position = "plot",
    plot.title          = element_text(face = "bold", size = 10.5),
    strip.text.x        = element_text(size = 7.2, face = "bold"),
    strip.text.y        = element_text(size = 7.0, face = "bold"),
    panel.border        = element_rect(color = "grey85", fill = NA, linewidth = 0.5)
  )

print(grafico_residui)
salva_pdf_04(grafico_residui, "residui_16_modelli_tfr.pdf", width_cm = 16, height_cm = 13.5)

# --- GRAFICO 4: Osservato vs Predetto sul Test Set (valori R2 calcolati dinamicamente) ---
r2_ols_full <- tabella_finale %>%
  filter(Set_Variabili == lbl_set_full, Modello == "1. Regressione Lineare (OLS)") %>%
  pull(R2_Test)
r2_rf_full <- tabella_finale %>%
  filter(Set_Variabili == lbl_set_full, Modello == "3. Random Forest") %>%
  pull(R2_Test)

lbl_ols_pan <- sprintf("OLS (Tutte le %d variabili)\nR2 Test = %.4f", k_reg, r2_ols_full[1])
lbl_rf_pan  <- sprintf("Random Forest (Tutte le %d variabili)\nR2 Test = %.4f", k_reg, r2_rf_full[1])

df_scatter_ml <- df_residui_16 %>%
  filter(
    Set_Variabili == lbl_set_full,
    Modello %in% c("1. Regressione Lineare (OLS)", "3. Random Forest")
  ) %>%
  mutate(
    Pannello = factor(
      ifelse(Modello == "1. Regressione Lineare (OLS)", lbl_ols_pan, lbl_rf_pan),
      levels = c(lbl_ols_pan, lbl_rf_pan)
    )
  )

g_scatter_ml <- ggplot(df_scatter_ml, aes(x = Predetto, y = Osservato, color = Modello)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey35", linewidth = 0.7) +
  geom_point(alpha = 0.80, size = 2.1, show.legend = FALSE) +
  facet_wrap(~ Pannello, nrow = 1) +
  scale_color_manual(values = c(
    "1. Regressione Lineare (OLS)" = "#636363",
    "3. Random Forest"             = "#2166AC"
  )) +
  labs(
    title = sprintf("Aderenza delle Previsioni Fuori Campione sul Test Set (n = %d)", n_test),
    x     = "TFR Predetto Fuori Campione",
    y     = "TFR Osservato (Test Set)"
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    plot.title.position = "plot",
    plot.title          = element_text(face = "bold", size = 10.5),
    strip.text          = element_text(face = "bold", size = 8.5),
    panel.border        = element_rect(color = "grey85", fill = NA, linewidth = 0.5)
  )

print(g_scatter_ml)
salva_pdf_04(g_scatter_ml, "osservati_vs_predetti_ml.pdf", width_cm = 16, height_cm = 8.6)

# --- GRAFICO 5: Permutation Variable Importance del Random Forest (set completo) ---
df_tr_full <- as.data.frame(X_train_std)
df_tr_full$tfr_tot <- y_train

fit_rf_imp <- ranger(
  tfr_tot ~ ., data = df_tr_full, num.trees = 500,
  mtry = max(1L, floor(ncol(X_train_std) / 3)), min.node.size = 5,
  importance = "permutation", seed = 42
)

df_imp_rf <- data.frame(
  Variabile  = names(fit_rf_imp$variable.importance),
  Importanza = as.numeric(fit_rf_imp$variable.importance),
  stringsAsFactors = FALSE
) %>%
  arrange(Importanza) %>%
  mutate(Variabile = factor(Variabile, levels = Variabile))

cat(sprintf("\n=== PERMUTATION IMPORTANCE RANDOM FOREST (%d REGRESSORI, ORDINE DECRESCENTE) ===\n", k_reg))
print(df_imp_rf %>% arrange(desc(Importanza)) %>% mutate(Importanza = round(Importanza, 5)), row.names = FALSE)

g_imp_rf <- ggplot(df_imp_rf, aes(x = Importanza, y = Variabile)) +
  geom_col(fill = "#2166AC", width = 0.72) +
  labs(
    title    = sprintf("Importanza Predittiva delle Variabili nel Random Forest (%d Regressori)", k_reg),
    subtitle = sprintf("Incremento dell'errore quadratico medio OOB alla permutazione casuale (Training Set, n = %d)", n_train),
    x        = "Permutation Importance (Incremento MSE OOB)",
    y        = NULL
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    plot.title.position = "plot",
    plot.title          = element_text(face = "bold", size = 10.5),
    plot.subtitle       = element_text(size = 8.5, color = "grey30")
  )

print(g_imp_rf)
salva_pdf_04(g_imp_rf, "rf_variable_importance.pdf", width_cm = 16, height_cm = 11.5)

# ------------------------------------------------------------------------------
# 7. SALVATAGGIO PACCHETTO MODELLI PER LA DASHBOARD INTERATTIVA SHINY
# ------------------------------------------------------------------------------
lista_vars_set <- lapply(lista_set, function(x) colnames(x$tr))

saveRDS(
  list(
    df             = df,
    idx_train      = idx_train,
    regressori_sel = regressori_sel,
    regressori_21  = regressori_sel,  # alias di compatibilita per app.R prima dell'aggiornamento
    medie_tr       = medie_tr,
    sd_tr          = sd_tr,
    lista_vars_set = lista_vars_set,
    tabella_finale = tabella_finale,
    tab_mlp_prof   = tab_mlp_prof,
    modelli        = modelli_salvati
  ),
  file = path_shiny
)

cat("\n==============================================================================\n")
cat("ESPORTAZIONE SCRIPT 4 COMPLETATA:\n")
cat(" - Tabelle .tex/.csv in:", normalizePath(dir_tab_04, mustWork = FALSE), "\n")
cat(" - Grafici .pdf in:     ", normalizePath(dir_gfx_04, mustWork = FALSE), "\n")
cat(" - Bundle Shiny in:     ", normalizePath(path_shiny, mustWork = FALSE), "\n")
cat("==============================================================================\n")