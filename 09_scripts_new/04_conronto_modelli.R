# ==============================================================================
# SCRIPT 4: MODELLAZIONE PREDITTIVA E CONFRONTO MACHINE LEARNING (TFR EUROPA)
# Dataset: panel_tesi_0NA_definitivo.csv (N = 29 Paesi, T = 14 anni, NT = 406)
# ==============================================================================

library(dplyr)
library(ranger)    # Random Forest
library(glmnet)    # Lasso (1-SE) e Ridge Regression (L2)
library(pls)       # Partial Least Squares (PLS-VIP)
library(plm)       # Modello panel Two-Way Fixed Effects (TWFE)
library(lmtest)    # Test sui coefficienti
library(sandwich)  # Errori standard robusti clusterizzati (HC1)
library(torch)     # Deep Learning (Multi-Layer Perceptron)
library(ggplot2)   # Grafici comparativi e diagnostica residui
library(knitr)     # Esportazione tabelle LaTeX

# ------------------------------------------------------------------------------
# 1. CARICAMENTO DATI E DEFINIZIONE DEI 21 REGRESSORI VALIDI
# ------------------------------------------------------------------------------
df <- read.csv("panel_tesi_0NA_definitivo.csv")

target <- "tfr_tot"

escludi <- c(
  "geo", "year", target,
  "tfr_1", "tfr_2", "quota_primo_figlio", "quota_secondo_figlio", # derivate dal target
  "disocc_giovanile"                                              # scartata in fase VIF
)

regressori_21 <- setdiff(names(df), escludi)
cat(sprintf("Osservazioni totali: %d | Regressori validi: %d\n",
            nrow(df), length(regressori_21)))

# ------------------------------------------------------------------------------
# 2. SPLIT TRAIN/TEST (80/20) E STANDARDIZZAZIONE SENZA DATA LEAKAGE
# ------------------------------------------------------------------------------
set.seed(42)
n <- nrow(df)
idx_train <- sample(seq_len(n), size = floor(0.80 * n))

train_df <- df[idx_train, ]
test_df  <- df[-idx_train, ]

y_train <- train_df[[target]]
y_test  <- test_df[[target]]

X_train_raw <- as.matrix(train_df[, regressori_21])
X_test_raw  <- as.matrix(test_df[, regressori_21])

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
  ncomp = 12,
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

# C. Selezione Econometrica TWFE (p < 0.05 sul training set)
pdata_tr  <- pdata.frame(train_df, index = c("geo", "year"))
form_twfe <- as.formula(paste(target, "~", paste(regressori_21, collapse = " + ")))
mod_twfe  <- plm(form_twfe, data = pdata_tr, model = "within", effect = "twoways")
test_twfe <- coeftest(mod_twfe, vcov = vcovHC(mod_twfe, type = "HC1", cluster = "group"))

vars_twfe <- rownames(test_twfe)[test_twfe[, 4] < 0.05]
if (length(vars_twfe) < 2) vars_twfe <- rownames(test_twfe)[test_twfe[, 4] < 0.10]

lista_set <- list(
  "1. Tutte (21 var.)" = list(
    tr = X_train_std,
    te = X_test_std
  ),
  "2. PLS-VIP > 1" = list(
    tr = X_train_std[, vars_pls_vip, drop = FALSE],
    te = X_test_std[, vars_pls_vip, drop = FALSE]
  ),
  "3. Lasso (1-SE)" = list(
    tr = X_train_std[, vars_lasso, drop = FALSE],
    te = X_test_std[, vars_lasso, drop = FALSE]
  ),
  "4. Econometria (TWFE)" = list(
    tr = X_train_std[, vars_twfe, drop = FALSE],
    te = X_test_std[, vars_twfe, drop = FALSE]
  )
)

cat("\n==================== RIEPILOGO SELEZIONE VARIABILI ====================\n")
cat(sprintf("PLS Componenti ottimali (1-SE): %d comp.\n", ncomp_1se))
cat(sprintf("1. PLS-VIP > 1   (%2d var.): %s\n", length(vars_pls_vip), paste(vars_pls_vip, collapse = ", ")))
cat(sprintf("2. Lasso 1-SE    (%2d var.): %s\n", length(vars_lasso), paste(vars_lasso, collapse = ", ")))
cat(sprintf("3. TWFE p < 0.05 (%2d var.): %s\n", length(vars_twfe), paste(vars_twfe, collapse = ", ")))
cat("=======================================================================\n\n")

# ------------------------------------------------------------------------------
# 4. FUNZIONI DI VALUTAZIONE E RETE NEURALE (MLP)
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

addestra_mlp <- function(X_tr, y_tr, X_te, epochs = 400, lr = 0.003) {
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
  
  modello       <- rete(p_in)
  ottimizzatore <- optim_adam(modello$parameters, lr = lr, weight_decay = 1e-2)
  loss_fn       <- nn_mse_loss()
  
  miglior_val_loss <- Inf
  migliori_pesi    <- NULL
  pazienza         <- 0
  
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
  
  # [AGGIUNTA SHINY] Estrazione pesi per inferenza in app.R
  pesi_export <- list(
    mu_x = mu_x, sd_x = sd_x, mu_y = mu_y, sd_y = sd_y,
    W1 = as.matrix(modello$fc1$weight$cpu()), b1 = as.numeric(modello$fc1$bias$cpu()),
    W2 = as.matrix(modello$fc2$weight$cpu()), b2 = as.numeric(modello$fc2$bias$cpu()),
    W3 = as.matrix(modello$fc3$weight$cpu()), b3 = as.numeric(modello$fc3$bias$cpu()),
    W4 = as.matrix(modello$out$weight$cpu()), b4 = as.numeric(modello$out$bias$cpu())
  )
  
  list(
    train = pred_tr_s * sd_y + mu_y,
    test  = pred_te_s * sd_y + mu_y,
    pesi  = pesi_export
  )
}

# ------------------------------------------------------------------------------
# 5. ADDESTRAMENTO E VALUTAZIONE DELLA GRIGLIA 4 x 4 = 16 MODELLI
# ------------------------------------------------------------------------------
risultati <- list()
residui_list <- list()
modelli_salvati <- list() # [AGGIUNTA SHINY]
k <- 1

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
    Modello = "1. Regressione Lineare (OLS)", as.list(m_lm)
  )
  residui_list[[k]] <- data.frame(
    Set_Variabili = nome_set,
    Modello       = "1. Regressione Lineare (OLS)",
    Osservato     = y_test,
    Predetto      = pred_lm_te,
    Residuo       = y_test - pred_lm_te
  )
  k <- k + 1
  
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
    Modello = "2. Ridge Regression (L2)", as.list(m_ridge)
  )
  residui_list[[k]] <- data.frame(
    Set_Variabili = nome_set,
    Modello       = "2. Ridge Regression (L2)",
    Osservato     = y_test,
    Predetto      = pred_ridge_te,
    Residuo       = y_test - pred_ridge_te
  )
  k <- k + 1
  
  # 3. Random Forest
  fit_rf <- ranger(
    tfr_tot ~ ., data = df_tr_mod, num.trees = 500,
    mtry = max(1, floor(ncol(X_tr) / 3)), min.node.size = 5, seed = 42
  )
  pred_rf_te <- as.numeric(predict(fit_rf, data = df_te_mod)$predictions)
  m_rf       <- calcola_metriche(y_train, fit_rf$predictions, y_test, pred_rf_te)
  risultati[[k]] <- data.frame(
    Set_Variabili = nome_set, N_Feature = ncol(X_tr),
    Modello = "3. Random Forest", as.list(m_rf)
  )
  residui_list[[k]] <- data.frame(
    Set_Variabili = nome_set,
    Modello       = "3. Random Forest",
    Osservato     = y_test,
    Predetto      = pred_rf_te,
    Residuo       = y_test - pred_rf_te
  )
  k <- k + 1
  
  # 4. Deep Learning (MLP)
  out_dl <- addestra_mlp(X_tr, y_train, X_te)
  m_dl   <- calcola_metriche(y_train, out_dl$train, y_test, out_dl$test)
  risultati[[k]] <- data.frame(
    Set_Variabili = nome_set, N_Feature = ncol(X_tr),
    Modello = "4. Deep Learning (MLP)", as.list(m_dl)
  )
  residui_list[[k]] <- data.frame(
    Set_Variabili = nome_set,
    Modello       = "4. Deep Learning (MLP)",
    Osservato     = y_test,
    Predetto      = out_dl$test,
    Residuo       = y_test - out_dl$test
  )
  k <- k + 1
  
  # [AGGIUNTA SHINY] Archiviazione modelli addestrati per il set corrente
  modelli_salvati[[nome_set]] <- list(
    vars  = colnames(X_tr),
    ols   = fit_lm,
    ridge = fit_ridge,
    rf    = fit_rf,
    mlp   = out_dl$pesi
  )
}

tabella_finale <- bind_rows(risultati)
rownames(tabella_finale) <- NULL

df_residui_16 <- bind_rows(residui_list)
rownames(df_residui_16) <- NULL

print(tabella_finale)
write.csv(tabella_finale, "tabella_risultati_ml_tfr.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. ESPORTAZIONE TABELLE (.tex) E GRAFICI (Plots RStudio + .png 300 DPI)
# ------------------------------------------------------------------------------
dir_tab_04 <- file.path("10_images", "tables", "04_Machine_Learning")
dir_gfx_04 <- file.path("10_images", "graphics", "04_Machine_Learning")
dir.create(dir_tab_04, recursive = TRUE, showWarnings = FALSE)
dir.create(dir_gfx_04, recursive = TRUE, showWarnings = FALSE)

formatta_lista_tex <- function(vettore_var) {
  paste(sprintf("\\texttt{%s}", gsub("_", "\\\\_", vettore_var)), collapse = ", ")
}

# --- TABELLA 1: Riepilogo dei 4 insiemi di variabili ---
tab_fs_tex <- data.frame(
  Criterio = c(
    "1. Tutte (21 var.)",
    sprintf("2. PLS-VIP $> 1$ ($H^* = %d$)", ncomp_1se),
    "3. Lasso (Regola 1-SE)",
    "4. Econometria (TWFE, $p < 0{,}05$)"
  ),
  p = c(
    length(regressori_21),
    length(vars_pls_vip),
    length(vars_lasso),
    length(vars_twfe)
  ),
  Regressori = c(
    "Set completo dei 21 regressori strutturali validati",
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
  col.names = c("Criterio di Selezione", "$p$", "Regressori Inclusi (stimati su $n_{\\text{train}} = 324$)"),
  caption   = "Riepilogo dei quattro insiemi di variabili esplicative costruiti sul solo training set ($n = 324$)",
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
  caption   = "Prestazioni predittive in-sample ($n_{\\text{train}} = 324$) e out-of-sample ($n_{\\text{test}} = 82$) sulla griglia $4 \\times 4$ (in grassetto il modello migliore per ciascun set)",
  label     = "risultati_ml"
))

tex_ml_fit <- sub("\\\\begin\\{tabular\\}", "\\\\resizebox{\\\\textwidth}{!}{%\n\\\\begin{tabular}", tex_ml_raw)
tex_ml_fit <- sub("\\\\end\\{tabular\\}", "\\\\end{tabular}%\n}", tex_ml_fit)
writeLines(tex_ml_fit, file.path(dir_tab_04, "tab_risultati_ml.tex"))

# --- GRAFICO 1: Ranking degli score PLS-VIP sul training set ---
df_vip <- data.frame(
  Variabile   = factor(names(vip_scores), levels = rev(names(vip_scores))),
  VIP         = as.numeric(vip_scores),
  Selezionata = ifelse(vip_scores > 1, "VIP > 1 (Selezionata)", "VIP <= 1 (Esclusa)")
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
    y        = "",
    fill     = "Esito selezione"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(g_vip)
ggsave(
  file.path(dir_gfx_04, "pls_vip_scores.png"),
  plot = g_vip, width = 9.5, height = 6.5, dpi = 300, bg = "white"
)

# --- GRAFICO 2: Confronto RMSE sul Test Set ---
grafico_ml <- ggplot(tabella_finale, aes(x = Set_Variabili, y = RMSE_Test, fill = Modello)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.68) +
  geom_text(
    aes(label = sprintf("%.3f", RMSE_Test)),
    position = position_dodge(width = 0.78),
    angle = 90,
    hjust = -0.15,
    size = 2.8,
    fontface = "bold"
  ) +
  scale_fill_manual(values = c(
    "1. Regressione Lineare (OLS)" = "#BDBDBD",
    "2. Ridge Regression (L2)"     = "#525252",
    "3. Random Forest"             = "#2166AC",
    "4. Deep Learning (MLP)"       = "#B2182B"
  )) +
  scale_y_continuous(limits = c(0, max(tabella_finale$RMSE_Test) * 1.24)) +
  labs(
    title = "Confronto Errore di Previsione (RMSE) sul Test Set (n = 82)",
    x     = "Set di Variabili in Ingresso",
    y     = "RMSE sul Test Set (più basso = migliore)",
    fill  = "Algoritmo"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

print(grafico_ml)
ggsave(
  file.path(dir_gfx_04, "confronto_modelli_ml_tfr.png"),
  plot = grafico_ml, width = 10.5, height = 5.6, dpi = 300, bg = "white"
)

# --- GRAFICO 3: Diagnostica dei residui sui 16 modelli ---
grafico_residui <- ggplot(df_residui_16, aes(x = Predetto, y = Residuo, color = Modello)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey35", linewidth = 0.7) +
  geom_point(alpha = 0.72, size = 1.9, show.legend = FALSE) +
  facet_grid(Set_Variabili ~ Modello) +
  scale_color_manual(values = c(
    "1. Regressione Lineare (OLS)" = "#737373",
    "2. Ridge Regression (L2)"     = "#252525",
    "3. Random Forest"             = "#2166AC",
    "4. Deep Learning (MLP)"       = "#B2182B"
  )) +
  labs(
    title = "Diagnostica dei Residui Out-of-Sample sui 16 Modelli (Test Set, n = 82)",
    x     = "TFR Predetto sul Test Set",
    y     = "Residuo (Osservato - Predetto)"
  ) +
  theme_minimal(base_size = 10.5) +
  theme(
    strip.text.x = element_text(size = 8.5, face = "bold"),
    strip.text.y = element_text(size = 8.2, face = "bold"),
    panel.border = element_rect(color = "grey85", fill = NA, linewidth = 0.5)
  )

print(grafico_residui)
ggsave(
  file.path(dir_gfx_04, "residui_16_modelli_tfr.png"),
  plot = grafico_residui, width = 11.5, height = 8.5, dpi = 300, bg = "white"
)

# --- GRAFICO 4: Osservato vs Predetto sul Test Set (OLS 21 var. vs RF 21 var.) ---
df_scatter_ml <- df_residui_16 %>%
  filter(
    Set_Variabili == "1. Tutte (21 var.)",
    Modello %in% c("1. Regressione Lineare (OLS)", "3. Random Forest")
  ) %>%
  mutate(
    Pannello = ifelse(
      Modello == "1. Regressione Lineare (OLS)",
      "OLS — Tutte le 21 variabili (R2 Test = 0.545)",
      "Random Forest — Tutte le 21 variabili (R2 Test = 0.838)"
    )
  )

g_scatter_ml <- ggplot(df_scatter_ml, aes(x = Predetto, y = Osservato, color = Modello)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey35", linewidth = 0.75) +
  geom_point(alpha = 0.80, size = 2.4, show.legend = FALSE) +
  facet_wrap(~ Pannello, nrow = 1) +
  scale_color_manual(values = c(
    "1. Regressione Lineare (OLS)" = "#636363",
    "3. Random Forest"             = "#2166AC"
  )) +
  labs(
    title = "Aderenza delle Previsioni Fuori Campione sul Test Set (n = 82)",
    x     = "TFR Predetto Fuori Campione",
    y     = "TFR Osservato (Test Set)"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    strip.text   = element_text(face = "bold", size = 10),
    panel.border = element_rect(color = "grey85", fill = NA, linewidth = 0.5)
  )

print(g_scatter_ml)
ggsave(
  file.path(dir_gfx_04, "osservati_vs_predetti_ml.png"),
  plot = g_scatter_ml, width = 10.5, height = 5.0, dpi = 300, bg = "white"
)

# --- GRAFICO 5: Permutation Variable Importance del Random Forest (21 var.) ---
df_tr_full <- as.data.frame(X_train_std)
df_tr_full$tfr_tot <- y_train

fit_rf_imp <- ranger(
  tfr_tot ~ ., data = df_tr_full, num.trees = 500,
  mtry = max(1, floor(ncol(X_train_std) / 3)), min.node.size = 5,
  importance = "permutation", seed = 42
)

df_imp_rf <- data.frame(
  Variabile  = names(fit_rf_imp$variable.importance),
  Importanza = as.numeric(fit_rf_imp$variable.importance)
) %>%
  arrange(Importanza) %>%
  mutate(Variabile = factor(Variabile, levels = Variabile))

g_imp_rf <- ggplot(df_imp_rf, aes(x = Importanza, y = Variabile)) +
  geom_col(fill = "#2166AC", width = 0.72) +
  labs(
    title    = "Importanza Predittiva delle Variabili nel Random Forest (21 Regressori)",
    subtitle = "Incremento dell'errore quadratico medio OOB alla permutazione casuale (Training Set, n = 324)",
    x        = "Permutation Importance (Incremento MSE OOB)",
    y        = ""
  ) +
  theme_minimal()

print(g_imp_rf)
ggsave(
  file.path(dir_gfx_04, "rf_variable_importance.png"),
  plot = g_imp_rf, width = 9.5, height = 6.2, dpi = 300, bg = "white"
)

# ------------------------------------------------------------------------------
# 7. [AGGIUNTA SHINY] SALVATAGGIO PACCHETTO MODELLI PER LA DASHBOARD INTERATTIVA
# ------------------------------------------------------------------------------
lista_vars_set <- lapply(lista_set, function(x) colnames(x$tr))

saveRDS(
  list(
    df             = df,
    idx_train      = idx_train,
    regressori_21  = regressori_21,
    medie_tr       = medie_tr,
    sd_tr          = sd_tr,
    lista_vars_set = lista_vars_set,
    tabella_finale = tabella_finale,
    modelli        = modelli_salvati
  ),
  file = "modelli_shiny_tesi.rds"
)
cat("\n[OK] File 'modelli_shiny_tesi.rds' salvato correttamente per app.R!\n")