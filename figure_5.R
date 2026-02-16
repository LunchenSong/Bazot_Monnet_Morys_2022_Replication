# ============================================================
# figure_5.R
# Replication of Figure 5 from Monnet
# (Central Banking and the Gold Standard)
# Response of the market price index to a BoE rate shock
# Translated from the original Stata "Figure 5.do"
# ============================================================

library(haven)
library(dplyr)
library(ggplot2)
library(fixest)
library(sandwich)
library(lmtest)

# ============================================================
# HELPER FUNCTIONS
# ============================================================

#' Generate lead and lag variables within panels
#' @param n_lags number of lags to create (3 for panel, 6 for US)
add_leads_lags <- function(df, vars, max_lead, n_lags = 3L,
                           panel_var = "panel") {
  for (y in vars) {
    # Leads: y0 (= y), y1, ..., y{max_lead}
    for (h in 0:max_lead) {
      col <- paste0(y, h)
      if (h == 0) {
        df[[col]] <- df[[y]]
      } else {
        df <- df %>%
          group_by(across(all_of(panel_var))) %>%
          mutate(!!col := dplyr::lead(!!sym(y), n = h)) %>%
          ungroup()
      }
    }
    # Lags: y_L1, ..., y_L{n_lags}
    for (i in seq_len(n_lags)) {
      col <- paste0(y, "_L", i)
      df <- df %>%
        group_by(across(all_of(panel_var))) %>%
        mutate(!!col := dplyr::lag(!!sym(y), n = i)) %>%
        ungroup()
    }
  }
  return(df)
}

#' Get Cholesky control variable names for response y at horizon h
get_chol_controls <- function(y, h, cholesky_order) {
  pos <- which(cholesky_order == y)
  if (pos <= 1) return(character(0))
  paste0(cholesky_order[1:(pos - 1)], h)
}

#' Get all lag variable names
get_lag_vars <- function(vars, n_lags = 3L) {
  unlist(lapply(vars, function(y) paste0(y, "_L", seq_len(n_lags))))
}

# ============================================================
# PANEL DATA PREPARATION (Figures 5a-5c)
# ============================================================

prepare_panel_fig5 <- function() {
  path <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_panel.dta"
  df <- read_dta(path) %>%
    arrange(panel, time_) %>%
    mutate(core = ifelse(panel == 1, 1, core)) %>%
    mutate(
      int_assets    = metalic_reserves + foreign_portfolio + foreign_funds,
      credit        = advances + domestic_portfolio,
      international = log(int_assets),
      domestic      = log(credit),
      rate          = discount_rate,
      ln_market     = log(market_index)
    ) %>%
    group_by(panel) %>%
    mutate(BoE = r_eng - dplyr::lag(r_eng)) %>%
    ungroup() %>%
    mutate(
      group1 = as.numeric(core == 1 & gold_standard == 1),
      group3 = as.numeric(gold_standard == 0),
      group2 = 1 - group1 - group3
    )

  rvars <- c("international", "domestic", "BoE", "rate", "x", "ln_market")
  df <- add_leads_lags(df, rvars, max_lead = 10, n_lags = 3,
                       panel_var = "panel")
  return(df)
}

#' Run panel LP for Figure 5
#' @param sample_filter optional expression to subset data (e.g. panel != 10)
run_panel_lp_fig5 <- function(df, interact_groups, sample_filter = NULL) {
  # Apply sample filter if provided
  if (!is.null(sample_filter)) {
    df <- df %>% filter(!!sample_filter)
  }

  rvars    <- c("international", "domestic", "BoE", "rate", "x", "ln_market")
  cholesky <- c("BoE", "international", "domestic", "ln_market", "rate", "x")
  lag_vars <- get_lag_vars(rvars, n_lags = 3)

  results <- list()

  for (y in rvars) {
    betas <- ses <- numeric(11)

    for (h in 0:10) {
      dep  <- paste0(y, h)
      main <- c("BoE", lag_vars)

      ints <- c()
      for (g in interact_groups) {
        ints <- c(ints, g, paste0(g, ":", c("BoE", lag_vars)))
      }

      chol <- get_chol_controls(y, h, cholesky)
      rhs  <- c(main, ints, chol, "time_")
      fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + "),
                               "| panel"))

      fit <- tryCatch(feols(fml, data = df, vcov = ~panel),
                      error = function(e) NULL)

      if (!is.null(fit) && "BoE" %in% names(coef(fit))) {
        betas[h + 1] <- coef(fit)["BoE"] * 100
        ses[h + 1]   <- se(fit)["BoE"] * 100
      } else {
        betas[h + 1] <- NA
        ses[h + 1]   <- NA
      }
    }

    if (y == "rate") { betas <- betas / 100; ses <- ses / 100 }

    results[[y]] <- data.frame(
      month = 0:10, beta = betas, se = ses,
      upper = betas + 1.96 * ses,
      lower = betas - 1.96 * ses,
      response = y
    )
  }

  # Normalize BoE impact at h=0
  results[["BoE"]]$beta[1]  <- 1
  results[["BoE"]]$upper[1] <- 1
  results[["BoE"]]$lower[1] <- 1

  # Keep months 0-8
  results <- lapply(results, function(d) filter(d, month <= 8))
  return(results)
}

# ============================================================
# US DATA PREPARATION (Figure 5d)
# ============================================================

prepare_us_fig5 <- function() {
  path <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_US.dta"
  df <- read_dta(path) %>%
    arrange(time_) %>%
    mutate(
      international = log(int_assets),
      treasury      = log(treasury),
      BoE           = r_eng - dplyr::lag(r_eng),
      rate          = us_comu,
      ln_market     = log(nber_index)
    )

  rvars <- c("international", "treasury", "BoE", "rate", "x", "ln_market")
  df$panel <- 1L
  df <- add_leads_lags(df, rvars, max_lead = 9, n_lags = 6,
                       panel_var = "panel")
  df$panel <- NULL
  return(df)
}

#' Run US LP for Figure 5 (Newey-West, 6 lags in control set)
run_us_lp_fig5 <- function(df) {
  rvars    <- c("international", "treasury", "BoE", "rate", "x", "ln_market")
  cholesky <- c("BoE", "international", "ln_market", "treasury", "rate", "x")
  lag_vars <- get_lag_vars(rvars, n_lags = 6)

  results <- list()

  for (y in rvars) {
    betas <- ses <- numeric(10)

    for (h in 0:9) {
      dep  <- paste0(y, h)
      chol <- get_chol_controls(y, h, cholesky)
      rhs  <- c("BoE", chol, lag_vars, "time_")
      fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + ")))

      fit <- tryCatch(lm(fml, data = df), error = function(e) NULL)

      if (!is.null(fit) && "BoE" %in% names(coef(fit))) {
        nw_vcov <- NeweyWest(fit, lag = 2, prewhite = FALSE)
        ct <- coeftest(fit, vcov = nw_vcov)
        betas[h + 1] <- ct["BoE", "Estimate"] * 100
        ses[h + 1]   <- ct["BoE", "Std. Error"] * 100
      } else {
        betas[h + 1] <- NA
        ses[h + 1]   <- NA
      }
    }

    if (y == "rate") { betas <- betas / 100; ses <- ses / 100 }

    results[[y]] <- data.frame(
      month = 0:9, beta = betas, se = ses,
      upper = betas + 1.96 * ses,
      lower = betas - 1.96 * ses,
      response = y
    )
  }

  results[["BoE"]]$beta[1]  <- 1
  results[["BoE"]]$upper[1] <- 1
  results[["BoE"]]$lower[1] <- 1

  results <- lapply(results, function(d) filter(d, month <= 8))
  return(results)
}

# ============================================================
# RUN ALL SUB-PANELS
# ============================================================

# --- Prepare data ---
cat("Preparing panel data...\n")
df_panel <- prepare_panel_fig5()

# --- Sub-panel 1: Core (reference = group1) ---
cat("Estimating Core...\n")
res_core <- run_panel_lp_fig5(df_panel,
                              interact_groups = c("group2", "group3"))

# --- Sub-panel 2: Peripheral (reference = group2) ---
cat("Estimating Peripheral...\n")
res_periph <- run_panel_lp_fig5(df_panel,
                                interact_groups = c("group1", "group3"))

# --- Sub-panel 3: Floating (reference = group3, exclude panel 10) ---
cat("Estimating Floating...\n")
res_float <- run_panel_lp_fig5(df_panel,
                               interact_groups = c("group1", "group2"),
                               sample_filter = expr(panel != 10))

# --- Sub-panel 4: United States ---
cat("Estimating US...\n")
df_us  <- prepare_us_fig5()
res_us <- run_us_lp_fig5(df_us)

# ============================================================
# COMBINED FIGURE 5
# ============================================================

# Extract only the ln_market IRF from each sub-panel
fig5_data <- bind_rows(
  res_core[["ln_market"]]   %>% mutate(panel_label = "Core"),
  res_periph[["ln_market"]] %>% mutate(panel_label = "Peripheral"),
  res_float[["ln_market"]]  %>% mutate(panel_label = "Floating"),
  res_us[["ln_market"]]     %>% mutate(panel_label = "US")
)

# Preserve sub-panel ordering
fig5_data$panel_label <- factor(fig5_data$panel_label,
                                levels = c("Core", "Peripheral",
                                           "Floating", "US"))

fig5 <- ggplot(fig5_data, aes(x = month)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey80") +
  geom_line(aes(y = beta), color = "blue", linewidth = 1) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  facet_wrap(~ panel_label, ncol = 2) +
  labs(
    title = "Response of the market price index",
    x     = "Months",
    y     = "percent"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    strip.background = element_rect(fill = "white", color = NA),
    legend.position  = "none",
    strip.text       = element_text(size = 10, face = "bold")
  )

# Save to file (works in non-interactive Rscript)
out_path <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Replication/figure_5.pdf"
ggsave(out_path, fig5, width = 8, height = 6)
cat("Figure 5 saved to:", out_path, "\n")
