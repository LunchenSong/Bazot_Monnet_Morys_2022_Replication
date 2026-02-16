# ============================================================
# figure_1_to_4.R
# Replication of Figures 1-4 from Monnet
# (Central Banking and the Gold Standard)
# Translated from the original Stata .do file
# ============================================================

# Install if needed:
# install.packages(c("haven", "dplyr", "ggplot2", "fixest", "sandwich", "lmtest"))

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
#' Leads: var0 (=var), var1, ..., var{max_lead}
#' Lags:  var_L1, var_L2, var_L3
add_leads_lags <- function(df, vars, max_lead, panel_var = "panel") {
  for (y in vars) {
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
    for (i in 1:3) {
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
#' Returns h-period-ahead values of all variables ordered before y
get_chol_controls <- function(y, h, cholesky_order) {
  pos <- which(cholesky_order == y)
  if (pos <= 1) return(character(0))
  paste0(cholesky_order[1:(pos - 1)], h)
}

#' Get all lag variable names (lags 1-3 of each variable)
get_lag_vars <- function(vars) {
  unlist(lapply(vars, function(y) paste0(y, "_L", 1:3)))
}

#' Plot IRFs as a 2x2 faceted plot
plot_irfs <- function(results, plot_vars, title_text) {
  plot_data <- bind_rows(results[plot_vars])
  plot_data$label <- factor(
    paste0("BoE -> ", plot_data$response),
    levels = paste0("BoE -> ", plot_vars)
  )

  ggplot(plot_data, aes(x = month)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey80") +
    geom_line(aes(y = beta), color = "blue", linewidth = 1) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    facet_wrap(~ label, scales = "free_y", ncol = 2) +
    labs(title = title_text, x = "Months", y = "percent") +
    theme_minimal() +
    theme(
      panel.background = element_rect(fill = "white", color = NA),
      plot.background  = element_rect(fill = "white", color = NA),
      strip.background = element_rect(fill = "white", color = NA),
      legend.position  = "none",
      strip.text       = element_text(size = 10, face = "bold")
    )
}

# ============================================================
# FIGURES 1-3: PANEL LOCAL PROJECTIONS
# ============================================================

prepare_panel <- function() {
  path <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_panel.dta"
  df <- read_dta(path) %>%
    arrange(panel, time_) %>%
    # Fix core for panel 1 (England)
    mutate(core = ifelse(panel == 1, 1, core)) %>%
    # Construct derived variables
    mutate(
      int_assets    = metalic_reserves + foreign_portfolio + foreign_funds,
      credit        = advances + domestic_portfolio,
      international = log(int_assets),
      domestic      = log(credit),
      rate          = discount_rate
    ) %>%
    # BoE = first difference of r_eng (within panel)
    group_by(panel) %>%
    mutate(BoE = r_eng - dplyr::lag(r_eng)) %>%
    ungroup() %>%
    # Define three country groups
    mutate(
      group1 = as.numeric(core == 1 & gold_standard == 1),
      group3 = as.numeric(gold_standard == 0),
      group2 = 1 - group1 - group3
    )

  rvars <- c("international", "domestic", "BoE", "rate", "x")
  df <- add_leads_lags(df, rvars, max_lead = 10, panel_var = "panel")
  return(df)
}

#' Run panel local projections for Figures 1-3
#' interact_groups: the two group dummies included as interactions
#'   (the omitted group is the reference whose IRF we estimate)
run_panel_lp <- function(df, interact_groups) {
  rvars    <- c("international", "domestic", "BoE", "rate", "x")
  cholesky <- c("BoE", "international", "domestic", "rate", "x")
  lag_vars <- get_lag_vars(rvars)

  results <- list()

  for (y in rvars) {
    betas <- ses <- numeric(11)

    for (h in 0:10) {
      dep <- paste0(y, h)

      # Main effects: BoE shock + all lags (lags 1-3 of all 5 variables)
      main <- c("BoE", lag_vars)

      # Group interaction terms: group main effect + group:BoE + group:lags
      ints <- c()
      for (g in interact_groups) {
        ints <- c(ints, g, paste0(g, ":", c("BoE", lag_vars)))
      }

      # Cholesky controls: h-step-ahead values of variables ordered before y
      chol <- get_chol_controls(y, h, cholesky)

      # Full RHS + panel FE
      rhs <- c(main, ints, chol, "time_")
      fml <- as.formula(paste(dep, "~", paste(rhs, collapse = " + "), "| panel"))

      # Estimate with cluster-robust SE (matches Stata xtreg, fe rob)
      fit <- tryCatch(
        feols(fml, data = df, vcov = ~panel),
        error = function(e) NULL
      )

      if (!is.null(fit) && "BoE" %in% names(coef(fit))) {
        betas[h + 1] <- coef(fit)["BoE"] * 100
        ses[h + 1]   <- se(fit)["BoE"] * 100
      } else {
        betas[h + 1] <- NA
        ses[h + 1]   <- NA
      }
    }

    # Rate is in levels (not log), undo the *100 scaling
    if (y == "rate") {
      betas <- betas / 100
      ses   <- ses / 100
    }

    results[[y]] <- data.frame(
      month    = 0:10,
      beta     = betas,
      se       = ses,
      upper    = betas + 1.96 * ses,
      lower    = betas - 1.96 * ses,
      response = y
    )
  }

  # Normalize BoE impact at h=0 to 1 (unit shock)
  results[["BoE"]]$beta[1]  <- 1
  results[["BoE"]]$upper[1] <- 1
  results[["BoE"]]$lower[1] <- 1

  # Keep months 0-8 for plotting (matching Stata: Months = _n-1 if _n<10)
  results <- lapply(results, function(d) filter(d, month <= 8))
  return(results)
}

# ============================================================
# FIGURE 4: US LOCAL PROJECTIONS (NEWEY-WEST)
# ============================================================

prepare_us <- function() {
  path <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_US.dta"
  df <- read_dta(path) %>%
    arrange(time_) %>%
    mutate(
      international = log(int_assets),
      treasury      = log(treasury),
      BoE           = r_eng - dplyr::lag(r_eng),
      rate          = us_comu
    )

  rvars <- c("international", "treasury", "BoE", "rate", "x")
  # Use a dummy panel variable for lead/lag generation
  df$panel <- 1L
  df <- add_leads_lags(df, rvars, max_lead = 9, panel_var = "panel")
  df$panel <- NULL
  return(df)
}

#' Run US local projections with Newey-West SE
run_us_lp <- function(df) {
  rvars    <- c("international", "treasury", "BoE", "rate", "x")
  cholesky <- c("BoE", "international", "treasury", "rate", "x")
  lag_vars <- get_lag_vars(rvars)

  results <- list()

  for (y in rvars) {
    betas <- ses <- numeric(10)

    for (h in 0:9) {
      dep <- paste0(y, h)

      # RHS: BoE + Cholesky controls + all lags + time trend
      chol <- get_chol_controls(y, h, cholesky)
      rhs  <- c("BoE", chol, lag_vars, "time_")
      fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + ")))

      fit <- tryCatch(lm(fml, data = df), error = function(e) NULL)

      if (!is.null(fit) && "BoE" %in% names(coef(fit))) {
        # Newey-West HAC SE with 2 lags (matching Stata: newey ..., lag(2))
        nw_vcov <- NeweyWest(fit, lag = 2, prewhite = FALSE)
        ct <- coeftest(fit, vcov = nw_vcov)
        betas[h + 1] <- ct["BoE", "Estimate"] * 100
        ses[h + 1]   <- ct["BoE", "Std. Error"] * 100
      } else {
        betas[h + 1] <- NA
        ses[h + 1]   <- NA
      }
    }

    if (y == "rate") {
      betas <- betas / 100
      ses   <- ses / 100
    }

    results[[y]] <- data.frame(
      month    = 0:9,
      beta     = betas,
      se       = ses,
      upper    = betas + 1.96 * ses,
      lower    = betas - 1.96 * ses,
      response = y
    )
  }

  # Normalize BoE impact at h=0 to 1
  results[["BoE"]]$beta[1]  <- 1
  results[["BoE"]]$upper[1] <- 1
  results[["BoE"]]$lower[1] <- 1

  results <- lapply(results, function(d) filter(d, month <= 8))
  return(results)
}

# ============================================================
# RUN ALL FIGURES
# ============================================================

# --- Prepare panel data (used by Figures 1-3) ---
cat("Preparing panel data...\n")
df_panel <- prepare_panel()

# --- Figure 1: Core countries on the gold standard ---
# Reference group = group1 (core & gold standard)
# Interactions with group2 (peripheral gold standard) and group3 (floating)
out_dir <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Replication"

cat("Estimating Figure 1...\n")
res1 <- run_panel_lp(df_panel, interact_groups = c("group2", "group3"))
ggsave(file.path(out_dir, "figure_1.pdf"),
       plot_irfs(res1, c("international", "domestic", "rate", "x"),
                 "Core countries on the gold standard"),
       width = 8, height = 6)

# --- Figure 2: Peripheral countries on the gold standard ---
# Reference group = group2 (peripheral & gold standard)
# Interactions with group1 (core gold standard) and group3 (floating)
cat("Estimating Figure 2...\n")
res2 <- run_panel_lp(df_panel, interact_groups = c("group1", "group3"))
ggsave(file.path(out_dir, "figure_2.pdf"),
       plot_irfs(res2, c("international", "domestic", "rate", "x"),
                 "Peripheral countries on the gold standard"),
       width = 8, height = 6)

# --- Figure 3: Countries on a floating exchange rate ---
# Reference group = group3 (floating exchange rate)
# Interactions with group1 (core gold standard) and group2 (peripheral gold standard)
cat("Estimating Figure 3...\n")
res3 <- run_panel_lp(df_panel, interact_groups = c("group1", "group2"))
ggsave(file.path(out_dir, "figure_3.pdf"),
       plot_irfs(res3, c("international", "domestic", "rate", "x"),
                 "Countries on a floating exchange rate"),
       width = 8, height = 6)

# --- Figure 4: United States ---
# Time-series LP with OLS + Newey-West SE (lag = 2)
cat("Estimating Figure 4...\n")
df_us <- prepare_us()
res4  <- run_us_lp(df_us)
ggsave(file.path(out_dir, "figure_4.pdf"),
       plot_irfs(res4, c("international", "treasury", "rate", "x"),
                 "United States"),
       width = 8, height = 6)

cat("Figures 1-4 saved.\n")
