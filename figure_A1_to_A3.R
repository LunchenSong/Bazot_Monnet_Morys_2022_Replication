# ============================================================
# figure_A1_to_A3.R
# Replication of Figures A1a, A1b, A1c, A2, A3 from Monnet
# (Central Banking and the Gold Standard)
# Decomposition: separates metallic reserves ("gold") from
# foreign assets ("international") instead of combining them.
# Translated from the original Stata "Figure A1 to A3.do"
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
add_leads_lags <- function(df, vars, max_lead, n_lags = 3L,
                           panel_var = "panel") {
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

#' Cholesky controls: h-step-ahead values of vars ordered before y
get_chol_controls <- function(y, h, cholesky_order) {
  pos <- which(cholesky_order == y)
  if (pos <= 1) return(character(0))
  paste0(cholesky_order[1:(pos - 1)], h)
}

#' All lag variable names
get_lag_vars <- function(vars, n_lags = 3L) {
  unlist(lapply(vars, function(y) paste0(y, "_L", seq_len(n_lags))))
}

#' Plot IRFs as a faceted plot
plot_irfs <- function(results, plot_vars, title_text, ncol = 3) {
  plot_data <- bind_rows(results[plot_vars])
  plot_data$label <- factor(
    paste0("BoE -> ", plot_data$response),
    levels = paste0("BoE -> ", plot_vars)
  )
  ggplot(plot_data, aes(x = month)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey80") +
    geom_line(aes(y = beta), color = "blue", linewidth = 1) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
    facet_wrap(~ label, scales = "free_y", ncol = ncol) +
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
# DATA PREPARATION
# Key difference from Figures 1-4:
#   international = log(foreign_portfolio + foreign_funds)
#   gold          = log(metalic_reserves)            [new]
# Instead of the combined:
#   international = log(metalic_reserves + foreign_portfolio + foreign_funds)
# ============================================================

prepare_panel_A <- function() {
  path <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_panel.dta"
  df <- read_dta(path) %>%
    arrange(panel, time_) %>%
    mutate(core = ifelse(panel == 1, 1, core)) %>%
    mutate(
      int_assets    = foreign_portfolio + foreign_funds,
      credit        = advances + domestic_portfolio,
      gold          = log(metalic_reserves),
      international = log(int_assets),
      domestic      = log(credit),
      rate          = discount_rate
    ) %>%
    group_by(panel) %>%
    mutate(BoE = r_eng - dplyr::lag(r_eng)) %>%
    ungroup() %>%
    # Replace NaN/Inf from log() with NA (matches Stata ln() behaviour)
    mutate(across(where(is.numeric),
                  ~ replace(., is.nan(.) | is.infinite(.), NA))) %>%
    mutate(
      group1 = as.numeric(core == 1 & gold_standard == 1),
      group3 = as.numeric(gold_standard == 0),
      group2 = 1 - group1 - group3
    )

  rvars <- c("international", "gold", "domestic", "BoE", "rate", "x")
  df <- add_leads_lags(df, rvars, max_lead = 10, n_lags = 3,
                       panel_var = "panel")
  return(df)
}

# ============================================================
# A1a-c: SINGLE-COUNTRY TIME-SERIES LP (NEWEY-WEST)
# ============================================================

run_country_lp <- function(df, panel_id) {
  df_sub <- df %>% filter(panel == panel_id)

  rvars    <- c("international", "gold", "domestic", "BoE", "rate", "x")
  cholesky <- c("BoE", "gold", "international", "domestic", "rate", "x")
  lag_vars <- get_lag_vars(rvars, n_lags = 3)

  results <- list()

  for (y in rvars) {
    betas <- ses <- numeric(11)

    for (h in 0:10) {
      dep  <- paste0(y, h)
      chol <- get_chol_controls(y, h, cholesky)
      rhs  <- c("BoE", lag_vars, chol, "time_")
      fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + ")))

      fit <- tryCatch(lm(fml, data = df_sub), error = function(e) NULL)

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
      month = 0:10, beta = betas, se = ses,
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
# A2, A3: PANEL LP WITH FIXED EFFECTS
# ============================================================

run_panel_lp_A <- function(df, interact_groups) {
  rvars    <- c("international", "gold", "domestic", "BoE", "rate", "x")
  cholesky <- c("BoE", "gold", "international", "domestic", "rate", "x")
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

  results[["BoE"]]$beta[1]  <- 1
  results[["BoE"]]$upper[1] <- 1
  results[["BoE"]]$lower[1] <- 1
  results <- lapply(results, function(d) filter(d, month <= 8))
  return(results)
}

# ============================================================
# RUN ALL FIGURES
# ============================================================

plot_vars <- c("international", "gold", "domestic", "rate", "x")
out_dir   <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Replication"

cat("Preparing panel data...\n")
df <- prepare_panel_A()

# --- Figure A1a: Belgium (panel == 2) ---
cat("Estimating Figure A1a (Belgium)...\n")
res_a1a <- run_country_lp(df, panel_id = 2)
fig_a1a <- plot_irfs(res_a1a, plot_vars, "Belgium")
ggsave(file.path(out_dir, "figure_A1a.pdf"), fig_a1a, width = 10, height = 6)

# --- Figure A1b: Austria (panel == 1) ---
cat("Estimating Figure A1b (Austria)...\n")
res_a1b <- run_country_lp(df, panel_id = 1)
fig_a1b <- plot_irfs(res_a1b, plot_vars, "Austria")
ggsave(file.path(out_dir, "figure_A1b.pdf"), fig_a1b, width = 10, height = 6)

# --- Figure A1c: Netherlands (panel == 5) ---
cat("Estimating Figure A1c (Netherlands)...\n")
res_a1c <- run_country_lp(df, panel_id = 5)
fig_a1c <- plot_irfs(res_a1c, plot_vars, "Netherlands")
ggsave(file.path(out_dir, "figure_A1c.pdf"), fig_a1c, width = 10, height = 6)

# --- Figure A2: Peripheral countries on the gold standard ---
# Reference = group2, interactions with group1 & group3
cat("Estimating Figure A2 (Peripheral GS)...\n")
res_a2 <- run_panel_lp_A(df, interact_groups = c("group1", "group3"))
fig_a2 <- plot_irfs(res_a2, plot_vars,
                    "Peripheral countries on the gold standard")
ggsave(file.path(out_dir, "figure_A2.pdf"), fig_a2, width = 10, height = 6)

# --- Figure A3: Countries on a floating exchange rate ---
# Reference = group3, interactions with group1 & group2
cat("Estimating Figure A3 (Floating)...\n")
res_a3 <- run_panel_lp_A(df, interact_groups = c("group1", "group2"))
fig_a3 <- plot_irfs(res_a3, plot_vars,
                    "Countries on a floating exchange rate")
ggsave(file.path(out_dir, "figure_A3.pdf"), fig_a3, width = 10, height = 6)

cat("All figures saved to:", out_dir, "\n")
