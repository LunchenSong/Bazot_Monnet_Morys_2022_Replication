# ============================================================
# figure_6.R
# Replication of Figure 6 from Monnet
# (Central Banking and the Gold Standard)
# US local projections using the Lennard shock as the impulse
# Translated from the original Stata "Figure 6.do"
# ============================================================

library(haven)
library(dplyr)
library(ggplot2)
library(sandwich)
library(lmtest)

# ============================================================
# HELPER FUNCTIONS
# ============================================================

#' Generate lead and lag variables (single time series)
add_leads_lags_ts <- function(df, vars, max_lead, n_lags = 3L) {
  for (y in vars) {
    for (h in 0:max_lead) {
      col <- paste0(y, h)
      if (h == 0) {
        df[[col]] <- df[[y]]
      } else {
        df[[col]] <- dplyr::lead(df[[y]], n = h)
      }
    }
    for (i in seq_len(n_lags)) {
      col <- paste0(y, "_L", i)
      df[[col]] <- dplyr::lag(df[[y]], n = i)
    }
  }
  return(df)
}

#' Get Cholesky control variable names for response y at horizon h
#' @param max_mapped maximum position index for which lead mappings exist.
#'   In the original Stata code the mapping loop runs j=1/7, so positions
#'   8+ have no mapped leads.  Pass max_mapped=7 to replicate this exactly.
get_chol_controls <- function(y, h, cholesky_order, max_mapped = NULL) {
  pos <- which(cholesky_order == y)
  if (pos <= 1) return(character(0))
  upper <- pos - 1
  if (!is.null(max_mapped)) upper <- min(upper, max_mapped)
  paste0(cholesky_order[1:upper], h)
}

#' Get all lag variable names
get_lag_vars <- function(vars, n_lags = 3L) {
  unlist(lapply(vars, function(y) paste0(y, "_L", seq_len(n_lags))))
}

# ============================================================
# DATA PREPARATION
# ============================================================

prepare_us_fig6 <- function() {
  path <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_US.dta"
  df <- read_dta(path) %>%
    arrange(time_) %>%
    mutate(
      international = log(int_assets),
      cycle         = log(cycle),
      treasury      = log(treasury),
      BoE           = lennard_shock,
      rate          = us_comu
      # p_eng, gold_eng, p_stock_eng, x are used as-is from the dataset
    ) %>%
    # Stata's ln() returns missing for non-positive values;
    # R's log() returns NaN/-Inf instead. Convert to NA to match Stata.
    mutate(across(where(is.numeric), ~ replace(., is.nan(.) | is.infinite(.), NA)))

  rvars <- c("international", "treasury", "BoE", "rate", "x",
             "cycle", "p_eng", "gold_eng", "p_stock_eng")
  df <- add_leads_lags_ts(df, rvars, max_lead = 9, n_lags = 3)
  return(df)
}

# ============================================================
# ESTIMATION: OLS + NEWEY-WEST
# ============================================================

run_us_lp_fig6 <- function(df) {
  rvars <- c("international", "treasury", "BoE", "rate", "x",
             "cycle", "p_eng", "gold_eng", "p_stock_eng")

  # Cholesky ordering (9 positions)
  # cycle(1) p_eng(2) gold_eng(3) p_stock_eng(4) BoE(5)
  # international(6) treasury(7) rate(8) x(9)
  cholesky <- c("cycle", "p_eng", "gold_eng", "p_stock_eng",
                "BoE", "international", "treasury", "rate", "x")

  lag_vars <- get_lag_vars(rvars, n_lags = 3)

  results <- list()

  for (y in rvars) {
    betas <- ses <- numeric(10)

    for (h in 0:9) {
      dep  <- paste0(y, h)

      # Replicate Stata: lead mapping only covers j=1..7,
      # so positions 8-9 (rate, x) only get controls from positions 1-7
      chol <- get_chol_controls(y, h, cholesky, max_mapped = 7)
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

  # Normalize BoE impact at h=0
  results[["BoE"]]$beta[1]  <- 1
  results[["BoE"]]$upper[1] <- 1
  results[["BoE"]]$lower[1] <- 1

  # Keep months 0-8
  results <- lapply(results, function(d) filter(d, month <= 8))
  return(results)
}

# ============================================================
# RUN AND PLOT
# ============================================================

cat("Preparing US data (Lennard shock)...\n")
df_us <- prepare_us_fig6()

cat("Estimating Figure 6...\n")
res <- run_us_lp_fig6(df_us)

# Plot the 4 IRFs shown in the paper: international, treasury, rate, x
plot_vars <- c("international", "treasury", "rate", "x")
plot_data <- bind_rows(res[plot_vars])
plot_data$label <- factor(
  paste0("BoE -> ", plot_data$response),
  levels = paste0("BoE -> ", plot_vars)
)

fig6 <- ggplot(plot_data, aes(x = month)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "grey80") +
  geom_line(aes(y = beta), color = "blue", linewidth = 1) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  facet_wrap(~ label, scales = "free_y", ncol = 2) +
  labs(title = "United States", x = "Months", y = "percent") +
  theme_minimal() +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    plot.background  = element_rect(fill = "white", color = NA),
    strip.background = element_rect(fill = "white", color = NA),
    legend.position  = "none",
    strip.text       = element_text(size = 10, face = "bold")
  )

# Save to file
out_path <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Replication/figure_6.pdf"
ggsave(out_path, fig6, width = 8, height = 6)
cat("Figure 6 saved to:", out_path, "\n")
