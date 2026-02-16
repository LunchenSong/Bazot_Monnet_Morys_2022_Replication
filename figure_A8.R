# ============================================================
# figure_A8.R — Replication of Figure A8 from Monnet
# Comparison of rate responses: market rate vs discount rate
# (core panel) vs US open market rate. Final plot overlays
# three rate IRF lines on a single axis.
# ============================================================
library(haven); library(dplyr); library(ggplot2)
library(fixest); library(sandwich); library(lmtest)

# ---- Helpers ----
add_leads_lags <- function(df, vars, max_lead, n_lags = 3L, panel_var = "panel") {
  for (y in vars) {
    for (h in 0:max_lead) {
      col <- paste0(y, h)
      if (h == 0) { df[[col]] <- df[[y]]
      } else {
        df <- df %>% group_by(across(all_of(panel_var))) %>%
          mutate(!!col := dplyr::lead(!!sym(y), n = h)) %>% ungroup()
      }
    }
    for (i in seq_len(n_lags)) {
      df <- df %>% group_by(across(all_of(panel_var))) %>%
        mutate(!!paste0(y,"_L",i) := dplyr::lag(!!sym(y), n = i)) %>% ungroup()
    }
  }
  return(df)
}
add_leads_lags_ts <- function(df, vars, max_lead, n_lags = 3L) {
  for (y in vars) {
    for (h in 0:max_lead) {
      col <- paste0(y, h)
      df[[col]] <- if (h == 0) df[[y]] else dplyr::lead(df[[y]], n = h)
    }
    for (i in seq_len(n_lags)) df[[paste0(y, "_L", i)]] <- dplyr::lag(df[[y]], n = i)
  }
  return(df)
}
get_chol <- function(y, h, cho) {
  pos <- which(cho == y); if (pos <= 1) character(0) else paste0(cho[1:(pos-1)], h)
}
get_lags <- function(vars, n = 3L) unlist(lapply(vars, function(y) paste0(y, "_L", 1:n)))

# ============================================================
# Part 1: Market rate response (panel FE, core reference)
# Adds market_rate to the model
# ============================================================
cat("Part 1: Market rate response...\n")
df1 <- read_dta("D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_panel.dta") %>%
  arrange(panel, time_) %>%
  mutate(core = ifelse(panel == 1, 1, core),
         int_assets = metalic_reserves + foreign_portfolio + foreign_funds,
         credit = advances + domestic_portfolio,
         international = log(int_assets), domestic = log(credit),
         rate = discount_rate, market = market_rate) %>%
  group_by(panel) %>% mutate(BoE = r_eng - dplyr::lag(r_eng)) %>% ungroup() %>%
  mutate(group1 = as.numeric(core == 1 & gold_standard == 1),
         group3 = as.numeric(gold_standard == 0),
         group2 = 1 - group1 - group3)

rvars1    <- c("international", "domestic", "BoE", "market", "rate", "x")
cholesky1 <- c("BoE", "international", "domestic", "market", "rate", "x")
df1 <- add_leads_lags(df1, rvars1, max_lead = 10, panel_var = "panel")
lags1 <- get_lags(rvars1)

# Run panel LP for market rate coefficient (core = group1 reference)
market_betas <- numeric(11)
for (h in 0:10) {
  dep  <- paste0("market", h)
  main <- c("BoE", lags1)
  ints <- c(); for (g in c("group2", "group3")) ints <- c(ints, g, paste0(g, ":", c("BoE", lags1)))
  chol <- get_chol("market", h, cholesky1)
  rhs  <- c(main, ints, chol, "time_")
  fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + "), "| panel"))
  fit  <- tryCatch(feols(fml, data = df1, vcov = ~panel), error = function(e) NULL)
  if (!is.null(fit) && "BoE" %in% names(coef(fit)))
    market_betas[h+1] <- coef(fit)["BoE"]  # already in levels, /100 later not needed
  else market_betas[h+1] <- NA
}

# ============================================================
# Part 2: Core country discount rate response (panel FE)
# Standard Figure 1 specification
# ============================================================
cat("Part 2: Core discount rate response...\n")
df2 <- read_dta("D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_panel.dta") %>%
  arrange(panel, time_) %>%
  mutate(core = ifelse(panel == 1, 1, core),
         int_assets = metalic_reserves + foreign_portfolio + foreign_funds,
         credit = advances + domestic_portfolio,
         international = log(int_assets), domestic = log(credit),
         rate = discount_rate) %>%
  group_by(panel) %>% mutate(BoE = r_eng - dplyr::lag(r_eng)) %>% ungroup() %>%
  mutate(group1 = as.numeric(core == 1 & gold_standard == 1),
         group3 = as.numeric(gold_standard == 0),
         group2 = 1 - group1 - group3)

rvars2    <- c("international", "domestic", "BoE", "rate", "x")
cholesky2 <- c("BoE", "international", "domestic", "rate", "x")
df2 <- add_leads_lags(df2, rvars2, max_lead = 10, panel_var = "panel")
lags2 <- get_lags(rvars2)

rate_betas <- numeric(11)
for (h in 0:10) {
  dep  <- paste0("rate", h)
  main <- c("BoE", lags2)
  ints <- c(); for (g in c("group2", "group3")) ints <- c(ints, g, paste0(g, ":", c("BoE", lags2)))
  chol <- get_chol("rate", h, cholesky2)
  rhs  <- c(main, ints, chol, "time_")
  fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + "), "| panel"))
  fit  <- tryCatch(feols(fml, data = df2, vcov = ~panel), error = function(e) NULL)
  if (!is.null(fit) && "BoE" %in% names(coef(fit)))
    rate_betas[h+1] <- coef(fit)["BoE"]  # rate is in levels, keep as is
  else rate_betas[h+1] <- NA
}

# ============================================================
# Part 3: US rate response (Newey-West)
# Standard Figure 4 specification
# ============================================================
cat("Part 3: US rate response...\n")
df3 <- read_dta("D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_US.dta") %>%
  arrange(time_) %>%
  mutate(international = log(int_assets), treasury = log(treasury),
         BoE = r_eng - dplyr::lag(r_eng), rate = us_comu)

rvars3    <- c("international", "treasury", "BoE", "rate", "x")
cholesky3 <- c("BoE", "international", "treasury", "rate", "x")
df3 <- add_leads_lags_ts(df3, rvars3, max_lead = 9)
lags3 <- get_lags(rvars3)

us_rate_betas <- numeric(10)
for (h in 0:9) {
  dep  <- paste0("rate", h)
  chol <- get_chol("rate", h, cholesky3)
  rhs  <- c("BoE", chol, lags3, "time_")
  fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + ")))
  fit  <- tryCatch(lm(fml, data = df3), error = function(e) NULL)
  if (!is.null(fit) && "BoE" %in% names(coef(fit))) {
    ct <- coeftest(fit, vcov = NeweyWest(fit, lag = 2, prewhite = FALSE))
    us_rate_betas[h+1] <- ct["BoE", "Estimate"]  # keep in levels
  } else us_rate_betas[h+1] <- NA
}

# ============================================================
# Combined plot: three rate series on same axes
# ============================================================
cat("Plotting...\n")
plot_df <- bind_rows(
  data.frame(month = 0:8, beta = market_betas[1:9],
             series = "Open market rate"),
  data.frame(month = 0:8, beta = rate_betas[1:9],
             series = "Central bank discount rate"),
  data.frame(month = 0:8, beta = us_rate_betas[1:9],
             series = "US open market rate")
)
plot_df$series <- factor(plot_df$series,
  levels = c("Open market rate", "Central bank discount rate", "US open market rate"))

fig <- ggplot(plot_df, aes(x = month, y = beta, color = series, linetype = series)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  scale_color_manual(values = c("blue", "red", "darkgreen")) +
  labs(title = "Rate responses to BoE shock",
       x = "Months", y = "", color = "", linetype = "") +
  theme_minimal() +
  theme(panel.background = element_rect(fill = "white", color = NA),
        plot.background  = element_rect(fill = "white", color = NA),
        legend.position  = "bottom")

out <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Replication/figure_A8.pdf"
ggsave(out, fig, width = 8, height = 5); cat("Figure A8 saved to:", out, "\n")
