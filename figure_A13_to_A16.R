# ============================================================
# figure_A13_to_A16.R — Replication of Figures A13-A16
# Like Figures 1-4 but with month fixed effects (i.month)
# instead of a linear time trend (time_)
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

plot_irfs <- function(results, plot_vars, title_text) {
  pd <- bind_rows(results[plot_vars])
  pd$label <- factor(paste0("BoE -> ", pd$response), levels = paste0("BoE -> ", plot_vars))
  ggplot(pd, aes(x = month)) +
    geom_ribbon(aes(ymin=lower, ymax=upper), fill="grey80") +
    geom_line(aes(y=beta), color="blue", linewidth=1) +
    geom_hline(yintercept=0, linewidth=0.5) +
    facet_wrap(~label, scales="free_y", ncol=2) +
    labs(title=title_text, x="Months", y="percent") +
    theme_minimal() + theme(panel.background=element_rect(fill="white",color=NA),
      plot.background=element_rect(fill="white",color=NA),
      strip.background=element_rect(fill="white",color=NA),
      legend.position="none", strip.text=element_text(size=10,face="bold"))
}

# ============================================================
# Panel data (A13-A15)
# Key change: month FE (factor(month)) instead of time_
# In fixest: | panel + month  (two-way FE)
# ============================================================
cat("Preparing panel data...\n")
df <- read_dta("D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_panel.dta") %>%
  arrange(panel, time_) %>%
  mutate(core = ifelse(panel == 1, 1, core),
         int_assets = metalic_reserves + foreign_portfolio + foreign_funds,
         credit = advances + domestic_portfolio,
         international = log(int_assets), domestic = log(credit),
         rate = discount_rate,
         month_fe = as.factor(month)) %>%
  group_by(panel) %>% mutate(BoE = r_eng - dplyr::lag(r_eng)) %>% ungroup() %>%
  mutate(group1 = as.numeric(core == 1 & gold_standard == 1),
         group3 = as.numeric(gold_standard == 0),
         group2 = 1 - group1 - group3)

rvars_p    <- c("international", "domestic", "BoE", "rate", "x")
cholesky_p <- c("BoE", "international", "domestic", "rate", "x")
df <- add_leads_lags(df, rvars_p, max_lead = 10, panel_var = "panel")
lag_vars_p <- get_lags(rvars_p)

run_panel_lp_month <- function(df, interact_groups) {
  results <- list()
  for (y in rvars_p) {
    betas <- ses <- numeric(11)
    for (h in 0:10) {
      dep  <- paste0(y, h)
      main <- c("BoE", lag_vars_p)
      ints <- c(); for (g in interact_groups) ints <- c(ints, g, paste0(g, ":", c("BoE", lag_vars_p)))
      chol <- get_chol(y, h, cholesky_p)
      rhs  <- c(main, ints, chol)
      # Use panel + month_fe as two-way FE (i.month in Stata)
      fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + "), "| panel + month_fe"))
      fit  <- tryCatch(feols(fml, data = df, vcov = ~panel), error = function(e) NULL)
      if (!is.null(fit) && "BoE" %in% names(coef(fit))) {
        betas[h+1] <- coef(fit)["BoE"] * 100; ses[h+1] <- se(fit)["BoE"] * 100
      } else { betas[h+1] <- NA; ses[h+1] <- NA }
    }
    if (y == "rate") { betas <- betas/100; ses <- ses/100 }
    results[[y]] <- data.frame(month=0:10, beta=betas, se=ses,
                               upper=betas+1.96*ses, lower=betas-1.96*ses, response=y)
  }
  results[["BoE"]]$beta[1] <- 1; results[["BoE"]]$upper[1] <- 1; results[["BoE"]]$lower[1] <- 1
  results <- lapply(results, function(d) filter(d, month <= 8))
  return(results)
}

plot_vars_p <- c("international", "domestic", "rate", "x")
out_dir <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Replication"

# A13: Core (ref = group1)
cat("Estimating A13 (Core, month FE)...\n")
res13 <- run_panel_lp_month(df, c("group2", "group3"))
ggsave(file.path(out_dir, "figure_A13.pdf"),
       plot_irfs(res13, plot_vars_p, "Core countries on the gold standard"),
       width=8, height=6)

# A14: Peripheral (ref = group2)
cat("Estimating A14 (Peripheral, month FE)...\n")
res14 <- run_panel_lp_month(df, c("group1", "group3"))
ggsave(file.path(out_dir, "figure_A14.pdf"),
       plot_irfs(res14, plot_vars_p, "Peripheral countries on the gold standard"),
       width=8, height=6)

# A15: Floating (ref = group3)
cat("Estimating A15 (Floating, month FE)...\n")
res15 <- run_panel_lp_month(df, c("group1", "group2"))
ggsave(file.path(out_dir, "figure_A15.pdf"),
       plot_irfs(res15, plot_vars_p, "Countries on a floating exchange rate"),
       width=8, height=6)

# ============================================================
# A16: US with month FE (Newey-West)
# Uses i.month instead of time_ in the regression
# ============================================================
cat("Estimating A16 (US, month FE)...\n")
df_us <- read_dta("D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_US.dta") %>%
  arrange(time_) %>%
  mutate(international = log(int_assets), treasury = log(treasury),
         BoE = r_eng - dplyr::lag(r_eng), rate = us_comu,
         month_fe = as.factor(month))

rvars_us    <- c("international", "treasury", "BoE", "rate", "x")
cholesky_us <- c("BoE", "international", "treasury", "rate", "x")
df_us <- add_leads_lags_ts(df_us, rvars_us, max_lead = 9)
lag_vars_us <- get_lags(rvars_us)

# Get month dummy variable names for the formula
month_levels <- levels(df_us$month_fe)
# Create dummies manually for lm() compatibility
for (m in month_levels[-1]) {
  df_us[[paste0("m_", m)]] <- as.numeric(df_us$month_fe == m)
}
month_dummies <- paste0("m_", month_levels[-1])

results_us <- list()
for (y in rvars_us) {
  betas <- ses <- numeric(10)
  for (h in 0:9) {
    dep  <- paste0(y, h)
    chol <- get_chol(y, h, cholesky_us)
    rhs  <- c("BoE", chol, lag_vars_us, month_dummies)
    fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + ")))
    fit  <- tryCatch(lm(fml, data = df_us), error = function(e) NULL)
    if (!is.null(fit) && "BoE" %in% names(coef(fit))) {
      ct <- coeftest(fit, vcov = NeweyWest(fit, lag = 2, prewhite = FALSE))
      betas[h+1] <- ct["BoE","Estimate"] * 100; ses[h+1] <- ct["BoE","Std. Error"] * 100
    } else { betas[h+1] <- NA; ses[h+1] <- NA }
  }
  if (y == "rate") { betas <- betas/100; ses <- ses/100 }
  results_us[[y]] <- data.frame(month=0:9, beta=betas, se=ses,
                                upper=betas+1.96*ses, lower=betas-1.96*ses, response=y)
}
results_us[["BoE"]]$beta[1] <- 1; results_us[["BoE"]]$upper[1] <- 1; results_us[["BoE"]]$lower[1] <- 1
results_us <- lapply(results_us, function(d) filter(d, month <= 8))

plot_vars_us <- c("international", "treasury", "rate", "x")
ggsave(file.path(out_dir, "figure_A16.pdf"),
       plot_irfs(results_us, plot_vars_us, "United States"),
       width=8, height=6)

cat("Figures A13-A16 saved.\n")
