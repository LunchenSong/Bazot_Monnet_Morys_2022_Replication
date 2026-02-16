# ============================================================
# figure_A7.R — Replication of Figure A7 from Monnet
# US LP with IV: BoE instrumented by green_iv
# 2SLS with HAC SE (bandwidth 2), original rate
# ============================================================
library(haven); library(dplyr); library(ggplot2)
library(AER); library(sandwich); library(lmtest)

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
get_chol_controls <- function(y, h, cho, max_mapped = NULL) {
  pos <- which(cho == y); if (pos <= 1) return(character(0))
  upper <- pos - 1; if (!is.null(max_mapped)) upper <- min(upper, max_mapped)
  paste0(cho[1:upper], h)
}
get_lag_vars <- function(vars, n_lags = 3L) unlist(lapply(vars, function(y) paste0(y, "_L", 1:n_lags)))

# --- Data ---
df <- read_dta("D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_US.dta") %>%
  arrange(time_) %>%
  mutate(international = log(int_assets),
         cycle = log(cycle),
         treasury = log(treasury),
         BoE = r_eng - dplyr::lag(r_eng)) %>%
  mutate(across(where(is.numeric), ~ replace(., is.nan(.) | is.infinite(.), NA)))
  # rate remains as-is (original Stata rate, NOT us_comu)

rvars    <- c("international", "treasury", "BoE", "rate", "x",
              "cycle", "p_eng", "gold_eng", "p_stock_eng")
cholesky <- c("cycle", "p_eng", "gold_eng", "p_stock_eng",
              "BoE", "international", "treasury", "rate", "x")
df <- add_leads_lags_ts(df, rvars, max_lead = 9)
lag_vars <- get_lag_vars(rvars)

# --- Estimation: 2SLS (BoE instrumented by green_iv), HAC SE ---
results <- list()
for (y in rvars) {
  betas <- ses <- numeric(10)
  for (h in 0:9) {
    dep  <- paste0(y, h)
    chol <- get_chol_controls(y, h, cholesky, max_mapped = 7)
    exog <- c(chol, lag_vars, "time_")

    # ivreg formula: dep ~ BoE + exog | green_iv + exog
    fml_str <- paste(dep, "~ BoE +", paste(exog, collapse = " + "),
                     "| green_iv +", paste(exog, collapse = " + "))
    fit <- tryCatch(ivreg(as.formula(fml_str), data = df), error = function(e) NULL)

    if (!is.null(fit) && "BoE" %in% names(coef(fit))) {
      ct <- coeftest(fit, vcov = NeweyWest(fit, lag = 2, prewhite = FALSE))
      betas[h+1] <- ct["BoE","Estimate"] * 100; ses[h+1] <- ct["BoE","Std. Error"] * 100
    } else { betas[h+1] <- NA; ses[h+1] <- NA }
  }
  if (y == "rate") { betas <- betas/100; ses <- ses/100 }
  results[[y]] <- data.frame(month=0:9, beta=betas, se=ses,
                             upper=betas+1.96*ses, lower=betas-1.96*ses, response=y)
}
results[["BoE"]]$beta[1] <- 1; results[["BoE"]]$upper[1] <- 1; results[["BoE"]]$lower[1] <- 1
results <- lapply(results, function(d) filter(d, month <= 8))

# --- Plot ---
plot_vars <- c("international", "treasury", "rate", "x")
pd <- bind_rows(results[plot_vars])
pd$label <- factor(paste0("BoE -> ", pd$response), levels = paste0("BoE -> ", plot_vars))

fig <- ggplot(pd, aes(x = month)) +
  geom_ribbon(aes(ymin=lower, ymax=upper), fill="grey80") +
  geom_line(aes(y=beta), color="blue", linewidth=1) +
  geom_hline(yintercept=0, linewidth=0.5) +
  facet_wrap(~label, scales="free_y", ncol=2) +
  labs(title="United States", x="Months", y="percent") +
  theme_minimal() + theme(panel.background=element_rect(fill="white",color=NA),
    plot.background=element_rect(fill="white",color=NA),
    strip.background=element_rect(fill="white",color=NA),
    legend.position="none", strip.text=element_text(size=10,face="bold"))

out <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Replication/figure_A7.pdf"
ggsave(out, fig, width=8, height=6); cat("Figure A7 saved to:", out, "\n")
