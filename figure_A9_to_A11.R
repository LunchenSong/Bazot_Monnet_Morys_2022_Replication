# ============================================================
# figure_A9_to_A11.R — Replication of Figures A9, A10, A11
# Panel LP using lennard_shock as impulse with external controls
# (cycle, p_eng, gold_eng, p_stock_eng in Cholesky ordering)
# ============================================================
library(haven); library(dplyr); library(ggplot2); library(fixest)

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
get_chol <- function(y, h, cho, max_mapped = NULL) {
  pos <- which(cho == y); if (pos <= 1) return(character(0))
  upper <- pos - 1; if (!is.null(max_mapped)) upper <- min(upper, max_mapped)
  paste0(cho[1:upper], h)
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

# ---- Data ----
cat("Preparing panel data...\n")
df <- read_dta("D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Data/DATA_panel.dta") %>%
  arrange(panel, time_) %>%
  mutate(core = ifelse(panel == 1, 1, core),
         int_assets = metalic_reserves + foreign_portfolio + foreign_funds,
         credit = advances + domestic_portfolio,
         international = log(int_assets), domestic = log(credit),
         rate = discount_rate,
         BoE = lennard_shock) %>%
  mutate(group1 = as.numeric(core == 1 & gold_standard == 1),
         group3 = as.numeric(gold_standard == 0),
         group2 = 1 - group1 - group3)

rvars    <- c("international", "domestic", "BoE", "rate", "x",
              "cycle", "gold_eng", "p_eng", "p_stock_eng")
cholesky <- c("cycle", "p_eng", "gold_eng", "p_stock_eng",
              "BoE", "international", "domestic", "rate", "x")
df <- add_leads_lags(df, rvars, max_lead = 10, panel_var = "panel")
lag_vars <- get_lags(rvars)

# ---- LP estimation ----
run_panel_lp <- function(df, interact_groups) {
  results <- list()
  for (y in rvars) {
    betas <- ses <- numeric(11)
    for (h in 0:10) {
      dep  <- paste0(y, h)
      main <- c("BoE", lag_vars)
      ints <- c(); for (g in interact_groups) ints <- c(ints, g, paste0(g, ":", c("BoE", lag_vars)))
      chol <- get_chol(y, h, cholesky, max_mapped = 7)
      rhs  <- c(main, ints, chol, "time_")
      fml  <- as.formula(paste(dep, "~", paste(rhs, collapse = " + "), "| panel"))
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

plot_vars <- c("international", "domestic", "rate", "x")
out_dir   <- "D:/DPhil_1/A_Thesis_Work/Paper_Reading/Monnet_Central_Banking_Gold_Standard/Monnet_Replication"

# A9: Core (ref = group1)
cat("Estimating A9 (Core)...\n")
res9 <- run_panel_lp(df, c("group2", "group3"))
ggsave(file.path(out_dir, "figure_A9.pdf"),
       plot_irfs(res9, plot_vars, "Core countries on the gold standard"),
       width=8, height=6)

# A10: Peripheral (ref = group2)
cat("Estimating A10 (Peripheral)...\n")
res10 <- run_panel_lp(df, c("group1", "group3"))
ggsave(file.path(out_dir, "figure_A10.pdf"),
       plot_irfs(res10, plot_vars, "Peripheral countries on the gold standard"),
       width=8, height=6)

# A11: Floating (ref = group3)
cat("Estimating A11 (Floating)...\n")
res11 <- run_panel_lp(df, c("group1", "group2"))
ggsave(file.path(out_dir, "figure_A11.pdf"),
       plot_irfs(res11, plot_vars, "Countries on a floating exchange rate"),
       width=8, height=6)

cat("Figures A9-A11 saved.\n")
