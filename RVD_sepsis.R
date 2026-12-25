# R version 4.2.3

library(mice)
library(ggplot2)
library(survival)
library(survminer)
library(dplyr)
library(car)
library(broom)
library(grid)
library(forestploter)
library(magick)
library(scales)
library(tableone)
library(survey)
library(cobalt)
library(figpatch)
library(patchwork)


# 1. Load data and exclude records with TTE timestamp >= death time (n = 37)
dat <- read.csv("main_data.csv")
time_df <- read.csv("time_data.csv")

dat <- left_join(
  dat,
  time_df[, c("stay_id", "intime_2", "outtime_2", "sepsistime", "measurementtime", "deathtime")],
  by = "stay_id"
)

dat$tte_from_icu <- dat$measurementtime - dat$intime_2
dat$tstart <- pmax(0, dat$tte_from_icu)
dat <- dat %>% filter(!(mort28 == 1 & !is.na(deathtime) & measurementtime >= deathtime))
nrow(dat)

# 2. Missing data and observed Table 1
missing_vars <- c("lac","lvef","weight","ca","mg","plt","wbc","hb","bun","cr","hco3","glu","na","k","gcs")
missing_summary <- data.frame(
  Variable = missing_vars,
  Total = nrow(dat),
  Missing = colSums(is.na(dat[, missing_vars])),
  Missing_pct = round(colSums(is.na(dat[, missing_vars])) / nrow(dat) * 100, 1)
)
missing_summary <- missing_summary[order(-missing_summary$Missing), ]
write.csv(missing_summary, "missing_summary.csv", row.names = FALSE)

cont_t1 <- c("age","weight","wbc","hb","plt","cr","bun","glu","lac","na","k","mg","ca","hco3",
             "sofa","gcs","icustay","hospstay","lvef")
cat_t1  <- c("sex","vaso","seda","vent","crrt","chf","ckd","copd","hyperte","dm","stroke",
             "aki","rvf2","rvf3")
tab1 <- CreateTableOne(vars = c(cont_t1, cat_t1), strata = "mort28", data = dat,
                       factorVars = cat_t1, test = TRUE, addOverall = TRUE,
                       argsApprox = list(correct = FALSE))
tab1_out <- print(tab1, nonnormal = cont_t1, contDigits = 1, catDigits = 1, pDigits = 3,
                  showAllLevels = FALSE, noSpaces = TRUE, printToggle = FALSE)
write.csv(tab1_out, "table1.csv", row.names = TRUE)

# 3. Multiple imputation (MICE, m = 5, maxit = 5, pmm)
imp_vars <- c(
  "age","sex","weight","wbc","hb","plt","cr","bun","glu","lac","na","k","mg","ca","hco3",
  "vent","vaso","seda","crrt","sofa","gcs","chf","ckd","copd","hyperte","dm","stroke",
  "lvef","rvf2","rvf3","aki","hospmort","hospstay","icustay","mort28","mort28time"
)
tempData <- mice(dat[, imp_vars], m = 5, maxit = 5, method = "pmm", seed = 10)

d_list <- lapply(1:5, function(i) {
  d_i <- mice::complete(tempData, action = i)
  d_i$stay_id         <- dat$stay_id
  d_i$intime_2        <- dat$intime_2
  d_i$outtime_2       <- dat$outtime_2
  d_i$sepsistime      <- dat$sepsistime
  d_i$measurementtime <- dat$measurementtime
  d_i$deathtime       <- dat$deathtime
  d_i$tte_from_icu    <- dat$tte_from_icu
  d_i$tstart          <- dat$tstart
  d_i$rvf2            <- as.factor(d_i$rvf2)
  d_i$rvf3            <- as.factor(d_i$rvf3)
  d_i$rvf_trend       <- as.numeric(as.character(d_i$rvf3))
  d_i
})

# 4. VIF
vif_model <- lm(mort28 ~ age+sex+weight+wbc+hb+plt+cr+bun+glu+lac+na+k+mg+ca+hco3+
                  vent+vaso+seda+crrt+sofa+gcs+chf+ckd+copd+hyperte+dm+stroke+lvef+rvf2,
                data = d_list[[5]])
print(round(vif(vif_model), 2))

# 5. Primary Cox models (pooled with Rubin's rules)
rhs_m1 <- "rvf2 + age + sex + weight"
rhs_m2 <- "rvf2 + age + sex + weight + chf + ckd + copd + hyperte + dm + stroke + sofa + gcs"
rhs_m3 <- "rvf2 + age + sex + weight + wbc + hb + plt + cr + bun + glu + lac + na + k + mg + ca + hco3 + vent + vaso + seda + crrt + sofa + gcs + chf + ckd + copd + hyperte + dm + stroke + lvef"

fit_crude <- as.mira(lapply(d_list, function(d) coxph(Surv(mort28time, mort28) ~ rvf2, data = d)))
fit_m1    <- as.mira(lapply(d_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m1)), data = d)))
fit_m2    <- as.mira(lapply(d_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m2)), data = d)))
fit_m3    <- as.mira(lapply(d_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3)), data = d)))

print(summary(pool(fit_crude), conf.int = TRUE, exponentiate = TRUE))
print(summary(pool(fit_m1),    conf.int = TRUE, exponentiate = TRUE))
print(summary(pool(fit_m2),    conf.int = TRUE, exponentiate = TRUE))
print(summary(pool(fit_m3),    conf.int = TRUE, exponentiate = TRUE))

uni_vars <- c("age","sex","weight","wbc","hb","plt","cr","bun","glu","lac","na","k","mg","ca","hco3",
              "vent","vaso","seda","crrt","sofa","gcs","chf","ckd","copd","hyperte","dm","stroke","lvef","rvf2")
uni_res <- lapply(uni_vars, function(v) {
  f_v <- as.mira(lapply(d_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", v)), data = d)))
  summary(pool(f_v), conf.int = TRUE, exponentiate = TRUE)
})
names(uni_res) <- uni_vars
print(uni_res)

rhs_rvf3  <- sub("^rvf2", "rvf3", rhs_m3)
rhs_trend <- sub("^rvf2", "rvf_trend", rhs_m3)
fit_rvf3  <- as.mira(lapply(d_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_rvf3)), data = d)))
fit_trend <- as.mira(lapply(d_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_trend)), data = d)))

print(summary(pool(fit_rvf3),  conf.int = TRUE, exponentiate = TRUE))
print(summary(pool(fit_trend), conf.int = TRUE, exponentiate = TRUE))

# 6. Secondary outcomes
fit_hosp <- as.mira(lapply(d_list, function(d) coxph(as.formula(paste("Surv(hospstay, hospmort) ~", rhs_m3)), data = d)))
print(summary(pool(fit_hosp), conf.int = TRUE, exponentiate = TRUE))

fit_aki <- as.mira(lapply(d_list, function(d) glm(as.formula(paste("aki ~", rhs_m3)), family = binomial(), data = d)))
print(summary(pool(fit_aki), conf.int = TRUE, exponentiate = TRUE))

fit_icustay  <- as.mira(lapply(d_list, function(d) lm(as.formula(paste("I(icustay / 24) ~", rhs_m3)), data = d)))
fit_hospstay <- as.mira(lapply(d_list, function(d) lm(as.formula(paste("I(hospstay / 24) ~", rhs_m3)), data = d)))
print(summary(pool(fit_icustay),  conf.int = TRUE))
print(summary(pool(fit_hospstay), conf.int = TRUE))

# 7. Kaplan-Meier curves and crude mortality plot
km_df <- d_list[[1]]
km_df$mort28time_day <- km_df$mort28time / 24
km_df$rvf2_f <- factor(km_df$rvf2, levels = c(0, 1), labels = c("Normal", "RVD"))
km_df$rvf3_f <- factor(km_df$rvf3, levels = c(0, 1, 2), labels = c("Normal", "Mild", "Moderate–severe"))

# Log-rank test P values
print(survdiff(Surv(mort28time_day, mort28) ~ rvf2_f, data = km_df))
print(survdiff(Surv(mort28time_day, mort28) ~ rvf3_f, data = km_df))

fit_rvf2 <- survfit(Surv(mort28time_day, mort28) ~ rvf2_f, data = km_df)
tiff(file = "Figure_2A.tiff", width = 4400, height = 4000, units = "px", res = 600, compression = "lzw")
p_rvf2 <- ggsurvplot(
  fit_rvf2, data = km_df,
  risk.table = TRUE, risk.table.col = "strata", risk.table.y.text = FALSE, risk.table.y.text.col = TRUE,
  risk.table.height = 0.25, risk.table.title = "Number at risk",
  pval = FALSE, conf.int = TRUE, conf.int.alpha = 0.12, censor = FALSE,
  xlim = c(0, 28), break.time.by = 7, xlab = "Days since ICU admission", ylab = "Survival probability",
  title = NULL, legend.title = "", legend = "top", legend.labs = c("Normal", "RVD"),
  palette = c("#1F4E79", "#C00000"), size = 1.2,
  ggtheme = theme_classic(base_size = 15), tables.theme = theme_classic(base_size = 13)
)
p_rvf2$plot <- p_rvf2$plot + coord_cartesian(ylim = c(0.5, 1.0)) +
  scale_y_continuous(breaks = seq(0.5, 1.0, 0.1), labels = number_format(accuracy = 0.1)) +
  scale_x_continuous(breaks = c(0, 7, 14, 21, 28)) +
  theme(axis.title = element_text(size = 16, face = "bold"), axis.text = element_text(size = 13, color = "black"),
        legend.position = "top", legend.text = element_text(size = 13),
        legend.key.width = unit(1.2, "cm"), legend.key.height = unit(0.45, "cm"),
        axis.line = element_line(linewidth = 0.8), axis.ticks = element_line(linewidth = 0.7),
        panel.grid.major.x = element_line(color = "grey85", linewidth = 0.5, linetype = "dashed")) +
  annotate("text", x = 1, y = 0.54, label = "Log-rank test\nP < 0.001", size = 4.5, hjust = 0)
p_rvf2$table <- p_rvf2$table +
  theme(axis.title.x = element_text(size = 14, face = "bold"), axis.text.x = element_text(size = 12, color = "black"),
        panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.4, linetype = "dashed"))
print(p_rvf2)
dev.off()

fit_rvf3 <- survfit(Surv(mort28time_day, mort28) ~ rvf3_f, data = km_df)
tiff(file = "Figure_2B.tiff", width = 4400, height = 4000, units = "px", res = 600, compression = "lzw")
p_rvf3 <- ggsurvplot(
  fit_rvf3, data = km_df,
  risk.table = TRUE, risk.table.col = "strata", risk.table.y.text = FALSE, risk.table.y.text.col = TRUE,
  risk.table.height = 0.25, risk.table.title = "Number at risk",
  pval = FALSE, conf.int = TRUE, conf.int.alpha = 0.12, censor = FALSE,
  xlim = c(0, 28), break.time.by = 7, xlab = "Days since ICU admission", ylab = "Survival probability",
  title = NULL, legend.title = "", legend = "top", legend.labs = c("Normal", "Mild", "Moderate–severe"),
  palette = c("#1F4E79", "#55A868", "#C00000"), size = 1.2,
  ggtheme = theme_classic(base_size = 15), tables.theme = theme_classic(base_size = 13)
)
p_rvf3$plot <- p_rvf3$plot + coord_cartesian(ylim = c(0.5, 1.0)) +
  scale_y_continuous(breaks = seq(0.5, 1.0, 0.1), labels = number_format(accuracy = 0.1)) +
  scale_x_continuous(breaks = c(0, 7, 14, 21, 28)) +
  theme(axis.title = element_text(size = 16, face = "bold"), axis.text = element_text(size = 13, color = "black"),
        legend.position = "top", legend.text = element_text(size = 13),
        legend.key.width = unit(1.2, "cm"), legend.key.height = unit(0.45, "cm"),
        axis.line = element_line(linewidth = 0.8), axis.ticks = element_line(linewidth = 0.7),
        panel.grid.major.x = element_line(color = "grey85", linewidth = 0.5, linetype = "dashed")) +
  annotate("text", x = 1, y = 0.54, label = "Log-rank test\nP < 0.001", size = 4.5, hjust = 0)
p_rvf3$table <- p_rvf3$table +
  theme(axis.title.x = element_text(size = 14, face = "bold"), axis.text.x = element_text(size = 12, color = "black"),
        panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.4, linetype = "dashed"))
print(p_rvf3)
dev.off()

tiff(file = "Figure_2_raw.tiff", width = 8000, height = 3600, units = "px", res = 600, compression = "lzw")
img1_lab <- fig_lab(fig = fig("Figure_2A.tiff"), lab = "A", pos = "top", hjust = 0, vjust = 1, size = 18, margin = ggplot2::margin(t = 50))
img2_lab <- fig_lab(fig = fig("Figure_2B.tiff"), lab = "B", pos = "top", hjust = 0, vjust = 1, size = 18, margin = ggplot2::margin(t = 50))
print(wrap_plots(img1_lab, img2_lab))
dev.off()
image_write(image_trim(image_read("Figure_2_raw.tiff"), fuzz = 8), "Figure_2.tiff", density = "600x600")

rvf_plot <- km_df %>%
  group_by(rvf3) %>%
  summarise(n = n(), cases = sum(mort28 == 1), rate = cases / n, .groups = "drop") %>%
  mutate(se = sqrt(rate * (1 - rate) / n), lower = rate - 1.96 * se, upper = rate + 1.96 * se)
rvf_plot$rvf3 <- factor(rvf_plot$rvf3, levels = c(0, 1, 2), labels = c("Normal", "Mild", "Moderate–severe"))
rvf_plot$x <- as.numeric(rvf_plot$rvf3)
rvf_plot$label_y <- rvf_plot$upper * 100 + 1.2
rvf_plot$col <- c("#008C95", "#7A4FA3", "#D81B60")

tiff(file = "Figure_S1.tiff", width = 5200, height = 4000, units = "px", compression = "lzw", res = 600)
p_pt <- ggplot(rvf_plot, aes(x = x, y = rate * 100)) +
  geom_segment(aes(x = 1, xend = 2, y = rate[1] * 100, yend = rate[2] * 100), linewidth = 1.1, color = "#3E6D9C") +
  geom_segment(aes(x = 2, xend = 3, y = rate[2] * 100, yend = rate[3] * 100), linewidth = 1.1, color = "#B62A7A") +
  geom_errorbar(aes(ymin = lower * 100, ymax = upper * 100, color = col), width = 0.08, linewidth = 0.75) +
  geom_point(aes(color = col), size = 5.2, shape = 21, fill = "white", stroke = 1.5) +
  geom_text(aes(y = label_y, label = sprintf("%.1f%%", rate * 100), color = col), size = 5.2, fontface = "bold") +
  scale_color_identity() +
  scale_x_continuous(breaks = 1:3, labels = levels(rvf_plot$rvf3), expand = expansion(mult = c(0.12, 0.12))) +
  scale_y_continuous(limits = c(10, 40), breaks = seq(10, 40, 10), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Right ventricular function", y = "28-day mortality (%)") +
  theme_classic(base_size = 14) +
  theme(panel.grid.major.y = element_line(color = "grey85", linewidth = 0.45, linetype = "dashed"),
        axis.title = element_text(face = "bold", size = 15), axis.text = element_text(size = 12.5, color = "black"))
print(p_pt)
dev.off()

# 8. Subgroup analyses and forest plot
base_covs <- c("age","sex","weight","wbc","hb","plt","cr","bun","glu","lac","na","k","mg","ca","hco3",
               "vent","vaso","seda","crrt","sofa","gcs","chf","ckd","copd","hyperte","dm","stroke","lvef")

run_subgroup_pair <- function(name, cond1, cond2, drop_var = NULL) {
  adj <- setdiff(base_covs, drop_var)
  fml <- as.formula(paste("Surv(mort28time, mort28) ~ rvf2 +", paste(adj, collapse = " + ")))
  f1 <- as.mira(lapply(d_list, function(d) coxph(fml, data = d[cond1(d), ])))
  f2 <- as.mira(lapply(d_list, function(d) coxph(fml, data = d[cond2(d), ])))
  s1 <- summary(pool(f1)); r1 <- s1[grep("^rvf2", s1$term)[1], ]
  s2 <- summary(pool(f2)); r2 <- s2[grep("^rvf2", s2$term)[1], ]
  z  <- (r1$estimate - r2$estimate) / sqrt(r1$std.error^2 + r2$std.error^2)
  p_int <- 2 * pnorm(-abs(z))
  data.frame(
    Subgroup = name,
    lvl1 = strsplit(name, " \\(| vs |\\)")[[1]][2],
    lvl2 = strsplit(name, " \\(| vs |\\)")[[1]][3],
    surv1 = sum(d_list[[1]][cond1(d_list[[1]]), "mort28"] == 0),
    died1 = sum(d_list[[1]][cond1(d_list[[1]]), "mort28"] == 1),
    est1  = exp(r1$estimate), low1 = exp(r1$estimate - 1.96*r1$std.error), hi1 = exp(r1$estimate + 1.96*r1$std.error),
    surv2 = sum(d_list[[1]][cond2(d_list[[1]]), "mort28"] == 0),
    died2 = sum(d_list[[1]][cond2(d_list[[1]]), "mort28"] == 1),
    est2  = exp(r2$estimate), low2 = exp(r2$estimate - 1.96*r2$std.error), hi2 = exp(r2$estimate + 1.96*r2$std.error),
    P_interaction = ifelse(p_int < 0.001, "<0.001", sprintf("%.3f", p_int)),
    stringsAsFactors = FALSE
  )
}

sg_table <- bind_rows(
  run_subgroup_pair("Age (<65 vs >=65)",        function(d) d$age < 65,   function(d) d$age >= 65),
  run_subgroup_pair("Sex (Male vs Female)",     function(d) d$sex == 1,   function(d) d$sex == 0,   "sex"),
  run_subgroup_pair("Vasopressor (Yes vs No)",  function(d) d$vaso == 1,  function(d) d$vaso == 0,  "vaso"),
  run_subgroup_pair("MV (Yes vs No)",           function(d) d$vent == 1,  function(d) d$vent == 0,  "vent"),
  run_subgroup_pair("Sedation (Yes vs No)",     function(d) d$seda == 1,  function(d) d$seda == 0,  "seda"),
  run_subgroup_pair("CHF (Yes vs No)",          function(d) d$chf == 1,   function(d) d$chf == 0,   "chf"),
  run_subgroup_pair("CKD (Yes vs No)",          function(d) d$ckd == 1,   function(d) d$ckd == 0,   "ckd"),
  run_subgroup_pair("LVEF (<50% vs >=50%)",     function(d) d$lvef < 50,  function(d) d$lvef >= 50),
  run_subgroup_pair("SOFA (<3 vs >=3)",         function(d) d$sofa < 3,   function(d) d$sofa >= 3)
)
print(sg_table)

m3_sum <- summary(pool(fit_m3))
m3_r <- m3_sum[grep("^rvf2", m3_sum$term)[1], ]
dt <- data.frame(
  Subgroup = "All patients",
  Survived = as.character(sum(d_list[[1]]$mort28 == 0)),
  Died = as.character(sum(d_list[[1]]$mort28 == 1)),
  est = exp(m3_r$estimate),
  low = exp(m3_r$estimate - 1.96 * m3_r$std.error),
  hi  = exp(m3_r$estimate + 1.96 * m3_r$std.error),
  P_interaction = "",
  stringsAsFactors = FALSE
)
for (i in 1:nrow(sg_table)) {
  hdr <- sub(" \\(.*$", "", sg_table$Subgroup[i])
  dt <- bind_rows(
    dt,
    data.frame(Subgroup = hdr, Survived = "", Died = "", est = NA, low = NA, hi = NA, P_interaction = ""),
    data.frame(Subgroup = sg_table$lvl1[i], Survived = as.character(sg_table$surv1[i]), Died = as.character(sg_table$died1[i]),
               est = sg_table$est1[i], low = sg_table$low1[i], hi = sg_table$hi1[i], P_interaction = sg_table$P_interaction[i]),
    data.frame(Subgroup = sg_table$lvl2[i], Survived = as.character(sg_table$surv2[i]), Died = as.character(sg_table$died2[i]),
               est = sg_table$est2[i], low = sg_table$low2[i], hi = sg_table$hi2[i], P_interaction = "")
  )
}
dt$is_header <- is.na(dt$est)
dt$Subgroup <- ifelse(dt$is_header, dt$Subgroup, paste0("   ", dt$Subgroup))
dt$`HR (95% CI)` <- ifelse(dt$is_header, "", sprintf("%.2f (%.2f–%.2f)", dt$est, dt$low, dt$hi))
dt$`P for interaction` <- dt$P_interaction
dt$` ` <- paste(rep(" ", 32), collapse = "")
dt$box_size <- ifelse(dt$is_header, NA, 0.45)
plot_data <- dt[, c("Subgroup", "Survived", "Died", " ", "HR (95% CI)", "P for interaction")]

tm <- forest_theme(base_size = 10.5, ci_col = "#153E75", ci_fill = "#153E75", ci_lwd = 1.5, ci_Theight = unit(0.11, "cm"),
                   refline_lwd = 1.1, refline_lty = "dashed", refline_col = "#D62728", xaxis_lwd = 1.0)

tiff("Figure_3_raw.tiff", width = 8000, height = 6000, units = "px", res = 600, compression = "lzw")
pf <- forest(plot_data, est = dt$est, lower = dt$low, upper = dt$hi, sizes = dt$box_size, ci_column = 4, ref_line = 1,
             xlim = c(0.5, 2.7), ticks_at = c(0.5, 1, 1.5, 2, 2.5), theme = tm)
pf <- edit_plot(pf, row = 1:nrow(dt), col = 1:ncol(plot_data), which = "background", gp = gpar(fill = "white", col = NA))
header_rows <- which(dt$is_header)
for (i in seq_along(header_rows)) {
  start <- header_rows[i]
  end <- ifelse(i < length(header_rows), header_rows[i + 1] - 1, nrow(dt))
  if (i %% 2 == 1) {
    pf <- edit_plot(pf, row = start:end, col = 1:ncol(plot_data), which = "background", gp = gpar(fill = "#F4F8FC", col = NA))
  }
}
pf <- edit_plot(pf, row = 1, col = 1:ncol(plot_data), which = "background", gp = gpar(fill = "#E8F1FA", col = NA))
pf <- edit_plot(pf, row = header_rows, col = 1, gp = gpar(fontface = "bold"))
pf <- edit_plot(pf, part = "header", gp = gpar(fontface = "bold"))
plot(pf)
dev.off()
image_write(image_trim(image_read("Figure_3_raw.tiff"), fuzz = 8), "Figure_3.tiff", format = "tiff", compression = "LZW", density = "600x600")

# 9. Selection bias, SMD, and IPTW
sep <- read.csv("sepsis_all.csv")
sep <- sep[!(sep$stay_id %in% setdiff(time_df$stay_id, dat$stay_id)), ]
sep$fenzu <- as.integer(sep$echo == 2)

continuous_vars <- c("age","weight","wbc","hb","plt","cr","bun","glu","lac","na","k","mg","ca","hco3","sofa","gcs")
categorical_vars <- c("sex","vent","vaso","seda","crrt","chf","ckd","copd","hyperte","dm","stroke")
ps_vars <- c(continuous_vars, categorical_vars)

tab_s5a <- CreateTableOne(vars = ps_vars, strata = "fenzu", data = sep, factorVars = categorical_vars, test = TRUE, smd = TRUE)
print(tab_s5a, smd = TRUE, nonnormal = continuous_vars)

tab_s5b <- CreateTableOne(vars = ps_vars, strata = "echo", data = sep, factorVars = categorical_vars, test = TRUE, smd = TRUE)
print(tab_s5b, smd = TRUE, nonnormal = continuous_vars)

ps_df <- sep
for (v in continuous_vars) ps_df[[v]][is.na(ps_df[[v]])] <- median(ps_df[[v]], na.rm = TRUE)

ps_model <- glm(as.formula(paste("fenzu ~", paste(ps_vars, collapse = " + "))), data = ps_df, family = binomial())
ps_df$ps_inclusion <- predict(ps_model, type = "response")
p_included <- mean(ps_df$fenzu == 1)
ps_df$sw <- ifelse(ps_df$fenzu == 1, p_included / ps_df$ps_inclusion, (1 - p_included) / (1 - ps_df$ps_inclusion))
ps_df$sw_trim <- pmin(pmax(ps_df$sw, quantile(ps_df$sw, 0.01)), quantile(ps_df$sw, 0.99))

bal <- bal.tab(ps_model, weights = ps_df$sw_trim, treat = ps_df$fenzu, estimand = "ATE",
               un = TRUE, abs = TRUE, stats = "mean.diffs", binary = "std")
print(bal$Balance[, c("Diff.Un", "Diff.Adj")])

tiff("Figure_S2.tiff", width = 4000, height = 5000, units = "px", res = 600, compression = "lzw")
p_love <- love.plot(bal, stats = "mean.diffs", abs = TRUE, threshold = 0.1, var.order = "unadjusted",
                    sample.names = c("Unweighted", "Weighted"), colors = c("#B22222", "#4C72B0"),
                    shapes = c(16, 15), size = 3.2, line = TRUE, stars = "none") +
  labs(title = "", x = "Standardized Mean Difference (SMD)", y = NULL) +
  theme_bw(base_size = 14) +
  theme(legend.position = "top", legend.title = element_blank(), panel.grid.minor = element_blank())
print(p_love)
dev.off()

w_map <- ps_df[ps_df$fenzu == 1, c("stay_id", "sw_trim")]
fit_iptw <- as.mira(lapply(d_list, function(d) {
  dm <- left_join(d, w_map, by = "stay_id")
  svycoxph(Surv(mort28time, mort28) ~ rvf2, design = svydesign(ids = ~1, weights = ~sw_trim, data = dm))
}))
fit_dr <- as.mira(lapply(d_list, function(d) {
  dm <- left_join(d, w_map, by = "stay_id")
  svycoxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3)), design = svydesign(ids = ~1, weights = ~sw_trim, data = dm))
}))
print(summary(pool(fit_iptw), conf.int = TRUE, exponentiate = TRUE))
print(summary(pool(fit_dr),   conf.int = TRUE, exponentiate = TRUE))

# 10. Alternative TTE time windows
for (win_h in c(24, 48, 72)) {
  f_w <- as.mira(lapply(d_list, function(d) {
    coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3)),
          data = d[(d$measurementtime - d$sepsistime) <= win_h, ])
  }))
  res_w <- summary(pool(f_w), conf.int = TRUE, exponentiate = TRUE)
  print(res_w[res_w$term == "rvf21", ])
}

# 11. Time-related bias and non-proportional hazards
for (L in c(24, 48, 72)) {
  f_lm <- as.mira(lapply(d_list, function(d) {
    dl <- d %>% filter(mort28time > L & tte_from_icu <= L) %>% mutate(lm_time = mort28time - L)
    coxph(as.formula(paste("Surv(lm_time, mort28) ~", rhs_m3)), data = dl)
  }))
  res_lm <- summary(pool(f_lm), conf.int = TRUE, exponentiate = TRUE)
  print(res_lm[res_lm$term == "rvf21", ])
}

fit_lt <- as.mira(lapply(d_list, function(d) {
  coxph(as.formula(paste("Surv(tstart, mort28time, mort28) ~", rhs_m3)), data = d)
}))
res_lt <- summary(pool(fit_lt), conf.int = TRUE, exponentiate = TRUE)
print(res_lt[res_lt$term == "rvf21", ])

rhs_td <- sub("^rvf2", "rvf2_td", rhs_m3)
fit_td <- as.mira(lapply(d_list, function(d) {
  d_pre  <- d %>% filter(tte_from_icu > 0) %>% mutate(ts = 0, te = tte_from_icu, ev = 0, rvf2_td = factor(0, levels = c(0, 1)))
  d_post <- d %>% mutate(ts = pmax(0, tte_from_icu), te = mort28time, ev = mort28, rvf2_td = rvf2)
  coxph(as.formula(paste("Surv(ts, te, ev) ~", rhs_td)), data = bind_rows(d_pre, d_post))
}))
res_td <- summary(pool(fit_td), conf.int = TRUE, exponentiate = TRUE)
print(res_td[res_td$term == "rvf2_td1", ])

for (i in 1:5) {
  zph_i <- cox.zph(coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3)), data = d_list[[i]]))
  print(zph_i$table[c("rvf2", "GLOBAL"), ])
}

for (cc in list(c(0, 168), c(168, 336), c(336, 672))) {
  f_pw <- as.mira(lapply(d_list, function(d) {
    dp <- d %>% filter(mort28time > cc[1]) %>%
      mutate(t_end = pmin(mort28time, cc[2]), ev = as.integer(mort28time <= cc[2] & mort28 == 1), t_beg = cc[1])
    coxph(as.formula(paste("Surv(t_beg, t_end, ev) ~", rhs_m3)), data = dp)
  }))
  res_pw <- summary(pool(f_pw), conf.int = TRUE, exponentiate = TRUE)
  print(res_pw[res_pw$term == "rvf21", ])
}

fit_l28 <- as.mira(lapply(d_list, function(d) glm(as.formula(paste("mort28 ~", rhs_m3)), family = binomial(), data = d)))
res_l28 <- summary(pool(fit_l28), conf.int = TRUE, exponentiate = TRUE)
print(res_l28[res_l28$term == "rvf21", ])

# 12. Regional RV abnormalities, treatment vars, CHF/COPD, and PH
echo_df <- read.csv("echo_details.csv")[, c("stay_id", "right_ventricle_function", "pulmonary_hypertension_severity", "psap3")]
d_echo_list <- lapply(d_list, function(d) {
  d %>% left_join(echo_df, by = "stay_id") %>%
    mutate(
      is_reg  = right_ventricle_function %in% c("Apical free wall hypo", "Basal RV hypo (McConnell's sign)"),
      rvf_sep = factor(ifelse(is_reg, 3, as.numeric(as.character(rvf3))), levels = 0:3, labels = c("Normal","Mild","ModSev","Regional")),
      ph3     = factor(psap3, levels = 0:2, labels = c("Normal_Borderline","Mild_PH","ModSev_PH")),
      ph4     = factor(ifelse(is.na(psap3), 3, psap3), levels = 0:3, labels = c("Normal_Borderline","Mild_PH","ModSev_PH","Unavailable"))
    )
})

fit_exreg  <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3)), data = d[!d$is_reg, ])))
fit_sepreg <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", sub("^rvf2","rvf_sep",rhs_m3))), data = d)))
rhs_notx   <- "rvf2 + age + sex + weight + wbc + hb + plt + cr + bun + glu + lac + na + k + mg + ca + hco3 + sofa + gcs + chf + ckd + copd + hyperte + dm + stroke + lvef"
fit_notx   <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_notx)), data = d)))
fit_nochf  <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", gsub("\\+ chf ","",rhs_m3))), data = d[d$chf == 0, ])))
fit_nocp   <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", gsub("\\+ copd ","",gsub("\\+ chf ","",rhs_m3)))), data = d[d$chf == 0 & d$copd == 0, ])))
fit_ph_sub  <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3, "+ ph3")), data = d[!is.na(d$ph3), ])))
fit_ph_full <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3, "+ ph4")), data = d)))
fit_ph_norm <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3)), data = d[!is.na(d$ph3) & d$ph3 == "Normal_Borderline", ])))
fit_ph_mild <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3)), data = d[!is.na(d$ph3) & d$ph3 == "Mild_PH", ])))
fit_ph_mod  <- as.mira(lapply(d_echo_list, function(d) coxph(as.formula(paste("Surv(mort28time, mort28) ~", rhs_m3)), data = d[!is.na(d$ph3) & d$ph3 == "ModSev_PH", ])))

s9_models <- list(
  Excluding_regional   = fit_exreg,
  Regional_separate    = fit_sepreg,
  Excluding_treatments = fit_notx,
  Excluding_CHF        = fit_nochf,
  Excluding_CHF_COPD   = fit_nocp,
  PH_assessed_adjusted = fit_ph_sub,
  PH_full_adjusted     = fit_ph_full,
  PH_Normal_Borderline = fit_ph_norm,
  PH_Mild              = fit_ph_mild,
  PH_Moderate_Severe   = fit_ph_mod
)
s9_results <- lapply(s9_models, function(fit) {
  r <- summary(pool(fit), conf.int = TRUE, exponentiate = TRUE)
  r[grep("^rvf2|^rvf_sepRegional", r$term), ]
})
print(s9_results)

# 13. Incident AKI and Fine-Gray competing risk models
# aki_stages.csv contains ICU AKI-positive records (KDIGO >= 1)
aki_raw <- read.csv("aki_stages.csv")
aki_sum <- aki_raw %>%
  inner_join(d_list[[1]][, c("stay_id","intime_2","outtime_2","measurementtime")], by = "stay_id") %>%
  filter(charttime_2 >= intime_2 & charttime_2 <= outtime_2) %>%
  group_by(stay_id) %>%
  summarise(any_aki = 1L, first_aki_time = min(charttime_2), .groups = "drop")

aki_flag <- d_list[[1]][, c("stay_id","measurementtime","outtime_2")] %>%
  left_join(aki_sum, by = "stay_id") %>%
  mutate(any_aki = coalesce(any_aki, 0L),
         pre_tte_aki  = as.integer(any_aki == 1L & first_aki_time <= measurementtime),
         post_tte_inc = as.integer(any_aki == 1L & first_aki_time > measurementtime),
         post_7d_inc  = as.integer(post_tte_inc == 1L & (first_aki_time - measurementtime) <= 168))

ar_ids <- aki_flag$stay_id[aki_flag$pre_tte_aki == 0 & aki_flag$measurementtime < aki_flag$outtime_2]
fit_inc_aki <- as.mira(lapply(d_list, function(d) {
  da <- left_join(d[d$stay_id %in% ar_ids, ], aki_flag[, c("stay_id","post_tte_inc")], by = "stay_id")
  glm(as.formula(paste("post_tte_inc ~", rhs_m3)), family = binomial(), data = da)
}))
fit_inc_7d <- as.mira(lapply(d_list, function(d) {
  da <- left_join(d[d$stay_id %in% ar_ids, ], aki_flag[, c("stay_id","post_7d_inc")], by = "stay_id")
  glm(as.formula(paste("post_7d_inc ~", rhs_m3)), family = binomial(), data = da)
}))
res_aki_inc <- summary(pool(fit_inc_aki), conf.int = TRUE, exponentiate = TRUE)
res_aki_7d  <- summary(pool(fit_inc_7d),  conf.int = TRUE, exponentiate = TRUE)
print(res_aki_inc[res_aki_inc$term == "rvf21", ])
print(res_aki_7d[res_aki_7d$term == "rvf21", ])

fit_fg_icu <- as.mira(lapply(d_list, function(d) {
  d$fstatus <- factor(ifelse(d$hospmort == 1 & !is.na(d$deathtime) & d$deathtime <= d$outtime_2, 2L, 1L),
                      levels = 0:2, labels = c("censor","alive_disch","death"))
  fg <- finegray(Surv(icustay, fstatus) ~ ., data = d, etype = "alive_disch")
  coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", rhs_m3)), weights = fgwt, cluster = stay_id, data = fg)
}))
fit_fg_hosp <- as.mira(lapply(d_list, function(d) {
  d$fstatus <- factor(ifelse(d$hospmort == 1, 2L, 1L), levels = 0:2, labels = c("censor","alive_disch","death"))
  fg <- finegray(Surv(hospstay, fstatus) ~ ., data = d, etype = "alive_disch")
  coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", rhs_m3)), weights = fgwt, cluster = stay_id, data = fg)
}))
res_fg_icu  <- summary(pool(fit_fg_icu),  conf.int = TRUE, exponentiate = TRUE)
res_fg_hosp <- summary(pool(fit_fg_hosp), conf.int = TRUE, exponentiate = TRUE)
print(res_fg_icu[res_fg_icu$term == "rvf21", ])
print(res_fg_hosp[res_fg_hosp$term == "rvf21", ])

sessionInfo()
