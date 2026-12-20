# Run from the project directory. See README.md for the two supported input files.
# Model estimates with tissue indices expressed per 100 cm3/m2.
regression <- function(d, predictors) {
  indices <- intersect(predictors, c("vfai", "sfai", "smi"))
  volume_terms <- intersect(predictors, c("vfa", "sfa", "sm", "torso"))
  rescale <- c(indices, volume_terms)
  if (length(rescale)) d[rescale] <- d[rescale] / 100
  fit <- lm(reformulate(predictors, "pdff"), data = d, na.action = na.fail)
  sm <- summary(fit)
  ci <- confint(fit)
  b <- unname(coef(fit))
  k <- c(NA_real_, vapply(d[predictors], sd, numeric(1)) / sd(d$pdff))
  vif <- if (length(predictors) == 1L) 1 else diag(solve(cor(d[predictors])))
  f <- unname(sm$fstatistic)
  data.frame(n = nobs(fit), term = names(coef(fit)), B = b,
             B_low = ci[, 1], B_high = ci[, 2], beta = b*k,
             beta_low = ci[, 1]*k, beta_high = ci[, 2]*k,
             p = coef(sm)[, 4], VIF = c(NA_real_, vif),
             R2 = sm$r.squared, adjusted_R2 = sm$adj.r.squared,
             F = f[1], df1 = f[2], df2 = f[3],
             model_p = pf(f[1], f[2], f[3], lower.tail = FALSE), row.names = NULL)
}

# BMI -> visceral fat -> liver PDFF. Standardize within each sex and bootstrap sample.
effects <- function(d, mediator) {
  x <- d$bmi
  y <- d$pdff
  m <- d[[mediator]]
  a <- unname(lm.fit(cbind(1, x), m)$coefficients[2])
  by <- unname(lm.fit(cbind(1, x, m), y)$coefficients)
  direct <- by[2]
  b <- by[3]
  indirect <- a*b
  total <- direct + indirect
  k <- sd(x)/sd(y)
  c(a = a, b = b, total = total, direct = direct, indirect = indirect,
    standardized_a = a*sd(x)/sd(m), standardized_b = b*sd(m)/sd(y),
    standardized_direct = direct*k, standardized_total = total*k,
    standardized_indirect = indirect*k, proportion_mediated_pct = 100*indirect/total)
}

mediation <- function(d, mediator, draws = 10000L) {
  set.seed(123)
  groups <- split(d, factor(d$sex, levels = c("female", "male")))
  point <- lapply(groups, effects, mediator = mediator)
  boot <- lapply(groups, function(g) {
    replicate(draws, effects(g[sample.int(nrow(g), replace = TRUE), ], mediator))
  })
  interval <- function(x) quantile(x, c(0.025, 0.975), names = FALSE)
  result <- lapply(names(groups), function(s) {
    ci <- t(apply(boot[[s]], 1, interval))
    data.frame(group = s, n = nrow(groups[[s]]), effect = names(point[[s]]),
               estimate = unname(point[[s]]), low95 = ci[, 1], high95 = ci[, 2],
               row.names = NULL)
  })
  delta <- boot$male["indirect", ] - boot$female["indirect", ]
  ci <- interval(delta)
  rbind(do.call(rbind, result),
        data.frame(group = "male minus female", n = nrow(d),
                   effect = "indirect_difference",
                   estimate = unname(point$male["indirect"] - point$female["indirect"]),
                   low95 = ci[1], high95 = ci[2]))
}

out <- "results"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")),
                                          row.names = FALSE, na = "")
# Author run: Rscript analysis.R "VF_unified_168(4).csv" [path/to/process.R]
# Public run: Rscript analysis.R participants.csv [path/to/process.R]
args <- commandArgs(trailingOnly = TRUE)
input <- if (length(args)) args[1] else if (file.exists("VF_unified_168(4).csv")) {
  "VF_unified_168(4).csv"
} else "participants.csv"
raw <- read.csv(input, stringsAsFactors = FALSE)
original <- "Pdff_a" %in% names(raw)
if (original) {
  stopifnot(!anyNA(raw$Pid), !anyDuplicated(raw$Pid))
  cols <- c(sex="Sex", age="Age", height="Height", bmi="Bmi", pdff="Pdff_a",
            r2star="R2_liv", vfa="Visc_vol", sfa="Subc_vol", sm="Musc_vol",
            torso="Tor_vol", vfai="Visc_in", sfai="Subc_in", smi="Musc_in")
  d <- setNames(raw[unname(cols)], names(cols))
  d <- data.frame(patient_id=sprintf("P%03d", seq_len(nrow(d))), d)
  # Release precision is preserved for model fitting. Rounding is for display only.
  write.csv(d, file.path(out, "participants.csv"), row.names=FALSE)
} else {
  d <- raw
}
required <- c("sex", "age", "height", "bmi", "pdff", "r2star", "vfa", "sfa", "sm", "torso")
stopifnot(all(required %in% names(d)), nrow(d) == 168L,
          all(complete.cases(d[required])), sum(d$sex == "female") == 92L,
          sum(d$sex == "male") == 76L, all(d$height > 0), all(d$torso > 0))
if ("patient_id" %in% names(d)) stopifnot(!anyDuplicated(d$patient_id))
# Participant-level BMI criterion, shown separately from the reported clinical counts.
bmi_counts <- aggregate(I(bmi >= 25) ~ sex, data = d, FUN = sum)
names(bmi_counts)[2] <- "BMI_ge_25"
save_table(bmi_counts, "bmi_threshold_counts")
if (file.exists("support/risk_factor_counts.csv")) {
  risk <- read.csv("support/risk_factor_counts.csv")
  risk$female_pct <- 100*risk$female/92L
  risk$male_pct <- 100*risk$male/76L
  risk$p_raw <- mapply(function(f, m) {
    counts <- rbind(c(f, 92L-f), c(m, 76L-m))
    chisq.test(counts, correct = FALSE)$p.value
  }, risk$female, risk$male)
  risk$p_BH <- p.adjust(risk$p_raw, "BH")
  save_table(risk, "supplement_risk_factors")
}
indices <- c("vfai", "sfai", "smi")
volumes <- c("vfa", "sfa", "sm")
if (!all(indices %in% names(d))) d[indices] <- d[volumes] / (d$height / 100)^2
ratios <- c("vfa_pct_torso", "sfa_pct_torso", "sm_pct_torso")
d[ratios] <- 100*d[volumes]/d$torso
groups <- function(x) list(overall = x, female = subset(x, sex == "female"),
                           male = subset(x, sex == "male"))
by_sex <- groups(d)[c("female", "male")]

table2_vars <- c("pdff", "bmi", "r2star", volumes, "torso", indices, ratios)
describe <- function(x) {
  q <- unname(quantile(x, c(.25, .50, .75)))
  data.frame(n = length(x), mean = mean(x), sd = sd(x),
             median = q[2], q1 = q[1], q3 = q[3])
}
baseline <- do.call(rbind, lapply(c("age", "height", "bmi", "pdff", "r2star"),
                                  function(v) data.frame(field = v, describe(d[[v]]))))
baseline$variable <- c("Age", "Height", "BMI", "MRI-PDFF", "Liver R2*")
baseline$unit <- c("years", "cm", "kg/m2", "%", "s^-1")
table1 <- baseline[c("variable", "unit", "n", "mean", "sd", "median", "q1", "q3")]
if (original) {
  fields <- c(Weight="Weight", ALT="Alt", AST="Ast", "Total bilirubin"="Tbil",
              GGT="Ggt", Albumin="Alb", "Prothrombin time"="Inr", Platelets="Plt")
  units <- c("kg", "IU/L", "IU/L", "umol/L", "IU/L", "g/L", "INR", "10^9/L")
  other <- do.call(rbind, lapply(seq_along(fields), function(i) {
    data.frame(variable=names(fields)[i], unit=units[i], describe(na.omit(raw[[fields[i]]])))
  }))
  save_table(other, "baseline_aggregate_only")
  table1 <- rbind(table1, other)
} else if (file.exists("support/baseline_aggregate_only.csv")) {
  table1 <- rbind(table1, read.csv("support/baseline_aggregate_only.csv"))
}
order1 <- c("Age","Height","Weight","BMI","MRI-PDFF","Liver R2*","ALT","AST",
            "Total bilirubin","GGT","Albumin","Prothrombin time","Platelets")
save_table(table1[order(match(table1$variable, order1)), ], "table1")
table2 <- do.call(rbind, lapply(table2_vars, function(v) {
  female <- by_sex$female[[v]]
  male <- by_sex$male[[v]]
  p <- wilcox.test(female, male, alternative = "two.sided",
                   exact = FALSE, correct = TRUE)$p.value
  data.frame(variable = v, female = describe(female), male = describe(male), p_raw = p)
}))
table2$p_BH <- p.adjust(table2$p_raw, "BH")
save_table(table2, "table2")

corr <- function(x, vars) do.call(rbind, lapply(vars, function(v) {
  test <- cor.test(x[[v]], x$pdff, method = "pearson")
  data.frame(variable = v, n = nrow(x), r = unname(test$estimate),
             low95 = test$conf.int[1], high95 = test$conf.int[2], p_raw = test$p.value)
}))
save_table(corr(d, c("bmi", "vfa", "sfa", "torso")), "overall_correlations")
bmi_corr <- do.call(rbind, lapply(names(groups(d)), function(s) {
  g <- groups(d)[[s]]
  do.call(rbind, lapply(c(volumes, "torso"), function(v) {
    ct <- cor.test(g$bmi, g[[v]], method = "pearson")
    data.frame(group = s, variable = v, n = nrow(g), r = unname(ct$estimate),
               low95 = ct$conf.int[1], high95 = ct$conf.int[2], p_raw = ct$p.value)
  }))
}))
save_table(bmi_corr, "bmi_volume_correlations")
# The original correction included 31 numeric columns per sex. Aggregate p-values
# supply the 23 additional inputs without releasing the corresponding person-level data.
extra <- NULL
if (original) {
  ancillary <- c("Tor","Visc","Subc","Fats","Musc","Pdff_a","Ff_panc","Ff_spl",
                 "ff_muscle","R2_liv","Vt_rat","St_rat","Ft_rat","Mt_rat","Vm_rat",
                 "Sm_rat","Vs_rat","Fats_vol","Tor_in","Fats_in","Age","Height","Weight")
  extra <- do.call(rbind, lapply(c("female","male"), function(s) {
    g <- raw[raw$Sex == s, ]
    do.call(rbind, lapply(ancillary, function(v) {
      ok <- complete.cases(g[[v]], g$Pdff_a)
      data.frame(sex=s, source_term=v, n=sum(ok),
                 p_raw=cor.test(g[[v]][ok], g$Pdff_a[ok], method="pearson")$p.value)
    }))
  }))
  save_table(extra, "table3_adjustment_inputs")
} else if (file.exists("support/table3_adjustment_inputs.csv")) {
  extra <- read.csv("support/table3_adjustment_inputs.csv")
}
corr_vars <- c("bmi", volumes, "torso", indices)
table3 <- do.call(rbind, lapply(names(by_sex), function(s) {
  z <- corr(by_sex[[s]], corr_vars)
  if (!is.null(extra)) {
    family <- c(z$p_raw, extra$p_raw[extra$sex == s])
    stopifnot(length(family) == 31)
    z$p_BH <- p.adjust(family, "BH")[seq_len(nrow(z))]
    z$p_BH_legacy_rounded <- p.adjust(round(family, 4), "BH")[seq_len(nrow(z))]
  } else {
    # The historical multiplicity family cannot be recovered from these fields alone.
    z$p_BH <- NA_real_
    z$p_BH_legacy_rounded <- NA_real_
  }
  data.frame(group = s, z)
}))
save_table(table3, "table3")

predictors <- c(indices, "age", "r2star")
cohorts <- list(full = d, pdff_ge5 = subset(d, pdff >= 5),
                r2star_restricted = subset(d, r2star <= (2.0 - 0.202)/0.0254))
stopifnot(nrow(cohorts$pdff_ge5) == 154, nrow(cohorts$r2star_restricted) == 165)
for (cohort in names(cohorts)) {
  g <- groups(cohorts[[cohort]])
  fits <- do.call(rbind, lapply(names(g), function(s) {
    data.frame(group = s, regression(g[[s]], predictors))
  }))
  save_table(fits, paste0(cohort, "_regression"))
  save_table(mediation(cohorts[[cohort]], "vfa"), paste0(cohort, "_mediation_vfa"))
}
univariable <- do.call(rbind, lapply(names(groups(d)), function(s) {
  do.call(rbind, lapply(corr_vars, function(v) {
    data.frame(group = s, predictor = v, regression(groups(d)[[s]], v))
  }))
}))
save_table(univariable, "full_univariable_regression")
# The indexed-mediator result reported in the manuscript is in males.
save_table(subset(mediation(d, "vfai"), group == "male"), "male_mediation_vfai")
male <- by_sex$male
path_fit <- function(formula, term, path) {
  sm <- coef(summary(lm(formula, data = male)))
  response <- all.vars(formula)[1]
  data.frame(path = path, B = sm[term,1], beta = sm[term,1]*sd(male[[term]])/sd(male[[response]]),
             p = sm[term,4])
}
save_table(rbind(path_fit(vfa ~ bmi, "bmi", "a"),
                 path_fit(pdff ~ bmi + vfa, "vfa", "b"),
                 path_fit(pdff ~ bmi + vfa, "bmi", "c_prime"),
                 path_fit(pdff ~ bmi, "bmi", "c")), "figure4_male_paths")
# Model 59 allows sex to moderate the a, b and direct paths.
# Report the interaction coefficients and a pooled case-bootstrap contrast.
{
  m <- "vfa"
  x <- transform(rbind(by_sex$male, by_sex$female), sex = factor(sex, levels = c("female", "male")))
  mediator_fit <- lm(as.formula(paste(m, "~ bmi * sex")), data = x)
  outcome_fit <- lm(as.formula(paste("pdff ~ (bmi +", m, ") * sex")), data = x)
  terms_table <- function(fit, outcome) {
    sm <- coef(summary(fit))
    ci <- confint(fit)
    data.frame(outcome = outcome, term = rownames(sm), B = sm[, 1], se = sm[, 2],
               low95 = ci[, 1], high95 = ci[, 2], p = sm[, 4], row.names = NULL)
  }
  save_table(rbind(terms_table(mediator_fit, m), terms_table(outcome_fit, "pdff")),
             paste0("model59_", m, "_paths"))
  indirect <- function(x) {
    g <- split(x, x$sex)
    ab <- vapply(g, function(s) unname(effects(s, m)["indirect"]), numeric(1))
    c(ab, male_minus_female = unname(ab["male"] - ab["female"]))
  }
  set.seed(123)
  draws <- replicate(10000L, indirect(x[sample.int(nrow(x), replace = TRUE), ]))
  ci <- t(apply(draws, 1, quantile, probs = c(.025, .975)))
  point <- indirect(x)
  save_table(data.frame(group = names(point), estimate = unname(point),
                        low95 = ci[, 1], high95 = ci[, 2]), paste0("model59_", m, "_effects"))
}

# Figure 5. The same 76 male participants enter both regressions.
male <- by_sex$male
draw_figure5 <- function() {
  par(mfrow = c(1, 2), mar = c(4.5, 4.7, 2.8, 1))
  plot(male$bmi, male$vfa, pch = 21, bg = "grey75", col = "grey25",
       xlab = expression(BMI~(kg/m^2)), ylab = expression(VFA~(cm^3)),
       main = "A   Path a")
  abline(lm(vfa ~ bmi, data = male), lwd = 2)
  rv <- resid(lm(vfa ~ bmi, data = male))
  ry <- resid(lm(pdff ~ bmi, data = male))
  plot(rv, ry, pch = 21, bg = "grey75", col = "grey25",
       xlab = expression("BMI-adjusted VFA residual"~(cm^3)),
       ylab = "BMI-adjusted MRI-PDFF residual (pp)", main = "B   Path b")
  abline(lm(ry ~ rv), lwd = 2)
}
pdf(file.path(out, "Figure_5.pdf"), width = 10, height = 4.8)
draw_figure5()
invisible(dev.off())
png(file.path(out, "Figure_5.png"), width = 10, height = 4.8, units = "in", res = 300)
draw_figure5()
invisible(dev.off())

# Run the official model 59 if PROCESS is loaded or its R script was supplied.
# The same model equations and a pooled case bootstrap are also fitted above.
if (length(args) >= 2L) source(args[2])
if (exists("process", mode = "function")) {
  # The original PROCESS workspace listed males first and preserved order within sex.
  analysis_data <- transform(rbind(by_sex$male, by_sex$female), Male = as.integer(sex == "male"))
  report <- capture.output(process(data = analysis_data, x = "bmi", m = "vfa",
                                   y = "pdff", w = "Male", model = 59,
                                   boot = 10000, seed = 123))
  writeLines(report, file.path(out, "PROCESS59_vfa.txt"))
  run_process4 <- function(x, mediator, label) {
    lines <- capture.output(process(data = x, x = "bmi", m = mediator, y = "pdff",
                                    model = 4, stand = 1, total = 1,
                                    boot = 10000, seed = 123))
    writeLines(lines, file.path(out, paste0("PROCESS4_", label, ".txt")))
  }
  run_process4(by_sex$male, "vfa", "male_vfa")
  run_process4(by_sex$female, "vfa", "female_vfa")
  run_process4(by_sex$male, "vfai", "male_vfai")
} else {
  message("Base-R model 59 completed. Supply the official process.R to also obtain the PROCESS report.")
}
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
