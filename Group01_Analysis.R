# SDS 207 | Social-media hours and mental-health scores in synthetic profiles
# Group 1 | Practice section 03p
# Run with Rscript Group01_Analysis.R or source("Group01_Analysis.R").
# Public Kaggle data, Beta-Binomial comparison, continuous-hours Bayesian model,
# held-out scoring and two explicitly documented example mechanisms.
# Base R only. Model seed 2026. Separate documented simulation seed 417.
# The shared baseline builds on the team's submitted sections (see README).

# -----------------------------------------------------------------------------
# 0. SETUP: seed, shared constants, folders                    (owner: Amira)
# -----------------------------------------------------------------------------
set.seed(2026)

# Resolve both Rscript and source() calls without changing the working directory.
locate_script <- function() {
  for (frame in rev(sys.frames())) {
    path <- frame$ofile
    if (is.character(path) && length(path) == 1 && file.exists(path)) {
      return(normalizePath(path, mustWork = TRUE))
    }
  }
  args <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  # Rscript can encode spaces in its --file argument. Prefer the literal path.
  paths <- unique(c(args, gsub("~+~", " ", args, fixed = TRUE)))
  paths <- paths[file.exists(paths)]
  if (length(paths)) return(normalizePath(paths[1]))
  # Line-by-line runs in RStudio ("Run" / "Run All"): use the file open in the editor.
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    path <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (is.character(path) && length(path) == 1 && nzchar(path) && file.exists(path)) {
      return(normalizePath(path, mustWork = TRUE))
    }
  }
  NA_character_   # last resort: the working directory is used below
}
script_file <- locate_script()
project_dir <- if (is.na(script_file)) getwd() else dirname(script_file)
group_stem <- if (is.na(script_file)) "Group01" else sub("_Analysis.*$", "", tools::file_path_sans_ext(basename(script_file)))
# The last alias accepts the raw filename from the earlier project draft.
candidate_names <- unique(c(paste0(group_stem, "_Data.csv"), "Group01_Data.csv",
                            "AI_SocialMedia_Student_Dataset.csv", "GroupXX_Data.csv"))
candidates <- file.path(project_dir, candidate_names)
available <- candidates[file.exists(candidates)]
if (!length(available)) stop("Put the group's raw CSV next to the R file, or setwd() to the ",
                             "folder that contains it. Expected: ",
                             paste(candidate_names, collapse = ", "))
if (length(unique(tools::md5sum(available))) > 1) {
  stop("Input names resolve to different raw data files. Keep the intended version.")
}
data_file <- available[1]
expected_md5 <- "ed2af3dc73db4fd8719793560bb7b1c9"
if (unname(tools::md5sum(data_file)) != expected_md5) {
  warning("Raw file bytes differ from Kaggle version 1. Review the source and reconciliation table.")
}
result_dir <- file.path(project_dir, "results")
figure_dir <- file.path(project_dir, "figures")
dir.create(result_dir, showWarnings = FALSE)
dir.create(figure_dir, showWarnings = FALSE)
save_table <- function(x, name) {
  write.csv(x, file.path(result_dir, name), row.names = FALSE, na = "")
}

hours_cut  <- 4.5                  # sample median split, NOT a health guideline
score_cut  <- 75                   # exploratory cutoff, NOT a clinical one
n_draws    <- 100000
prior_main <- c(a = 1,  b = 1)     # Beta(1,1)
prior_alt  <- c(a = 10, b = 10)    # Beta(10,10), centred at 0.5
cred_level <- 0.95

# Shared object names used below (do not rename):
#   dat ; n_low, y_low, n_high, y_high ; post_low, post_high ;
#   draws_low, draws_high ; summ_main, summ_alt


# -----------------------------------------------------------------------------
# 1. DATA IMPORT, AUDIT, CLEANING, GROUPS               (owner: Bekturgan)
#    Adapted from 01_Bekturgan_Data_Preparation.R (same logic and checks)
# -----------------------------------------------------------------------------
raw <- read.csv(data_file, stringsAsFactors = FALSE, check.names = FALSE,
                colClasses = "character", na.strings = c("", "NA", "NaN", "NULL"))
expected <- c("Student_ID", "Age", "Gender", "Education_Level",
              "Daily_Social_Media_Hours", "Daily_AI_Tool_Usage_Hours", "Sleep_Hours",
              "Physical_Activity_Hours", "Mental_Health_Score", "Physical_Health_Score")
if (!identical(names(raw), expected)) stop("CSV columns differ from the documented source file.")

missing_cells <- sapply(raw, function(x) sum(is.na(x) | trimws(x) == "", na.rm = TRUE))
save_table(data.frame(variable = names(raw), missing_or_blank = missing_cells),
           "missing_values.csv")
if (sum(missing_cells) > 0) stop("Missing values require a documented decision.")
duplicate_rows <- sum(duplicated(raw))
duplicate_ids  <- sum(duplicated(raw$Student_ID))
if (duplicate_rows > 0 || duplicate_ids > 0) stop("Duplicate rows or IDs require review.")

dat <- raw
numeric_columns <- c("Age", "Daily_Social_Media_Hours", "Daily_AI_Tool_Usage_Hours",
                     "Sleep_Hours", "Physical_Activity_Hours", "Mental_Health_Score",
                     "Physical_Health_Score")
for (v in numeric_columns) {
  dat[[v]] <- suppressWarnings(as.numeric(raw[[v]]))
  if (any(!is.finite(dat[[v]]))) stop(paste("Non-numeric or non-finite value in", v))
}
hour_columns <- grep("Hours$", names(dat), value = TRUE)
hour_flags  <- sum(sapply(dat[hour_columns], function(x) sum(x < 0 | x > 24)))
score_flags <- sum(sapply(dat[c("Mental_Health_Score", "Physical_Health_Score")],
                          function(x) sum(x < 0 | x > 100)))
age_flags   <- sum(dat$Age < 0 | dat$Age > 120 | dat$Age != floor(dat$Age))
if (hour_flags + age_flags > 0) stop("Age or hour values require review.")
if (score_flags > 0) warning("Scores outside 0-100 require review; scale is undocumented.")

# Unusual values are FLAGGED for review, not removed (no exclusions).
unusual <- data.frame(Student_ID = character(), variable = character(), value = numeric(),
                      lower_IQR_fence = numeric(), upper_IQR_fence = numeric())
for (v in numeric_columns) {
  qs <- quantile(dat[[v]], c(0.25, 0.75), names = FALSE)
  fences <- qs + c(-1.5, 1.5) * diff(qs)
  idx <- which(dat[[v]] < fences[1] | dat[[v]] > fences[2])
  if (length(idx)) unusual <- rbind(unusual, data.frame(
    Student_ID = dat$Student_ID[idx], variable = v, value = dat[[v]][idx],
    lower_IQR_fence = fences[1], upper_IQR_fence = fences[2]))
}
save_table(unusual, "unusual_values_for_review.csv")
save_table(data.frame(Student_ID = character(), reason = character()), "exclusions_log.csv")

save_table(do.call(rbind, lapply(numeric_columns, function(v) {
  x <- dat[[v]]
  data.frame(variable = v, n = length(x), mean = mean(x), sd = sd(x), min = min(x),
             q25 = unname(quantile(x, 0.25)), median = median(x),
             q75 = unname(quantile(x, 0.75)), max = max(x))
})), "numeric_summary.csv")
save_table(do.call(rbind, lapply(c("Gender", "Education_Level"), function(v) {
  t <- table(dat[[v]])
  data.frame(variable = v, category = names(t), n = as.integer(t))
})), "category_counts.csv")

# Primary comparison: groups and outcome
dat$Usage_Group <- factor(ifelse(dat$Daily_Social_Media_Hours <= hours_cut, "Lower", "Higher"),
                          levels = c("Lower", "Higher"))
dat$High_Mental_Health <- as.integer(dat$Mental_Health_Score >= score_cut)

group_counts <- do.call(rbind, lapply(levels(dat$Usage_Group), function(g) {
  x <- dat[dat$Usage_Group == g, ]
  data.frame(group = g, n = nrow(x), y = sum(x$High_Mental_Health),
             failures = nrow(x) - sum(x$High_Mental_Health),
             observed_proportion = mean(x$High_Mental_Health))
}))
save_table(group_counts, "group_counts.csv")
save_table(dat, "analysis_ready_data.csv")

# Shared names used by all later sections
n_low  <- group_counts$n[1];  y_low  <- group_counts$y[1]
n_high <- group_counts$n[2];  y_high <- group_counts$y[2]

# Reconciliation with the proposal: stops the script if anything differs
reference <- data.frame(
  check    = c("N", "Raw columns", "Median hours", "Lower n", "Lower y", "Higher n", "Higher y"),
  expected = c(16000, 10, 4.5, 8014, 4661, 7986, 2451),
  observed = c(nrow(raw), ncol(raw), median(dat$Daily_Social_Media_Hours),
               n_low, y_low, n_high, y_high))
reference$matches <- reference$expected == reference$observed
save_table(reference, "proposal_reconciliation.csv")
if (!all(reference$matches)) stop("The data file does not reproduce the proposal's counts.")
cat("Data audit OK: 16,000 rows retained; proposal counts reproduced.\n")
print(group_counts)

quality <- data.frame(
  measure = c("rows", "columns", "blank or missing cells", "duplicate IDs", "duplicate rows",
              "IQR-flagged cells", "IQR-flagged profiles", "excluded rows"),
  count = c(nrow(raw), ncol(raw), sum(missing_cells), duplicate_ids, duplicate_rows,
            nrow(unusual), length(unique(unusual$Student_ID)), 0))
save_table(quality, "data_quality_summary.csv")



# -----------------------------------------------------------------------------
# 2. DESCRIPTIVE TABLE AND FIGURES 1-3                              (owner: Diana)
#    Table 1 + Figures 1-3 are Diana's versions (base drafts by Bekturgan).
#    All figures are saved twice: figures/*.png (slides) and figures/*.pdf (report).
# -----------------------------------------------------------------------------
draw_plot <- function(name, fun, width = 8, height = 3.6) {
  pdf(file.path(figure_dir, paste0(name, ".pdf")), width = width, height = height)
  fun(); dev.off()
  if (capabilities("png")) {
    # Default device type: "windows" on Windows, "quartz" on macOS, cairo on Linux.
    png(file.path(figure_dir, paste0(name, ".png")), width = width, height = height,
        units = "in", res = 200)
    fun(); dev.off()
  }
}
col_low  <- "#167D8D"; col_high <- "#C46B35"      # lower use / higher use
cols     <- c(col_low, col_high)
src <- paste("Synthetic data (Kaggle: srisyra02, CC0), N = 16,000 profiles.",
             "Not real students; score >= 75 is an exploratory cutoff.")
footer <- function(extra = NULL) {
  mtext(src, side = 1, line = 5.2, adj = 0, cex = 0.6, col = "grey35")
  if (!is.null(extra)) mtext(extra, side = 1, line = 6.0, adj = 0, cex = 0.6, col = "grey35")
}
lo <- dat[dat$Usage_Group == "Lower",  ]
hi <- dat[dat$Usage_Group == "Higher", ]
dat$hi75 <- dat$High_Mental_Health == 1; lo$hi75 <- lo$High_Mental_Health == 1; hi$hi75 <- hi$High_Mental_Health == 1

# ---- Table 1 (Diana, DIA-03) ----
sm <- function(x) {
  e <- table(factor(x$Education_Level, levels = c("High School", "College", "University")))
  c(n = nrow(x), y_score75 = sum(x$hi75), observed_pct = round(100 * mean(x$hi75), 2),
    hours_mean = round(mean(x$Daily_Social_Media_Hours), 2), hours_sd = round(sd(x$Daily_Social_Media_Hours), 2),
    score_mean = round(mean(x$Mental_Health_Score), 2), score_sd = round(sd(x$Mental_Health_Score), 2),
    score_median = round(median(x$Mental_Health_Score), 2),
    age_mean = round(mean(x$Age), 2), age_sd = round(sd(x$Age), 2),
    highschool_n = e[[1]], college_n = e[[2]], university_n = e[[3]])
}
table1 <- cbind(Lower_use = sm(lo), Higher_use = sm(hi), All = sm(dat))
print(table1)
write.csv(table1, file.path(result_dir, "Table1_EDA_summary.csv"))

# ---- Figure 1: hours histogram, split at 4.5 h ----
br <- seq(0, 14, by = 0.5)
h1 <- hist(dat$Daily_Social_Media_Hours, breaks = br, plot = FALSE)   # right-closed: 4.5 stays in lower bin
draw_plot("Fig1_social_media_hours", function() {
  par(mar = c(8, 5, 3, 1), las = 1)
  plot(h1, col = ifelse(h1$breaks[-1] <= hours_cut, col_low, col_high), border = "white",
       main = "Figure 1. Daily social-media use, split into the two usage groups",
       xlab = "Daily_Social_Media_Hours (hours per day)", ylab = "Number of profiles",
       ylim = c(0, max(h1$counts) * 1.22), xlim = c(0, 14))
  abline(v = hours_cut, lty = 2, lwd = 2)
  text(4.65, max(h1$counts) * 1.17, "Cut-off = sample median, 4.5 hours/day", adj = c(0, 1), cex = 0.9)
  text(2.0, max(h1$counts) * 1.17, sprintf("Lower use (<= 4.5 h/day)\nn = %s", format(n_low, big.mark = ",")),
       col = col_low, font = 2, adj = c(0.5, 1))
  text(10, max(h1$counts) * 0.80, sprintf("Higher use (> 4.5 h/day)\nn = %s", format(n_high, big.mark = ",")),
       col = col_high, font = 2, adj = c(0.5, 1))
  footer()
}, width = 10, height = 5.6)

# ---- Figure 2: scores by group, score >= 75 shaded ----
sb <- seq(30, 95, by = 2.5)
panel <- function(x, col, lab, y, n, show_cut_label = FALSE) {
  h <- hist(x$Mental_Health_Score, breaks = sb, right = FALSE, plot = FALSE)   # left-closed: 75.0 starts a bin
  plot(NA, xlim = c(30, 95), ylim = c(0, 1250), xlab = "", ylab = "Profiles", main = "", xaxs = "i")
  for (i in seq_along(h$counts)) {
    rect(h$breaks[i], 0, h$breaks[i + 1], h$counts[i], border = "white",
         col = adjustcolor(col, alpha.f = if (h$breaks[i] >= score_cut) 1 else 0.35))
  }
  abline(v = score_cut, lty = 2, lwd = 2)
  text(32, 1200, sprintf("%s, n = %s\nscore >= 75: %s of %s (%.1f%%)", lab, format(n, big.mark = ","),
                         format(y, big.mark = ","), format(n, big.mark = ","), 100 * y / n),
       col = col, font = 2, adj = c(0, 1))
  if (show_cut_label) text(74.5, 1200, "exploratory cut-off = 75", adj = c(1, 1), cex = 0.85)
}
draw_plot("Fig2_scores_by_group", function() {
  par(mfrow = c(2, 1), mar = c(1.5, 5, 2.5, 1), oma = c(7, 0, 0, 0), las = 1)
  panel(lo, col_low,  "Lower use (<= 4.5 h/day)",  y_low,  n_low,  TRUE)
  title("Figure 2. Mental-health scores by usage group (dark bars = score >= 75)", line = 0.8)
  par(mar = c(4, 5, 0.5, 1))
  panel(hi, col_high, "Higher use (> 4.5 h/day)", y_high, n_high)
  mtext("Mental_Health_Score (scale and construction undocumented)", side = 1, line = 2.6)
  mtext(src, side = 1, line = 5.2, adj = 0, cex = 0.6, col = "grey35")
  mtext(sprintf("Group means: %.1f (lower use) vs %.1f (higher use).",
                mean(lo$Mental_Health_Score), mean(hi$Mental_Health_Score)),
        side = 1, line = 6.0, adj = 0, cex = 0.6, col = "grey35")
}, width = 10, height = 5.6)

# ---- Figure 3: observed shares with denominators (data only, no model) ----
p_obs <- c(y_low / n_low, y_high / n_high)
draw_plot("Fig3_observed_success_share", function() {
  par(mar = c(10, 5, 3, 1), las = 1)
  b <- barplot(100 * p_obs, col = cols, ylim = c(0, 100), width = 0.55, space = c(0.6, 1.4),
               names.arg = c(sprintf("Lower use\n(<= 4.5 h/day)\nn = %s", format(n_low, big.mark = ",")),
                             sprintf("Higher use\n(> 4.5 h/day)\nn = %s", format(n_high, big.mark = ","))),
               ylab = "Profiles with Mental_Health_Score >= 75 (%)",
               main = "Figure 3. Observed share with score >= 75 (data only, no model)")
  text(b, 100 * p_obs + 5, sprintf("%.2f%%\n(%s of %s)", 100 * p_obs,
       format(c(y_low, y_high), big.mark = ","), format(c(n_low, n_high), big.mark = ",")), font = 2)
  mtext(src, side = 1, line = 7.2, adj = 0, cex = 0.6, col = "grey35")
  mtext("Observed y/n in this file; the posterior (Figure 4) adds model uncertainty.", side = 1, line = 8.0,
        adj = 0, cex = 0.6, col = "grey35")
}, width = 10, height = 5.6)


# -----------------------------------------------------------------------------
# 3. BAYESIAN MODEL AND POSTERIOR                              (owner: Dimash)
# -----------------------------------------------------------------------------
# Conjugate update: theta_g | y ~ Beta(a + y_g, b + n_g - y_g)
posterior_summary <- function(y_low, n_low, y_high, n_high, prior, level = cred_level) {
  a <- prior[["a"]]; b <- prior[["b"]]
  p_low  <- c(a = a + y_low,  b = b + n_low  - y_low)
  p_high <- c(a = a + y_high, b = b + n_high - y_high)
  d_low  <- rbeta(n_draws, p_low[["a"]],  p_low[["b"]])
  d_high <- rbeta(n_draws, p_high[["a"]], p_high[["b"]])
  diff   <- d_low - d_high
  pr     <- c((1 - level) / 2, 1 - (1 - level) / 2)
  one <- function(x) c(mean = mean(x), median = median(x),
                       lower = unname(quantile(x, pr[1])), upper = unname(quantile(x, pr[2])))
  tab <- data.frame(quantity = c("theta_low", "theta_high", "theta_low - theta_high"),
                    rbind(one(d_low), one(d_high), one(diff)))
  params <- list(p_low, p_high)
  for (j in 1:2) {
    u <- params[[j]]
    tab[j, c("mean", "median", "lower", "upper")] <- as.list(c(
      u[["a"]] / sum(u), qbeta(c(.5, pr), u[["a"]], u[["b"]])))
  }
  tab$mean[3] <- tab$mean[1] - tab$mean[2]
  list(post_low = p_low, post_high = p_high, draws_low = d_low, draws_high = d_high,
       table = tab, prob_low_gt_high = mean(diff > 0))
}

res_main   <- posterior_summary(y_low, n_low, y_high, n_high, prior_main)
post_low   <- res_main$post_low;   post_high  <- res_main$post_high
draws_low  <- res_main$draws_low;  draws_high <- res_main$draws_high
summ_main  <- res_main$table

cat("\nPosterior parameters, Beta(1,1) prior:\n")
print(rbind(low = post_low, high = post_high))
# Expected: low Beta(4662, 3354); high Beta(2452, 5536)
stopifnot(post_low[["a"]] == 4662, post_low[["b"]] == 3354,
          post_high[["a"]] == 2452, post_high[["b"]] == 5536)
print(summ_main)
cat("P(theta_low > theta_high | data) approx.", res_main$prob_low_gt_high, "\n")
# If this prints 1: report "approximately 1 (simulation estimate; no draw
# had theta_low <= theta_high)", not absolute certainty.
save_table(summ_main, "posterior_summary_beta11.csv")



# A five-percentage-point benchmark is illustrative and has no clinical interpretation.
delta_main <- draws_low - draws_high
p_gt_005   <- mean(delta_main > 0.05)
cat("P(theta_low - theta_high > 0.05 | data) approx.", p_gt_005, "\n")
save_table(data.frame(threshold_pp = 5, P_delta_gt_threshold = p_gt_005,
                      note = "simulation estimate; illustrative threshold"),
           "practical_importance.csv")


# -----------------------------------------------------------------------------
# 4. PRIOR SENSITIVITY AND MODEL CHECKS (owner: Dana; DAN-01 ... DAN-05)
# -----------------------------------------------------------------------------
# Predeclared plan: 4, 4.5, 5 hours (near the median); 70, 75, 80 scores
# (near the exploratory score threshold). All 9 combinations; no selection.
# Symmetric priors shrink toward 0.5; Beta(100,100) is a stress test.
# Both checks describe the synthetic file only. No new seed here: the draws
# continue the shared random stream started by set.seed(2026) in Section 0.
prior_stress <- c(a = 100, b = 100)
res_alt <- posterior_summary(y_low, n_low, y_high, n_high, prior_alt)
res_stress <- posterior_summary(y_low, n_low, y_high, n_high, prior_stress)
summ_alt <- res_alt$table
# Group means/intervals exact; delta interval and directional probabilities MC.
dana_summary <- function(res, label) {
  tab <- res$table
  for (i in 1:2) {
    p <- list(res$post_low, res$post_high)[[i]]
    tab[i, c("mean", "median", "lower", "upper")] <- as.list(c(
      p[["a"]]/sum(p), qbeta(c(.5,.025,.975), p[["a"]], p[["b"]])))
  }
  dd <- res$draws_low - res$draws_high
  tab$mean[3] <- res$post_low[["a"]]/sum(res$post_low) - res$post_high[["a"]]/sum(res$post_high)
  data.frame(prior = label, tab, P_low_gt_high = mean(dd > 0),
             P_high_gt_low = mean(dd < 0))
}
sensitivity <- rbind(dana_summary(res_main, "Beta(1,1)"),
                     dana_summary(res_alt, "Beta(10,10)"),
                     dana_summary(res_stress, "Beta(100,100)"))
print(sensitivity); save_table(sensitivity, "prior_sensitivity.csv")
draw_plot("Fig6_prior_sensitivity", function() {
  t <- sensitivity[sensitivity$quantity == "theta_low - theta_high", ]
  par(mar = c(4.5, 7, 3, 1), las = 1)
  plot(t$mean, 3:1, xlim = range(t$lower, t$upper), ylim = c(.6,3.4),
       yaxt = "n", pch = 19, col = cols[1], xlab = "Difference in model probabilities",
       ylab = "", main = "Figure 6. Prior sensitivity of the difference (synthetic data)")
  axis(2, at = 3:1, labels = t$prior, las = 1)
  segments(t$lower, 3:1, t$upper, 3:1, col = cols[1], lwd = 2)
})

# DAN-03: replicate each group's count conditional on posterior theta draws.
ppc_low <- rbinom(n_draws, n_low, draws_low)
ppc_high <- rbinom(n_draws, n_high, draws_high)
ppc_row <- function(g, n, y, sim) {
  ci <- quantile(sim, c(.025,.975), names = FALSE)
  data.frame(group=g,n=n,observed=y,predictive_mean=mean(sim),
             lower=ci[1],upper=ci[2], P_rep_ge_observed=mean(sim>=y),
             P_rep_le_observed=mean(sim<=y))
}
ppc_table <- rbind(ppc_row("Lower",n_low,y_low,ppc_low),
                   ppc_row("Higher",n_high,y_high,ppc_high))
print(ppc_table); save_table(ppc_table,"posterior_predictive_groups.csv")
draw_plot("Fig7_posterior_predictive_totals", function() {
  par(mfrow=c(1,2),mar=c(4.5,4.5,3,1),las=1)
  for (i in 1:2) {
    sim <- list(ppc_low,ppc_high)[[i]]; obs <- c(y_low,y_high)[i]
    hist(sim, breaks=50, col=c("#C6E2E6","#F2D3BE")[i],border="white",
         main=c("Lower group (<=4.5 h)","Higher group (>4.5 h)")[i],
         xlab="Replicated count with score >= 75")
    abline(v=obs,col="firebrick",lwd=2)
    legend("topright",paste("Observed =",obs),col="firebrick",lwd=2,bty="n",cex=.8)
  }
}, width=9,height=4)
# Matching fitted totals is weak evidence: the same counts fitted theta.

# DAN-04 and proposal extension: actual CSV rows are required.
if (exists("dat") && is.data.frame(dat) && all(c("Daily_Social_Media_Hours",
    "Mental_Health_Score") %in% names(dat))) {
  h <- dat$Daily_Social_Media_Hours; s <- dat$Mental_Health_Score
  stopifnot(all(is.finite(h)), all(is.finite(s)))
  # Refit all nine combinations using baseline prior, independently by group.
  alt_cutoffs <- expand.grid(hours=c(4,4.5,5),score=c(70,75,80))
  cutoff_table <- do.call(rbind,lapply(seq_len(nrow(alt_cutoffs)),function(i) {
    hc <- alt_cutoffs$hours[i]; sc <- alt_cutoffs$score[i]
    low <- h<=hc; good <- s>=sc
    nl <- sum(low); nh <- sum(!low); yl <- sum(low & good); yh <- sum(!low & good)
    if (min(nl,nh)==0) stop("Empty group at a predeclared cutoff")
    rr <- if (hc == hours_cut && sc == score_cut) res_main else
      posterior_summary(yl,nl,yh,nh,prior_main)
    tt <- dana_summary(rr,"Beta(1,1)")
    data.frame(hours=hc,score=sc,n_low=nl,y_low=yl,n_high=nh,y_high=yh,
      theta_low=tt$mean[1],low_CrI_lower=tt$lower[1],low_CrI_upper=tt$upper[1],
      theta_high=tt$mean[2],high_CrI_lower=tt$lower[2],high_CrI_upper=tt$upper[2],
      delta_mean=tt$mean[3],delta_lower=tt$lower[3],delta_upper=tt$upper[3],
      P_low_gt_high=tt$P_low_gt_high[3],P_high_gt_low=tt$P_high_gt_low[3])
  }))
  print(cutoff_table); save_table(cutoff_table,"cutoff_sensitivity.csv")
  draw_plot("Fig9_cutoff_sensitivity",function() {
    t <- cutoff_table; lab <- paste(t$hours,"h / score",t$score)
    par(mar=c(4.5,9,3,1),las=1)
    plot(t$delta_mean,9:1,xlim=range(0,t$delta_lower,t$delta_upper),ylim=c(.5,9.5),
         yaxt="n",pch=19,col=cols[1],xlab="Difference in model probabilities",ylab="",
         main="Figure 9. All nine predeclared cutoffs (synthetic data)")
    axis(2,at=9:1,labels=lab,las=1,cex.axis=.8); abline(v=0,lty=2)
    segments(t$delta_lower,9:1,t$delta_upper,9:1,col=cols[1],lwd=2)
  },width=8,height=5)

  # Within-group predictive check: four contiguous hour bands, approximately
  # equal counts. Boundaries use exposure only; equal hours never split.
  # Choose nearest cumulative quartile among feasible distinct-hour splits.
  make_bands <- function(x) {
    u <- sort(unique(x)); k <- length(u)
    if(k<4) stop("Fewer than four distinct hour values in a usage group")
    cum <- cumsum(tabulate(match(x,u),nbins=k)); cuts <- integer(3); prev <- 0L
    for(j in 1:3) {
      cand <- seq.int(prev+1L,k-(4L-j))
      cuts[j] <- cand[which.min(abs(cum[cand]-length(x)*j/4))]; prev <- cuts[j]
    }
    cut(x,breaks=c(-Inf,u[cuts],Inf),labels=FALSE,right=TRUE)
  }
  band_check <- function(g, idx, theta) {
    hh <- h[idx]; gg <- s[idx]>=score_cut; band <- make_bands(hh)
    obs <- sapply(1:4,function(j) sum(gg[band==j]))
    nn <- tabulate(band,nbins=4)
    # Shared theta per draw preserves dependence of replicated band counts.
    rep <- sapply(nn,function(k) rbinom(n_draws,k,theta))
    expected <- outer(theta,nn); variance <- outer(theta*(1-theta),nn)
    Tobs <- rowSums((matrix(obs,n_draws,4,byrow=TRUE)-expected)^2/variance)
    Trep <- rowSums((rep-expected)^2/variance)
    tab <- do.call(rbind,lapply(1:4,function(j) {
      t <- ppc_row(g,nn[j],obs[j],rep[,j]); t$band <- j
      t$min_hours <- min(hh[band==j]); t$max_hours <- max(hh[band==j]); t
    }))
    list(table=tab, p=mean(Trep>=Tobs), exceedances=sum(Trep>=Tobs),
         Tobs_mean=mean(Tobs), Trep_mean=mean(Trep))
  }
  bl <- band_check("Lower",h<=hours_cut,draws_low)
  bh <- band_check("Higher",h>hours_cut,draws_high)
  bands <- rbind(bl$table,bh$table)
  bands$observed_rate <- bands$observed/bands$n
  bands$predicted_rate <- bands$predictive_mean/bands$n
  bands$lower_rate <- bands$lower/bands$n; bands$upper_rate <- bands$upper/bands$n
  bands$outside_pointwise_95_PI <- bands$observed<bands$lower | bands$observed>bands$upper
  band_discrepancy <- data.frame(group=c("Lower","Higher"), Bayesian_p=c(bl$p,bh$p),
    exceedances=c(bl$exceedances,bh$exceedances), draws=n_draws,
    Tobs_mean=c(bl$Tobs_mean,bh$Tobs_mean), Trep_mean=c(bl$Trep_mean,bh$Trep_mean))
  print(bands); print(band_discrepancy)
  save_table(bands,"posterior_predictive_hour_bands.csv")
  save_table(band_discrepancy,"posterior_predictive_band_discrepancy.csv")
  draw_plot("Fig8_posterior_predictive_hour_bands",function() {
    par(mfrow=c(1,2),mar=c(5,4.5,3,1),las=1)
    for(g in c("Lower","Higher")) {
      t <- bands[bands$group==g,]; lab <- paste(t$min_hours,t$max_hours,sep="-")
      plot(1:4,t$predicted_rate,ylim=c(0,1),xaxt="n",pch=19,col=cols[1],
           main=paste(g,"use"),xlab="Hour bands (hours/day)",ylab="Proportion with score >=75")
      axis(1,at=1:4,labels=lab,cex.axis=.8)
      segments(1:4,t$lower_rate,1:4,t$upper_rate,col=cols[1],lwd=2)
      points(1:4,t$observed_rate,col="firebrick",pch=4,lwd=2,cex=1.3)
      legend("topright",c("Predictive mean / 95% PI","Observed"),pch=c(19,4),
             col=c(cols[1],"firebrick"),bty="n",cex=.7)
    }
  },width=10,height=4)
  # Pointwise intervals are not simultaneous; discrepancy is descriptive,
  # not a proof of independence. Extreme p or systematic deviations suggest
  # that constant theta within each group may be inadequate.
} else {
  stop("CSV data unavailable for cutoff and hour-band checks.")
}
# DAN-05: unknown generator, score construction and within-group heterogeneity;
# assumed independence; threshold binning; association only, no clinical inference.


# -----------------------------------------------------------------------------
# 5. POSTERIOR FIGURES 4-5                          (owner: Diana, with Dimash)
# -----------------------------------------------------------------------------
aL <- post_low[["a"]];  bL <- post_low[["b"]]
aH <- post_high[["a"]]; bH <- post_high[["b"]]
crL <- qbeta(c(0.025, 0.975), aL, bL); crH <- qbeta(c(0.025, 0.975), aH, bH)
mL <- aL / (aL + bL); mH <- aH / (aH + bH)
x <- seq(0.26, 0.62, length.out = 2000)
draw_plot("Fig4_posterior_densities", function() {
  par(mar = c(8, 5, 3, 1), las = 1)
  plot(NA, xlim = c(0.26, 0.62), ylim = c(-10, 100), yaxt = "n",
       xlab = expression(theta ~ "= model probability that Mental_Health_Score >= 75"),
       ylab = "Posterior density",
       main = expression("Figure 4. Posterior distributions of " * theta * " for each usage group (Beta(1,1) prior)"))
  axis(2, at = seq(0, 100, 20))
  draw_one <- function(a, b, cr, m, col, lab, tx, adj) {
    xs <- seq(cr[1], cr[2], length.out = 300)
    polygon(c(cr[1], xs, cr[2]), c(0, dbeta(xs, a, b), 0), col = adjustcolor(col, alpha.f = 0.30), border = NA)
    lines(x, dbeta(x, a, b), col = col, lwd = 3)
    segments(cr[1], -5, cr[2], -5, col = col, lwd = 6, lend = 1)
    points(m, -5, pch = 21, bg = "white", col = col, lwd = 2, cex = 1.5)
    text(tx, 48, sprintf("%s: Beta(%s, %s)\nmean %.4f\n95%% CrI [%.4f, %.4f]", lab,
         format(a, big.mark = ","), format(b, big.mark = ","), m, cr[1], cr[2]),
         col = col, font = 2, adj = adj, cex = 0.9)
  }
  draw_one(aL, bL, crL, mL, col_low,  "Lower use",  mL - 0.012, c(1, 0.5))
  draw_one(aH, bH, crH, mH, col_high, "Higher use", mH + 0.012, c(0, 0.5))
  arrows(mL, 92, mH, 92, code = 3, length = 0.08, lwd = 1.5)
  text((mL + mH) / 2, 95, sprintf("difference in means = %.1f percentage points", 100 * (mL - mH)), cex = 0.9)
  footer("Shaded area / thick bar = 95% credible interval; circle = posterior mean. The two intervals do not overlap.")
}, width = 10, height = 5.6)

delta <- draws_low - draws_high
d_ci  <- quantile(delta, c(0.025, 0.975))
delta_density <- density(delta, from = .24, to = .31, n = 501)
save_table(data.frame(delta = delta_density$x, density = delta_density$y),
           "difference_density.csv")
cat(sprintf("delta: mean %.4f, SD %.4f, 95%% CrI [%.4f, %.4f], draws > 0: %d of %d\n",
            mean(delta), sd(delta), d_ci[1], d_ci[2], sum(delta > 0), n_draws))
draw_plot("Fig5_posterior_difference", function() {
  par(mar = c(8, 5, 3, 1), las = 1)
  hist(delta, breaks = seq(0.20, 0.34, by = 0.0025), freq = FALSE, col = adjustcolor("#6B6B8D", 0.55), border = "white",
       xlim = c(-0.01, 0.335), ylim = c(0, 66),
       xlab = expression(delta == theta[low] - theta[high] ~ "(difference in probability)"),
       ylab = "Posterior density", main = "Figure 5. Posterior of the difference between the groups")
  abline(v = 0, lty = 2, lwd = 2); text(0.004, 58, "0 = no difference", adj = c(0, 0.5), cex = 0.85)
  rect(d_ci[1], 0, d_ci[2], 2.6, col = "grey15", border = NA)
  text(mean(delta), 58, sprintf("mean %.1f pp\n95%% CrI [%.1f, %.1f] pp", 100 * mean(delta), 100 * d_ci[1], 100 * d_ci[2]),
       font = 2, cex = 0.9)
  footer(sprintf("%s posterior draws (seed 2026). Black bar = 95%% credible interval. Draws > 0: %s of %s.",
                 format(n_draws, big.mark = ","), format(sum(delta > 0), big.mark = ","), format(n_draws, big.mark = ",")))
}, width = 10, height = 5.6)


# 6. Continuous-hours extension. This was added after examining the group check.
# The likelihood is evaluated for each distinct exposure, with binomial counts.
# Priors: alpha ~ Normal(0, 1.5^2), beta ~ Normal(0, 0.5^2) per hour.
# A two-dimensional posterior grid avoids a Markov chain or extra R packages.
log_one_plus_exp <- function(x) pmax(x, 0) + log1p(exp(-abs(x)))

hour_summary <- function(hours, outcome) {
  values <- sort(unique(hours))
  index <- match(hours, values)
  data.frame(x = values - hours_cut,
             n = tabulate(index, length(values)),
             y = tabulate(index[outcome == 1], length(values)))
}

fit_hours <- function(hours, outcome, resolution = 101, slope_sd = 0.5) {
  g <- hour_summary(hours, outcome)
  design <- cbind(1, g$x)
  prior_precision <- diag(c(1 / 1.5^2, 1 / slope_sd^2))
  objective <- function(par) {
    eta <- drop(design %*% par)
    sum(g$n * log_one_plus_exp(eta) - g$y * eta) +
      drop(crossprod(par, prior_precision %*% par)) / 2
  }
  gradient <- function(par) {
    drop(crossprod(design, g$n * plogis(design %*% par) - g$y) +
           prior_precision %*% par)
  }
  opt <- optim(c(0, 0), objective, gradient, method = "BFGS",
               control = list(reltol = 1e-12))
  if (opt$convergence != 0) stop("Continuous-hours posterior mode failed.")
  p <- drop(plogis(design %*% opt$par))
  precision <- crossprod(design, design * (g$n * p * (1 - p))) + prior_precision
  scale <- sqrt(diag(solve(precision)))
  a <- opt$par[1] + seq(-7, 7, length.out = resolution) * scale[1]
  b <- opt$par[2] + seq(-7, 7, length.out = resolution) * scale[2]
  log_likelihood <- vapply(b, function(slope) {
    eta <- outer(g$x * slope, a, "+")
    drop(crossprod(g$y, eta) - crossprod(g$n, log_one_plus_exp(eta)))
  }, numeric(length(a)))
  log_posterior <- log_likelihood +
    outer(dnorm(a, 0, 1.5, log = TRUE), dnorm(b, 0, slope_sd, log = TRUE), "+")
  w <- exp(log_posterior - max(log_posterior))
  w <- w / sum(w)
  border <- matrix(FALSE, nrow(w), ncol(w))
  border[c(1, nrow(w)), ] <- TRUE
  border[, c(1, ncol(w))] <- TRUE
  if (sum(w[border]) > 1e-6) stop("Posterior grid needs wider bounds.")
  grid <- expand.grid(alpha = a, beta = b)
  grid$weight <- as.vector(w)
  list(grid = grid, edge_mass = sum(w[border]), resolution = resolution)
}

# Linear interpolation through cumulative mid-cell probabilities.
grid_summary <- function(x, w) {
  ids <- order(x)
  x <- x[ids]; w <- w[ids]
  u <- unique(x)
  mass <- as.vector(rowsum(w, match(x, u), reorder = FALSE))
  mid <- cumsum(mass) - mass / 2
  q <- approx(mid, u, xout = c(.025, .975), rule = 2, ties = "ordered")$y
  c(mean = sum(x * w), lower = q[1], upper = q[2])
}

probability_at <- function(model, hour) {
  grid <- model$grid
  grid_summary(plogis(grid$alpha + grid$beta * (hour - hours_cut)), grid$weight)
}

fit <- fit_hours(h, as.integer(s >= score_cut))
coarse <- fit_hours(h, as.integer(s >= score_cut), resolution = 61)
grid <- fit$grid
logit_stats <- function(model) {
  z <- model$grid
  ans <- rbind(alpha = grid_summary(z$alpha, z$weight),
               beta_per_hour = grid_summary(z$beta, z$weight),
               odds_ratio_per_hour = grid_summary(exp(z$beta), z$weight),
               p_at_2h = probability_at(model, 2),
               p_at_4.5h = probability_at(model, 4.5),
               p_at_7h = probability_at(model, 7),
               delta_2h_minus_7h =
                 grid_summary(plogis(z$alpha + z$beta * (2 - hours_cut)) -
                              plogis(z$alpha + z$beta * (7 - hours_cut)), z$weight))
  data.frame(quantity = rownames(ans), ans, row.names = NULL)
}
logit_summary <- logit_stats(fit)
save_table(logit_summary, "continuous_posterior.csv")
coarse_delta <- max(abs(as.matrix(logit_summary[, 2:4]) -
                         as.matrix(logit_stats(coarse)[, 2:4])))
if (coarse_delta > 0.0006) stop("Continuous-hours grid refinement did not agree.")
save_table(data.frame(fine_grid = fit$resolution, coarse_grid = coarse$resolution,
                      fine_border_mass = fit$edge_mass, max_summary_change = coarse_delta),
           "continuous_grid_check.csv")
get_logit_sensitivity <- function(sd) {
  f <- if (sd == 0.5) fit else fit_hours(h, as.integer(s >= score_cut), slope_sd = sd)
  z <- logit_stats(f)
  data.frame(slope_prior_sd = sd, z[z$quantity %in%
    c("odds_ratio_per_hour", "delta_2h_minus_7h"), ])
}
save_table(do.call(rbind, lapply(c(.25, .5, 1), get_logit_sensitivity)),
           "continuous_prior_sensitivity.csv")

plot_hours <- seq(min(h), max(h), by = .1)
curve_values <- t(vapply(plot_hours, function(k) probability_at(fit, k), numeric(3)))
curve_table <- data.frame(hours = plot_hours, curve_values)
save_table(curve_table, "continuous_curve.csv")

# Regenerate outcomes at the actual exposure values in the SAME eight bands.
# A parameter pair is shared by all profiles in each replicate. Conditional
# counts are binomial only among profiles with exactly the same hours.
set.seed(2026)
n_predictive <- 5000L
indices <- sample.int(nrow(grid), n_predictive, replace = TRUE, prob = grid$weight)
a <- grid$alpha[indices]; b <- grid$beta[indices]
band_index <- integer(length(h))
is_low <- h <= hours_cut
band_index[is_low] <- make_bands(h[is_low])
band_index[!is_low] <- 4L + make_bands(h[!is_low])
band_fit <- do.call(rbind, lapply(seq_len(8), function(j) {
  sel <- band_index == j
  hg <- hour_summary(h[sel], as.integer(s[sel] >= score_cut))
  counts <- numeric(n_predictive)
  for (i in seq_len(nrow(hg))) {
    counts <- counts + rbinom(n_predictive, hg$n[i], plogis(a + b * hg$x[i]))
  }
  obs <- sum(s[sel] >= score_cut)
  pi <- quantile(counts, c(.025, .975), names = FALSE, type = 1)
  stopifnot(sum(sel) == bands$n[j], obs == bands$observed[j])
  data.frame(band = j, min_h = min(h[sel]), max_h = max(h[sel]), mean_h = mean(h[sel]),
    n = sum(sel), observed = obs, observed_rate = obs / sum(sel),
    group_mean = bands$predictive_mean[j], group_lower = bands$lower[j],
    group_upper = bands$upper[j], group_outside = bands$outside_pointwise_95_PI[j],
    continuous_mean = mean(counts), continuous_lower = pi[1], continuous_upper = pi[2],
    continuous_outside = obs < pi[1] || obs > pi[2])
}))
save_table(band_fit, "model_comparison_bands.csv")

# Internal prediction check. IDs with suffix divisible by five are scored once.
# Both models are refitted on the remaining 80% and use only training outcomes.
id_num <- as.integer(sub("^STU_", "", dat$Student_ID))
stopifnot(!anyNA(id_num), !anyDuplicated(id_num))
test <- (id_num %% 5L) == 0L
train <- !test
event <- as.integer(s >= score_cut)
train_group_means <- vapply(c(TRUE, FALSE), function(g) {
  sel <- train & (is_low == g)
  (sum(event[sel]) + 1) / (sum(sel) + 2)
}, numeric(1))
p_group <- ifelse(is_low[test], train_group_means[1], train_group_means[2])
train_fit <- fit_hours(h[train], event[train])
test_hours <- unique(h[test])
p_unique <- vapply(test_hours, function(k) {
  tg <- train_fit$grid
  sum(tg$weight * plogis(tg$alpha + tg$beta * (k - hours_cut)))
}, numeric(1))
p_cont <- p_unique[match(h[test], test_hours)]
scores <- function(prob) c(Brier = mean((prob - event[test])^2),
  log_loss = -mean(event[test] * log(prob) + (1 - event[test]) * log1p(-prob)))
perf <- rbind(scores(p_group), scores(p_cont))
validation <- data.frame(model = c("Two groups", "Continuous hours"),
                         n_train = sum(train), n_test = sum(test), perf, row.names = NULL)
save_table(validation, "holdout_scores.csv")

draw_plot("Fig10_continuous_hours", function() {
  par(mar = c(4.8, 5, 3, 1), las = 1)
  with(curve_table, {
    plot(hours, mean, type = "n", ylim = c(0, 1), xlab = "Social-media hours per day",
         ylab = "Probability of score >= 75", main = "Continuous hours and score probability")
    polygon(c(hours, rev(hours)), c(lower, rev(upper)), border = NA, col = "#C5E1E1")
    lines(hours, mean, col = col_low, lwd = 3)
  })
  points(band_fit$mean_h, band_fit$observed_rate, pch = 19)
  legend("topright", c("Posterior mean", "95% credible band (pointwise)", "Observed band share"),
         col = c(col_low, "#C5E1E1", "black"), lty = c(1, 1, NA), lwd = c(3, 7, NA),
         pch = c(NA, NA, 19), bty = "n", cex = .85)
}, width = 8.2, height = 4.5)

draw_plot("Fig11_same_band_model_check", function() {
  par(mfrow = c(1, 2), mar = c(4.7, 5, 3, .7), las = 1)
  for (name in c("group", "continuous")) {
    j <- band_fit$band
    lo <- band_fit[[paste0(name, "_lower")]] / band_fit$n
    hi <- band_fit[[paste0(name, "_upper")]] / band_fit$n
    mu <- band_fit[[paste0(name, "_mean")]] / band_fit$n
    plot(j, mu, ylim = c(0, .8), xlim = c(.6, 8.4), pch = 19, col = col_low,
         xlab = "Hour band (lowest to highest)", ylab = "Share at or above 75",
         main = if (name == "group") "Two groups" else "Continuous hours")
    segments(j, lo, j, hi, lwd = 3, col = col_low)
    points(j, band_fit$observed_rate, pch = 4, lwd = 2, cex = 1.2, col = "#A14924")
  }
}, width = 9, height = 4)

# 7. Documented simulation about identifiability. These are two new artificial
# populations, each of 16,000 rows. Neither is a proposed Kaggle generator.
# The choices 0.65 and 0.35 are design constants, independent of its counts.
set.seed(417)
simulate_mechanism <- function(mechanism, n = 16000L) {
  if (mechanism == "Direct hours rule") {
    hours <- runif(n, 0, 9)
    low <- hours <= 4.5
    high_score <- rbinom(n, 1, ifelse(low, .65, .35)) == 1
  } else {
    u <- rbinom(n, 1, .5)
    low <- rbinom(n, 1, ifelse(u == 1, .8, .2)) == 1
    hours <- runif(n, ifelse(low, 0, 4.5), ifelse(low, 4.5, 9))
    high_score <- rbinom(n, 1, ifelse(u == 1, .75, .25)) == 1
  }
  score <- runif(n, ifelse(high_score, 75, 50), ifelse(high_score, 100, 75))
  stopifnot(all(low == (hours <= 4.5)), all(high_score == (score >= 75)))
  data.frame(mechanism = mechanism, hours = hours, score = score)
}
toy <- rbind(simulate_mechanism("Direct hours rule"),
             simulate_mechanism("Shared hidden factor"))
save_table(toy, "documented_simulation_rows.csv")
simulation <- do.call(rbind, lapply(split(toy, toy$mechanism), function(t) {
  low <- t$hours <= 4.5
  y <- t$score >= 75
  data.frame(mechanism = t$mechanism[1], n = nrow(t), lower_n = sum(low),
             lower_y = sum(low & y), higher_n = sum(!low), higher_y = sum(!low & y),
             empirical_delta = mean(y[low]) - mean(y[!low]), population_delta = .30)
}))
save_table(simulation, "documented_mechanisms.csv")
set.seed(418)
recovery <- do.call(rbind, lapply(seq_len(nrow(simulation)), function(i) {
  row <- simulation[i, ]
  fit_sim <- posterior_summary(row$lower_y, row$lower_n, row$higher_y, row$higher_n, prior_main)
  d <- fit_sim$table[3, ]
  data.frame(mechanism = row$mechanism, population_delta = row$population_delta,
             mean = d$mean, lower = d$lower, upper = d$upper,
             prob_positive = fit_sim$prob_low_gt_high,
             interval_contains_truth = d$lower <= row$population_delta & row$population_delta <= d$upper)
}))
save_table(recovery, "documented_simulation_posteriors.csv")
print(logit_summary)
print(validation)
print(simulation)
print(recovery)


# Compact figures used verbatim in the shared slides and individual study materials.
teal <- "#167782"
amber <- "#AC522C"
ink <- "#24373D"
soft <- "#DCE3E3"
fill <- "#BDDBD9"
display_par <- function(margins = c(3.1, 4.5, .45, .6)) {
  par(mar = margins, mgp = c(2.2, .57, 0), tcl = -.23, las = 1, family = "sans",
      col.axis = ink, col.lab = ink, fg = "#849395", cex.axis = .91, cex.lab = 1,
      xaxs = "i", yaxs = "i", bty = "n")
}
frame_plot <- function(xlim, ylim, xtext, ytext, xt, yt, percentages = FALSE) {
  plot.new()
  plot.window(xlim = xlim, ylim = ylim)
  abline(h = yt, col = soft, lwd = .8)
  axis(1, at = xt)
  axis(2, at = yt, labels = if (percentages) paste0(round(100 * yt), "%") else format(yt, trim = TRUE))
  title(xlab = xtext, ylab = ytext)
}
draw_plot("Display1_hours", function() {
  display_par()
  top <- ceiling(max(h1$counts) / 500) * 500
  frame_plot(c(0, 14), c(0, top), "Social-media hours per day", "Profiles",
             seq(0, 14, 2), seq(0, top, 500))
  rect(head(h1$breaks, -1), 0, tail(h1$breaks, -1) - .025, h1$counts,
       col = ifelse(tail(h1$breaks, -1) <= hours_cut, teal, amber), border = NA)
  abline(v = hours_cut, lty = 2, lwd = 1.5, col = ink)
  text(hours_cut + .17, top * .94, "Median 4.5 h", adj = 0, col = ink, cex = .91)
}, width = 7.5, height = 3.75)

score_share <- function(values) hist(values, breaks = sb, right = FALSE, plot = FALSE)$counts / length(values)
shares <- cbind(score_share(lo$Mental_Health_Score), score_share(hi$Mental_Health_Score))
draw_plot("Display2_scores", function() {
  display_par()
  top <- ceiling(max(shares) / .05) * .05
  frame_plot(range(sb), c(0, top), "Mental-health score", "Share within group",
             seq(30, 90, 10), seq(0, top, .05), TRUE)
  step_x <- as.vector(rbind(head(sb, -1), tail(sb, -1)))
  for (j in seq_len(ncol(shares))) {
    color <- c(teal, amber)[j]
    step_y <- rep(shares[, j], each = 2)
    polygon(c(step_x[1], step_x, tail(step_x, 1)), c(0, step_y, 0),
            col = adjustcolor(color, alpha.f = .14), border = NA)
    lines(step_x, step_y, lwd = 2.2, col = color)
  }
  abline(v = score_cut, lty = 2, lwd = 1.4, col = ink)
  text(score_cut + .7, top * .08, "75", adj = 0, col = ink)
  legend("topleft", c("4.5 h/day or less", "Over 4.5 h/day"), col = c(teal, amber),
         lwd = 2.2, bty = "n", text.col = ink, cex = .91)
}, width = 7.5, height = 3.75)

draw_plot("Display3_gap", function() {
  display_par()
  xx <- delta_density$x * 100
  yy <- delta_density$y / 100
  frame_plot(c(24, 31), c(0, max(yy) * 1.1), "Lower-use minus higher-use probability (percentage points)",
             "Posterior density", 24:31, seq(0, .5, .1))
  endpoints <- 100 * as.numeric(d_ci)
  inside <- xx > endpoints[1] & xx < endpoints[2]
  xx_fill <- c(endpoints[1], xx[inside], endpoints[2])
  yy_fill <- approx(xx, yy, xx_fill)$y
  polygon(c(xx_fill[1], xx_fill, tail(xx_fill, 1)), c(0, yy_fill, 0), col = fill, border = NA)
  lines(xx, yy, lwd = 2.2, col = teal)
  abline(v = 100 * summ_main$mean[3], lty = 2, col = teal, lwd = 1.4)
}, width = 7.5, height = 3.75)

draw_plot("Display4_curve", function() {
  display_par()
  frame_plot(c(0, 14), c(0, .82), "Social-media hours per day", "Probability of score at least 75",
             seq(0, 14, 2), seq(0, .8, .2), TRUE)
  with(curve_table, {
    polygon(c(hours, rev(hours)), c(lower, rev(upper)), col = fill, border = NA)
    lines(hours, mean, col = teal, lwd = 2.2)
  })
  points(band_fit$mean_h, band_fit$observed_rate, pch = 21, col = "white", bg = amber, cex = 1.12)
  legend("topright", c("Posterior mean", "95% credible interval", "Observed band share"),
         col = c(teal, fill, amber), lty = c(1, 1, NA), lwd = c(2.2, 6, NA),
         pch = c(NA, NA, 19), bty = "n", text.col = ink, cex = .83)
}, width = 7.75, height = 3.75)

draw_plot("Display5_checks", function() {
  par(mfrow = c(1, 2))
  for (method in c("group", "continuous")) {
    display_par(c(3, 3.6, 1.35, .6))
    j <- band_fit$band
    frame_plot(c(.6, 8.4), c(0, .82), "Hour band, low to high",
               if (method == "group") "Share with score at least 75" else "",
               1:8, seq(0, .8, .2), TRUE)
    title(main = if (method == "group") "Two groups" else "Continuous hours",
          line = .3, adj = 0, cex.main = 1.03, col.main = ink)
    lower <- band_fit[[paste0(method, "_lower")]] / band_fit$n
    upper <- band_fit[[paste0(method, "_upper")]] / band_fit$n
    centers <- band_fit[[paste0(method, "_mean")]] / band_fit$n
    xx <- j - .08
    segments(xx, lower, xx, upper, col = teal, lwd = 2)
    segments(xx - .055, lower, xx + .055, lower, col = teal, lwd = 1.5)
    segments(xx - .055, upper, xx + .055, upper, col = teal, lwd = 1.5)
    points(xx, centers, pch = 19, col = teal, cex = .76)
    points(j + .08, band_fit$observed_rate, pch = 4, col = amber, cex = .94, lwd = 2)
  }
}, width = 10, height = 3.55)

# -----------------------------------------------------------------------------
# 7b. ADDITIONAL CHECKS FOR THE REPORT (deterministic: no random numbers drawn,
#     so every simulation result above is unchanged)
# -----------------------------------------------------------------------------
# (a) Prior strength. Beta(k, k) in both groups acts like 2k imaginary profiles
#     per group, half of them with score >= 75. The posterior mean is
#     w * 0.5 + (1 - w) * y / n with weight w = 2k / (2k + n).
delta_at_k <- function(k) (y_low + k) / (n_low + 2 * k) - (y_high + k) / (n_high + 2 * k)
prior_strength <- do.call(rbind, lapply(c(1, 10, 100, 1000, 4000, 8000), function(k) {
  data.frame(prior = sprintf("Beta(%g, %g)", k, k),
             imaginary_profiles_per_group = 2 * k,
             prior_weight_lower_group = 2 * k / (2 * k + n_low),
             theta_low_mean = (y_low + k) / (n_low + 2 * k),
             theta_high_mean = (y_high + k) / (n_high + 2 * k),
             delta_mean_pp = 100 * delta_at_k(k))
}))
# k at which the Beta(1,1) posterior-mean gap would be cut in half
k_half <- uniroot(function(k) delta_at_k(k) - delta_at_k(1) / 2, c(1, 1e6), tol = 1e-6)$root
# delta(k) has numerator (y_low*n_high - y_high*n_low) + k*(2*(y_low - y_high) + n_high - n_low).
# Both terms are positive here, so no symmetric common prior can make the gap negative.
sign_terms <- c(constant = y_low * n_high - y_high * n_low,
                slope_in_k = 2 * (y_low - y_high) + n_high - n_low)
save_table(prior_strength, "prior_strength.csv")
cat(sprintf("\nSign check: constant term %s, slope in k %s (both > 0).",
            format(sign_terms[["constant"]], big.mark = ","), format(sign_terms[["slope_in_k"]], big.mark = ",")))
cat(sprintf("\nPrior strength: Beta(%.0f, %.0f) in both groups halves the gap (%.0f imaginary profiles per group).\n",
            k_half, k_half, 2 * k_half))
print(prior_strength)

# (b) How far is the delta posterior from zero? Exact Beta moments, Normal approximation.
beta_moments <- function(p) {
  a0 <- p[["a"]]; b0 <- p[["b"]]
  c(mean = a0 / (a0 + b0), var = a0 * b0 / ((a0 + b0)^2 * (a0 + b0 + 1)))
}
m_low <- beta_moments(post_low); m_high <- beta_moments(post_high)
delta_sd <- sqrt(m_low[["var"]] + m_high[["var"]])
z_delta <- (m_low[["mean"]] - m_high[["mean"]]) / delta_sd
tail_check <- data.frame(delta_mean = m_low[["mean"]] - m_high[["mean"]], delta_sd = delta_sd,
                         z = z_delta,
                         log10_P_delta_le_0_normal_approx = pnorm(z_delta, lower.tail = FALSE, log.p = TRUE) / log(10))
save_table(tail_check, "delta_distance_from_zero.csv")
cat(sprintf("delta posterior mean is %.1f posterior SDs above 0 (Normal approximation).\n", z_delta))

# (c) Covariate balance between the usage groups (descriptive).
balance_vars <- c("Sleep_Hours", "Physical_Activity_Hours", "Daily_AI_Tool_Usage_Hours", "Age")
covariate_balance <- do.call(rbind, lapply(balance_vars, function(v) {
  xl <- dat[[v]][dat$Usage_Group == "Lower"]
  xh <- dat[[v]][dat$Usage_Group == "Higher"]
  data.frame(variable = v, lower_use_mean = mean(xl), higher_use_mean = mean(xh),
             difference = mean(xl) - mean(xh),
             standardized_difference = (mean(xl) - mean(xh)) / sqrt((var(xl) + var(xh)) / 2),
             correlation_with_social_media_hours = cor(dat[[v]], dat$Daily_Social_Media_Hours),
             correlation_with_mental_health_score = cor(dat[[v]], dat$Mental_Health_Score))
}))
save_table(covariate_balance, "covariate_balance.csv")
print(covariate_balance)

# (d) Point masses at exactly zero (visible as the first bar of Figure 1).
zero_vars <- c("Daily_Social_Media_Hours", "Daily_AI_Tool_Usage_Hours", "Physical_Activity_Hours")
zero_values <- data.frame(variable = zero_vars,
                          profiles_at_exactly_zero = sapply(zero_vars, function(v) sum(dat[[v]] == 0)),
                          row.names = NULL)
zero_values$share_score_75_if_zero <- c(mean(dat$High_Mental_Health[dat$Daily_Social_Media_Hours == 0]), NA, NA)
save_table(zero_values, "zero_values.csv")
print(zero_values)

# (e) Exploratory adjustment. Bernoulli-logit model for score >= 75 with predictors
#     centred at their means. Priors as in Section 6: intercept N(0, 1.5^2), every
#     slope N(0, 0.5^2) per hour. With 16,000 profiles the posterior is close to
#     Normal, so we report the posterior mode and the inverse-Hessian SD (Normal
#     approximation, Gelman et al. BDA ch. 4) instead of a five-dimensional grid.
#     Association only: sleep and activity could be confounders OR consequences of
#     social-media use; these data cannot tell which.
normal_approx_logit <- function(vars) {
  X <- cbind(1, scale(as.matrix(dat[vars]), center = TRUE, scale = FALSE))
  colnames(X) <- c("intercept", vars)
  y <- dat$High_Mental_Health
  P <- diag(c(1 / 1.5^2, rep(1 / 0.5^2, length(vars))), nrow = ncol(X))
  neg_log_post <- function(b) {
    eta <- drop(X %*% b)
    sum(log_one_plus_exp(eta) - y * eta) + drop(crossprod(b, P %*% b)) / 2
  }
  grad <- function(b) drop(crossprod(X, plogis(drop(X %*% b)) - y) + P %*% b)
  opt <- optim(rep(0, ncol(X)), neg_log_post, grad, method = "BFGS",
               control = list(reltol = 1e-12, maxit = 500))
  if (opt$convergence != 0) warning("Adjusted logistic optimiser did not report convergence.")
  p <- plogis(drop(X %*% opt$par))
  post_sd <- sqrt(diag(solve(crossprod(X, X * (p * (1 - p))) + P)))
  data.frame(model = if (length(vars) == 1) "hours only" else "hours + sleep + activity + AI hours",
             term = colnames(X), posterior_mode = opt$par, posterior_sd = post_sd,
             lower = opt$par - 1.96 * post_sd, upper = opt$par + 1.96 * post_sd,
             odds_ratio = exp(opt$par), odds_ratio_lower = exp(opt$par - 1.96 * post_sd),
             odds_ratio_upper = exp(opt$par + 1.96 * post_sd), row.names = NULL)
}
adjust_vars <- c("Daily_Social_Media_Hours", "Sleep_Hours", "Physical_Activity_Hours",
                 "Daily_AI_Tool_Usage_Hours")
adjusted_logit <- rbind(normal_approx_logit(adjust_vars[1]), normal_approx_logit(adjust_vars))
save_table(adjusted_logit, "adjusted_logistic_normal_approx.csv")
print(adjusted_logit[adjusted_logit$term != "intercept", c("model", "term", "odds_ratio",
                                                            "odds_ratio_lower", "odds_ratio_upper")])

draw_plot("Fig12_prior_strength", function() {
  ks <- 10^seq(0, 5, length.out = 300)
  par(mar = c(4.8, 5, 3, 1), las = 1)
  plot(ks, 100 * delta_at_k(ks), log = "x", type = "l", lwd = 3, col = col_low, ylim = c(0, 30),
       xlab = "k in a Beta(k, k) prior for both groups (log scale; 2k imaginary profiles per group)",
       ylab = "Posterior mean gap (pp)",
       main = "How strong must a prior centred at 0.5 be to shrink the gap?")
  abline(h = 100 * delta_at_k(1) / 2, lty = 2, col = "grey40")
  abline(v = k_half, lty = 3, col = "grey40")
  points(c(1, 10, 100), 100 * delta_at_k(c(1, 10, 100)), pch = 19, col = col_high)
  text(k_half, 4, sprintf("k = %s halves the gap", format(round(k_half), big.mark = ",")),
       pos = 4, cex = 0.85)
  text(1, 24, "Orange points: the three priors used in Section 4", pos = 4, cex = 0.8, col = col_high)
}, width = 8.2, height = 4.5)


# -----------------------------------------------------------------------------
# 8. REPRODUCIBILITY INFO                                      (owner: Amira)
# -----------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(result_dir, "R_session_info.txt"))
cat("\nDone. Tables in results/, figures in figures/.\n")

