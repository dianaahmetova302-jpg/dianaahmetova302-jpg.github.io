SDS 207 • Social-media hours and mental-health scores in synthetic profiles
Group 1 • Practice section 03p

Run
  1. Extract all files together. Use R 4.5.0 or a compatible recent R version.
     The analysis uses only packages included with R (stats, graphics, grDevices,
     utils and tools). No installation or network connection is needed.
  2. From that directory: Rscript --vanilla Group01_Analysis.R
     In RStudio, open the script and click "Source", or run it line by line
     ("Run All"). Line-by-line runs find the folder through RStudio when the
     optional rstudioapi package is installed; otherwise they use the working
     directory (setwd() to the folder first if needed). Keep
     Group01_Data.csv next to the script. It also recognises the publisher's
     original CSV filename.
  3. Read the CSVs in results/ and the reproducible PDF/PNG plots in figures/.
     results/R_session_info.txt records the runtime of the actual run.
     Display1 to Display5 are compact versions of the main figures for the
     written reports. Group01_Presentation.pdf is the 13-slide deck the group
     presents; its figures were drawn from earlier versions of the team scripts.
     Every count, posterior parameter and exact summary on the slides is
     reproduced by this script. Monte Carlo summaries (difference intervals,
     predictive intervals) can differ from a fresh run in the second decimal
     place, e.g. 25.97 vs 25.98 pp.

Study question and original data
  How large is the difference in the model probability of a score of at least
  75 between profiles at <=4.5 and >4.5 social-media hours per day? Does a
  continuous-hours model explain the pattern missed by these two averages?
  The group comparison was proposed first. The continuous model, internal
  prediction check and mechanism demonstration are exploratory extensions.

  Source: Srimathy Sivanessan (srisyra02), Kaggle, version 1, CC0.
  https://www.kaggle.com/datasets/srisyra02/ai-and-social-media-impact-student-health-and-grades
  The publisher metadata and official version 1 archive were checked on
  29 November 2026. The single CSV in the release is byte-for-byte identical
  to Group01_Data.csv. See Data_Source.json for the source and SHA-256.
  N=16,000 synthetic profiles, 10 original fields, ages 13–25, zero missing
  cells, duplicate rows or duplicate identifiers. All rows were retained.
  There are 508 IQR flags in 492 profiles. These are review flags.
  The median split of 4.5 hours is descriptive. The score threshold 75 is
  exploratory. The creator's description and download give no generation
  rules or score formula. It is unknown whether hours were used to construct
  the score. The file contains no grades variable.

Two-group analysis
  For each group g, Y_g | theta_g ~ Binomial(n_g, theta_g), with independent
  Beta(1,1) priors; the resulting posterior is Beta(a+y, b+n-y). Assumptions
  include independent profiles and a common probability within each group.
  Group means and 95% equal-tailed credible intervals are analytic. The
  difference mean is analytic; its interval and directional probability use
  100,000 independent posterior pairs (set.seed(2026)). All pairs gave delta>0.
  The optional 5-percentage-point threshold is an illustrative benchmark.
  Prior sensitivity uses Beta(10,10) and Beta(100,100), both centred at 0.5.
  All 9 combinations of 4/4.5/5 hours and 70/75/80 score are fit with Beta(1,1).
  The alternate cutoffs change the groups or event being compared.

Continuous hours and internal prediction
  Each outcome is Bernoulli. logit(p_i) = alpha + beta * (hours_i - 4.5).
  Independent priors: alpha ~ Normal(0, 1.5^2); beta ~ Normal(0, 0.5^2).
  At 4.5 hours the intercept prior gives a central 95% probability range of
  about 0.05–0.95; on the odds scale the slope prior gives a central 95% range
  about 0.38–2.66 per additional hour. These are weak modelling assumptions.
  The data likelihood is aggregated only across identical hours. A 101 x 101
  grid spans seven local posterior SDs in each direction; posterior weights
  are calculated from the exact likelihood and priors. The grid is checked
  against a 61 x 61 grid and for negligible mass on its boundary. The 95%
  intervals are model-conditional. Slope prior SDs 0.25 and 1.0 are also tested.

  Eight contiguous hour bands (four per broad group, keeping tied hours
  together) are identical in both model checks. For the continuous model,
  5,000 predictive replicates share one coefficient draw across all profiles
  per replicate and simulate outcomes at each actual hour value. All reported
  band intervals are pointwise. The original group model uses 100,000 draws.
  For internal scoring, both models are refit on the 12,800 profiles whose
  numeric ID is not divisible by five. They predict the other 3,200 once.
  Scores use posterior-averaged probabilities. Brier = mean((p-y)^2);
  log loss is the mean negative Bernoulli log probability; lower is better.
  This split checks prediction within the same file. The overall data pattern
  had already been explored, and the holdout is not an external cohort.

Documented simulation with two mechanisms
  This separate experiment demonstrates why an association cannot identify
  how the Kaggle score was built. It uses seed 417 and 16,000 new rows per
  mechanism. The illustrative probabilities below were specified for the
  mathematical example, not estimated from the Kaggle data.
  A. Draw H uniformly on [0,9]. Draw high-score status with probability 0.65
     at H<=4.5 and 0.35 at H>4.5.
  B. Draw U ~ Bernoulli(0.5). Given U=1 or 0 respectively, draw low-use status
     with probability 0.80 or 0.20 and independently draw high-score status
     with probability 0.75 or 0.25. Conditional on low/high-use status, draw
     H uniformly on [0,4.5] or (4.5,9]. The score rule in B uses U alone.
  In both mechanisms, draw a score uniformly on [75,100] for high-score
  status and [50,75) otherwise. The half-open endpoints have probability zero.
  Model B implies 0.8*0.75+0.2*0.25=0.65 for low use, and
  0.2*0.75+0.8*0.25=0.35 for high use. The two mechanisms therefore have the
  same observed joint law for hours and score and a population gap of 30 pp.
  These examples concern the broad gap. Neither is a reconstruction of the
  publisher's mechanism or the within-group slope in its file. The same
  Beta(1,1) analysis is fitted independently to the two simulated datasets.
  With seed 418 and 100,000 posterior pairs per model, both 95% credible
  intervals contain the known gap of 30 pp (documented_simulation_posteriors.csv).

Additional deterministic checks (Section 7b; no random numbers are drawn)
  a. Prior strength. Beta(k,k) in both groups acts like 2k imaginary profiles
     per group. Beta(3999,3999), about 8,000 imaginary profiles per group, as
     many as the data in each group, would be needed to halve the posterior
     mean gap (27.46 -> 13.73 pp). Because y_low*n_high - y_high*n_low > 0 and
     2(y_low - y_high) + n_high - n_low > 0, no prior of this symmetric form
     can reverse its sign (prior_strength.csv, Fig12_prior_strength).
  b. The posterior mean of delta is 36.4 posterior SDs above zero (exact Beta
     moments, Normal approximation; delta_distance_from_zero.csv). This is
     why all 100,000 draws were positive.
  c. Covariate balance (covariate_balance.csv). Lower-use profiles sleep
     6.84 vs 6.25 h (standardised difference 0.48) and are more active
     (1.38 vs 1.12 h, 0.25). AI-tool hours and age are balanced. Sleep and
     activity are both positively correlated with the score.
  d. 568 profiles (3.6%) report exactly 0 social-media hours; 77.8% of them
     score >= 75. AI-tool and activity hours also have point masses at 0,
     consistent with values truncated at zero by the generator (zero_values.csv).
  e. Exploratory adjustment (adjusted_logistic_normal_approx.csv). Same priors
     as Section 6, Normal approximation at the posterior mode. Odds ratio per
     extra social-media hour: 0.733 (0.721-0.744) alone; 0.772 (0.760-0.784)
     with sleep, physical activity and AI-tool hours. About one sixth of the
     log-odds slope is shared with these variables. They may be confounders
     or consequences of social-media use; the data cannot distinguish these.

Results to reconcile with the slides and individual draft
  results/group_counts.csv; posterior_summary_beta11.csv; prior_sensitivity.csv;
  cutoff_sensitivity.csv; continuous_posterior.csv; continuous_grid_check.csv;
  continuous_prior_sensitivity.csv; model_comparison_bands.csv; holdout_scores.csv;
  documented_mechanisms.csv; prior_strength.csv; delta_distance_from_zero.csv;
  covariate_balance.csv; zero_values.csv; adjusted_logistic_normal_approx.csv.
  Row-level simulated examples are regenerated in
  documented_simulation_rows.csv. Results are independent of a network service.
  Primary gap 27.46 pp, 95% CrI 25.98 to 28.94 pp.
  Eight-band misses: 7 for two groups and 0 for continuous hours.
  Held-out Brier: 0.2266 and 0.2148.
  Held-out log loss: 0.6453 and 0.6180, respectively.

Shared work and assistance
  The supplied team materials attribute data audit/cleaning to Bekturgan,
  integration to Amira, baseline posterior calculations to Dimash, descriptive
  and posterior figures to Diana, and baseline sensitivity/model checks to Dana.
  Zhadyra is assigned presentation/documentation review in the tracker.
  Roles are recorded for context; individual contributions should reflect the
  actual work done. 
  Members should verify and understand the code and disclose material assistance.

Sources
  Sivanessan S. AI & Social Media Impact: Student Health & Grades, Kaggle v1.
  Gelman A et al. Bayesian Data Analysis, 3rd ed., chapters 2-4 and 6.
  https://sites.stat.columbia.edu/gelman/book/
  R Core Team. R 4.5.0. https://www.r-project.org/
