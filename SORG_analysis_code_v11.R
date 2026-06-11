# ==============================================================================
# SORG Analysis Pipeline: v11
# ==============================================================================

# --- 1. Setup & Libraries -------------------------------------------------------

required_packages <- c("tidyverse", "pROC", "rmda", "gridExtra", "boot")
new_pkgs <- required_packages[!(required_packages %in% installed.packages()[, "Package"])]
if (length(new_pkgs)) install.packages(new_pkgs)

library(tidyverse)
library(pROC)
library(rmda)
library(gridExtra)
library(boot)

dir_figures <- "Figures_SORG_Final_v11"
dir_tables <- "Tables_SORG_Final_v11"
if (!dir.exists(dir_figures)) dir.create(dir_figures)
if (!dir.exists(dir_tables)) dir.create(dir_tables)

# --- 2. Data Loading & Preprocessing -------------------------------------------

candidate_files <- c(
  "SORG_pelvic_filtered_categorized.csv",
  "SORG_pelvic_final_merged.csv"
)

filename <- candidate_files[file.exists(candidate_files)][1]
if (is.na(filename)) {
  stop("No input file found. Expected one of: ", paste(candidate_files, collapse = ", "))
}

raw_data <- read_csv(filename, na = c("", "NA", "N/A", "NULL"), show_col_types = FALSE)

parse_probability <- function(x) {
  if (is.numeric(x)) {
    return(x)
  }

  parsed <- as.numeric(str_remove(as.character(x), "%"))
  if (any(parsed > 1, na.rm = TRUE)) {
    parsed <- parsed / 100
  }

  parsed
}

clean_bool <- function(x) {
  case_when(
    is.logical(x) ~ x,
    str_to_lower(as.character(x)) %in% c("true", "t", "1", "yes", "y") ~ TRUE,
    str_to_lower(as.character(x)) %in% c("false", "f", "0", "no", "n") ~ FALSE,
    TRUE ~ NA
  )
}

require_columns <- function(data, columns, data_name = "data") {
  missing_columns <- setdiff(columns, names(data))
  if (length(missing_columns) > 0) {
    stop(
      data_name,
      " is missing required column(s): ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
}

sanitize_filename <- function(x) {
  x %>%
    str_replace_all("[^A-Za-z0-9]+", "_") %>%
    str_replace_all("^_|_$", "")
}

message("Using input file: ", filename)

# The merged CSV stores final outcome columns as death_y/survival_duration_y.
# The older categorized CSV may already use death/survival_duration.
if (!"death" %in% names(raw_data) && "death_y" %in% names(raw_data)) {
  raw_data <- raw_data %>% rename(death = death_y)
}
if (!"survival_duration" %in% names(raw_data) && "survival_duration_y" %in% names(raw_data)) {
  raw_data <- raw_data %>% rename(survival_duration = survival_duration_y)
}

required_input_columns <- c(
  "death",
  "survival_duration",
  "op_date",
  "RT_date",
  "Group_Category",
  "Acetabulum",
  "SI_joint",
  "Weight_bearing",
  "Non_weight_bearing",
  "spine_42D_default",
  "spine_90D_default",
  "spine_1Y_default",
  "extremity_90D",
  "extremity_1Y"
)
require_columns(raw_data, required_input_columns, "raw_data")

df <- raw_data %>%
  mutate(
    across(
      c(
        spine_42D_default,
        spine_90D_default,
        spine_1Y_default,
        extremity_90D,
        extremity_1Y
      ),
      parse_probability
    ),
    across(
      c(Acetabulum, SI_joint, Weight_bearing, Non_weight_bearing),
      clean_bool
    ),
    pelvic_location_group = case_when(
      Acetabulum & SI_joint ~ "Both periacetabular and SI joint involvement",
      Acetabulum & !SI_joint ~ "Periacetabular involvement only",
      !Acetabulum & SI_joint ~ "SI joint involvement only",
      !Acetabulum & !SI_joint ~ "Neither periacetabular nor SI joint involvement",
      TRUE ~ NA_character_
    ),
    outcome_42D = case_when(
      survival_duration > 42 ~ 1,
      survival_duration <= 42 & death == 1 ~ 0,
      TRUE ~ NA_real_
    ),
    outcome_90D = case_when(
      survival_duration > 90 ~ 1,
      survival_duration <= 90 & death == 1 ~ 0,
      TRUE ~ NA_real_
    ),
    outcome_1Y = case_when(
      survival_duration > 365 ~ 1,
      survival_duration <= 365 & death == 1 ~ 0,
      TRUE ~ NA_real_
    )
  )

pelvic_location_counts <- df %>%
  count(pelvic_location_group, name = "n") %>%
  arrange(pelvic_location_group)
write_csv(pelvic_location_counts, file.path(dir_tables, "0_Pelvic_Location_Group_Counts.csv"))
print(pelvic_location_counts)

# --- 3. Analysis Configuration --------------------------------------------------

groups_config <- list(
  list(name = "Overall", expr = expression(TRUE)),
  list(name = "Treatment_Surgery", expr = expression(!is.na(op_date))),
  list(name = "Treatment_Radiotherapy_Alone", expr = expression(is.na(op_date) & !is.na(RT_date))),
  list(name = "Spine_Ext_Both", expr = expression(Group_Category == "Spine > 0, Extremity > 0")),
  list(name = "Spine_Only", expr = expression(Group_Category == "Spine > 0, Extremity = 0")),
  list(name = "Ext_Only", expr = expression(Group_Category == "Spine = 0, Extremity > 0")),
  list(name = "Pelvic_Only", expr = expression(Group_Category == "Spine = 0, Extremity = 0")),
  list(
    name = "Pelvic_Both_Periacetabular_SI",
    expr = expression(pelvic_location_group == "Both periacetabular and SI joint involvement")
  ),
  list(
    name = "Pelvic_Periacetabular_Only",
    expr = expression(pelvic_location_group == "Periacetabular involvement only")
  ),
  list(
    name = "Pelvic_SI_Only",
    expr = expression(pelvic_location_group == "SI joint involvement only")
  ),
  list(
    name = "Pelvic_Neither_Periacetabular_SI",
    expr = expression(pelvic_location_group == "Neither periacetabular nor SI joint involvement")
  ),
  list(name = "WB_True_NWB_False", expr = expression(Weight_bearing == TRUE & Non_weight_bearing == FALSE)),
  list(name = "WB_False_NWB_True", expr = expression(Weight_bearing == FALSE & Non_weight_bearing == TRUE)),
  list(name = "WB_True_NWB_True", expr = expression(Weight_bearing == TRUE & Non_weight_bearing == TRUE))
)

models_config <- list(
  "42D" = list(
    outcome = "outcome_42D",
    models = c("spine_42D_default"),
    labels = c("SORG spine")
  ),
  "90D" = list(
    outcome = "outcome_90D",
    models = c("extremity_90D", "spine_90D_default"),
    labels = c("SORG extremity", "SORG spine")
  ),
  "1Y" = list(
    outcome = "outcome_1Y",
    models = c("extremity_1Y", "spine_1Y_default"),
    labels = c("SORG extremity", "SORG spine")
  )
)

# --- 4. Core Analysis Functions -------------------------------------------------

boot_brier <- function(data, indices) {
  d <- data[indices, ]
  brier_model <- mean((d$prob - d$outcome)^2)
  null_pred <- mean(d$outcome)
  brier_null <- mean((null_pred - d$outcome)^2)
  c(brier_model, brier_null)
}

run_roc <- function(data, outcome, models, labels, group, tp) {
  clean_data <- data %>%
    select(all_of(c(outcome, models))) %>%
    filter(!is.na(.data[[outcome]])) %>%
    na.omit()

  if (nrow(clean_data) < 5 || length(unique(clean_data[[outcome]])) < 2) {
    return(NULL)
  }

  n_events <- sum(clean_data[[outcome]] == 0)
  cols <- c("#E41A1C", "#377EB8", "#4DAF4A")
  safe_group <- sanitize_filename(group)

  jpeg(
    file.path(dir_figures, paste0("ROC_", safe_group, "_", tp, ".jpg")),
    width = 800,
    height = 800,
    quality = 90
  )
  roc_ref <- roc(clean_data[[outcome]], clean_data[[models[1]]], quiet = TRUE, ci = TRUE, direction = "auto")
  plot(roc_ref, col = cols[1], main = "", lwd = 2, legacy.axes = TRUE)

  res_list <- list()
  ci1 <- ci(roc_ref)
  res_list[[1]] <- data.frame(
    Group = group,
    Timepoint = tp,
    Model = labels[1],
    AUC = as.numeric(auc(roc_ref)),
    CI_L = as.numeric(ci1[1]),
    CI_U = as.numeric(ci1[3]),
    P_Value = "Ref",
    N = nrow(clean_data),
    Events = n_events
  )

  legend_txt <- c(sprintf("%s (AUC=%.3f)", labels[1], auc(roc_ref)))
  if (length(models) > 1) {
    for (i in 2:length(models)) {
      roc_curr <- roc(clean_data[[outcome]], clean_data[[models[i]]], quiet = TRUE, ci = TRUE, direction = "auto")
      lines(roc_curr, col = cols[i], lwd = 2)
      test <- roc.test(roc_ref, roc_curr, method = "delong")
      p_val <- ifelse(test$p.value < 0.001, "< 0.001", sprintf("%.3f", test$p.value))
      ci_curr <- ci(roc_curr)
      res_list[[i]] <- data.frame(
        Group = group,
        Timepoint = tp,
        Model = labels[i],
        AUC = as.numeric(auc(roc_curr)),
        CI_L = as.numeric(ci_curr[1]),
        CI_U = as.numeric(ci_curr[3]),
        P_Value = p_val,
        N = nrow(clean_data),
        Events = n_events
      )
      legend_txt <- c(legend_txt, sprintf("%s (AUC=%.3f, p=%s)", labels[i], auc(roc_curr), p_val))
    }
  }
  legend("bottomright", legend = legend_txt, col = cols[seq_along(legend_txt)], lwd = 2)
  dev.off()

  do.call(rbind, res_list)
}

run_calib <- function(data, outcome, model_col, model_name, group, tp) {
  clean_df <- data %>%
    select(all_of(c(outcome, model_col))) %>%
    filter(!is.na(.data[[outcome]]), !is.na(.data[[model_col]]))
  prob <- clean_df[[model_col]]
  y <- clean_df[[outcome]]
  if (length(y) < 10 || length(unique(y)) < 2) {
    return(NULL)
  }

  boot_data <- data.frame(prob = prob, outcome = y)
  set.seed(123)
  b_res <- boot(data = boot_data, statistic = boot_brier, R = 1000)

  brier_model_val <- b_res$t0[1]
  ci_model <- boot.ci(b_res, type = "perc", index = 1)
  brier_model_ci <- ci_model$percent[4:5]
  brier_null_val <- b_res$t0[2]
  ci_null <- boot.ci(b_res, type = "perc", index = 2)
  brier_null_ci <- ci_null$percent[4:5]

  p_adj <- pmin(pmax(prob, 1e-15), 1 - 1e-15)
  fit <- glm(y ~ qlogis(p_adj), family = binomial)
  intercept <- coef(fit)[1]
  slope <- coef(fit)[2]
  slope_ci <- confint.default(fit, parm = 2, level = 0.95)

  cal_data <- data.frame(prob = prob, y = y)
  cal_bins <- cal_data %>%
    mutate(bin = ntile(prob, 10)) %>%
    group_by(bin) %>%
    summarise(mean_pred = mean(prob), mean_obs = mean(y), .groups = "drop")

  p <- ggplot() +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    geom_smooth(
      data = cal_data,
      aes(x = prob, y = y),
      method = "loess",
      color = "#377EB8",
      se = TRUE,
      fill = "#B3CDE3"
    ) +
    geom_point(data = cal_bins, aes(x = mean_pred, y = mean_obs), color = "#E41A1C", size = 2) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Predicted Probability", y = "Observed Probability") +
    theme_minimal()

  safe_group <- sanitize_filename(group)
  safe_model <- sanitize_filename(model_name)
  ggsave(
    file.path(dir_figures, paste0("Calib_", safe_group, "_", tp, "_", safe_model, ".jpg")),
    p,
    width = 6,
    height = 6
  )

  data.frame(
    Group = group,
    Timepoint = tp,
    Model = model_name,
    Brier_Model = brier_model_val,
    Brier_Model_CI_L = brier_model_ci[1],
    Brier_Model_CI_U = brier_model_ci[2],
    Brier_Null = brier_null_val,
    Brier_Null_CI_L = brier_null_ci[1],
    Brier_Null_CI_U = brier_null_ci[2],
    Intercept = intercept,
    Slope = slope,
    Slope_CI_L = slope_ci[1],
    Slope_CI_U = slope_ci[2]
  )
}

run_dca <- function(data, outcome, models, labels, group, tp) {
  clean_df <- data %>%
    select(all_of(c(outcome, models))) %>%
    na.omit()
  if (nrow(clean_df) < 10 || length(unique(clean_df[[outcome]])) < 2) {
    cat(sprintf("   > DCA Skipped: insufficient data for %s - %s\n", group, tp))
    return(NULL)
  }

  dca_list <- list()
  valid_labels <- c()
  data_points_list <- list()

  for (i in seq_along(models)) {
    tryCatch({
      f <- as.formula(paste(outcome, "~", models[i]))
      dca_obj <- decision_curve(
        f,
        data = clean_df,
        family = binomial(link = "logit"),
        thresholds = seq(0, 1, by = 0.01),
        confidence.intervals = "none"
      )
      dca_list[[length(dca_list) + 1]] <- dca_obj
      valid_labels <- c(valid_labels, labels[i])
      if (!is.null(dca_obj$derived.data)) {
        tmp_data <- dca_obj$derived.data %>%
          select(thresholds, NB, cost.benefit.ratio) %>%
          mutate(Group = group, Timepoint = tp, Model = labels[i])
        data_points_list[[length(data_points_list) + 1]] <- tmp_data
      }
    }, error = function(e) {
      cat(sprintf("   > DCA Error (%s): %s\n", labels[i], e$message))
    })
  }

  if (length(dca_list) > 0) {
    safe_group <- sanitize_filename(group)
    filename_dca <- file.path(dir_figures, paste0("DCA_", safe_group, "_", tp, ".jpg"))
    jpeg(filename_dca, width = 800, height = 600)

    tryCatch({
      model_colors <- if (length(dca_list) == 1) c("blue") else c("#FF2D2D", "#0080FF")
      plot_decision_curve(
        dca_list,
        curve.names = valid_labels,
        col = model_colors,
        confidence.intervals = FALSE,
        standard.colors = c("black", "darkcyan"),
        ylim = c(-0.05, 1.05),
        main = "",
        xlab = "Threshold Probability",
        ylab = "Net Benefit",
        legend.position = "topright"
      )
    }, error = function(e) {
      cat(sprintf("   > DCA Plotting Error: %s\n", e$message))
    })

    dev.off()
    cat(sprintf("   > DCA Saved: %s\n", filename_dca))
    if (length(data_points_list) > 0) {
      return(do.call(rbind, data_points_list))
    }
  }
  NULL
}

run_binary_metrics <- function(data, outcome, models, labels, group, tp) {
  res_list <- list()
  for (i in seq_along(models)) {
    clean_df <- data %>%
      select(all_of(c(outcome, models[i]))) %>%
      filter(!is.na(.data[[outcome]]), !is.na(.data[[models[i]]]))
    prob <- clean_df[[models[i]]]
    y <- clean_df[[outcome]]
    if (length(y) < 5 || length(unique(y)) < 2) {
      next
    }

    roc_obj <- roc(y, prob, quiet = TRUE, direction = "auto")
    coords_res <- coords(
      roc_obj,
      "best",
      best.method = "youden",
      ret = c("threshold", "tp", "tn", "fp", "fn"),
      transpose = FALSE
    )
    if (nrow(coords_res) > 1) {
      coords_res <- coords_res[1, ]
    }

    TP <- coords_res$tp
    TN <- coords_res$tn
    FP <- coords_res$fp
    FN <- coords_res$fn
    N <- TP + TN + FP + FN
    recall <- TP / (TP + FN)
    ppv <- TP / (TP + FP)

    res_list[[i]] <- data.frame(
      Group = group,
      Timepoint = tp,
      Model = labels[i],
      Threshold = coords_res$threshold,
      Recall = recall,
      Specificity = TN / (TN + FP),
      PPV = ppv,
      NPV = TN / (TN + FN),
      Accuracy = (TP + TN) / N,
      F1 = 2 * recall * ppv / (recall + ppv),
      N = N
    )
  }
  do.call(rbind, res_list)
}

# --- 5. Main Execution Loop -----------------------------------------------------

results_auc <- list()
results_calib <- list()
results_dca <- list()
results_bin <- list()

cat("Starting SORG Analysis Pipeline (v11 - four pelvic location groups)...\n")

for (grp in groups_config) {
  cat("\nProcessing Group:", grp$name, "\n")
  sub_df <- df %>% filter(eval(grp$expr))
  if (nrow(sub_df) < 5) {
    cat("  Skipping (Insufficient Data)\n")
    next
  }

  for (tp_name in names(models_config)) {
    cfg <- models_config[[tp_name]]
    valid_idx <- which(cfg$models %in% names(sub_df))
    if (length(valid_idx) == 0) {
      next
    }
    curr_models <- cfg$models[valid_idx]
    curr_labels <- cfg$labels[valid_idx]
    cat("  Timepoint:", tp_name, "\n")

    results_auc[[length(results_auc) + 1]] <- run_roc(
      sub_df,
      cfg$outcome,
      curr_models,
      curr_labels,
      grp$name,
      tp_name
    )

    for (i in seq_along(curr_models)) {
      results_calib[[length(results_calib) + 1]] <- run_calib(
        sub_df,
        cfg$outcome,
        curr_models[i],
        curr_labels[i],
        grp$name,
        tp_name
      )
    }

    dca_data <- run_dca(sub_df, cfg$outcome, curr_models, curr_labels, grp$name, tp_name)
    if (!is.null(dca_data)) {
      results_dca[[length(results_dca) + 1]] <- dca_data
    }

    results_bin[[length(results_bin) + 1]] <- run_binary_metrics(
      sub_df,
      cfg$outcome,
      curr_models,
      curr_labels,
      grp$name,
      tp_name
    )
  }
}

# --- 6. Save Results ------------------------------------------------------------

compact_rows <- function(x) {
  x <- x[!vapply(x, is.null, logical(1))]
  if (length(x) == 0) {
    return(NULL)
  }
  do.call(rbind, x)
}

final_auc_raw <- compact_rows(results_auc)
if (!is.null(final_auc_raw)) {
  final_auc <- final_auc_raw %>%
    mutate(AUC_CI = sprintf("%.3f (%.3f-%.3f)", AUC, CI_L, CI_U)) %>%
    select(Group, Timepoint, Model, N, Events, AUC_CI, P_Value)
  write_csv(final_auc, file.path(dir_tables, "1_AUROC_Results.csv"))
}

final_calib_raw <- compact_rows(results_calib)
if (!is.null(final_calib_raw)) {
  final_calib <- final_calib_raw %>%
    mutate(
      Brier_Formatted = sprintf("%.3f (%.3f-%.3f)", Brier_Model, Brier_Model_CI_L, Brier_Model_CI_U),
      Null_Brier_Formatted = sprintf("%.3f (%.3f-%.3f)", Brier_Null, Brier_Null_CI_L, Brier_Null_CI_U),
      Slope_Formatted = sprintf("%.3f (%.3f-%.3f)", Slope, Slope_CI_L, Slope_CI_U),
      Intercept = sprintf("%.3f", Intercept)
    ) %>%
    select(Group, Timepoint, Model, Brier_Formatted, Null_Brier_Formatted, Intercept, Slope_Formatted)
  write_csv(final_calib, file.path(dir_tables, "2_Calibration_Brier_Results.csv"))
}

final_bin_raw <- compact_rows(results_bin)
if (!is.null(final_bin_raw)) {
  final_bin <- final_bin_raw %>%
    mutate(across(where(is.numeric), ~ sprintf("%.3f", .)))
  write_csv(final_bin, file.path(dir_tables, "3_Binary_Classification_Metrics.csv"))
}

final_dca <- compact_rows(results_dca)
if (!is.null(final_dca)) {
  write_csv(final_dca, file.path(dir_tables, "4_DCA_Data_Points.csv"))
  cat("DCA Numeric Data saved to '4_DCA_Data_Points.csv'\n")
}

cat("\n========================================\n")
cat("Analysis Complete!\n")
cat("Figures saved in:", dir_figures, "\n")
cat("Tables saved in:", dir_tables, "\n")
cat("========================================\n")
