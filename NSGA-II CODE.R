# === Project: Climate-Based Crop Optimization Using NSGA-II (Winter Cereals) ===
# === Author: Akash Paimpallil Jose ===
# === Purpose: Identify best planting months for winter wheat and barley (1885–2024) ===

# ------------------------ Load Libraries ------------------------
required_pkgs <- c(
  "mco","readxl","dplyr","ggplot2","tidyr","stringr","scales",
  "Kendall","trend","viridis","RColorBrewer"
)
invisible(lapply(required_pkgs, function(pkg) {
  if (!require(pkg, character.only = TRUE)) install.packages(pkg, dependencies = TRUE)
  library(pkg, character.only = TRUE)
}))

# NSGA settings
NSGA_POPSIZE <- 48     # population size
NSGA_GENERATIONS <- 50            # number of generations

# Epochs for effect-size comparisons
EPOCH1 <- c(1885, 1940)
EPOCH2 <- c(1980, 2024)

# ---- GDD-driven duration toggle ----
USE_GDD_DRIVEN_DURATION <- TRUE
MIN_DUR_FACTOR <- 0.5
MAX_DUR_FACTOR <- 2.0

# ------------------------ Utility ------------------------
safe_start_month <- function(x) {
  sm <- round(x)
  # For winter cereals, constrain to autumn sowing (Sep-Nov)
  pmin(11, pmax(9, sm))
}

months <- tolower(month.abb)
weeks_per_month <- 365.25 / 12 / 7  # ≈4.348

# ------------------------ Load Climate Data ------------------------
read_monthly_file <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  df <- readxl::read_excel(path) %>% rename_with(tolower)
  if (!("year" %in% names(df))) stop("Missing 'year' column in: ", path)
  if (!all(months %in% colnames(df))) {
    missing <- setdiff(months, colnames(df))
    stop("Missing month columns in ", path, ": ", paste(missing, collapse = ", "))
  }
  df %>%
    mutate(year = suppressWarnings(as.numeric(year))) %>%
    select(year, all_of(months)) %>%
    filter(year >= 1885, year <= 2024)
}

temp_data <- tryCatch(read_monthly_file("TEMPERATURE.xlsx"),
                      error = function(e) stop("Error loading temperature data: ", e$message))
prec_data <- tryCatch(read_monthly_file("PRECIPITATION.xlsx"),
                      error = function(e) stop("Error loading precipitation data: ", e$message))

stopifnot(nrow(temp_data) == nrow(prec_data),
          all(temp_data$year == prec_data$year, na.rm = TRUE))

stopifnot(all(complete.cases(temp_data[, months])),
          all(complete.cases(prec_data[, months])))

decade_breaks <- seq(min(temp_data$year, na.rm = TRUE), max(temp_data$year, na.rm = TRUE) + 10, by = 10)
decade_labels <- paste(head(decade_breaks, -1), tail(decade_breaks, -1) - 1, sep = "–")

# ------------------------ Biophysical Winter Cereal Phase Definitions ------------------------
# Focus on the two dominant winter cereals in England: wheat and barley
crop_requirements <- list(
  wheat = list(
    name = "Wheat", type = "winter",
    phases = list(
      list(name = "Germination/Emergence", temp = c(3, 20), precip = c(25, 60), gdd = 100, weeks = 2),
      list(name = "Tillering/Vernalization", temp = c(0, 12), precip = c(40, 80), gdd = 200, weeks = 8),
      list(name = "Stem Elongation", temp = c(8, 20), precip = c(50, 100), gdd = 400, weeks = 4),
      list(name = "Booting/Heading", temp = c(12, 22), precip = c(40, 80), gdd = 200, weeks = 3),
      list(name = "Anthesis", temp = c(15, 25), precip = c(30, 60), gdd = 150, weeks = 1),
      list(name = "Grain Filling", temp = c(16, 24), precip = c(30, 70), gdd = 600, weeks = 4),
      list(name = "Maturation/Ripening", temp = c(18, 28), precip = c(10, 40), gdd = 200, weeks = 2)
    )
  ),
  barley = list(
    name = "Barley", type = "winter",
    phases = list(
      list(name = "Germination/Emergence", temp = c(3, 18), precip = c(30, 70), gdd = 90, weeks = 2),
      list(name = "Tillering/Vernalization", temp = c(0, 10), precip = c(40, 80), gdd = 180, weeks = 6),
      list(name = "Stem Elongation", temp = c(8, 18), precip = c(45, 90), gdd = 350, weeks = 4),
      list(name = "Heading/Awn Emergence", temp = c(12, 20), precip = c(35, 70), gdd = 180, weeks = 2),
      list(name = "Anthesis", temp = c(14, 22), precip = c(30, 60), gdd = 120, weeks = 1),
      list(name = "Grain Filling", temp = c(15, 22), precip = c(25, 60), gdd = 500, weeks = 3),
      list(name = "Maturation", temp = c(16, 26), precip = c(10, 35), gdd = 150, weeks = 2)
    )
  )
)

# ------------------------ Shared helpers ------------------------
phase_climate_value <- function(values_curr, values_next, start_time, weeks) {
  len_months <- weeks / weeks_per_month
  end_time <- start_time + len_months
  overlap_interval <- function(a, b, m_start, m_end) pmax(0, pmin(b, m_end) - pmax(a, m_start))
  overlaps_curr <- numeric(12); overlaps_next <- numeric(12)
  if (end_time <= 12) {
    for (m in 0:11) overlaps_curr[m + 1] <- overlap_interval(start_time, end_time, m, m + 1)
  } else {
    part1_end <- 12; part2_end <- end_time - 12
    for (m in 0:11) {
      overlaps_curr[m + 1] <- overlap_interval(start_time, part1_end, m, m + 1)
      overlaps_next[m + 1] <- overlap_interval(0, part2_end, m, m + 1)
    }
    if (is.null(values_next)) { overlaps_curr <- overlaps_curr + overlaps_next; overlaps_next[] <- 0 }
  }
  total_overlap <- sum(overlaps_curr) + sum(overlaps_next)
  if (total_overlap <= 0) return(NA_real_)
  val_curr <- if (!is.null(values_curr)) sum(values_curr * overlaps_curr) else 0
  val_next <- if (!is.null(values_next)) sum(values_next * overlaps_next) else 0
  (val_curr + val_next) / total_overlap
}

compute_biological_penalty <- function(val, range, stress_factors = NULL) {
  if (all(is.na(val))) {
    base_pen <- mean(abs(range - mean(range)))
  } else {
    val <- val[!is.na(val)]
    below <- pmax(0, range[1] - val)
    above <- pmax(0, val - range[2])
    base_pen <- mean(below + above)
  }
  if (!is.null(stress_factors)) base_pen <- base_pen * (1 + sum(stress_factors, na.rm = TRUE))
  base_pen
}

# ------------------------ Biophysical evaluator ------------------------
BASE_TEMPS <- list(wheat = 0, barley = 0)
OPTIMAL_TEMPS <- list(wheat = 15, barley = 14)
CRITICAL_TEMPS <- list(frost_kill = -6, heat_stress = 30, terminal_heat = 35)
VERNALIZATION_DAYS <- list(wheat = 40, barley = 30)
PHOTOPERIOD_CRITICAL <- list(wheat = 12, barley = 11)
DAYLEN <- c(8,9,11,13,15,17,17,16,14,12,9,8)

USE_VERNALIZATION <- TRUE
USE_PHOTOPERIOD   <- TRUE
USE_MOISTURE_STRESS <- TRUE
USE_HEAT_STRESS     <- TRUE

gdd_daily <- function(temp, base_temp, optimal_temp) pmax(0, pmin(temp, optimal_temp) - base_temp)

expected_vern_days <- function(month_means, required_days, weeks_window) {
  if (required_days == 0) return(required_days)
  sdT <- 3
  days_total <- round(weeks_window * 7)
  p_in <- mean(pnorm(7, mean = month_means, sd = sdT) - pnorm(0, mean = month_means, sd = sdT), na.rm = TRUE)
  days_total * p_in
}

photoperiod_effect <- function(month_idx, critical_hours) {
  dl <- DAYLEN[month_idx]
  if (dl >= critical_hours) 1.0 else dl / critical_hours
}

pet_simple <- function(temp) { pet <- 16 * (10 * temp / 30)^1.5; pmax(0, pet) }
water_stress_idx <- function(precip, temp, phase_name) {
  if (!USE_MOISTURE_STRESS || any(is.na(c(precip, temp)))) return(0)
  pet <- pet_simple(temp); wb <- precip - pet
  if (grepl("Germination|Emergence", phase_name)) {
    return(pmax(0, pmin(1, ifelse(wb < -10, 1 - (wb + 10)/-20, 0))))
  } else if (grepl("Grain Filling|Anthesis", phase_name)) {
    return(pmax(0, pmin(1, ifelse(wb < -5, 1 - (wb + 5)/-15, 0))))
  } else {
    return(pmax(0, pmin(1, ifelse(wb < 0, 1 - wb/-10, 0))))
  }
}

heat_stress_idx <- function(mean_temp, phase_name, weeks) {
  if (!USE_HEAT_STRESS || is.na(mean_temp)) return(0)
  sdT <- 3; days <- weeks * 7
  p_hot  <- 1 - pnorm(CRITICAL_TEMPS$heat_stress, mean = mean_temp, sd = sdT)
  p_ext  <- 1 - pnorm(CRITICAL_TEMPS$terminal_heat, mean = mean_temp, sd = sdT)
  heat_days <- days * p_hot; extreme_days <- days * p_ext
  if (grepl("Heading|Grain Filling|Anthesis|Booting|Panicle", phase_name)) {
    stress <- (heat_days * 0.05) + (extreme_days * 0.15)
  } else {
    stress <- (extreme_days * 0.03)
  }
  pmin(1, stress)
}

evaluate_crop_vec_biophysical <- function(crop, temp_vec_curr, prec_vec_curr,
                                          temp_vec_next = NULL, prec_vec_next = NULL, start_month) {
  temp_score <- 0; prec_score <- 0
  current_time <- (start_month - 1) %% 12
  crop_name <- tolower(crop$name)
  base_temp <- BASE_TEMPS[[crop_name]]; opt_temp <- OPTIMAL_TEMPS[[crop_name]]
  vern_req <- VERNALIZATION_DAYS[[crop_name]]; photo_crit <- PHOTOPERIOD_CRITICAL[[crop_name]]
  
  # Enhanced vernalization check for winter cereals
  if (!is.null(crop$type) && crop$type == "winter" && USE_VERNALIZATION && vern_req > 0) {
    winter_idx <- c(11,12,1,2,3)  # Nov-Mar vernalization window
    winter_means <- temp_vec_curr[winter_idx]
    # For autumn-sown crops, include next year's winter months if available
    if (!is.null(temp_vec_next)) {
      winter_means_next <- temp_vec_next[1:3]  # Jan-Mar of next year
      winter_means <- c(winter_means[1:2], winter_means_next)  # Nov-Dec current + Jan-Mar next
    }
    vern_days <- expected_vern_days(winter_means, vern_req, weeks_window = 15)
    if (vern_days < 0.8 * vern_req) {
      temp_score <- temp_score + 50 * (1 - (vern_days / vern_req))
    }
  }
  
  for (i in seq_along(crop$phases)) {
    ph <- crop$phases[[i]]
    nominal_weeks <- ph$weeks
    t_nom <- phase_climate_value(temp_vec_curr, temp_vec_next, current_time, nominal_weeks)
    
    if (USE_GDD_DRIVEN_DURATION && !is.null(ph$gdd) && !is.na(t_nom)) {
      daily_gdd <- gdd_daily(t_nom, base_temp, opt_temp)
      if (daily_gdd <= 0) {
        adj_weeks <- nominal_weeks * MAX_DUR_FACTOR
      } else {
        weeks_needed <- ph$gdd / (daily_gdd * 7)
        dur_factor   <- weeks_needed / nominal_weeks
        dur_factor   <- pmin(pmax(dur_factor, MIN_DUR_FACTOR), MAX_DUR_FACTOR)
        adj_weeks    <- nominal_weeks * dur_factor
      }
    } else {
      adj_weeks <- nominal_weeks
    }
    
    tval <- phase_climate_value(temp_vec_curr, temp_vec_next, current_time, adj_weeks)
    pval <- phase_climate_value(prec_vec_curr, prec_vec_next, current_time, adj_weeks)
    
    stresses <- c()
    stresses <- c(stresses, water_stress_idx(precip = pval, temp = tval, phase_name = ph$name))
    stresses <- c(stresses, heat_stress_idx(mean_temp = tval, phase_name = ph$name, weeks = adj_weeks))
    
    if (USE_PHOTOPERIOD) {
      cm <- floor(current_time) %% 12 + 1
      peff <- photoperiod_effect(cm, photo_crit)
      if (peff < 1) stresses <- c(stresses, 1 - peff)
    }
    
    tpen <- compute_biological_penalty(tval, ph$temp, stresses)
    ppen <- compute_biological_penalty(pval, ph$precip, NULL)
    
    # Enhanced weighting for winter cereal phases
    phase_weight <- switch(ph$name,
                           "Anthesis" = 2.0, "Grain Filling" = 1.8,
                           "Heading/Awn Emergence" = 1.5, "Booting/Heading" = 1.5,
                           "Stem Elongation" = 1.2, 
                           "Tillering/Vernalization" = 1.3,  # Higher weight for winter cereals
                           "Tillering" = 1.1,
                           "Germination/Emergence" = 1.0, "Maturation/Ripening" = 0.8, "Maturation" = 0.8, 1.0
    )
    
    temp_score <- temp_score + phase_weight * tpen
    prec_score <- prec_score + phase_weight * ppen
    
    current_time <- (current_time + adj_weeks / weeks_per_month) %% 12
  }
  
  # Winter-specific frost risk for autumn establishment
  if (start_month %in% c(9,10,11)) {
    early_winter_months <- c(11,12,1)
    min_t <- temp_vec_curr[early_winter_months]
    if (!is.null(temp_vec_next)) {
      min_t <- c(min_t[1:2], temp_vec_next[1])  # Nov-Dec current + Jan next
    }
    if (any(min_t < CRITICAL_TEMPS$frost_kill, na.rm = TRUE)) temp_score <- temp_score + 30
  }
  
  c(temp_score, prec_score)
}

evaluate_crop_vec <- function(crop, temp_vec_curr, prec_vec_curr,
                              temp_vec_next = NULL, prec_vec_next = NULL, start_month) {
  evaluate_crop_vec_biophysical(crop, temp_vec_curr, prec_vec_curr, temp_vec_next, prec_vec_next, start_month)
}

# ------------------------ IMPROVED JOINT OPTIMIZATION FUNCTION ------------------------
evaluate_all_crops_vec <- function(crops, temp_vec_curr, prec_vec_curr, temp_vec_next = NULL, prec_vec_next = NULL) {
  function(x) {
    start_month <- safe_start_month(x[1])
    score_mat <- sapply(crops, function(crop) {
      evaluate_crop_vec(crop, temp_vec_curr, prec_vec_curr, temp_vec_next, prec_vec_next, start_month)
    })
    
    # Get individual crop penalties
    wheat_penalties <- score_mat[,1]
    barley_penalties <- score_mat[,2]
    
    # Calculate total penalties for each crop
    wheat_total <- sum(wheat_penalties)
    barley_total <- sum(barley_penalties)
    
    # Set reasonable penalty thresholds based on data analysis
    # These should be adjusted based on your data distribution
    max_acceptable_temp_penalty <- 120
    max_acceptable_prec_penalty <- 120
    
    # Apply penalty multipliers if individual crops exceed reasonable thresholds
    temp_penalty_multiplier <- 1
    prec_penalty_multiplier <- 1
    
    # Penalize if either crop's temperature penalty is too high
    if (wheat_penalties[1] > max_acceptable_temp_penalty || barley_penalties[1] > max_acceptable_temp_penalty) {
      temp_penalty_multiplier <- 2
    }
    
    # Penalize if either crop's precipitation penalty is too high  
    if (wheat_penalties[2] > max_acceptable_prec_penalty || barley_penalties[2] > max_acceptable_prec_penalty) {
      prec_penalty_multiplier <- 2
    }
    
    # Use weighted average instead of simple sum, with constraint penalties
    base_temp_penalty <- 0.5 * wheat_penalties[1] + 0.5 * barley_penalties[1]
    base_prec_penalty <- 0.5 * wheat_penalties[2] + 0.5 * barley_penalties[2]
    
    # Apply constraint penalties
    final_temp_penalty <- base_temp_penalty * temp_penalty_multiplier
    final_prec_penalty <- base_prec_penalty * prec_penalty_multiplier
    
    c(final_temp_penalty, final_prec_penalty)
  }
}

# ------------------------ Pareto utilities ------------------------
is_dominated <- function(mat) {
  n <- nrow(mat); dom <- logical(n)
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if (all(mat[j, ] <= mat[i, ]) && any(mat[j, ] < mat[i, ])) { dom[i] <- TRUE; break }
  }
  dom
}

knee_point <- function(pareto_df, obj1 = "temp_penalty", obj2 = "prec_penalty") {
  if (nrow(pareto_df) == 0) return(tibble(start_month = NA_integer_, temp_penalty = NA_real_, prec_penalty = NA_real_, knee_score = NA_real_))
  pareto_df <- tidyr::drop_na(pareto_df, all_of(c(obj1, obj2)))
  if (nrow(pareto_df) == 0) return(tibble(start_month = NA_integer_, temp_penalty = NA_real_, prec_penalty = NA_real_, knee_score = NA_real_))
  mat <- as.matrix(pareto_df[, c(obj1, obj2)])
  normed <- apply(mat, 2, function(col) { rng <- range(col, na.rm = TRUE); if (diff(rng) == 0) rep(0, length(col)) else (col - rng[1])/(rng[2]-rng[1]) })
  if (!is.matrix(normed)) normed <- matrix(normed, nrow = 1, ncol = 2)
  idx1 <- which.min(normed[, 1]); idx2 <- which.min(normed[, 2])
  p1 <- normed[idx1, ]; p2 <- normed[idx2, ]; v <- p2 - p1; v_norm <- sqrt(sum(v^2))
  if (v_norm == 0) { res <- pareto_df[1, , drop = FALSE]; res$knee_score <- 0; return(res) }
  distances <- apply(normed, 1, function(p) abs(v[2]*(p[1]-p1[1]) - v[1]*(p[2]-p1[2]))/v_norm)
  res <- pareto_df[which.max(distances), , drop = FALSE]; res$knee_score <- max(distances); res
}

# ------------------------ NSGA runs with live ETA ------------------------
all_solutions <- list()
common_solutions_list <- list()
scores_list <- list()
best_knee_solutions <- list()
best_common_knee <- list()

n_years <- nrow(temp_data)
n_crops <- length(crop_requirements)
tasks_total <- n_years * (n_crops + 1)
tasks_done <- 0
t0 <- Sys.time()

print_eta <- function(stage) {
  elapsed <- difftime(Sys.time(), t0, units = "secs") |> as.numeric()
  rate <- if (tasks_done > 0) elapsed / tasks_done else NA_real_
  remain <- if (is.finite(rate)) (tasks_total - tasks_done) * rate else NA_real_
  fmt <- function(s) { if (is.na(s) || !is.finite(s)) "--:--:--" else {
    s <- round(s); sprintf("%02d:%02d:%02d", s %/% 3600, (s %% 3600) %/% 60, s %% 60)
  }}
  cat(sprintf("\r[%d/%d] %-20s | elapsed %s | ETA %s",
              tasks_done, tasks_total, stage, fmt(elapsed), fmt(remain)))
  flush.console()
}

cat("Starting NSGA-II optimization for WINTER CEREALS (September-November sowing)...\n")
cat("Focus: Winter wheat and barley - the dominant cereal crops in England\n")
cat("Using IMPROVED joint optimization with constraint penalties...\n")

for (i in seq_len(n_years)) {
  year <- temp_data$year[i]
  row_temp <- temp_data[i, months]; row_prec <- prec_data[i, months]
  next_temp <- if (i < n_years) temp_data[i + 1, months] else NULL
  next_prec <- if (i < n_years) prec_data[i + 1, months] else NULL
  temp_vec_curr <- as.numeric(row_temp[1, months]); prec_vec_curr <- as.numeric(row_prec[1, months])
  temp_vec_next <- if (!is.null(next_temp)) as.numeric(next_temp[1, months]) else NULL
  prec_vec_next <- if (!is.null(next_prec)) as.numeric(next_prec[1, months]) else NULL
  
  # Per-crop optimization (autumn sowing for winter cereals)
  for (crop_name in names(crop_requirements)) {
    crop <- crop_requirements[[crop_name]]
    set.seed(as.integer(year) * 100 + match(crop_name, names(crop_requirements)))
    stage <- sprintf("Year %d - %s", year, crop_name); print_eta(stage)
    res <- nsga2(
      fn = function(x) evaluate_crop_vec(crop, temp_vec_curr, prec_vec_curr, temp_vec_next, prec_vec_next, safe_start_month(x[1])),
      idim = 1, odim = 2,
      lower.bounds = c(9), upper.bounds = c(11),  # September-November sowing for winter cereals
      popsize = NSGA_POPSIZE, generations = NSGA_GENERATIONS
    )
    df <- as.data.frame(res$value); colnames(df) <- c("temp_penalty", "prec_penalty")
    df$start_month <- safe_start_month(res$par[, 1])
    df$total_penalty <- df$temp_penalty + df$prec_penalty
    df$crop <- crop_name; df$solution_id <- seq_len(nrow(df)); df$year <- year
    key <- paste(year, crop_name, sep = "_")
    all_solutions[[key]] <- df
    
    yr_key <- as.character(year)
    if (is.null(scores_list[[yr_key]])) scores_list[[yr_key]] <- list()
    scores_list[[yr_key]][[crop_name]] <- min(df$total_penalty, na.rm = TRUE)
    
    nd_flag <- !is_dominated(as.matrix(df[, c("temp_penalty", "prec_penalty")]))
    pareto_df <- df[nd_flag, , drop = FALSE]
    knee <- knee_point(pareto_df, "temp_penalty", "prec_penalty")
    minsum <- pareto_df %>% slice_min(order_by = temp_penalty + prec_penalty, n = 1, with_ties = FALSE)
    
    best_knee_solutions[[key]] <- knee %>% mutate(crop = crop_name, year = year, selector = "knee")
    best_knee_solutions[[paste0(key, "_minsum")]] <- minsum %>% mutate(crop = crop_name, year = year, selector = "minsum")
    
    tasks_done <- tasks_done + 1
    print_eta(stage)
  }
  
  # Joint optimization for winter cereals (autumn sowing) - NOW IMPROVED
  set.seed(as.integer(year) * 100 + 999)
  stage <- sprintf("Year %d - joint IMPROVED", year); print_eta(stage)
  joint_fn_vec <- evaluate_all_crops_vec(crop_requirements, temp_vec_curr, prec_vec_curr, temp_vec_next, prec_vec_next)
  resj <- nsga2(fn = joint_fn_vec, idim = 1, odim = 2,
                lower.bounds = c(9), upper.bounds = c(11),  # September-November sowing for winter cereals
                popsize = NSGA_POPSIZE, generations = NSGA_GENERATIONS)
  df_joint <- as.data.frame(resj$value); colnames(df_joint) <- c("temp_penalty", "prec_penalty")
  df_joint$start_month <- safe_start_month(resj$par[, 1])
  df_joint$total_penalty <- df_joint$temp_penalty + df_joint$prec_penalty
  df_joint$year <- year; df_joint$solution_id <- seq_len(nrow(df_joint))
  common_solutions_list[[as.character(year)]] <- df_joint
  
  nd_flag_joint <- !is_dominated(as.matrix(df_joint[, c("temp_penalty", "prec_penalty")]))
  pareto_joint <- df_joint[nd_flag_joint, , drop = FALSE]
  knee_joint <- knee_point(pareto_joint, "temp_penalty", "prec_penalty")
  minsum_joint <- pareto_joint %>% slice_min(order_by = temp_penalty + prec_penalty, n = 1, with_ties = FALSE)
  best_common_knee[[as.character(year)]] <- knee_joint %>% mutate(year = year, selector = "knee")
  best_common_knee[[paste0(as.character(year), "_minsum")]] <- minsum_joint %>% mutate(year = year, selector = "minsum")
  
  tasks_done <- tasks_done + 1
  print_eta(stage)
}
cat("\nAll NSGA-II runs complete for WINTER CEREALS.\n")
cat("IMPROVED joint optimization implemented with constraint penalties.\n")

# ------------------------ Combine and aggregate ------------------------
combined_solutions <- bind_rows(all_solutions) %>%
  mutate(decade = cut(year, breaks = decade_breaks, labels = decade_labels, right = FALSE))

best_knee_df <- bind_rows(best_knee_solutions) %>%
  filter(selector == "knee") %>%
  mutate(decade = cut(year, breaks = decade_breaks, labels = decade_labels, right = FALSE),
         total_penalty = temp_penalty + prec_penalty)

# Global scaling for cross-year/crop comparability
global_temp_median <- median(best_knee_df$temp_penalty, na.rm = TRUE)
global_temp_iqr <- IQR(best_knee_df$temp_penalty, na.rm = TRUE)
global_prec_median <- median(best_knee_df$prec_penalty, na.rm = TRUE)
global_prec_iqr <- IQR(best_knee_df$prec_penalty, na.rm = TRUE)

best_knee_df <- best_knee_df %>%
  mutate(
    norm_temp_global = if (global_temp_iqr == 0) 0 else (temp_penalty - global_temp_median) / global_temp_iqr,
    norm_prec_global = if (global_prec_iqr == 0) 0 else (prec_penalty - global_prec_median) / global_prec_iqr,
    combined_norm_penalty = norm_temp_global + norm_prec_global
  )

# Best crop per year (knee-based, globally normalized)
best_crop_per_year <- best_knee_df %>%
  group_by(year) %>%
  slice_min(order_by = combined_norm_penalty, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(decade = cut(year, breaks = decade_breaks, labels = decade_labels, right = FALSE))

# Best crop per decade (modal)
best_crop_per_decade <- best_crop_per_year %>%
  group_by(decade, crop) %>%
  tally(name = "count") %>%
  group_by(decade) %>%
  mutate(frac = count / sum(count)) %>%
  arrange(decade, desc(frac)) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  select(decade, best_crop = crop, frac)

# Aggregate scores per decade
scores_df <- bind_rows(lapply(names(scores_list), function(yr) {
  tibble(
    year = as.integer(yr),
    wheat = scores_list[[yr]]$wheat,
    barley = scores_list[[yr]]$barley
  )
})) %>%
  mutate(decade = cut(year, breaks = decade_breaks, labels = decade_labels, right = FALSE)) %>%
  group_by(decade) %>%
  summarise(
    wheat = mean(wheat, na.rm = TRUE),
    barley = mean(barley, na.rm = TRUE),
    .groups = "drop"
  )


cat("\n joint optimization complete!\n")


# ------------------------ Plots for Winter Cereals ------------------------
# 1) Decadal climate penalties
long_scores <- scores_df %>%
  select(decade, barley, wheat) %>%
  pivot_longer(cols = -decade, names_to = "crop", values_to = "score")

ggplot(long_scores, aes(x = decade, y = score, color = crop, group = crop)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  labs(title = "Decadal Climate Penalties for Winter Cereals (lower = better)",
       subtitle = "September-November sowing optimization: Wheat and Barley",
       x = "Decade", 
       y = "Penalty", 
       color = "Crop") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 14),
    axis.text.y = element_text(face = "bold", size = 14),
    axis.title.x = element_text(face = "bold", size = 16),
    axis.title.y = element_text(face = "bold", size = 16),
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(face = "bold", size = 14),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(face = "bold", size = 12)
  )
# 2) Scatter of all NSGA solutions + crop medians per decade
all_solutions_df <- combined_solutions
median_points <- combined_solutions %>%
  group_by(decade, crop) %>%
  summarise(
    median_temp = median(temp_penalty, na.rm = TRUE),
    median_prec = median(prec_penalty, na.rm = TRUE),
    .groups = "drop"
  ) %>% arrange(decade, median_temp)

ggplot(long_scores, aes(x = decade, y = score, color = crop, group = crop)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  labs(title = "Decadal Climate Penalties for Winter Cereals (lower = better)",
       subtitle = "September-November sowing optimization: Wheat and Barley",
       x = "Decade", 
       y = "Penalty", 
       color = "Crop") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 16),  # Even bigger years
    axis.text.y = element_text(face = "bold", size = 16),                        # Even bigger values
    axis.title.x = element_text(face = "bold", size = 16),
    axis.title.y = element_text(face = "bold", size = 16),
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(face = "bold", size = 14),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(face = "bold", size = 12)
  )
# 3) Joint knee tables + modal month per decade
best_common_knee_df <- bind_rows(best_common_knee) %>%
  filter(selector == "knee") %>%
  mutate(decade = cut(year, breaks = decade_breaks, labels = decade_labels, right = FALSE),
         start_month_name = month.abb[start_month],
         total_penalty = temp_penalty + prec_penalty) %>%
  select(year, decade, start_month, start_month_name, temp_penalty, prec_penalty, total_penalty)

best_common_per_decade <- best_common_knee_df %>%
  group_by(decade, start_month) %>% tally(name = "count") %>%
  group_by(decade) %>% mutate(frac = count / sum(count)) %>%
  arrange(decade, desc(frac)) %>% slice_head(n = 1) %>% ungroup() %>%
  mutate(start_month_name = month.abb[start_month]) %>%
  select(decade, best_start_month = start_month, best_start_month_name = start_month_name, frac)
print("Modal autumn sowing months for winter cereals by decade:")
print(best_common_per_decade)

common_median_per_decade <- best_common_knee_df %>%
  group_by(decade) %>%
  summarise(
    median_temp = median(temp_penalty, na.rm = TRUE),
    median_prec = median(prec_penalty, na.rm = TRUE),
    .groups = "drop"
  )

ggplot(all_solutions_df, aes(x = temp_penalty, y = prec_penalty)) +
  geom_point(aes(color = crop), alpha = 0.25, size = 1) +
  geom_point(data = common_median_per_decade, 
             aes(x = median_temp, y = median_prec), 
             color = "black", size = 4, shape = 18) +
  facet_wrap(~ decade) +
  labs(title = "Common Feasible Solution per Decade for Winter Cereals",
       subtitle = "Joint NSGA-II optimization for autumn sowing: Wheat and Barley",
       x = "Temperature Penalty", 
       y = "Precipitation Penalty", 
       color = "Crop") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(face = "bold", size = 16),
    axis.text.y = element_text(face = "bold", size = 16),
    axis.title.x = element_text(face = "bold", size = 16),
    axis.title.y = element_text(face = "bold", size = 16),
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(face = "bold", size = 14),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(face = "bold", size = 12),
    strip.text = element_text(face = "bold", size = 13)
  )

# 4) Start-month fluctuation per crop (decadal mean ± SD) - autumn focus
best_start_months_df <- best_knee_df %>% select(decade, crop, start_month)
start_month_fluctuation <- best_start_months_df %>%
  group_by(decade, crop) %>%
  summarise(mean_month = mean(start_month), sd_month = sd(start_month), .groups = "drop")

ggplot(start_month_fluctuation, aes(x = decade, y = mean_month, color = crop, group = crop)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_month - sd_month, ymax = mean_month + sd_month), width = 0.3) +
  scale_y_continuous(breaks = 9:11, labels = month.abb[9:11], limits = c(8.5, 11.5)) +
  labs(title = "Optimal Autumn Sowing Timing for Winter Cereals (Decadal Means ± SD)",
       subtitle = "September-November sowing window: Winter wheat and barley",
       x = "Decade",
       y = "Optimal Sowing Month",
       color = "Crop") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 16),
    axis.text.y = element_text(face = "bold", size = 16),
    axis.title.x = element_text(face = "bold", size = 16),
    axis.title.y = element_text(face = "bold", size = 16),
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(face = "bold", size = 14),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(face = "bold", size = 12)
  )

# 5) Best common start-month fluctuation for winter cereals
common_start_fluctuation <- best_common_knee_df %>%
  group_by(decade) %>%
  summarise(mean_month = mean(start_month, na.rm = TRUE),
            sd_month = sd(start_month, na.rm = TRUE), .groups = "drop")

ggplot(common_start_fluctuation, aes(x = decade, y = mean_month, group = 1)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = mean_month - sd_month, ymax = mean_month + sd_month), 
                width = 0.3) +
  scale_y_continuous(breaks = 9:11, labels = month.abb[9:11], limits = c(8.5, 11.5)) +
  labs(title = "Optimal Joint Autumn Sowing Timing for Winter Cereals (Mean ± SD)",
       subtitle = "Compromise sowing strategy for winter wheat and barley",
       x = "Decade", 
       y = "Optimal Sowing Month") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 16),
    axis.text.y = element_text(face = "bold", size = 16),
    axis.title.x = element_text(face = "bold", size = 16),
    axis.title.y = element_text(face = "bold", size = 16),
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(face = "bold", size = 14)
  )

# ------------------------ Validation via Enumeration (Autumn Months Only) ------------------------
month_distance <- function(a, b) { diff <- abs(a - b) %% 12; pmin(diff, 12 - diff) }

enumerate_start_months <- function(crop, row_temp, row_prec, next_temp, next_prec) {
  tv <- as.numeric(row_temp[1, months]); pv <- as.numeric(row_prec[1, months])
  tvn <- if (!is.null(next_temp)) as.numeric(next_temp[1, months]) else NULL
  pvn <- if (!is.null(next_prec)) as.numeric(next_prec[1, months]) else NULL
  bind_rows(lapply(9:11, function(sm) {  # Only autumn months for winter cereals
    sc <- evaluate_crop_vec(crop, tv, pv, tvn, pvn, sm)
    data.frame(start_month = sm, temp_penalty = sc[1], prec_penalty = sc[2], total_penalty = sum(sc))
  }))
}

enumerate_joint <- function(crops, row_temp, row_prec, next_temp, next_prec) {
  tv <- as.numeric(row_temp[1, months]); pv <- as.numeric(row_prec[1, months])
  tvn <- if (!is.null(next_temp)) as.numeric(next_temp[1, months]) else NULL
  pvn <- if (!is.null(next_prec)) as.numeric(next_prec[1, months]) else NULL
  fn <- evaluate_all_crops_vec(crops, tv, pv, tvn, pvn)
  bind_rows(lapply(9:11, function(sm) {  # Only autumn months for winter cereals
    sc <- fn(c(sm))
    data.frame(start_month = sm, temp_penalty = sc[1], prec_penalty = sc[2], total_penalty = sum(sc))
  }))
}

get_pareto <- function(df) {
  mat <- as.matrix(df[, c("temp_penalty", "prec_penalty")]); nd <- !is_dominated(mat); df[nd, , drop = FALSE]
}

compare_fronts <- function(nsga_df, enum_df) {
  pareto_nsga <- get_pareto(nsga_df); pareto_enum <- get_pareto(enum_df)
  nsga_mat <- as.matrix(pareto_nsga[, c("temp_penalty", "prec_penalty")])
  enum_mat <- as.matrix(pareto_enum[, c("temp_penalty", "prec_penalty")])
  coverage <- mean(apply(enum_mat, 1, function(e) any(apply(nsga_mat, 1, function(n) all(n <= e)))))
  knee_nsga <- knee_point(pareto_nsga); knee_enum <- knee_point(pareto_enum)
  list(
    coverage_enum_by_nsga = coverage,
    enum_pareto_size = nrow(pareto_enum),
    nsga_pareto_size = nrow(pareto_nsga),
    knee_match = knee_nsga$start_month == knee_enum$start_month,
    knee_diff = month_distance(knee_nsga$start_month, knee_enum$start_month),
    knee_enum = knee_enum, knee_nsga = knee_nsga
  )
}

validate_all <- function(all_solutions_list, crop_reqs, temp_data, prec_data) {
  res <- list(); n_years <- nrow(temp_data)
  for (i in seq_len(n_years)) {
    year <- temp_data$year[i]; row_temp <- temp_data[i, months]; row_prec <- prec_data[i, months]
    next_temp <- if (i < n_years) temp_data[i + 1, months] else NULL
    next_prec <- if (i < n_years) prec_data[i + 1, months] else NULL
    for (crop_name in names(crop_reqs)) {
      key <- paste(year, crop_name, sep = "_"); nsga_df <- all_solutions_list[[key]]
      if (is.null(nsga_df)) next
      crop <- crop_reqs[[crop_name]]
      enum_df <- enumerate_start_months(crop, row_temp, row_prec, next_temp, next_prec)
      cmp <- compare_fronts(nsga_df, enum_df)
      res[[key]] <- tibble(
        year = year, crop = crop_name,
        coverage = cmp$coverage_enum_by_nsga,
        enum_pareto_size = cmp$enum_pareto_size,
        nsga_pareto_size = cmp$nsga_pareto_size,
        knee_match = cmp$knee_match,
        knee_diff = cmp$knee_diff,
        best_enum_start = cmp$knee_enum$start_month,
        best_nsga_start = cmp$knee_nsga$start_month
      )
    }
  }
  bind_rows(res)
}

validate_joint <- function(common_solutions_list, crops, temp_data, prec_data) {
  res <- list(); n_years <- nrow(temp_data)
  for (i in seq_len(n_years)) {
    year <- temp_data$year[i]; nsga_df <- common_solutions_list[[as.character(year)]]
    if (is.null(nsga_df)) next
    row_temp <- temp_data[i, months]; row_prec <- prec_data[i, months]
    next_temp <- if (i < n_years) temp_data[i + 1, months] else NULL
    next_prec <- if (i < n_years) prec_data[i + 1, months] else NULL
    enum_df <- enumerate_joint(crops, row_temp, row_prec, next_temp, next_prec)
    cmp <- compare_fronts(nsga_df, enum_df)
    res[[as.character(year)]] <- tibble(
      year = year, crop = "joint",
      coverage = cmp$coverage_enum_by_nsga,
      enum_pareto_size = cmp$enum_pareto_size,
      nsga_pareto_size = cmp$nsga_pareto_size,
      knee_match = cmp$knee_match,
      knee_diff = cmp$knee_diff,
      best_enum_start = cmp$knee_enum$start_month,
      best_nsga_start = cmp$knee_nsga$start_month
    )
  }
  bind_rows(res)
}

validation_df <- validate_all(all_solutions, crop_requirements, temp_data, prec_data)
joint_validation_df <- validate_joint(common_solutions_list, crop_requirements, temp_data, prec_data)

summary_metrics <- validation_df %>%
  group_by(crop) %>%
  summarise(
    mean_coverage = mean(coverage, na.rm = TRUE),
    pct_knee_match = mean(knee_match, na.rm = TRUE),
    median_knee_diff = median(knee_diff, na.rm = TRUE),
    .groups = "drop"
  )

joint_summary <- joint_validation_df %>%
  summarise(
    mean_coverage = mean(coverage, na.rm = TRUE),
    pct_knee_match = mean(knee_match, na.rm = TRUE),
    median_knee_diff = median(knee_diff, na.rm = TRUE)
  )

cat("\nValidation Results for Winter Cereals (Autumn Sowing):\n")
print(summary_metrics); print(joint_summary)

# Diagnostic plots for winter cereals
ggplot(validation_df, aes(x = year, y = coverage, color = crop)) +
  geom_line(alpha = 0.85, linewidth = 1.2) +
  geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
  facet_wrap(~ crop) +
  labs(
    title = "NSGA-II Coverage of Enumerated Pareto Solutions (Winter Cereals)",
    subtitle = "Validation across 140 years of autumn sowing optimization: Wheat and Barley",
    x = "Year",
    y = "Coverage (fraction of enumeration Pareto weakly dominated)",
    color = "Crop"
  ) +
  theme_minimal() +
  theme(
    axis.title.x = element_text(face = "bold", colour = "#0B0B0B", size = 16),
    axis.title.y = element_text(face = "bold", colour = "#0B0B0B", size = 16),
    axis.text.x = element_text(face = "bold", colour = "#0B0B0B", size = 16),
    axis.text.y = element_text(face = "bold", colour = "#0B0B0B", size = 16),
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(face = "bold", size = 14),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(face = "bold", size = 12),
    strip.text = element_text(face = "bold", size = 13)
  )

ggplot(validation_df, aes(x = factor(knee_diff), fill = crop)) +
  geom_bar(position = "dodge", alpha = 0.7) +
  labs(
    title = "Distribution of Knee-Point Sowing Month Differences (Winter Cereals)",
    subtitle = "NSGA-II vs Complete Enumeration comparison: Wheat and Barley",
    x = "Circular Distance (months)",
    y = "Count",
    fill = "Crop"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 18),
    plot.subtitle = element_text(face = "bold", size = 14),
    axis.title.x = element_text(face = "bold", size = 16),
    axis.title.y = element_text(face = "bold", size = 16),
    axis.text.x = element_text(face = "bold", size = 16),
    axis.text.y = element_text(face = "bold", size = 16),
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(face = "bold", size = 12)
  )
# ------------------------ Climate trend summaries ------------------------

# Temperature analysis
annual_temp_summary <- temp_data %>%
  pivot_longer(cols = all_of(months), names_to = "month", values_to = "temperature") %>%
  group_by(year) %>%
  summarise(mean_annual_temp = mean(temperature, na.rm = TRUE)) %>%
  mutate(decade = cut(year, breaks = decade_breaks, labels = decade_labels, right = FALSE))

decadal_temp_summary <- annual_temp_summary %>%
  group_by(decade) %>%
  summarise(mean_decadal_temp = mean(mean_annual_temp, na.rm = TRUE), .groups = "drop")

# Temperature plot
ggplot(decadal_temp_summary, aes(x = decade, y = mean_decadal_temp, group = 1)) +
  # annual points (darker, outlined)
  geom_point(
    data = annual_temp_summary, aes(y = mean_annual_temp),
    shape = 21, size = 3, fill = "#FDB863", color = "#0B0B0B", 
    alpha = 0.75, stroke = 0.7
  ) +
  # decadal trend (hot red) + darker outlined points
  geom_line(linewidth = 1.6, color = "#D73027") +
  geom_point(shape = 21, size = 4, fill = "#D73027", color = "#0B0B0B", stroke = 0.7) +
  labs(
    title = "Fluctuation in Mean Temperature per Decade",
    x = "Decade",
    y = "Average Annual Temperature (°C)"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", colour = "#0B0B0B", size = 18),  # Size set to 18
    axis.text.y = element_text(face = "bold", colour = "#0B0B0B", size = 18),  # Size set to 18
    axis.title.x = element_text(face = "bold", colour = "#0B0B0B", size = 18),  # Size set to 18
    axis.title.y = element_text(face = "bold", colour = "#0B0B0B", size = 18)   # Size set to 18
  )
# Precipitation analysis
annual_prec_summary <- prec_data %>%
  pivot_longer(cols = all_of(months), names_to = "month", values_to = "precipitation") %>%
  group_by(year) %>%
  summarise(mean_annual_precip = mean(precipitation, na.rm = TRUE)) %>%
  mutate(decade = cut(year, breaks = decade_breaks, labels = decade_labels, right = FALSE))

decadal_prec_summary <- annual_prec_summary %>%
  group_by(decade) %>%
  summarise(mean_decadal_precip = mean(mean_annual_precip, na.rm = TRUE), .groups = "drop")

# Precipitation plot
ggplot(decadal_prec_summary, aes(x = decade, y = mean_decadal_precip, group = 1)) +
  # annual points (darker, outlined; cool blue fill)
  geom_point(
    data = annual_prec_summary, aes(y = mean_annual_precip),
    shape = 21, size = 3, fill = "#67A9CF", color = "#0B0B0B", 
    alpha = 0.75, stroke = 0.7
  ) +
  # decadal trend (deep blue) + darker outlined points
  geom_line(linewidth = 1.6, color = "#2166AC") +
  geom_point(shape = 21, size = 4, fill = "#2166AC", color = "#0B0B0B", stroke = 0.7) +
  labs(
    title = "Fluctuation in Mean Precipitation per Decade",
    x = "Decade",
    y = "Average Monthly Precipitation (mm)"
  ) +
  theme_minimal(base_size = 18) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", colour = "#0B0B0B", size = 18),
    axis.text.y = element_text(face = "bold", colour = "#0B0B0B", size = 18),
    axis.title.x = element_text(face = "bold", colour = "#0B0B0B", size = 18),
    axis.title.y = element_text(face = "bold", colour = "#0B0B0B", size = 18)
  )


# Kendall trend on start-month shifts (for autumn sowing)
k_trend <- best_knee_df %>%
  group_by(crop) %>%
  reframe({
    d <- na.omit(data.frame(year, start_month))
    if (nrow(d) < 2) {
      tibble(kendall_tau = NA_real_, kendall_p = NA_real_)
    } else {
      K <- Kendall::Kendall(d$year, d$start_month)
      tibble(kendall_tau = K$tau, kendall_p = K$sl)
    }
  })
cat("\nKendall trend analysis for winter cereal sowing timing:\n")
print(k_trend)

# Epoch comparison for winter cereals
best_knee_df_epochs <- best_knee_df %>%
  mutate(epoch = case_when(
    year >= EPOCH1[1] & year <= EPOCH1[2] ~ sprintf("%d–%d", EPOCH1[1], EPOCH1[2]),
    year >= EPOCH2[1] & year <= EPOCH2[2] ~ sprintf("%d–%d", EPOCH2[1], EPOCH2[2]),
    TRUE ~ NA_character_
  )) %>% filter(!is.na(epoch))

epoch_summary <- best_knee_df_epochs %>%
  group_by(crop, epoch) %>%
  summarise(
    mean_start_month = mean(start_month, na.rm = TRUE),
    med_temp_pen = median(temp_penalty, na.rm = TRUE),
    med_prec_pen = median(prec_penalty, na.rm = TRUE),
    n = dplyr::n(), .groups = "drop"
  )
cat("\nEpoch comparison for winter cereals:\n")
print(epoch_summary)

cat("\nWinter Cereal Analysis Complete.\n")

