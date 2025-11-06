################################################################################
# Statistical Modeling Approach to COVID-19 Case Trends in the Philippines
# Using Generalized Additive Models (GAM)
# Author: HirokiShinsei
# Date: 2025-01-05
################################################################################

# Load required libraries
required_packages <- c(
  "mgcv",      # GAM modeling
  "lubridate", # Date handling
  "forecast",  # Time series functions
  "zoo",       # Rolling functions (rollmean, rollapply)
  "ggplot2",   # Visualization
  "gridExtra", # Multiple plots
  "viridis",   # Color palettes
  "scales",    # Scaling functions
  "MASS",      # Statistical functions
  "dplyr",     # Data manipulation - LOAD LAST to avoid conflicts
  "tidyr"      # Data tidying
)

# Install missing packages
new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
if(length(new_packages)) {
  cat("Installing missing packages:", paste(new_packages, collapse = ", "), "\n")
  install.packages(new_packages, dependencies = TRUE)
}

# Load libraries in specific order to avoid conflicts
invisible(lapply(c("mgcv", "lubridate", "forecast", "zoo", "ggplot2", 
                   "gridExtra", "viridis", "scales", "MASS"), 
                 library, character.only = TRUE))

# Load dplyr LAST to ensure its functions take precedence
library(dplyr, warn.conflicts = FALSE)
library(tidyr, warn.conflicts = FALSE)

################################################################################
# 1. DATA LOADING AND PREPROCESSING
################################################################################

load_and_preprocess_data <- function(filepath) {
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("LOADING AND PREPROCESSING DATA\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  # Load data
  df <- read.csv(filepath, stringsAsFactors = FALSE)
  
  # Display column names to verify structure
  cat("Column names found:\n")
  print(names(df))
  cat("\n")
  
  # Convert date and sort
  df <- df %>%
    dplyr::mutate(Day = as.Date(Day)) %>%
    dplyr::arrange(Day) %>%
    dplyr::filter(!is.na(Day))
  
  # Rename the cases column (handle different possible names)
  if("Daily.new.confirmed.cases.of.COVID.19" %in% names(df)) {
    df <- df %>% dplyr::rename(cases = `Daily.new.confirmed.cases.of.COVID.19`)
  } else if("Daily new confirmed cases of COVID-19" %in% names(df)) {
    df <- df %>% dplyr::rename(cases = `Daily new confirmed cases of COVID-19`)
  } else {
    # Find the column with "cases" or "COVID" in the name
    case_col <- grep("case|covid|confirm", names(df), ignore.case = TRUE, value = TRUE)[1]
    if(!is.na(case_col)) {
      names(df)[names(df) == case_col] <- "cases"
    } else {
      stop("Could not find cases column in data")
    }
  }
  
  # Handle missing and negative values
  df$cases[is.na(df$cases)] <- 0
  df$cases[df$cases < 0] <- 0
  
  # Print summary
  cat("Data Summary:\n")
  cat(sprintf("  Total observations: %d\n", nrow(df)))
  cat(sprintf("  Date range: %s to %s\n", min(df$Day), max(df$Day)))
  cat(sprintf("  Total cases: %s\n", format(sum(df$cases), big.mark = ",")))
  cat(sprintf("  Mean daily cases: %.2f\n", mean(df$cases)))
  cat(sprintf("  Median daily cases: %.2f\n", median(df$cases)))
  cat(sprintf("  Max daily cases: %s\n\n", format(max(df$cases), big.mark = ",")))
  
  return(df)
}

################################################################################
# 2. DATA AUGMENTATION AND FEATURE ENGINEERING
################################################################################

augment_data <- function(df) {
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("DATA AUGMENTATION AND FEATURE ENGINEERING\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  # First, create all basic features
  df <- df %>%
    dplyr::mutate(
      # Time-based features
      time_index = as.numeric(Day - min(Day)),
      time_scaled = as.numeric(scale(time_index)),
      
      # Calendar features
      year = lubridate::year(Day),
      month = lubridate::month(Day),
      week = lubridate::week(Day),
      day_of_week = lubridate::wday(Day, label = FALSE),
      day_of_month = lubridate::mday(Day),
      day_of_year = lubridate::yday(Day),
      quarter = lubridate::quarter(Day),
      
      # Weekend indicator
      is_weekend = ifelse(day_of_week %in% c(1, 7), 1, 0),
      
      # Cyclical encodings for periodic features
      month_sin = sin(2 * pi * month / 12),
      month_cos = cos(2 * pi * month / 12),
      week_sin = sin(2 * pi * week / 52),
      week_cos = cos(2 * pi * week / 52),
      day_of_week_sin = sin(2 * pi * day_of_week / 7),
      day_of_week_cos = cos(2 * pi * day_of_week / 7),
      
      # Polynomial time features
      time_squared = time_index^2,
      time_cubed = time_index^3
    )
  
  # Moving averages using zoo package
  df$cases_ma3 <- zoo::rollmean(df$cases, k = 3, fill = NA, align = "center")
  df$cases_ma7 <- zoo::rollmean(df$cases, k = 7, fill = NA, align = "center")
  df$cases_ma14 <- zoo::rollmean(df$cases, k = 14, fill = NA, align = "center")
  df$cases_ma21 <- zoo::rollmean(df$cases, k = 21, fill = NA, align = "center")
  df$cases_ma30 <- zoo::rollmean(df$cases, k = 30, fill = NA, align = "center")
  
  # Trailing moving averages
  df$cases_tma7 <- zoo::rollmean(df$cases, k = 7, fill = NA, align = "right")
  df$cases_tma14 <- zoo::rollmean(df$cases, k = 14, fill = NA, align = "right")
  
  # Volatility (rolling standard deviation)
  df$cases_sd7 <- zoo::rollapply(df$cases, width = 7, FUN = sd, fill = NA, align = "center", partial = FALSE)
  df$cases_sd14 <- zoo::rollapply(df$cases, width = 14, FUN = sd, fill = NA, align = "center", partial = FALSE)
  
  # Add remaining features
  df <- df %>%
    dplyr::mutate(
      # Lag features
      cases_lag1 = dplyr::lag(cases, 1),
      cases_lag7 = dplyr::lag(cases, 7),
      cases_lag14 = dplyr::lag(cases, 14),
      
      # Growth rates
      growth_rate_7d = (cases - dplyr::lag(cases, 7)) / (dplyr::lag(cases, 7) + 1),
      growth_rate_14d = (cases - dplyr::lag(cases, 14)) / (dplyr::lag(cases, 14) + 1),
      
      # Transformations
      cases_log = log(cases + 1),
      cases_sqrt = sqrt(cases),
      
      # Differencing for stationarity
      cases_diff1 = c(NA, diff(cases, differences = 1)),
      
      # Interaction features
      time_month_interact = time_index * month,
      time_dow_interact = time_index * day_of_week,
      
      # Categorize months into seasons (Philippines: dry vs wet)
      season = ifelse(month %in% c(11, 12, 1, 2, 3, 4), "dry", "wet")
    )
  
  # Add 7-day differencing separately
  cases_diff7_vec <- rep(NA, nrow(df))
  if(nrow(df) > 7) {
    cases_diff7_vec[(8:nrow(df))] <- diff(df$cases, lag = 7)
  }
  df$cases_diff7 <- cases_diff7_vec
  
  # Box-Cox transformation (only on positive values)
  lambda <- 1
  if(sum(df$cases > 0) > 10) {
    tryCatch({
      lambda <- forecast::BoxCox.lambda(df$cases[df$cases > 0])
      df$cases_boxcox <- forecast::BoxCox(df$cases, lambda)
      cat(sprintf("Box-Cox lambda: %.4f\n", lambda))
    }, error = function(e) {
      df$cases_boxcox <<- df$cases
      cat("Box-Cox: Using identity transform\n")
    })
  } else {
    df$cases_boxcox <- df$cases
    cat("Box-Cox: Not enough positive values, using identity transform\n")
  }
  
  # Epidemic phase indicators - adjusted to avoid missing levels
  df$phase <- cut(df$time_index, 
                  breaks = quantile(df$time_index, probs = seq(0, 1, 0.25)),
                  labels = c("Phase1", "Phase2", "Phase3", "Phase4"),
                  include.lowest = TRUE)
  
  cat(sprintf("Total features created: %d\n", ncol(df)))
  cat(sprintf("Rows with complete cases: %d\n\n", sum(complete.cases(df))))
  
  return(list(data = df, boxcox_lambda = lambda))
}

################################################################################
# 3. EXPLORATORY DATA ANALYSIS PLOTS
################################################################################

plot_exploratory_analysis <- function(df) {
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("GENERATING EXPLORATORY DATA ANALYSIS PLOTS\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  # Verify that required columns exist
  if(!"day_of_week" %in% names(df)) {
    cat("Warning: day_of_week column not found. Skipping some plots.\n")
    return(NULL)
  }
  
  # Plot 1: Time series of daily cases
  p1 <- ggplot(df, aes(x = Day, y = cases)) +
    geom_line(color = "steelblue", linewidth = 0.7) +
    geom_point(alpha = 0.3, size = 0.5, color = "steelblue") +
    labs(title = "COVID-19 Daily New Cases in the Philippines",
         subtitle = paste("Date Range:", min(df$Day), "to", max(df$Day)),
         x = "Date", y = "Daily New Cases") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  # Plot 2: Moving averages comparison
  p2 <- ggplot(df, aes(x = Day)) +
    geom_line(aes(y = cases), color = "gray80", alpha = 0.5, linewidth = 0.3) +
    geom_line(aes(y = cases_ma7, color = "7-day MA"), linewidth = 1, na.rm = TRUE) +
    geom_line(aes(y = cases_ma14, color = "14-day MA"), linewidth = 1, na.rm = TRUE) +
    geom_line(aes(y = cases_ma30, color = "30-day MA"), linewidth = 1, na.rm = TRUE) +
    scale_color_manual(values = c("7-day MA" = "blue", 
                                  "14-day MA" = "red", 
                                  "30-day MA" = "green")) +
    labs(title = "Moving Averages of Daily Cases",
         x = "Date", y = "Cases", color = "Moving Average") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "bottom")
  
  # Plot 3: Day of week pattern
  p3 <- df %>%
    dplyr::mutate(day_name = factor(day_of_week, 
                                    levels = 1:7, 
                                    labels = c("Sun", "Mon", "Tue", "Wed", "Thu", "Fri", "Sat"))) %>%
    ggplot(aes(x = day_name, y = cases)) +
    geom_boxplot(fill = "lightblue", alpha = 0.7) +
    labs(title = "Cases Distribution by Day of Week",
         x = "Day of Week", y = "Daily Cases") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  # Plot 4: Monthly pattern
  p4 <- df %>%
    dplyr::mutate(month_name = factor(month, 
                                      levels = 1:12, 
                                      labels = month.abb)) %>%
    ggplot(aes(x = month_name, y = cases)) +
    geom_boxplot(fill = "lightcoral", alpha = 0.7) +
    labs(title = "Cases Distribution by Month",
         x = "Month", y = "Daily Cases") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  # Plot 5: Distribution of cases
  p5 <- ggplot(df, aes(x = cases)) +
    geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7, color = "black") +
    labs(title = "Distribution of Daily Cases",
         x = "Daily Cases", y = "Frequency") +
    scale_x_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  # Plot 6: Log-transformed distribution
  p6 <- ggplot(df, aes(x = cases_log)) +
    geom_histogram(bins = 50, fill = "forestgreen", alpha = 0.7, color = "black") +
    labs(title = "Distribution of Log-Transformed Cases",
         x = "Log(Cases + 1)", y = "Frequency") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  # Combine and save plots
  tryCatch({
    combined1 <- grid.arrange(p1, p2, ncol = 1)
    ggsave("01_time_series_overview.png", combined1, width = 14, height = 10, dpi = 300)
    cat("✓ Saved: 01_time_series_overview.png\n")
  }, error = function(e) {
    cat("Error saving 01_time_series_overview.png:", e$message, "\n")
  })
  
  tryCatch({
    combined2 <- grid.arrange(p3, p4, p5, p6, ncol = 2)
    ggsave("02_data_distributions.png", combined2, width = 14, height = 10, dpi = 300)
    cat("✓ Saved: 02_data_distributions.png\n")
  }, error = function(e) {
    cat("Error saving 02_data_distributions.png:", e$message, "\n")
  })
  
  # Plot 7: Seasonality heatmap
  tryCatch({
    df_heatmap <- df %>%
      dplyr::group_by(year, month) %>%
      dplyr::summarise(avg_cases = mean(cases, na.rm = TRUE), .groups = "drop")
    
    p7 <- ggplot(df_heatmap, aes(x = factor(month), y = factor(year), fill = avg_cases)) +
      geom_tile(color = "white") +
      scale_fill_viridis(option = "plasma", labels = comma) +
      labs(title = "Average Daily Cases by Month and Year",
           x = "Month", y = "Year", fill = "Avg Cases") +
      theme_minimal() +
      theme(plot.title = element_text(face = "bold", size = 14))
    
    ggsave("03_seasonality_heatmap.png", p7, width = 12, height = 8, dpi = 300)
    cat("✓ Saved: 03_seasonality_heatmap.png\n")
  }, error = function(e) {
    cat("Error saving 03_seasonality_heatmap.png:", e$message, "\n")
  })
}

################################################################################
# 4. TRAIN-TEST SPLIT
################################################################################

create_train_test_split <- function(df, test_size = 0.2) {
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("CREATING TRAIN-TEST SPLIT\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  # Temporal split
  n <- nrow(df)
  split_point <- floor(n * (1 - test_size))
  
  train_data <- df[1:split_point, ]
  test_data <- df[(split_point + 1):n, ]
  
  cat(sprintf("Training set: %d observations (%.1f%%)\n", 
              nrow(train_data), (1 - test_size) * 100))
  cat(sprintf("Test set: %d observations (%.1f%%)\n", 
              nrow(test_data), test_size * 100))
  cat(sprintf("Split date: %s\n\n", test_data$Day[1]))
  
  return(list(train = train_data, test = test_data, split_point = split_point))
}

################################################################################
# 5. MODEL FITTING FUNCTIONS
################################################################################

fit_all_models <- function(train_data) {
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("FITTING ALL GAM MODELS\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  models <- list()
  
  # MODEL 1: Simple smooth on time (Gaussian)
  cat("Fitting Model 1: Simple smooth on time (Gaussian)...\n")
  models$model_1 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "cr"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 2: Time + day of week (Gaussian)
  cat("Fitting Model 2: Time + day of week (Gaussian)...\n")
  models$model_2 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "cr") + 
          s(day_of_week, k = 7, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 3: Time + monthly seasonality (Gaussian)
  cat("Fitting Model 3: Time + monthly seasonality (Gaussian)...\n")
  models$model_3 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "cr") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 4: Comprehensive (Time + day of week + month) (Gaussian)
  cat("Fitting Model 4: Time + day of week + month (Gaussian)...\n")
  models$model_4 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "cr") + 
          s(day_of_week, k = 7, bs = "cc") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 5: Tensor product (time × month) (Gaussian)
  cat("Fitting Model 5: Tensor product (time × month) (Gaussian)...\n")
  models$model_5 <- tryCatch({
    gam(cases ~ te(time_index, month, k = c(20, 10)) + 
          s(day_of_week, k = 7, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 6: Adaptive smooth with more flexibility (Gaussian)
  cat("Fitting Model 6: Adaptive smooth (Gaussian)...\n")
  models$model_6 <- tryCatch({
    gam(cases ~ s(time_index, k = 50, bs = "ad") + 
          s(day_of_week, k = 7, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 7: Log-transformed response (Gaussian on log scale)
  cat("Fitting Model 7: Log-transformed response...\n")
  models$model_7 <- tryCatch({
    gam(cases_log ~ s(time_index, k = 30, bs = "cr") + 
          s(day_of_week, k = 7, bs = "cc") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 8: Negative Binomial (for count data)
  cat("Fitting Model 8: Negative Binomial...\n")
  models$model_8 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "cr") + 
          s(day_of_week, k = 7, bs = "cc") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = nb())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 9: Gamma distribution (for positive continuous data)
  cat("Fitting Model 9: Gamma distribution...\n")
  train_data_pos <- train_data[train_data$cases > 0, ]
  if(nrow(train_data_pos) > 50) {
    models$model_9 <- tryCatch({
      gam(cases ~ s(time_index, k = 30, bs = "cr") + 
            s(day_of_week, k = 7, bs = "cc") + 
            s(month, k = 12, bs = "cc"),
          data = train_data_pos,
          method = "REML",
          family = Gamma(link = "log"))
    }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  } else {
    cat("Skipping Model 9: Not enough positive cases\n")
    models$model_9 <- NULL
  }
  
  # MODEL 10: Quasi-Poisson (handles overdispersion)
  cat("Fitting Model 10: Quasi-Poisson...\n")
  models$model_10 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "cr") + 
          s(day_of_week, k = 7, bs = "cc") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = quasipoisson())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 11: With cyclical encodings
  cat("Fitting Model 11: With cyclical encodings...\n")
  models$model_11 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "cr") + 
          s(month_sin, month_cos, k = 10, bs = "tp") +
          s(day_of_week_sin, day_of_week_cos, k = 7, bs = "tp"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 12: With lag features
  cat("Fitting Model 12: With lag features...\n")
  train_lag <- train_data[!is.na(train_data$cases_lag7), ]
  if(nrow(train_lag) > 50) {
    models$model_12 <- tryCatch({
      gam(cases ~ s(time_index, k = 30, bs = "cr") + 
            s(cases_lag7, k = 20, bs = "cr") +
            s(day_of_week, k = 7, bs = "cc"),
          data = train_lag,
          method = "REML",
          family = gaussian())
    }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  } else {
    cat("Skipping Model 12: Not enough non-NA lag data\n")
    models$model_12 <- NULL
  }
  
  # MODEL 13: With moving average features
  cat("Fitting Model 13: With moving average features...\n")
  train_ma <- train_data[!is.na(train_data$cases_ma7), ]
  if(nrow(train_ma) > 50) {
    models$model_13 <- tryCatch({
      gam(cases ~ s(time_index, k = 30, bs = "cr") + 
            s(cases_ma7, k = 20, bs = "cr") +
            s(day_of_week, k = 7, bs = "cc") +
            s(month, k = 12, bs = "cc"),
          data = train_ma,
          method = "REML",
          family = gaussian())
    }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  } else {
    cat("Skipping Model 13: Not enough non-NA MA data\n")
    models$model_13 <- NULL
  }
  
  # MODEL 14: Thin plate spline (different basis)
  cat("Fitting Model 14: Thin plate spline...\n")
  models$model_14 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "tp") + 
          s(day_of_week, k = 7, bs = "cc") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 15: P-splines (Bayesian penalized splines)
  cat("Fitting Model 15: P-splines...\n")
  models$model_15 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "ps") + 
          s(day_of_week, k = 7, bs = "cc") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 16: With interaction between time and season
  cat("Fitting Model 16: Time × season interaction...\n")
  models$model_16 <- tryCatch({
    gam(cases ~ s(time_index, by = season, k = 20, bs = "cr") + 
          s(day_of_week, k = 7, bs = "cc") +
          season,
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 17: With random effect for phase - REMOVED due to phase level issues
  cat("Skipping Model 17: Random effect for phase (avoiding factor level issues)\n")
  models$model_17 <- NULL
  
  # MODEL 18: Box-Cox transformed response
  cat("Fitting Model 18: Box-Cox transformed response...\n")
  models$model_18 <- tryCatch({
    gam(cases_boxcox ~ s(time_index, k = 30, bs = "cr") + 
          s(day_of_week, k = 7, bs = "cc") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 19: Square root transformed response
  cat("Fitting Model 19: Square root transformed response...\n")
  models$model_19 <- tryCatch({
    gam(cases_sqrt ~ s(time_index, k = 30, bs = "cr") + 
          s(day_of_week, k = 7, bs = "cc") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = gaussian())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # MODEL 20: Tweedie distribution (flexible for various distributions)
  cat("Fitting Model 20: Tweedie distribution...\n")
  models$model_20 <- tryCatch({
    gam(cases ~ s(time_index, k = 30, bs = "cr") + 
          s(day_of_week, k = 7, bs = "cc") + 
          s(month, k = 12, bs = "cc"),
        data = train_data,
        method = "REML",
        family = tw())
  }, error = function(e) { cat("Error:", e$message, "\n"); NULL })
  
  # Remove NULL models (failed fits)
  models <- models[!sapply(models, is.null)]
  
  cat(sprintf("\nSuccessfully fitted %d models\n", length(models)))
  
  return(models)
}

################################################################################
# 6. MODEL EVALUATION
################################################################################

evaluate_model <- function(model, train_data, test_data, model_name) {
  
  # Get predictions
  train_pred <- predict(model, newdata = train_data, type = "response")
  test_pred <- predict(model, newdata = test_data, type = "response")
  
  # Handle transformed responses
  if (grepl("model_7", model_name)) {
    # Log-transformed
    train_pred <- exp(train_pred) - 1
    test_pred <- exp(test_pred) - 1
  } else if (grepl("model_18", model_name)) {
    # Box-Cox transformed (need to reverse)
    train_pred <- pmax(train_pred, 0)
    test_pred <- pmax(test_pred, 0)
  } else if (grepl("model_19", model_name)) {
    # Square root transformed
    train_pred <- train_pred^2
    test_pred <- test_pred^2
  }
  
  # Ensure non-negative predictions
  train_pred <- pmax(train_pred, 0)
  test_pred <- pmax(test_pred, 0)
  
  # Get actual values
  train_actual <- train_data$cases
  test_actual <- test_data$cases
  
  # Handle cases where model uses subset of data
  if (length(train_pred) != length(train_actual)) {
    valid_idx <- complete.cases(model$model)
    train_actual <- train_actual[valid_idx]
  }
  
  # Calculate metrics on training data
  train_rmse <- sqrt(mean((train_actual - train_pred)^2, na.rm = TRUE))
  train_mae <- mean(abs(train_actual - train_pred), na.rm = TRUE)
  train_mape <- mean(abs((train_actual - train_pred) / (train_actual + 1)) * 100, na.rm = TRUE)
  
  # Calculate metrics on test data
  test_rmse <- sqrt(mean((test_actual - test_pred)^2, na.rm = TRUE))
  test_mae <- mean(abs(test_actual - test_pred), na.rm = TRUE)
  test_mape <- mean(abs((test_actual - test_pred) / (test_actual + 1)) * 100, na.rm = TRUE)
  
  # Calculate R² with check for zero variance
  test_r2 <- tryCatch({
    if(sd(test_pred) == 0 || sd(test_actual) == 0) {
      0
    } else {
      cor(test_actual, test_pred, use = "complete.obs")^2
    }
  }, error = function(e) { 0 })
  
  # Model statistics
  aic <- AIC(model)
  bic <- BIC(model)
  deviance <- deviance(model)
  dev_expl <- summary(model)$dev.expl * 100
  
  # GCV score
  gcv <- model$gcv.ubre
  
  # Effective degrees of freedom
  edf <- sum(model$edf)
  
  return(data.frame(
    Model = model_name,
    Train_RMSE = train_rmse,
    Test_RMSE = test_rmse,
    Train_MAE = train_mae,
    Test_MAE = test_mae,
    Train_MAPE = train_mape,
    Test_MAPE = test_mape,
    Test_R2 = test_r2,
    AIC = aic,
    BIC = bic,
    GCV = gcv,
    Deviance = deviance,
    Dev_Explained = dev_expl,
    EDF = edf,
    stringsAsFactors = FALSE
  ))
}

evaluate_all_models <- function(models, train_data, test_data) {
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("EVALUATING ALL MODELS\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  results_list <- lapply(names(models), function(name) {
    cat(sprintf("Evaluating %s...\n", name))
    tryCatch({
      evaluate_model(models[[name]], train_data, test_data, name)
    }, error = function(e) {
      cat(sprintf("Error evaluating %s: %s\n", name, e$message))
      return(NULL)
    })
  })
  
  # Combine results
  results <- do.call(rbind, results_list[!sapply(results_list, is.null)])
  
  # Sort by test RMSE
  results <- results %>%
    dplyr::arrange(Test_RMSE)
  
  cat("\nEvaluation complete!\n")
  
  return(results)
}

################################################################################
# 7. MODEL SELECTION
################################################################################

select_best_model <- function(results, models) {
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("BEST MODEL SELECTION\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  # Normalize metrics for ranking
  results_norm <- results %>%
    dplyr::mutate(
      RMSE_rank = rank(Test_RMSE),
      MAE_rank = rank(Test_MAE),
      MAPE_rank = rank(Test_MAPE),
      R2_rank = rank(-Test_R2),  # Higher is better
      AIC_rank = rank(AIC),
      BIC_rank = rank(BIC),
      GCV_rank = rank(GCV)
    ) %>%
    dplyr::mutate(
      avg_rank = (RMSE_rank + MAE_rank + MAPE_rank + R2_rank + 
                    AIC_rank + BIC_rank + GCV_rank) / 7
    ) %>%
    dplyr::arrange(avg_rank)
  
  best_model_name <- results_norm$Model[1]
  best_model <- models[[best_model_name]]
  
  cat(sprintf("🏆 BEST MODEL: %s\n\n", best_model_name))
  
  cat("Top 5 Models by Average Rank:\n")
  print(results_norm %>% 
          dplyr::select(Model, avg_rank, Test_RMSE, Test_R2, AIC) %>% 
          head(5))
  
  return(list(
    best_model_name = best_model_name,
    best_model = best_model,
    rankings = results_norm
  ))
}

################################################################################
# 8. COMPREHENSIVE VISUALIZATION FUNCTIONS
################################################################################

plot_model_comparison <- function(results) {
  cat("\nGenerating model comparison plots...\n")
  
  p1 <- ggplot(results %>% head(10), aes(x = reorder(Model, Test_RMSE), y = Test_RMSE)) +
    geom_bar(stat = "identity", fill = "steelblue", alpha = 0.8) +
    geom_text(aes(label = round(Test_RMSE, 0)), hjust = -0.1, size = 3) +
    coord_flip() +
    labs(title = "Test RMSE Comparison (Top 10 Models)",
         x = "Model", y = "RMSE") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  p2 <- ggplot(results %>% head(10), aes(x = reorder(Model, -Test_R2), y = Test_R2)) +
    geom_bar(stat = "identity", fill = "forestgreen", alpha = 0.8) +
    geom_text(aes(label = round(Test_R2, 3)), hjust = -0.1, size = 3) +
    coord_flip() +
    labs(title = "Test R² Comparison (Top 10 Models)",
         x = "Model", y = "R²") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  p3 <- ggplot(results %>% head(10), aes(x = reorder(Model, AIC), y = AIC)) +
    geom_bar(stat = "identity", fill = "coral", alpha = 0.8) +
    geom_text(aes(label = format(round(AIC, 0), big.mark = ",")), hjust = -0.1, size = 3) +
    coord_flip() +
    labs(title = "AIC Comparison (Top 10 Models)",
         x = "Model", y = "AIC") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  p4 <- ggplot(results %>% head(10), aes(x = reorder(Model, Test_MAE), y = Test_MAE)) +
    geom_bar(stat = "identity", fill = "mediumpurple", alpha = 0.8) +
    geom_text(aes(label = round(Test_MAE, 0)), hjust = -0.1, size = 3) +
    coord_flip() +
    labs(title = "Test MAE Comparison (Top 10 Models)",
         x = "Model", y = "MAE") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  combined <- grid.arrange(p1, p2, p3, p4, ncol = 2,
                           top = "Model Performance Comparison")
  
  ggsave("04_model_comparison.png", combined, width = 16, height = 12, dpi = 300)
  cat("✓ Saved: 04_model_comparison.png\n")
  
  # Additional metric comparison
  p5 <- ggplot(results, aes(x = Test_RMSE, y = Test_R2, color = Model)) +
    geom_point(size = 4, alpha = 0.7) +
    geom_text(aes(label = Model), hjust = -0.1, vjust = 0.5, size = 3) +
    labs(title = "Model Performance: RMSE vs R²",
         subtitle = "Lower RMSE and Higher R² is better",
         x = "Test RMSE", y = "Test R²") +
    scale_x_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "none")
  
  p6 <- ggplot(results, aes(x = AIC, y = BIC, color = Model)) +
    geom_point(size = 4, alpha = 0.7) +
    geom_text(aes(label = Model), hjust = -0.1, vjust = 0.5, size = 3) +
    labs(title = "Model Complexity: AIC vs BIC",
         subtitle = "Lower values indicate better model fit",
         x = "AIC", y = "BIC") +
    scale_x_continuous(labels = comma) +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "none")
  
  combined2 <- grid.arrange(p5, p6, ncol = 2)
  ggsave("05_model_tradeoffs.png", combined2, width = 16, height = 8, dpi = 300)
  cat("✓ Saved: 05_model_tradeoffs.png\n")
  
  return(list(combined, combined2))
}

plot_all_models_fit <- function(models, train_data, test_data) {
  cat("\nGenerating individual model fit plots...\n")
  
  model_names <- names(models)
  n_models <- length(model_names)
  
  # Create a grid of plots for all models
  plots_per_page <- 6
  n_pages <- ceiling(n_models / plots_per_page)
  
  for (page in 1:n_pages) {
    start_idx <- (page - 1) * plots_per_page + 1
    end_idx <- min(page * plots_per_page, n_models)
    
    plot_list <- list()
    
    for (i in start_idx:end_idx) {
      model_name <- model_names[i]
      model <- models[[model_name]]
      
      # Get predictions
      train_pred <- predict(model, newdata = train_data, type = "response")
      test_pred <- predict(model, newdata = test_data, type = "response")
      
      # Handle transformed responses
      if (grepl("model_7", model_name)) {
        train_pred <- exp(train_pred) - 1
        test_pred <- exp(test_pred) - 1
      } else if (grepl("model_19", model_name)) {
        train_pred <- train_pred^2
        test_pred <- test_pred^2
      }
      
      train_pred <- pmax(train_pred, 0)
      test_pred <- pmax(test_pred, 0)
      
      # Combine data
      plot_data <- data.frame(
        Day = c(train_data$Day, test_data$Day),
        Actual = c(train_data$cases, test_data$cases),
        Predicted = c(train_pred, test_pred),
        Type = c(rep("Training", nrow(train_data)), 
                 rep("Testing", nrow(test_data)))
      )
      
      # Calculate R2 for this model
      test_r2 <- tryCatch({
        if(sd(test_pred) == 0) 0 else cor(test_data$cases, test_pred, use = "complete.obs")^2
      }, error = function(e) 0)
      
      p <- ggplot(plot_data, aes(x = Day)) +
        geom_point(aes(y = Actual, color = Type), alpha = 0.2, size = 0.5) +
        geom_line(aes(y = Predicted, color = Type), linewidth = 0.8) +
        geom_vline(xintercept = test_data$Day[1], linetype = "dashed", 
                   color = "black", alpha = 0.3) +
        scale_color_manual(values = c("Training" = "blue", "Testing" = "red")) +
        labs(title = sprintf("%s (Test R²=%.3f)", model_name, test_r2),
             x = "", y = "Cases") +
        scale_y_continuous(labels = comma) +
        theme_minimal() +
        theme(plot.title = element_text(face = "bold", size = 10),
              legend.position = "none",
              axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
      
      plot_list[[i - start_idx + 1]] <- p
    }
    
    combined <- do.call(grid.arrange, c(plot_list, ncol = 2))
    filename <- sprintf("06_all_models_fit_page%d.png", page)
    ggsave(filename, combined, width = 16, height = 12, dpi = 300)
    cat(sprintf("✓ Saved: %s\n", filename))
  }
}

plot_best_model_fit <- function(best_model, train_data, test_data, 
                                split_point, best_model_name) {
  cat("\nGenerating best model fit plots...\n")
  
  # Get predictions
  train_pred <- predict(best_model, newdata = train_data, type = "response")
  test_pred <- predict(best_model, newdata = test_data, type = "response")
  
  # Handle transformed responses
  if (grepl("model_7", best_model_name)) {
    train_pred <- exp(train_pred) - 1
    test_pred <- exp(test_pred) - 1
  } else if (grepl("model_19", best_model_name)) {
    train_pred <- train_pred^2
    test_pred <- test_pred^2
  }
  
  train_pred <- pmax(train_pred, 0)
  test_pred <- pmax(test_pred, 0)
  
  # Combine data for plotting
  plot_data <- data.frame(
    Day = c(train_data$Day, test_data$Day),
    Actual = c(train_data$cases, test_data$cases),
    Predicted = c(train_pred, test_pred),
    Type = c(rep("Training", nrow(train_data)), 
             rep("Testing", nrow(test_data)))
  )
  
  # Time series plot
  p1 <- ggplot(plot_data, aes(x = Day)) +
    geom_point(aes(y = Actual, color = Type), alpha = 0.3, size = 1) +
    geom_line(aes(y = Predicted, color = Type), linewidth = 1.2) +
    geom_vline(xintercept = test_data$Day[1], linetype = "dashed", 
               color = "black", alpha = 0.5, linewidth = 1) +
    scale_color_manual(values = c("Training" = "blue", "Testing" = "red")) +
    labs(title = paste("Best Model Fit:", best_model_name),
         subtitle = "Points = Actual, Lines = Predicted | Dashed line = Train/Test Split",
         x = "Date", y = "Daily Cases") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "bottom")
  
  # Residual plot
  plot_data$Residuals <- plot_data$Actual - plot_data$Predicted
  
  p2 <- ggplot(plot_data, aes(x = Predicted, y = Residuals, color = Type)) +
    geom_point(alpha = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 1) +
    geom_smooth(method = "loess", se = TRUE, alpha = 0.2) +
    scale_color_manual(values = c("Training" = "blue", "Testing" = "orange")) +
    labs(title = "Residual Plot",
         subtitle = "Should show random scatter around zero",
         x = "Predicted Values", y = "Residuals") +
    scale_x_continuous(labels = comma) +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "bottom")
  
  # Q-Q plot
  p3 <- ggplot(plot_data, aes(sample = Residuals)) +
    stat_qq(color = "steelblue", alpha = 0.6) +
    stat_qq_line(color = "red", linewidth = 1) +
    facet_wrap(~Type) +
    labs(title = "Q-Q Plot of Residuals",
         subtitle = "Points should follow the red line for normality") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14))
  
  # Histogram of residuals
  p4 <- ggplot(plot_data, aes(x = Residuals, fill = Type)) +
    geom_histogram(alpha = 0.6, bins = 50, position = "identity") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red", linewidth = 1) +
    scale_fill_manual(values = c("Training" = "blue", "Testing" = "orange")) +
    labs(title = "Distribution of Residuals",
         subtitle = "Should be approximately normal and centered at zero",
         x = "Residuals", y = "Frequency") +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "bottom")
  
  combined <- grid.arrange(p1, p2, p3, p4, ncol = 2,
                           top = paste("Diagnostic Plots -", best_model_name))
  
  ggsave("07_best_model_diagnostics.png", combined, width = 16, height = 12, dpi = 300)
  cat("✓ Saved: 07_best_model_diagnostics.png\n")
  
  # Additional diagnostic plots
  p5 <- ggplot(plot_data, aes(x = Day, y = Residuals, color = Type)) +
    geom_point(alpha = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    geom_smooth(method = "loess", se = TRUE, alpha = 0.2) +
    scale_color_manual(values = c("Training" = "blue", "Testing" = "orange")) +
    labs(title = "Residuals Over Time",
         subtitle = "Check for temporal patterns in errors",
         x = "Date", y = "Residuals") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "bottom")
  
  p6 <- ggplot(plot_data, aes(x = Actual, y = Predicted, color = Type)) +
    geom_point(alpha = 0.5) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "red", linewidth = 1) +
    scale_color_manual(values = c("Training" = "blue", "Testing" = "orange")) +
    labs(title = "Actual vs Predicted",
         subtitle = "Points should lie close to the diagonal line",
         x = "Actual Cases", y = "Predicted Cases") +
    scale_x_continuous(labels = comma) +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "bottom")
  
  combined2 <- grid.arrange(p5, p6, ncol = 2)
  ggsave("08_best_model_additional_diagnostics.png", combined2, width = 16, height = 8, dpi = 300)
  cat("✓ Saved: 08_best_model_additional_diagnostics.png\n")
  
  return(list(combined, combined2))
}

plot_partial_effects <- function(best_model, best_model_name, models, results) {
  cat("\nGenerating partial effect plots...\n")
  
  # Best model partial effects
  tryCatch({
    png("09_best_model_partial_effects.png", width = 16, height = 12, units = "in", res = 300)
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))
    plot(best_model, scheme = 2, pages = 1, shade = TRUE, residuals = TRUE,
         main = paste("Partial Effects -", best_model_name),
         cex.main = 1.5, cex.lab = 1.2)
    dev.off()
    cat("✓ Saved: 09_best_model_partial_effects.png\n")
  }, error = function(e) {
    cat("Could not generate partial effects plot:", e$message, "\n")
  })
  
  # Plot partial effects for top 5 models
  top5_models <- results$Model[1:min(5, nrow(results))]
  
  for (model_name in top5_models) {
    tryCatch({
      filename <- sprintf("10_partial_effects_%s.png", model_name)
      png(filename, width = 14, height = 10, units = "in", res = 300)
      par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))
      plot(models[[model_name]], scheme = 2, pages = 1, shade = TRUE,
           main = paste("Partial Effects -", model_name),
           cex.main = 1.3, cex.lab = 1.1)
      dev.off()
      cat(sprintf("✓ Saved: %s\n", filename))
    }, error = function(e) {
      cat(sprintf("Could not generate partial effects for %s: %s\n", model_name, e$message))
    })
  }
}

plot_residual_comparison <- function(models, train_data, test_data, results) {
  cat("\nGenerating residual comparison plots...\n")
  
  # Compare residuals across top models
  top5_models <- results$Model[1:min(5, nrow(results))]
  
  residual_data <- data.frame()
  
  for (model_name in top5_models) {
    model <- models[[model_name]]
    
    # Get predictions
    test_pred <- predict(model, newdata = test_data, type = "response")
    
    # Handle transformed responses
    if (grepl("model_7", model_name)) {
      test_pred <- exp(test_pred) - 1
    } else if (grepl("model_19", model_name)) {
      test_pred <- test_pred^2
    }
    
    test_pred <- pmax(test_pred, 0)
    
    residuals <- test_data$cases - test_pred
    
    temp_df <- data.frame(
      Model = model_name,
      Residuals = residuals,
      Predicted = test_pred
    )
    
    residual_data <- rbind(residual_data, temp_df)
  }
  
  # Boxplot of residuals
  p1 <- ggplot(residual_data, aes(x = Model, y = Residuals, fill = Model)) +
    geom_boxplot(alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    coord_flip() +
    labs(title = "Residual Distribution by Model (Top 5)",
         subtitle = "Test Set Residuals",
         x = "Model", y = "Residuals") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "none")
  
  # Violin plot
  p2 <- ggplot(residual_data, aes(x = Model, y = Residuals, fill = Model)) +
    geom_violin(alpha = 0.7) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
    coord_flip() +
    labs(title = "Residual Distribution (Violin Plot)",
         subtitle = "Shows distribution density",
         x = "Model", y = "Residuals") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "none")
  
  combined <- grid.arrange(p1, p2, ncol = 1)
  ggsave("11_residual_comparison.png", combined, width = 14, height = 10, dpi = 300)
  cat("✓ Saved: 11_residual_comparison.png\n")
}

plot_prediction_intervals <- function(best_model, train_data, test_data, best_model_name) {
  cat("\nGenerating prediction interval plots...\n")
  
  # Get predictions with standard errors
  train_pred <- predict(best_model, newdata = train_data, type = "response", se.fit = TRUE)
  test_pred <- predict(best_model, newdata = test_data, type = "response", se.fit = TRUE)
  
  # Handle transformed responses
  if (grepl("model_7", best_model_name)) {
    train_fit <- exp(train_pred$fit) - 1
    test_fit <- exp(test_pred$fit) - 1
    train_se <- exp(train_pred$se.fit) - 1
    test_se <- exp(test_pred$se.fit) - 1
  } else if (grepl("model_19", best_model_name)) {
    train_fit <- train_pred$fit^2
    test_fit <- test_pred$fit^2
    train_se <- 2 * train_pred$fit * train_pred$se.fit
    test_se <- 2 * test_pred$fit * test_pred$se.fit
  } else {
    train_fit <- train_pred$fit
    test_fit <- test_pred$fit
    train_se <- train_pred$se.fit
    test_se <- test_pred$se.fit
  }
  
  # Create confidence intervals (95%)
  plot_data <- data.frame(
    Day = c(train_data$Day, test_data$Day),
    Actual = c(train_data$cases, test_data$cases),
    Predicted = c(train_fit, test_fit),
    Lower = c(train_fit - 1.96 * train_se, test_fit - 1.96 * test_se),
    Upper = c(train_fit + 1.96 * train_se, test_fit + 1.96 * test_se),
    Type = c(rep("Training", nrow(train_data)), rep("Testing", nrow(test_data)))
  )
  
  # Ensure non-negative bounds
  plot_data$Lower <- pmax(plot_data$Lower, 0)
  plot_data$Upper <- pmax(plot_data$Upper, 0)
  plot_data$Predicted <- pmax(plot_data$Predicted, 0)
  
  p <- ggplot(plot_data, aes(x = Day)) +
    geom_ribbon(aes(ymin = Lower, ymax = Upper, fill = Type), alpha = 0.3) +
    geom_line(aes(y = Predicted, color = Type), linewidth = 1) +
    geom_point(aes(y = Actual), alpha = 0.2, size = 0.5) +
    geom_vline(xintercept = test_data$Day[1], linetype = "dashed", color = "black", alpha = 0.5) +
    scale_color_manual(values = c("Training" = "blue", "Testing" = "red")) +
    scale_fill_manual(values = c("Training" = "blue", "Testing" = "red")) +
    labs(title = paste("Prediction Intervals -", best_model_name),
         subtitle = "95% Confidence Intervals | Points = Actual, Lines = Predicted",
         x = "Date", y = "Daily Cases") +
    scale_y_continuous(labels = comma) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", size = 14),
          legend.position = "bottom")
  
  ggsave("12_prediction_intervals.png", p, width = 16, height = 8, dpi = 300)
  cat("✓ Saved: 12_prediction_intervals.png\n")
}

################################################################################
# 9. REPORTING
################################################################################

generate_report <- function(results, best_model_name, best_model, df, models) {
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("GENERATING COMPREHENSIVE REPORT\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  sink("analysis_report.txt")
  
  cat(rep("=", 70), "\n")
  cat("COVID-19 STATISTICAL MODELING REPORT - PHILIPPINES\n")
  cat("Using Generalized Additive Models (GAM)\n")
  cat(rep("=", 70), "\n\n")
  
  cat(sprintf("Generated: %s\n", Sys.time()))
  cat(sprintf("Author: HirokiShinsei\n\n"))
  
  cat(rep("-", 70), "\n")
  cat("EXECUTIVE SUMMARY\n")
  cat(rep("-", 70), "\n")
  best_results <- results[results$Model == best_model_name, ]
  cat(sprintf("Best Model Selected: %s\n", best_model_name))
  cat(sprintf("Test RMSE: %.2f\n", best_results$Test_RMSE))
  cat(sprintf("Test R²: %.4f\n", best_results$Test_R2))
  cat(sprintf("Test MAE: %.2f\n", best_results$Test_MAE))
  cat(sprintf("AIC: %.2f\n", best_results$AIC))
  cat(sprintf("Deviance Explained: %.2f%%\n\n", best_results$Dev_Explained))
  
  cat(rep("-", 70), "\n")
  cat("DATA SUMMARY\n")
  cat(rep("-", 70), "\n")
  cat(sprintf("Total observations: %d\n", nrow(df)))
  cat(sprintf("Date range: %s to %s\n", min(df$Day), max(df$Day)))
  cat(sprintf("Duration: %d days\n", as.numeric(max(df$Day) - min(df$Day))))
  cat(sprintf("Total cases: %s\n", format(sum(df$cases), big.mark = ",")))
  cat(sprintf("Mean daily cases: %.2f\n", mean(df$cases)))
  cat(sprintf("Median daily cases: %.2f\n", median(df$cases)))
  cat(sprintf("Max daily cases: %s (on %s)\n", 
              format(max(df$cases), big.mark = ","),
              df$Day[which.max(df$cases)]))
  cat(sprintf("Min daily cases: %s\n", format(min(df$cases), big.mark = ",")))
  cat(sprintf("Standard deviation: %.2f\n", sd(df$cases)))
  cat(sprintf("Coefficient of variation: %.2f%%\n\n", (sd(df$cases)/mean(df$cases))*100))
  
  cat(rep("-", 70), "\n")
  cat("MODEL COMPARISON - ALL MODELS\n")
  cat(rep("-", 70), "\n\n")
  
  # Format results for better display
  results_display <- results %>%
    dplyr::mutate(
      Train_RMSE = round(Train_RMSE, 2),
      Test_RMSE = round(Test_RMSE, 2),
      Train_MAE = round(Train_MAE, 2),
      Test_MAE = round(Test_MAE, 2),
      Train_MAPE = round(Train_MAPE, 2),
      Test_MAPE = round(Test_MAPE, 2),
      Test_R2 = round(Test_R2, 4),
      AIC = round(AIC, 2),
      BIC = round(BIC, 2),
      GCV = round(GCV, 2),
      Deviance = round(Deviance, 2),
      Dev_Explained = round(Dev_Explained, 2),
      EDF = round(EDF, 2)
    )
  
  print(results_display)
  
  cat("\n", rep("-", 70), "\n")
  cat("TOP 5 MODELS RANKING\n")
  cat(rep("-", 70), "\n\n")
  
  top5 <- results %>% head(5)
  for(i in 1:nrow(top5)) {
    cat(sprintf("%d. %s\n", i, top5$Model[i]))
    cat(sprintf("   Test RMSE: %.2f | Test R²: %.4f | AIC: %.2f\n", 
                top5$Test_RMSE[i], top5$Test_R2[i], top5$AIC[i]))
    cat(sprintf("   Test MAE: %.2f | Test MAPE: %.2f%%\n\n", 
                top5$Test_MAE[i], top5$Test_MAPE[i]))
  }
  
  cat(rep("-", 70), "\n")
  cat("BEST MODEL DETAILS\n")
  cat(rep("-", 70), "\n")
  cat(sprintf("Selected Model: %s\n\n", best_model_name))
  
  cat("Model Formula:\n")
  print(formula(best_model))
  cat("\n")
  
  cat("Model Summary:\n")
  cat(rep("-", 70), "\n")
  print(summary(best_model))
  
  cat("\n", rep("-", 70), "\n")
  cat("MODEL PERFORMANCE METRICS\n")
  cat(rep("-", 70), "\n\n")
  
  cat("Training Set Performance:\n")
  cat(sprintf("  RMSE: %.2f\n", best_results$Train_RMSE))
  cat(sprintf("  MAE: %.2f\n", best_results$Train_MAE))
  cat(sprintf("  MAPE: %.2f%%\n\n", best_results$Train_MAPE))
  
  cat("Test Set Performance:\n")
  cat(sprintf("  RMSE: %.2f\n", best_results$Test_RMSE))
  cat(sprintf("  MAE: %.2f\n", best_results$Test_MAE))
  cat(sprintf("  MAPE: %.2f%%\n", best_results$Test_MAPE))
  cat(sprintf("  R²: %.4f\n\n", best_results$Test_R2))
  
  cat("Model Selection Criteria:\n")
  cat(sprintf("  AIC: %.2f\n", best_results$AIC))
  cat(sprintf("  BIC: %.2f\n", best_results$BIC))
  cat(sprintf("  GCV: %.2f\n", best_results$GCV))
  cat(sprintf("  Deviance: %.2f\n", best_results$Deviance))
  cat(sprintf("  Deviance Explained: %.2f%%\n", best_results$Dev_Explained))
  cat(sprintf("  Effective Degrees of Freedom: %.2f\n\n", best_results$EDF))
  
  cat(rep("-", 70), "\n")
  cat("MODEL DESCRIPTIONS\n")
  cat(rep("-", 70), "\n\n")
  
  descriptions <- c(
    "model_1" = "Simple smooth spline on time (Gaussian) - Baseline model",
    "model_2" = "Time + day of week effect (Gaussian) - Captures weekly patterns",
    "model_3" = "Time + monthly seasonality (Gaussian) - Captures seasonal trends",
    "model_4" = "Time + day of week + month (Gaussian) - Comprehensive temporal model",
    "model_5" = "Tensor product: time × month + day of week (Gaussian) - Interaction model",
    "model_6" = "Adaptive smooth spline (Gaussian) - Flexible basis functions",
    "model_7" = "Log-transformed response (Gaussian) - For multiplicative effects",
    "model_8" = "Negative Binomial distribution - For overdispersed count data",
    "model_9" = "Gamma distribution (log link) - For positive continuous data",
    "model_10" = "Quasi-Poisson distribution - Handles overdispersion in counts",
    "model_11" = "With cyclical encodings - Periodic feature transformations",
    "model_12" = "With lag features - Incorporates past values",
    "model_13" = "With moving average features - Smoothed historical data",
    "model_14" = "Thin plate spline basis - Alternative basis function",
    "model_15" = "P-splines (Bayesian penalized) - Penalized B-splines",
    "model_16" = "Time × season interaction - Dry vs wet season effects",
    "model_18" = "Box-Cox transformed response - Optimal power transformation",
    "model_19" = "Square root transformed response - Variance stabilizing transform",
    "model_20" = "Tweedie distribution - Flexible compound Poisson-Gamma"
  )
  
  for (name in names(descriptions)) {
    if(name %in% results$Model) {
      cat(sprintf("%-10s: %s\n", name, descriptions[name]))
    }
  }
  
  cat("\n", rep("-", 70), "\n")
  cat("KEY FINDINGS AND INTERPRETATION\n")
  cat(rep("-", 70), "\n\n")
  
  cat("1. Model Selection:\n")
  cat(sprintf("   The %s was selected as the best model based on a\n", best_model_name))
  cat("   comprehensive ranking across multiple criteria (RMSE, MAE, R², AIC, BIC, GCV).\n\n")
  
  cat("2. Model Performance:\n")
  if(best_results$Test_R2 > 0.8) {
    cat("   Excellent fit with high R² indicating strong predictive power.\n")
  } else if(best_results$Test_R2 > 0.6) {
    cat("   Good fit with moderate R² indicating reasonable predictive power.\n")
  } else {
    cat("   Moderate fit. Consider additional features or different approach.\n")
  }
  
  cat(sprintf("   The model explains %.1f%% of the deviance in the data.\n\n", 
              best_results$Dev_Explained))
  
  cat("3. Prediction Accuracy:\n")
  avg_cases <- mean(df$cases)
  relative_rmse <- (best_results$Test_RMSE / avg_cases) * 100
  cat(sprintf("   Average error (RMSE): %.0f cases\n", best_results$Test_RMSE))
  cat(sprintf("   Relative error: %.1f%% of mean daily cases\n", relative_rmse))
  cat(sprintf("   Mean absolute error: %.0f cases\n\n", best_results$Test_MAE))
  
  cat("4. Model Complexity:\n")
  cat(sprintf("   Effective degrees of freedom: %.2f\n", best_results$EDF))
  if(best_results$EDF < 10) {
    cat("   Simple model with low complexity - less prone to overfitting.\n\n")
  } else if(best_results$EDF < 30) {
    cat("   Moderate complexity - balanced between fit and parsimony.\n\n")
  } else {
    cat("   Complex model - captures detailed patterns but check for overfitting.\n\n")
  }
  
  cat(rep("-", 70), "\n")
  cat("GENERATED VISUALIZATIONS\n")
  cat(rep("-", 70), "\n\n")
  
  viz_files <- c(
    "01_time_series_overview.png" = "Overview of COVID-19 time series and moving averages",
    "02_data_distributions.png" = "Data distributions by day of week, month, and overall",
    "03_seasonality_heatmap.png" = "Seasonality heatmap showing patterns over time",
    "04_model_comparison.png" = "Comparison of all model performances",
    "05_model_tradeoffs.png" = "Model tradeoff analysis (RMSE vs R², AIC vs BIC)",
    "06_all_models_fit_page1.png" = "Individual fit plots for all models",
    "07_best_model_diagnostics.png" = "Comprehensive diagnostics for best model",
    "08_best_model_additional_diagnostics.png" = "Additional diagnostic plots",
    "09_best_model_partial_effects.png" = "Partial effects of smooth terms",
    "11_residual_comparison.png" = "Residual comparison across top models",
    "12_prediction_intervals.png" = "Prediction intervals with confidence bands"
  )
  
  for(file in names(viz_files)) {
    cat(sprintf("✓ %s\n   %s\n\n", file, viz_files[file]))
  }
  
  cat(rep("-", 70), "\n")
  cat("RECOMMENDATIONS\n")
  cat(rep("-", 70), "\n\n")
  
  cat("1. Model Usage:\n")
  cat("   - Use this model for forecasting short-term COVID-19 trends\n")
  cat("   - Consider prediction intervals for uncertainty quantification\n")
  cat("   - Regularly update model as new data becomes available\n\n")
  
  cat("2. Limitations:\n")
  cat("   - Model assumes patterns observed in training data continue\n")
  cat("   - External factors (policy changes, variants) may affect predictions\n")
  cat("   - Long-term forecasts should be interpreted with caution\n\n")
  
  cat("3. Future Improvements:\n")
  cat("   - Incorporate external covariates (mobility, vaccination rates)\n")
  cat("   - Consider hierarchical models for regional analysis\n")
  cat("   - Implement real-time model updating framework\n\n")
  
  cat(rep("=", 70), "\n")
  cat("END OF REPORT\n")
  cat(rep("=", 70), "\n")
  
  sink()
  
  cat("✓ Saved: analysis_report.txt\n")
}

################################################################################
# 10. MAIN EXECUTION
################################################################################

main <- function(filepath = "phdaily-new-confirmed-covid-19-cases.csv") {
  
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("COVID-19 STATISTICAL MODELING - PHILIPPINES\n")
  cat("Using Generalized Additive Models (GAM)\n")
  cat("Author: HirokiShinsei\n")
  cat("Date: 2025-01-05\n")
  cat(rep("=", 70), "\n", sep = "")
  
  # Check if file exists
  if(!file.exists(filepath)) {
    stop(sprintf("Error: File '%s' not found in current directory.\nCurrent directory: %s", 
                 filepath, getwd()))
  }
  
  # Step 1: Load and preprocess data
  df <- load_and_preprocess_data(filepath)
  
  # Step 2: Augment data with features
  augmented <- augment_data(df)
  df <- augmented$data
  
  # Step 3: Exploratory Data Analysis
  plot_exploratory_analysis(df)
  
  # Step 4: Create train-test split
  split_data <- create_train_test_split(df, test_size = 0.2)
  train_data <- split_data$train
  test_data <- split_data$test
  
  # Step 5: Fit all models
  models <- fit_all_models(train_data)
  
  # Step 6: Evaluate all models
  results <- evaluate_all_models(models, train_data, test_data)
  
  # Step 7: Select best model
  selection <- select_best_model(results, models)
  best_model_name <- selection$best_model_name
  best_model <- selection$best_model
  
  # Step 8: Generate visualizations
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("GENERATING COMPREHENSIVE VISUALIZATIONS\n")
  cat(rep("=", 70), "\n", sep = "")
  
  plot_model_comparison(results)
  plot_all_models_fit(models, train_data, test_data)
  plot_best_model_fit(best_model, train_data, test_data, 
                      split_data$split_point, best_model_name)
  plot_partial_effects(best_model, best_model_name, models, results)
  plot_residual_comparison(models, train_data, test_data, results)
  plot_prediction_intervals(best_model, train_data, test_data, best_model_name)
  
  # Step 9: Generate report
  generate_report(results, best_model_name, best_model, df, models)
  
  cat("\n", rep("=", 70), "\n", sep = "")
  cat("ANALYSIS COMPLETE!\n")
  cat(rep("=", 70), "\n\n", sep = "")
  
  cat("Generated files:\n")
  cat("  ✓ 01_time_series_overview.png - Time series overview and moving averages\n")
  cat("  ✓ 02_data_distributions.png - Data distributions and patterns\n")
  cat("  ✓ 03_seasonality_heatmap.png - Seasonality heatmap\n")
  cat("  ✓ 04_model_comparison.png - Model performance comparison\n")
  cat("  ✓ 05_model_tradeoffs.png - Model tradeoff analysis\n")
  cat("  ✓ 06_all_models_fit_page*.png - Individual model fits\n")
  cat("  ✓ 07_best_model_diagnostics.png - Best model diagnostics\n")
  cat("  ✓ 08_best_model_additional_diagnostics.png - Additional diagnostics\n")
  cat("  ✓ 09_best_model_partial_effects.png - Partial effects (best model)\n")
  cat("  ✓ 10_partial_effects_*.png - Partial effects (top 5 models)\n")
  cat("  ✓ 11_residual_comparison.png - Residual comparison\n")
  cat("  ✓ 12_prediction_intervals.png - Prediction intervals\n")
  cat("  ✓ analysis_report.txt - Comprehensive analysis report\n\n")
  
  cat("Summary:\n")
  cat(sprintf("  Best Model: %s\n", best_model_name))
  best_results <- results[results$Model == best_model_name, ]
  cat(sprintf("  Test R²: %.4f\n", best_results$Test_R2))
  cat(sprintf("  Test RMSE: %.2f\n", best_results$Test_RMSE))
  cat(sprintf("  Test MAE: %.2f\n", best_results$Test_MAE))
  cat(sprintf("  AIC: %.2f\n\n", best_results$AIC))
  
  # Return results
  return(list(
    data = df,
    models = models,
    results = results,
    best_model = best_model,
    best_model_name = best_model_name,
    train_data = train_data,
    test_data = test_data,
    selection = selection
  ))
}

################################################################################
# RUN THE ANALYSIS
################################################################################

# Execute the main analysis
cat("\n")
cat("Starting COVID-19 GAM Analysis for the Philippines...\n")
cat("Loading data from: phdaily-new-confirmed-covid-19-cases.csv\n")
cat("\n")

# Run the analysis
analysis <- main("phdaily-new-confirmed-covid-19-cases.csv")

# Display final summary
cat("\n", rep("=", 70), "\n", sep = "")
cat("ANALYSIS RESULTS STORED\n")
cat(rep("=", 70), "\n", sep = "")
cat("\nYou can access the results using:\n")
cat("  - analysis$best_model       : Best fitted GAM model\n")
cat("  - analysis$models            : List of all fitted models\n")
cat("  - analysis$results           : Performance metrics table\n")
cat("  - analysis$data              : Full augmented dataset\n")
cat("  - analysis$train_data        : Training dataset\n")
cat("  - analysis$test_data         : Testing dataset\n")
cat("\nExample usage:\n")
cat("  summary(analysis$best_model)           # Model summary\n")
cat("  View(analysis$results)                 # View all results\n")
cat("  plot(analysis$best_model, pages=1)     # Plot smooth terms\n")
cat("\n")