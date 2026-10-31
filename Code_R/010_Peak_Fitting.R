# ================================================================
# FTIR peak fitting / spectral deconvolution using pseudo-Voigt bands
#
# No external R packages are required.
#
# Each prescribed peak is modeled as:
#   amplitude * [(1 - eta) * Gaussian + eta * Lorentzian]
#
# Parameters:
#   amplitude >= 0
#   center     = prescribed position, fixed or adjustable
#   fwhm       = full width at half maximum
#   eta        = Gaussian/Lorentzian mixing parameter from 0 to 1
# ================================================================


# ------------------------------------------------
# 1. Pseudo-Voigt peak function
# ------------------------------------------------
pseudo_voigt <- function(x, amplitude, center, fwhm, eta) {
  
  # Gaussian with height = 1 at the center
  gaussian <- exp(
    -4 * log(2) * ((x - center) / fwhm)^2
  )
  
  # Lorentzian with height = 1 at the center
  lorentzian <- 1 / (
    1 + 4 * ((x - center) / fwhm)^2
  )
  
  amplitude * ((1 - eta) * gaussian + eta * lorentzian)
}


# ------------------------------------------------
# 2. Main fitting function
# ------------------------------------------------
fit_ftir_peaks <- function(
    wavenumber,
    intensity,
    peak_positions,
    fit_range = NULL,
    center_tolerance = 10,
    fix_centers = FALSE,
    initial_fwhm = 20,
    fwhm_bounds = c(2, 100),
    initial_eta = 0.5,
    baseline_order = 1,
    subtract_linear_baseline = FALSE,
    normalize = FALSE,
    n_starts = 10,
    random_seed = 123,
    maximum_iterations = 10000,
    plot_result = TRUE
) {
  
  # ------------------------
  # Input validation
  # ------------------------
  if (length(wavenumber) != length(intensity)) {
    stop("'wavenumber' and 'intensity' must have the same length.")
  }
  
  if (length(peak_positions) < 1) {
    stop("At least one potential peak position must be provided.")
  }
  
  if (any(!is.finite(wavenumber)) || any(!is.finite(intensity))) {
    stop("The input spectrum contains NA, NaN, or infinite values.")
  }
  
  if (initial_fwhm <= 0) {
    stop("'initial_fwhm' must be positive.")
  }
  
  if (length(fwhm_bounds) != 2 ||
      fwhm_bounds[1] <= 0 ||
      fwhm_bounds[2] <= fwhm_bounds[1]) {
    stop("'fwhm_bounds' must contain a valid positive lower and upper bound.")
  }
  
  if (initial_eta < 0 || initial_eta > 1) {
    stop("'initial_eta' must be between 0 and 1.")
  }
  
  if (baseline_order < 0 ||
      baseline_order != as.integer(baseline_order)) {
    stop("'baseline_order' must be a non-negative integer.")
  }
  
  n_starts <- max(1, as.integer(n_starts))
  
  # Remove missing observations if present
  keep <- complete.cases(wavenumber, intensity)
  x <- as.numeric(wavenumber[keep])
  y <- as.numeric(intensity[keep])
  
  # Sort internally from low to high wavenumber
  ordering <- order(x)
  x <- x[ordering]
  y <- y[ordering]
  
  # ------------------------
  # Restrict fitting range
  # ------------------------
  if (!is.null(fit_range)) {
    
    if (length(fit_range) != 2) {
      stop("'fit_range' must contain two values.")
    }
    
    lower_range <- min(fit_range)
    upper_range <- max(fit_range)
    
    selected <- x >= lower_range & x <= upper_range
    
    x <- x[selected]
    y <- y[selected]
  }
  
  if (length(x) < 10) {
    stop("The selected fitting range contains too few observations.")
  }
  
  peak_positions <- sort(as.numeric(peak_positions))
  
  if (any(peak_positions < min(x) | peak_positions > max(x))) {
    stop("All prescribed peak positions must be inside the fitting range.")
  }
  
  number_of_peaks <- length(peak_positions)
  
  # ------------------------
  # Optional preprocessing
  # ------------------------
  original_y <- y
  preprocessing_baseline <- rep(0, length(y))
  
  if (subtract_linear_baseline) {
    preprocessing_baseline <- approx(
      x = c(min(x), max(x)),
      y = c(y[1], y[length(y)]),
      xout = x
    )$y
    
    y <- y - preprocessing_baseline
  }
  
  normalization_factor <- 1
  
  if (normalize) {
    normalization_factor <- max(abs(y))
    
    if (normalization_factor == 0) {
      stop("Cannot normalize a spectrum with zero intensity variation.")
    }
    
    y <- y / normalization_factor
    preprocessing_baseline <- preprocessing_baseline /
      normalization_factor
  }
  
  # ------------------------
  # Scale x for the baseline
  #
  # This improves numerical stability because polynomial
  # baseline terms otherwise involve large wavenumber values.
  # ------------------------
  x_mid <- mean(range(x))
  x_half_range <- diff(range(x)) / 2
  x_scaled <- (x - x_mid) / x_half_range
  
  # Polynomial baseline design matrix:
  # order 0: constant
  # order 1: constant + linear
  # order 2: constant + linear + quadratic
  baseline_matrix <- sapply(
    0:baseline_order,
    function(power) x_scaled^power
  )
  
  if (baseline_order == 0) {
    baseline_matrix <- matrix(
      baseline_matrix,
      ncol = 1
    )
  }
  
  number_of_baseline_terms <- baseline_order + 1
  
  # ------------------------
  # Estimate initial amplitudes
  # ------------------------
  baseline_initial_model <- lm(
    y ~ poly(
      x_scaled,
      degree = max(1, baseline_order),
      raw = TRUE
    )
  )
  
  rough_baseline <- fitted(baseline_initial_model)
  rough_signal <- y - rough_baseline
  
  initial_amplitudes <- sapply(
    peak_positions,
    function(position) {
      
      local_distance <- abs(x - position)
      
      local_window <- local_distance <=
        max(initial_fwhm, 2 * median(diff(x)))
      
      if (any(local_window)) {
        height <- max(rough_signal[local_window], na.rm = TRUE)
      } else {
        height <- rough_signal[which.min(local_distance)]
      }
      
      max(height, 0.01 * diff(range(y)), 1e-8)
    }
  )
  
  # Initial polynomial baseline coefficients
  baseline_initial_fit <- lm.fit(
    x = baseline_matrix,
    y = y
  )
  
  initial_baseline_coefficients <-
    baseline_initial_fit$coefficients
  
  initial_baseline_coefficients[
    !is.finite(initial_baseline_coefficients)
  ] <- 0
  
  # ------------------------
  # Parameter layout
  #
  # If centers are fitted:
  #   amplitudes, centers, FWHM values, eta values, baseline
  #
  # If centers are fixed:
  #   amplitudes, FWHM values, eta values, baseline
  # ------------------------
  unpack_parameters <- function(parameters) {
    
    index <- 1
    
    amplitudes <- parameters[
      index:(index + number_of_peaks - 1)
    ]
    
    index <- index + number_of_peaks
    
    if (fix_centers) {
      centers <- peak_positions
    } else {
      centers <- parameters[
        index:(index + number_of_peaks - 1)
      ]
      
      index <- index + number_of_peaks
    }
    
    fwhm_values <- parameters[
      index:(index + number_of_peaks - 1)
    ]
    
    index <- index + number_of_peaks
    
    eta_values <- parameters[
      index:(index + number_of_peaks - 1)
    ]
    
    index <- index + number_of_peaks
    
    baseline_coefficients <- parameters[
      index:(index + number_of_baseline_terms - 1)
    ]
    
    list(
      amplitude = amplitudes,
      center = centers,
      fwhm = fwhm_values,
      eta = eta_values,
      baseline = baseline_coefficients
    )
  }
  
  # ------------------------
  # Build fitted spectrum
  # ------------------------
  predict_components <- function(parameters) {
    
    pars <- unpack_parameters(parameters)
    
    peak_matrix <- matrix(
      0,
      nrow = length(x),
      ncol = number_of_peaks
    )
    
    for (j in seq_len(number_of_peaks)) {
      peak_matrix[, j] <- pseudo_voigt(
        x = x,
        amplitude = pars$amplitude[j],
        center = pars$center[j],
        fwhm = pars$fwhm[j],
        eta = pars$eta[j]
      )
    }
    
    fitted_baseline <- as.vector(
      baseline_matrix %*% pars$baseline
    )
    
    fitted_total <- rowSums(peak_matrix) +
      fitted_baseline
    
    list(
      total = fitted_total,
      baseline = fitted_baseline,
      peaks = peak_matrix
    )
  }
  
  # ------------------------
  # Objective function
  # ------------------------
  objective_function <- function(parameters) {
    
    prediction <- predict_components(parameters)$total
    residuals <- y - prediction
    
    sum(residuals^2)
  }
  
  # ------------------------
  # Initial parameters
  # ------------------------
  starting_parameters <- c(initial_amplitudes)
  
  if (!fix_centers) {
    starting_parameters <- c(
      starting_parameters,
      peak_positions
    )
  }
  
  starting_parameters <- c(
    starting_parameters,
    rep(initial_fwhm, number_of_peaks),
    rep(initial_eta, number_of_peaks),
    initial_baseline_coefficients
  )
  
  # ------------------------
  # Lower and upper bounds
  # ------------------------
  intensity_span <- max(diff(range(y)), max(abs(y)), 1e-8)
  
  lower_bounds <- rep(0, number_of_peaks)
  upper_bounds <- rep(10 * intensity_span, number_of_peaks)
  
  if (!fix_centers) {
    
    if (length(center_tolerance) == 1) {
      center_tolerance <- rep(
        center_tolerance,
        number_of_peaks
      )
    }
    
    if (length(center_tolerance) != number_of_peaks) {
      stop(
        "'center_tolerance' must have length 1 or equal ",
        "the number of peaks."
      )
    }
    
    lower_bounds <- c(
      lower_bounds,
      peak_positions - center_tolerance
    )
    
    upper_bounds <- c(
      upper_bounds,
      peak_positions + center_tolerance
    )
  }
  
  lower_bounds <- c(
    lower_bounds,
    rep(fwhm_bounds[1], number_of_peaks),
    rep(0, number_of_peaks),
    rep(-10 * intensity_span, number_of_baseline_terms)
  )
  
  upper_bounds <- c(
    upper_bounds,
    rep(fwhm_bounds[2], number_of_peaks),
    rep(1, number_of_peaks),
    rep(10 * intensity_span, number_of_baseline_terms)
  )
  
  # Ensure starting parameters are inside bounds
  small_offset <- 1e-8
  
  starting_parameters <- pmax(
    starting_parameters,
    lower_bounds + small_offset
  )
  
  starting_parameters <- pmin(
    starting_parameters,
    upper_bounds - small_offset
  )
  
  # ------------------------
  # Multiple-start optimization
  # ------------------------
  set.seed(random_seed)
  
  best_fit <- NULL
  best_objective <- Inf
  optimization_results <- vector("list", n_starts)
  
  for (start_number in seq_len(n_starts)) {
    
    current_start <- starting_parameters
    
    if (start_number > 1) {
      
      # Randomize amplitude guesses
      amplitude_index <- seq_len(number_of_peaks)
      
      current_start[amplitude_index] <-
        starting_parameters[amplitude_index] *
        runif(number_of_peaks, 0.5, 1.5)
      
      current_index <- number_of_peaks + 1
      
      # Randomize peak positions within their allowed range
      if (!fix_centers) {
        center_index <- current_index:
          (current_index + number_of_peaks - 1)
        
        current_start[center_index] <- runif(
          number_of_peaks,
          lower_bounds[center_index],
          upper_bounds[center_index]
        )
        
        current_index <- current_index + number_of_peaks
      }
      
      # Randomize FWHM
      fwhm_index <- current_index:
        (current_index + number_of_peaks - 1)
      
      current_start[fwhm_index] <- runif(
        number_of_peaks,
        max(fwhm_bounds[1], initial_fwhm * 0.5),
        min(fwhm_bounds[2], initial_fwhm * 1.5)
      )
      
      current_index <- current_index + number_of_peaks
      
      # Randomize pseudo-Voigt mixing parameter
      eta_index <- current_index:
        (current_index + number_of_peaks - 1)
      
      current_start[eta_index] <- runif(
        number_of_peaks,
        0,
        1
      )
      
      current_start <- pmax(
        current_start,
        lower_bounds + small_offset
      )
      
      current_start <- pmin(
        current_start,
        upper_bounds - small_offset
      )
    }
    
    current_fit <- try(
      optim(
        par = current_start,
        fn = objective_function,
        method = "L-BFGS-B",
        lower = lower_bounds,
        upper = upper_bounds,
        control = list(
          maxit = maximum_iterations,
          factr = 1e7
        )
      ),
      silent = TRUE
    )
    
    optimization_results[[start_number]] <- current_fit
    
    if (!inherits(current_fit, "try-error")) {
      if (is.finite(current_fit$value) &&
          current_fit$value < best_objective) {
        
        best_fit <- current_fit
        best_objective <- current_fit$value
      }
    }
  }
  
  if (is.null(best_fit)) {
    stop("Peak fitting failed for all starting parameter sets.")
  }
  
  # ------------------------
  # Extract results
  # ------------------------
  best_parameters <- unpack_parameters(best_fit$par)
  fitted_components <- predict_components(best_fit$par)
  
  fitted_y <- fitted_components$total
  fitted_baseline <- fitted_components$baseline
  individual_peaks <- fitted_components$peaks
  residuals <- y - fitted_y
  
  # Peak area calculated numerically
  peak_areas <- sapply(
    seq_len(number_of_peaks),
    function(j) {
      sum(
        diff(x) *
          (
            individual_peaks[-length(x), j] +
              individual_peaks[-1, j]
          ) / 2
      )
    }
  )
  
  # Goodness-of-fit statistics
  sse <- sum(residuals^2)
  sst <- sum((y - mean(y))^2)
  
  r_squared <- if (sst > 0) {
    1 - sse / sst
  } else {
    NA_real_
  }
  
  rmse <- sqrt(mean(residuals^2))
  
  number_of_parameters <- length(best_fit$par)
  number_of_observations <- length(y)
  
  adjusted_r_squared <- if (
    is.finite(r_squared) &&
    number_of_observations > number_of_parameters + 1
  ) {
    1 - (1 - r_squared) *
      (number_of_observations - 1) /
      (number_of_observations - number_of_parameters - 1)
  } else {
    NA_real_
  }
  
  # Parameter table
  peak_table <- data.frame(
    peak = seq_len(number_of_peaks),
    prescribed_position = peak_positions,
    fitted_position = best_parameters$center,
    position_shift = best_parameters$center - peak_positions,
    amplitude = best_parameters$amplitude,
    fwhm = best_parameters$fwhm,
    eta = best_parameters$eta,
    area = peak_areas
  )
  
  # Component data frame
  component_data <- data.frame(
    wavenumber = x,
    observed = y,
    fitted = fitted_y,
    baseline = fitted_baseline,
    residual = residuals
  )
  
  for (j in seq_len(number_of_peaks)) {
    component_data[[paste0("peak_", j)]] <-
      individual_peaks[, j]
  }
  
  # ------------------------
  # Plot results
  # ------------------------
  if (plot_result) {
    
    old_parameters <- par(
      no.readonly = TRUE
    )
    
    on.exit(
      par(old_parameters),
      add = TRUE
    )
    
    layout(
      matrix(c(1, 1, 2), nrow = 3)
    )
    
    par(mar = c(3, 4, 2, 1))
    
    plot(
      x,
      y,
      type = "l",
      lwd = 1.5,
      col = "black",
      xlim = rev(range(x)),
      xlab = "",
      ylab = "Intensity",
      main = "FTIR peak fitting"
    )
    
    lines(
      x,
      fitted_y,
      col = "red",
      lwd = 2
    )
    
    lines(
      x,
      fitted_baseline,
      col = "darkgreen",
      lwd = 1.5,
      lty = 2
    )
    
    peak_colors <- grDevices::rainbow(
      number_of_peaks,
      s = 0.7,
      v = 0.8
    )
    
    for (j in seq_len(number_of_peaks)) {
      lines(
        x,
        fitted_baseline + individual_peaks[, j],
        col = peak_colors[j],
        lwd = 1.2
      )
      
      abline(
        v = best_parameters$center[j],
        col = peak_colors[j],
        lty = 3
      )
    }
    
    legend(
      "topright",
      legend = c(
        "Observed",
        "Total fit",
        "Baseline"
      ),
      col = c(
        "black",
        "red",
        "darkgreen"
      ),
      lty = c(1, 1, 2),
      lwd = c(1.5, 2, 1.5),
      bty = "n"
    )
    
    mtext(
      "Wavenumber (cm^-1)",
      side = 1,
      line = 2
    )
    
    par(mar = c(4, 4, 1, 1))
    
    plot(
      x,
      residuals,
      type = "l",
      col = "steelblue",
      xlim = rev(range(x)),
      xlab = expression(paste("Wavenumber (cm"^{-1}, ")")),
      ylab = "Residual"
    )
    
    abline(
      h = 0,
      lty = 2,
      col = "grey40"
    )
  }
  
  # ------------------------
  # Return output
  # ------------------------
  result <- list(
    peak_parameters = peak_table,
    component_data = component_data,
    baseline_coefficients = best_parameters$baseline,
    statistics = list(
      SSE = sse,
      RMSE = rmse,
      R_squared = r_squared,
      adjusted_R_squared = adjusted_r_squared,
      number_of_observations = number_of_observations,
      number_of_parameters = number_of_parameters
    ),
    convergence = best_fit$convergence,
    convergence_message = best_fit$message,
    objective_value = best_fit$value,
    raw_optim_result = best_fit,
    preprocessing = list(
      normalized = normalize,
      normalization_factor = normalization_factor,
      linear_baseline_subtracted = subtract_linear_baseline,
      original_selected_intensity = original_y,
      preprocessing_baseline = preprocessing_baseline
    ),
    settings = list(
      prescribed_peak_positions = peak_positions,
      centers_fixed = fix_centers,
      center_tolerance = center_tolerance,
      fwhm_bounds = fwhm_bounds,
      baseline_order = baseline_order,
      number_of_starts = n_starts
    )
  )
  
  class(result) <- "ftir_peak_fit"
  
  return(result)
}