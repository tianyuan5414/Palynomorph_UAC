#This script stores abandoned code during drafting

#Sphagnum-pseudo-Voigt
{
  # Initial peak positions
  initial_centers <- as.numeric(peakIdenList[[1]][, 1])
  
  n_peaks <- length(initial_centers)
  
  # Initial parameters and bounds
  pv_start <- numeric()
  pv_lower <- numeric()
  pv_upper <- numeric()
  
  for (center in initial_centers) {
    
    pv_start <- c(
      pv_start,
      max((rawSmooBCSpecMatSph[1, -1])) / n_peaks,
      center,
      20,
      0.5
    )
    
    pv_lower <- c(
      pv_lower,
      0,
      center - 20,
      2,
      0
    )
    
    pv_upper <- c(
      pv_upper,
      Inf,
      center + 20,
      100,
      1
    )
  }
  
  # Fit
  fit_pv <- nls.lm(
    par = pv_start,
    
    fn = function(parameters) {
      
      multi_pv(
        as.numeric(colnames(rawSmooBCSpecMatSph)[-1]),
        parameters,
        n_peaks
      ) - as.numeric(rawSmooBCSpecMatSph[1, -1])
      
    },
    
    lower = pv_lower,
    upper = pv_upper,
    
    control = nls.lm.control(
      maxiter = 1000
    )
  )
  
  # Fitted curve
  pv_fitted <- multi_pv(
    as.numeric(colnames(rawSmooBCSpecMatSph)[-1]),
    fit_pv$par,
    n_peaks
  )
  
  # Plot
  plot(
    as.numeric(colnames(rawSmooBCSpecMatSph)[-1]),
    as.numeric(rawSmooBCSpecMatSph[1, -1]),
    type = "l",
    col = "black",
    lwd = 2,
    xlab = "Wavenumber (cm-1)",
    ylab = "Absorbance"
  )
  
  lines(
    as.numeric(colnames(rawSmooBCSpecMatSph)[-1]),
    pv_fitted,
    col = "red",
    lwd = 2
  )
  
  legend(
    "topright",
    legend = c(
      "Experimental",
      "Pseudo-Voigt fit"
    ),
    col = c("black", "red"),
    lty = 1,
    lwd = 2
  )
}

#Pseudo-Voigt peak
pseudo_voigt <- function(x, A, mu, fwhm, eta) {
  
  gaussian_part <- exp(
    -4 * log(2) * ((x - mu) / fwhm)^2
  )
  
  lorentzian_part <- 1 /
    (1 + 4 * ((x - mu) / fwhm)^2)
  
  A * (
    eta * lorentzian_part +
      (1 - eta) * gaussian_part
  )
  
}

# Multi-peak pseudo-Voigt function
multi_pv <- function(x, parameters, n_peaks) {
  
  result <- rep(0, length(x))
  
  for (i in seq_len(n_peaks)) {
    
    idx <- (i - 1) * 4
    
    A <- parameters[idx + 1]
    mu <- parameters[idx + 2]
    fwhm <- parameters[idx + 3]
    eta <- parameters[idx + 4]
    
    result <- result +
      pseudo_voigt(
        x, A, mu, fwhm, eta
      )
  }
  
  return(result)
}