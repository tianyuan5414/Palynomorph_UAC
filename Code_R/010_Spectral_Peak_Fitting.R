#This script aims at apply peak fitting on FTIR spectra, to assign
  #Gaussian peaks to identified peaks

#Load necessary packages
{
  library(minpack.lm)
  library(ggplot2)
  library(photobiology)
  library(dplyr)
  library(readr)
  library(pracma)
  library(tidyr)
  
  #Paralell processing
  library(doSNOW)
}

#Declare necessary functions
{
  #Automatic peak detection
  autoPeakDecQuan <- function(
    tempSpec, 
    tempMinPeakWid, 
    tempMinPeakWidMax,
    plot = FALSE, 
    tempTol = 0
  ) {
    #Extract the spectra resolution
    tempResu <- floor(tempMinPeakWid / 
                        abs(as.numeric(names(tempSpec))[2] - as.numeric(names(tempSpec))[1])
    )
    
    tempResu2 <- floor(tempMinPeakWidMax / 
                         abs(as.numeric(names(tempSpec))[2] - as.numeric(names(tempSpec))[1])
    )
    
    #Get peak positions (central position) for all peaks identified in current
    #spectrum
    tempPeakPos <- as.numeric(names(tempSpec))[
      which(find_peaks(x = as.numeric(tempSpec),
                       local.threshold = tempTol,
                       span = tempResu,
                       strict = FALSE)
      )
    ]
    
    #Find the peak ranges, acting on the peak position identified before
    #Create a matrix storing the peak range information
    tempPeakRange <- matrix(nrow = length(tempPeakPos),
                            ncol = 5,
                            dimnames = list(c(),
                                            c('Peak_Pos',
                                              'Peak_L',
                                              'Peak_R',
                                              'Peak_Height',
                                              'Peak_Area')
                            )
    )
    
    #Fill in the matrix
    tempPeakRange[ ,1] <- tempPeakPos
    
    #Loop to go through all identified peaks - left
    for (loopI in 1:length(tempPeakPos)) {
      
      tempLeftSig <- tempSpec[which(as.numeric(names(tempSpec)) == 
                                      tempPeakPos[loopI]
      )
      ]
      
      #Assign an indicator to terminate the loop for range searching
      tempIndcator <- 1
      
      tempIndLeftIndcator <- 1
      
      while (tempIndcator == 1) {
        
        if ((which(as.numeric(names(tempSpec)) == 
                   tempPeakPos[loopI]) - tempIndLeftIndcator < 1) | (tempIndLeftIndcator > tempResu2)) {
          
          #Assign the terminate indicator to 0, for preparing to stop the loop
          tempIndcator <- 0
          
          break
          
        } else {
          
          if (tempLeftSig > tempSpec[which(as.numeric(names(tempSpec)) == 
                                           tempPeakPos[loopI]
          ) - tempIndLeftIndcator]) {
            
            tempLeftSig <- tempSpec[which(as.numeric(names(tempSpec)) == 
                                            tempPeakPos[loopI]
            ) - tempIndLeftIndcator]
            
            tempIndLeftIndcator <- tempIndLeftIndcator + 1
            
          }else{
            
            #Assign the terminate indicator to 0, for preparing to stop the loop
            tempIndcator <- 0
            
            #This indicate that the search might approach its local peak
            #boundary, then apply a boundary checking referring to the 
            #boundary tolerance index defined by the spectra resolution
            for (loopJ in 1:ceiling(tempResu / 4)) {
              
              if ((which(as.numeric(names(tempSpec)) == 
                         tempPeakPos[loopI]
              ) - tempIndLeftIndcator - loopJ) < 1) {
                
                tempRightSig <- tempSpec[which(as.numeric(names(tempSpec)) == 
                                                 tempPeakPos[loopI]
                ) + tempIndLeftIndcator - loopJ + 1]
                
                tempIndcator <- 0
                
                tempIndLeftIndcator <- tempIndLeftIndcator + loopJ
                
                break
                
              }else {
                
                #Search for the local minimum for left section of the current peak
                if (tempLeftSig > tempSpec[which(as.numeric(names(tempSpec)) == 
                                                 tempPeakPos[loopI]
                ) - tempIndLeftIndcator - loopJ]) {
                  
                  tempLeftSig <- tempSpec[which(as.numeric(names(tempSpec)) == 
                                                  tempPeakPos[loopI]
                  ) - tempIndLeftIndcator - loopJ]
                  
                  #Reassign the terminate indicator to 1, to continue the loop
                  tempIndcator <- 1
                  
                  tempIndLeftIndcator <- tempIndLeftIndcator + loopJ
                  
                  #Stop the loop for boundary detection
                  break
                }
              }
            }
          }
        }
        #Record the peak range inot matrix
        tempPeakRange[loopI, 2] <- names(tempSpec)[which(as.numeric(names(tempSpec)) == 
                                                           tempPeakPos[loopI]) - 
                                                     tempIndLeftIndcator + 1
        ]
      }
    }
    
    #Loop to go through all identified peaks - right
    for (loopI in 1:length(tempPeakPos)) {
      
      tempRightSig <- tempSpec[which(as.numeric(names(tempSpec)) == 
                                       tempPeakPos[loopI]
      )
      ]
      
      #Assign an indicator to terminate the loop for range searching
      tempIndcator <- 1
      
      tempIndRightIndcator <- 1
      
      while (tempIndcator == 1) {
        
        if (which(as.numeric(names(tempSpec)) == 
                  tempPeakPos[loopI]) + tempIndRightIndcator > ncol(tempSpec) | (tempIndRightIndcator > tempResu2)) {
          
          #Assign the terminate indicator to 0, for preparing to stop the loop
          tempIndcator <- 0
          
          break
          
        } else {
          
          if (tempRightSig > tempSpec[which(as.numeric(names(tempSpec)) == 
                                            tempPeakPos[loopI]
          ) + tempIndRightIndcator]) {
            
            tempRightSig <- tempSpec[which(as.numeric(names(tempSpec)) == 
                                             tempPeakPos[loopI]
            ) + tempIndRightIndcator]
            
            tempIndRightIndcator <- tempIndRightIndcator + 1
            
          }else{
            
            #Assign the terminate indicator to 0, for preparing to stop the loop
            tempIndcator <- 0
            
            #This indicate that the search might approach its local peak
            #boundary, then apply a boundary checking referring to the 
            #boundary tolerance index defined by the spectra resolution
            for (loopJ in 1:ceiling(tempResu / 4)) {
              
              if ((which(as.numeric(names(tempSpec)) == 
                         tempPeakPos[loopI]
              ) + tempIndRightIndcator + loopJ) > ncol(tempSpec)) {
                
                tempRightSig <- tempSpec[which(as.numeric(names(tempSpec)) == 
                                                 tempPeakPos[loopI]
                ) + tempIndRightIndcator + loopJ - 1]
                
                tempIndcator <- 0
                
                tempIndRightIndcator <- tempIndRightIndcator + loopJ
                
                break
                
              }else {
                
                #Search for the local minimum for left section of the current peak
                if (tempRightSig > tempSpec[which(as.numeric(names(tempSpec)) == 
                                                  tempPeakPos[loopI]
                ) + tempIndRightIndcator + loopJ]) {
                  
                  tempRightSig <- tempSpec[which(as.numeric(names(tempSpec)) == 
                                                   tempPeakPos[loopI]
                  ) + tempIndRightIndcator + loopJ]
                  
                  #Reassign the terminate indicator to 1, to continue the loop
                  tempIndcator <- 1
                  
                  tempIndRightIndcator <- tempIndRightIndcator + loopJ
                  
                  #Stop the loop for boundary detection
                  break
                }
                
              }
            }
          }
        }
      }
      
      #Record the peak range inot matrix
      tempPeakRange[loopI, 3] <- names(tempSpec)[which(as.numeric(names(tempSpec)) == 
                                                         tempPeakPos[loopI]) + 
                                                   tempIndRightIndcator - 1
      ]
      
      tempPeakRange[loopI, 4] <- as.numeric(tempSpec)[which(as.numeric(names(tempSpec)) ==
                                                              tempPeakPos[loopI])
      ]
      
      tempPeakRange[loopI, 5] <- unlist(spd_area_bands(t(rev(rbind(tempSpec, rep(0, length(tempSpec))))),
                                                       bands = tempPeakRange[loopI, c(3,2)],
                                                       refine = FALSE)$area)[1]
    }
    
    
    #Plot the current spectrum with information extracted, if corresponding
    #variable is set as true
    if (plot == TRUE) {
      #View an example of specta read
      plot(x = as.numeric(names(tempSpec)),
           y = tempSpec,
           type = 'l',
           xlim = rev(range(as.numeric(names(tempSpec)
           )
           )
           )
      )
      
      #Add reference lines around peaks identified on the sample spectra
      abline(v=tempPeakPos, col="blue")
    }
    
    #Output the matrix
    return(tempPeakRange)
  }
  
  #Ben's peak calculation functions
  {
    # Load peak detection script
    source("https://raw.githubusercontent.com/benbell95/peak-detection/main/r/peak_detection.r")
    # Load peak area script
    source("https://raw.githubusercontent.com/benbell95/peak-detection/main/r/peak_area.r")
  }
  
  #Gaussian peak
  gaussian <- function(x, A, mu, sigma) {
    
    A * exp(
      -(x - mu)^2 / (2 * sigma^2)
    )
    
  }
  
  #Lorentzian peak
  lorentzian <- function(x, A, mu, gamma) {
    
    A * gamma^2 /
      ((x - mu)^2 + gamma^2)
    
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
  
  # Multi-Gaussian function
  multi_gaussian <- function(x, parameters) {
    
    result <- rep(0, length(x))
    
    for (i in seq_len(n_peaks)) {
      
      A <- parameters[(i - 1) * 3 + 1]
      mu <- parameters[(i - 1) * 3 + 2]
      sigma <- parameters[(i - 1) * 3 + 3]
      
      result <- result +
        gaussian(x, A, mu, sigma)
      
    }
    
    return(result)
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
}

#Load FTIR spectra and find all peaks at individual spectrum
{
  #Sphagnum
  {
    #Read smoothed and baseline corrected spectra matrix
    rawSmooBCSpecMatSph <- read.csv(file.path('Data_R',
                                         'Sphagnum_CEE.csv'),
                                    header = TRUE,
                                    row.names = 1)
    
    #Adjust the column names of the spectral dataset
    colnames(rawSmooBCSpecMatSph) <- c('Batch', seq(from = 1800, to = 800,by = -4))
    
    #Automatically find all peaks on each spectrum
    peakIdenList <- vector(mode = 'list', length = nrow(rawSmooBCSpecMatSph))
    
    cl <- makeCluster(15, type="SOCK")
    registerDoSNOW(cl)
    
    peakIdenList <-  foreach(loopI = 1:length(peakIdenList),
                            .packages = c('photobiology')) %dopar% 
      {
        autoPeakDecQuan(rawSmooBCSpecMatSph[loopI, -1],
                        12,
                        200
        )
      }
   
    stopCluster(cl)
    
    rm(cl
    )
    
    
  }
}

#Apply peak fitting on individual spectra, according to the peak identification results in the last
  #section
{
  #Sphagnum-Gaussian
  {
    # Initial peak positions
    initial_centers <- as.numeric(peakIdenList[[1]][, 1])
    
    n_peaks <- length(initial_centers)
    
    
    # Initial parameter values
    start_parameters <- numeric()
    
    for (center in initial_centers) {
      
      start_parameters <- c(
        start_parameters,
        max((rawSmooBCSpecMatSph[1, -1]), na.rm = TRUE) / n_peaks,
        center,
        10
      )
      
    }
    
    # Parameter bounds
    lower_bounds <- numeric()
    upper_bounds <- numeric()
    
    for (center in initial_centers) {
      
      lower_bounds <- c(
        lower_bounds,
        0,
        center - 20,
        1
      )
      
      upper_bounds <- c(
        upper_bounds,
        Inf,
        center + 20,
        50
      )
      
    }
    
    # Fit using nonlinear least squares
    fit <- nls.lm(
      par = start_parameters,
      
      fn = function(parameters) {
        
        multi_gaussian(as.numeric(colnames(rawSmooBCSpecMatSph)[-1]), parameters) -
          as.numeric(rawSmooBCSpecMatSph[1,-1])
        
      },
      
      lower = lower_bounds,
      upper = upper_bounds,
      
      control = nls.lm.control(
        maxiter = 1000
      )
    )
    
    
    # Extract fitted parameters
    fitted_parameters <- fit$par
    
    peak_results <- data.frame(
      Peak = seq_len(n_peaks),
      
      Height = fitted_parameters[
        seq(1, length(fitted_parameters), by = 3)
      ],
      
      Center = fitted_parameters[
        seq(2, length(fitted_parameters), by = 3)
      ],
      
      Sigma = fitted_parameters[
        seq(3, length(fitted_parameters), by = 3)
      ]
    )
    
    # Calculate FWHM
    peak_results$FWHM <-
      2 * sqrt(2 * log(2)) *
      peak_results$Sigma
    
    # Calculate integrated Gaussian peak area
    peak_results$Area <-
      peak_results$Height *
      peak_results$Sigma *
      sqrt(2 * pi)
    
    # Relative peak area
    peak_results$Relative_Area_Percent <-
      100 * peak_results$Area /
      sum(peak_results$Area)
    
    print(peak_results)
  }
  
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
}