#This script aims at exploring approaches to composite three taxa signals,
  #according to the monitoring UV-B variations in modern era

#Load necessary packages
{
  #Paralell processing
  library(doSNOW)
  
  #Triangle diagram
  library(ggtern)
  library(plotly)
  library(readr)
  library(dplyr)
  library(tidyr)
}

#Declare necessary functions
{
  #Function to return all combination results given a vector
  combResAll <- function(combVec) {
    
    #Temporal list for different combination levels
    tempList <- vector(mode = 'list', length = length(combVec))
    
    tempNum <- 0
    
    names(tempList) <- 1:length(combVec)
    
    #Loop to record all combinations for given vector
    for (loopI in 1:length(combVec)) {
      
      tempList[[loopI]] <- combn(combVec, m = loopI)
      
      tempNum <- tempNum + ncol(tempList[[loopI]])
      
    }
    
    #Temporal list for all combination results
    tempListUn <- vector(mode = 'list', length = tempNum)
    
    tempInd <- 0
    
    #Loop to unlist the last combination list elements
    for (loopI in 1:length(tempList)) {
      
      tempListUn[(tempInd + 1):(tempInd + ncol(tempList[[loopI]]))] <-
        asplit(tempList[[loopI]], MARGIN = 2)
      
      
      tempInd <- tempInd + ncol(tempList[[loopI]])
    }
    
    return(tempListUn)
  }
  
  #Function to output all possible combination index under given combination index
  combResIndTaxa <- function(combResList1,
                             combResList2,
                             combResList3){
    
    #Matrix for recording all index
    tempIndMat <- expand.grid(combResList1,
                              combResList2,
                              combResList3)
    
    return(tempIndMat)
  }
  
  #Merge two vectors while keeping the output vector the same length as the origincal longer one
  mergeVec <- function(tarVec1, tarVec2){
    
    tempVec <- if(length(tarVec1) >= length(tarVec2)) tarVec1 else tarVec2
    
    tempVec[1:length(tarVec2)] <- tarVec2
    
    return(tempVec)
  }
  
  #Calculate the (multi)month UVB sums under given critical months
  UVBMonthlySum <- function(critiMon, UVBData) {
    
    tempVec <- as.vector(critiMon)
    
    tempSum <- 0
    
    for (loopI in 1:length(tempVec)) {
      
      tempSum <- tempSum + UVBData[UVBData[, 1] == tempVec[loopI], 2]
      
    }
    
    return(tempSum)
  }
  
  #According to the full combination results, calculate the scaling factor over
    #three taxa
  scaleFactor <- function(combListMul, UVBData) {
    
    #Get the full combination conditions for three taxa among all critical months
    tempComb <- combResIndTaxa(combListMul[[1]],
                               combListMul[[2]],
                               combListMul[[3]])
    
    tempUVBSum1 <- unlist(lapply(tempComb[, 1],UVBMonthlySum, UVBData = UVBData))
    tempUVBSum2 <- unlist(lapply(tempComb[, 2],UVBMonthlySum, UVBData = UVBData))
    tempUVBSum3 <- unlist(lapply(tempComb[, 3],UVBMonthlySum, UVBData = UVBData))
    
    #Create a matrix to store the critical months for three taxa
    tempCriticalMonMat <- matrix(nrow = nrow(tempComb) + 2,
                                 ncol = 36)
    
    tempCriticalMonMat[1,] <- c(rep('Sphagnum', 12),
                                rep('Alnus', 12),
                                rep('Calluna', 12))
    tempCriticalMonMat[2,] <- rep(1:12, 3)
    
    #Create matrix for storing scaling factor among three taxa
    tempScalingMat <- matrix(nrow = nrow(tempComb),
                             ncol = 3,
                             dimnames = list(c(),
                                             c('Sphagnum',
                                               'Alnus',
                                               'Calluna')))
    
    #Loop to records the critical months for three taxa into the information matrix
    for (loopI in 3:nrow(tempCriticalMonMat)) {
      
      #Sphagnum critical month
      tempCriticalMonMat[loopI, 1:12] <- mergeVec(rep(NA, 12), 
                                                  unlist(tempComb[loopI - 2, 1]))
      
      #Alnus critical month
      tempCriticalMonMat[loopI, 13:24] <- mergeVec(rep(NA, 12), 
                                                   unlist(tempComb[loopI - 2, 2]))
      
      #Calluna critical month
      tempCriticalMonMat[loopI, 25:36] <- mergeVec(rep(NA, 12), 
                                                   unlist(tempComb[loopI - 2, 3]))
      
      #Acting on the critical months on current condition, calculate the scaling factor on UAC
      tempTotalSum <- sum(tempUVBSum1[loopI - 2],
                          tempUVBSum2[loopI - 2],
                          tempUVBSum3[loopI - 2])
      
      tempScalingMat[loopI - 2, 1] <- tempUVBSum1[loopI - 2] / tempTotalSum
      tempScalingMat[loopI - 2, 2] <- tempUVBSum2[loopI - 2] / tempTotalSum
      tempScalingMat[loopI - 2, 3] <- tempUVBSum3[loopI - 2] / tempTotalSum
    }
    
    return(list(tempCriticalMonMat,
                tempScalingMat))
  }
  
  bwFilter <- function(arrayTime, arrayData, interInterval, interType, cutoffFreq, filterType, filterOrder) {
    
    #Transfer the original timespace into a new timespace
    arrayTimeNew <- seq(from = arrayTime[1], to = arrayTime[length(arrayTime)], by = interInterval)
    
    #interpolate the original data into targeted timespace
    arrayDataNew <- approx(arrayTime, arrayData, arrayTimeNew, method = interType)[[2]]
    
    #Prescribe a Butterworth filter
    bwFil <- butter(filterOrder, cutoffFreq, type = filterType)
    
    #Apply filtering function on the raw data
    arrayDataNewFiltered <- filtfilt(bwFil, arrayDataNew)
    
    #Output the results
    return(c(arrayTimeNew, arrayDataNewFiltered))
  }
  
  my.bw <- function(Ages,Data){
    #pad the dataset with 500 yr of mean value 
    Ages <- round(Ages,0)
    Pad.Age <- c(rev(seq(min(Ages)-1, min(Ages) - 500, -1)), Ages, seq(max(Ages)+1, max(Ages)+500,1))
    Pad.Data <- c(rep(mean(Data),500),Data,rep(mean(Data), 500))
    #Filter the raw data with interval of 1
    bwf <- matrix(data = bwFilter(Pad.Age, Pad.Data, 1, 'linear', 1/100, 'low', 2),
                  nrow = length(bwFilter(Pad.Age, Pad.Data, 1, 'linear', 1/100, 'low', 2)) / 2,
                  ncol = 2, byrow = FALSE)
    bwf <- bwf[-c(1:500),]
    bwf <- head(bwf,-500)
    bw.df <- data.frame(Age = bwf[,1], Filt.Data = bwf[,2])
    
    #Output the filter results
    return(bw.df)
  }
}

#Input UAC data
{
  UACSignals <- read.csv(file = file.path('Output_R', 'signalMultipleApproMatScaSmoo.csv'),
                         header = TRUE, row.names = 1)
  UACSignals <- UACSignals[which(UACSignals[,2] <= 4000),]
  
  UACSignalsOri <- read.csv(file = file.path('Output_R', 'signalMultipleApproMatSca.csv'),
                            header = TRUE, row.names = 1)
  UACSignalsOri <- UACSignalsOri[which(UACSignalsOri[,3] <= 4000),]
  
  UACSignalsSph <- UACSignals[which(UACSignals[, 1] == 'Sph'),]
  UACSignalsAln <- UACSignals[which(UACSignals[, 1] == 'Aln'),]
  UACSignalsCal <- UACSignals[which(UACSignals[, 1] == 'Cal'),]
  
  UACSignalsOriSph <- UACSignalsOri[which(UACSignalsOri[, 1] == 'Sph'),]
  UACSignalsOriAln <- UACSignalsOri[which(UACSignalsOri[, 1] == 'Aln'),]
  UACSignalsOriCal <- UACSignalsOri[which(UACSignalsOri[, 1] == 'Cal'),]
  
  #Trim the UAC signals of three taxa, to arrange them into the same time sequence
  commonTimeSeq <- sort(unique(c(UACSignalsSph[,2], UACSignalsAln[,2], UACSignalsCal[,2])))
  # commonBatch <- sort(unique(c(UACSignalsSph[,2], UACSignalsAln[,2], UACSignalsCal[,2])))
  
  #Create a matrix for PCA analysis, with UAC signals of three taxa
  pcaMatAllTaxa <- matrix(nrow = length(commonTimeSeq),
                          ncol = 8,
                          dimnames = list(
                            c(), 
                            c('Depth', 'Cal_Years_BP',
                              'Sphagnum', 'Sphagnum_SD',
                              'Alnus', 'Alnus_SD',
                              'Calluna', 'Calluna_SD')
                          )
  )
  
  #Fill in the matrix
  # pcaMatAllTaxa[, 1] <- commonBatch * 2
  pcaMatAllTaxa[, 1] <- 999
  
  pcaMatAllTaxa[, 2] <- commonTimeSeq
  
  for (loopI in 1:nrow(pcaMatAllTaxa)) {
    
    
    pcaMatAllTaxa[loopI, 3] <- approx(x = UACSignalsSph[,2], y = UACSignalsSph[,3],
                                      xout = pcaMatAllTaxa[loopI, 2])[[2]]
    # pcaMatAllTaxa[loopI, 4] <- approx(x = UACSignalsSph[,3], y = UACSignalsSph[,5],
    #                                   xout = pcaMatAllTaxa[loopI, 2])[[2]]
    pcaMatAllTaxa[loopI, 4]  <- 999
    
    pcaMatAllTaxa[loopI, 5] <- approx(x = UACSignalsAln[,2], y = UACSignalsAln[,3],
                                      xout = pcaMatAllTaxa[loopI, 2])[[2]]
    # pcaMatAllTaxa[loopI, 6] <- approx(x = UACSignalsAln[,3], y = UACSignalsAln[,5],
    #                                   xout = pcaMatAllTaxa[loopI, 2])[[2]]
    pcaMatAllTaxa[loopI, 6]  <- 999
    
    pcaMatAllTaxa[loopI, 7] <- approx(x = UACSignalsCal[,2], y = UACSignalsCal[,3],
                                      xout = pcaMatAllTaxa[loopI, 2])[[2]]
    # pcaMatAllTaxa[loopI, 8] <- approx(x = UACSignalsCal[,3], y = UACSignalsCal[,5],
    #                                   xout = pcaMatAllTaxa[loopI, 2])[[2]]
    pcaMatAllTaxa[loopI, 8]  <- 999
  }
  
  #Remove rows with NA
  pcaMatAllTaxa <- pcaMatAllTaxa[which(apply(pcaMatAllTaxa, 1, all)),-1]
}

#Input UV-B monitoring data
{
  #Read ground UV-B monitoring data around Manchester
  groundUVB <- read.csv(file.path('Data_R', 'Manchester_UVB.csv'),
                        header = FALSE)
  
  #Group by months
  groundUVBMon <- 
    aggregate(groundUVB[, 2], 
              by = list(Category = groundUVB[, 1]), 
              FUN=sum)
  
  #Calculate the average monthly doses
  monthResi <- groundUVBMon[, 1] %% 12
  groundUVBMonMean <- 
    aggregate(groundUVBMon[, 2], 
              by = list(Category = monthResi), 
              FUN=mean)
  
  groundUVBMonSD <- 
    aggregate(groundUVBMon[, 2], 
              by = list(Category = monthResi), 
              FUN=range)
  groundUVBMonMean[, 1] <- groundUVBMonMean[, 1] + 1
  
  groundUVBMonSD[, 1] <- groundUVBMonSD[, 1] + 1
  
  colnames(groundUVBMonMean) <- c('Month', 'Mean_UVB')
}

#Input TSI records (Now using newer TSI data from Wu et al., 2018)
{
  #Read TSI data
  TSIRaw <- apply(as.matrix(read.csv(file.path('Data_R',
                                               'SATIRE-M_wu18_tsi.csv'))), c(1,2),
                  as.numeric)
  
  #Transfer tbe BC/AD ages into Cal. years BP
  TSIRaw[, 1] <- 1950 - TSIRaw[ ,1]
  
  #Reverse the order of row
  TSIRaw <- TSIRaw[order(TSIRaw[, 1]),]
  
  #Rename the columns
  colnames(TSIRaw) <- c('Years_BP', 'dTSI')
  
  #Transfer the matrix into data frame
  TSIRaw <- as.data.frame(TSIRaw)
  
  #Smooth the dTSI data at level of 80 years
  TSISmooPlot <- my.bw(TSIRaw[, 1], TSIRaw[, 2])
}

#Input Walton moss data
{
  #Read WM data
  WMRaw <- read.csv(file.path('Data_R', 'Daley2010.csv'))
  
  #Rename the columns
  colnames(WMRaw) <- c('Years_BP_d18O', 'd18O', 'Years_BP_WTD', 'WTD')
  
  #Transfer the matrix into data frame
  WMRaw <- as.data.frame(WMRaw)
  
  #Smooth the dWMI data at level of 80 years
  WTDBW <- my.bw(WMRaw[, 3], WMRaw[, 4])
  d18OBW <- my.bw(WMRaw[which(!is.na(WMRaw[, 1])), 1], WMRaw[which(!is.na(WMRaw[, 1])), 2])
}

#Input VSSI data
{
  vssiRaw <- read.csv(file.path('Data_R', 'VolSulferMat.csv'), row.names = 1)
  
  vssiRaw[, 1] <- -vssiRaw[, 1]
  vssiRaw[, 3] <- -vssiRaw[, 3]
  
  vssiBW <- my.bw(vssiRaw[, 1], vssiRaw[, 2])
}

#West Mediterranean index
{
  #Read raw data
  WMIRaw <- apply(as.matrix(read.csv(file.path('Data_R', 'WMI_AitBrahim.csv'))), c(1,2),
                  as.numeric)
  
  #Reverse the order of row
  WMIRaw <- WMIRaw[order(WMIRaw[, 1]),]
  
  #Rename the columns
  colnames(WMIRaw) <- c('Years_BP', 'WMI')
  
  #Transfer the matrix into data frame
  WMIRaw <- as.data.frame(WMIRaw)
  
  #Smooth the dWMI data at level of 80 years
  WMIBW <- my.bw(WMIRaw[, 1], WMIRaw[, 2])
}

#Scaling UAC signals according to anticipated critical months
{
  #Calculate scaling factors for all anticipated critical months
  scalingFactorAll <- scaleFactor(list(combResAll(4:8),
                                       combResAll(c(1:3,8:12)),
                                       combResAll(7:9)
                                       ),
                                  groundUVBMonMean
                                  )
  
  #Prepare matrix for all possible pollination months combinations
  seasonUACSyn <- matrix(nrow = nrow(pcaMatAllTaxa),
                         ncol = nrow(scalingFactorAll[[2]]))
  
  #Loop to fill the matrix
  loopI <- 1
  while (loopI <= nrow(scalingFactorAll[[2]])) {
    
    seasonUACSyn[, loopI] <- pcaMatAllTaxa[, 2] * scalingFactorAll[[2]][loopI, 1] +
      pcaMatAllTaxa[, 4] * scalingFactorAll[[2]][loopI, 2] +
      pcaMatAllTaxa[, 6] * scalingFactorAll[[2]][loopI, 3]
    
    loopI <- loopI + 1
  }
  
  #Attach depth information to this matrix
  seasonUACSyn <- cbind(date = pcaMatAllTaxa[, 1],
                        seasonUACSyn)
}

#TSI
{
  #Compare the scaled UACs with TSI
  {
    #Prepare a matrix for correlation statistics
    seasonCorMat <- matrix(data = NA,
                           nrow = nrow(scalingFactorAll[[2]]),
                           ncol = ncol(scalingFactorAll[[2]]) + 1,
                           dimnames = list(c(),
                                           c(colnames(scalingFactorAll[[2]]), 
                                             'TSI_Cor')))
    
    #Prepare TSI data for the time sequence analysed
    seasonTSIVec <- approx(x = TSISmooPlot[, 1],
                           y = TSISmooPlot[, 2],
                           xout = seasonUACSyn[, 1])[[2]]
    
    #Fill the matrix
    seasonCorMat[,1:3] <- as.matrix(scalingFactorAll[[2]])
    loopI <- 1
    while (loopI <= nrow(seasonCorMat)) {
      
      seasonCorMat[loopI, 4] <- cor(seasonUACSyn[, loopI + 1], seasonTSIVec,
                                    method = 'pearson',
                                    use = 'pairwise.complete.obs')
      
      loopI <- loopI + 1
    }
    
    #Add month information on correlation results
    seasonTSIVecInfo <- cbind(scalingFactorAll[[1]][-1:-2,], seasonCorMat)
  }
  
  #Plot triangle diagram
  {
    pointFactor <- 10
    #Season weighted UACs
    ggtern() +
      geom_point(data = as.data.frame(seasonCorMat[which(seasonCorMat[, 4] >= 0.63),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = seasonCorMat[which(seasonCorMat[, 4] >= 0.63),4] * pointFactor,
                 color = 'red',
                 alpha = 1) +
      geom_point(data = as.data.frame(seasonCorMat[which(seasonCorMat[, 4] <= 0.01),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = seasonCorMat[which(seasonCorMat[, 4] <= 0.01),4] * pointFactor,
                 color = 'blue',
                 alpha = 1) +
      geom_point(data = as.data.frame(seasonCorMat[which((seasonCorMat[, 4] < 0.63) &
                                                           (seasonCorMat[, 4] > 0.01)),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = seasonCorMat[which((seasonCorMat[, 4] < 0.63) &
                                             (seasonCorMat[, 4] > 0.01)),4] * pointFactor,
                 shape = 21,
                 color = 'black',
                 alpha = 0.01) +
      scale_size(name = "Pearson correlation",
                 range = c(0.2,0.7) * pointFactor,
                 breaks = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7) * pointFactor,
                 labels = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7)) +
      labs(title="Season weighting factors") +
      theme_rgbw()
  }
}

#d18O
{
  #Compare the scaled UACs with d18O
  {
    #Prepare a matrix for correlation statistics
    seasonCorMat <- matrix(data = NA,
                           nrow = nrow(scalingFactorAll[[2]]),
                           ncol = ncol(scalingFactorAll[[2]]) + 1,
                           dimnames = list(c(),
                                           c(colnames(scalingFactorAll[[2]]), 
                                             'd18O_Cor')))
    
    #Prepare d18O data for the time sequence analysed
    seasond18OVec <- approx(x = d18OBW[, 1],
                           y = d18OBW[, 2],
                           xout = seasonUACSyn[, 1])[[2]]
    
    #Fill the matrix
    seasonCorMat[,1:3] <- as.matrix(scalingFactorAll[[2]])
    loopI <- 1
    while (loopI <= nrow(seasonCorMat)) {
      
      seasonCorMat[loopI, 4] <- cor(seasonUACSyn[, loopI + 1], seasond18OVec,
                                    method = 'pearson',
                                    use = 'pairwise.complete.obs')
      
      loopI <- loopI + 1
    }
    
    #Add month information on correlation results
    seasond18OVecInfo <- cbind(scalingFactorAll[[1]][-1:-2,], seasonCorMat)
  }
  
  #Plot triangle diagram
  {
    pointFactor <- 10
    #Season weighted UACs
    ggtern() +
      geom_point(data = as.data.frame(seasonCorMat[which(seasonCorMat[, 4] >= 0.769348),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = seasonCorMat[which(seasonCorMat[, 4] >= 0.769348),4] * pointFactor,
                 color = 'red',
                 alpha = 1) +
      geom_point(data = as.data.frame(seasonCorMat[which(seasonCorMat[, 4] <= 0.01),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = seasonCorMat[which(seasonCorMat[, 4] <= 0.01),4] * pointFactor,
                 color = 'blue',
                 alpha = 1) +
      geom_point(data = as.data.frame(seasonCorMat[which((seasonCorMat[, 4] < 0.769348) &
                                                           (seasonCorMat[, 4] > 0.01)),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = seasonCorMat[which((seasonCorMat[, 4] < 0.769348) &
                                             (seasonCorMat[, 4] > 0.01)),4] * pointFactor,
                 shape = 21,
                 color = 'black',
                 alpha = 0.01) +
      scale_size(name = "Pearson correlation",
                 range = c(0.2,0.7) * pointFactor,
                 breaks = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7) * pointFactor,
                 labels = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7)) +
      labs(title="Season weighting factors") +
      theme_rgbw()
  }
}

#VSSI
{
  #Compare the scaled UACs with vssi
  {
    #Prepare a matrix for correlation statistics
    seasonCorMat <- matrix(data = NA,
                           nrow = nrow(scalingFactorAll[[2]]),
                           ncol = ncol(scalingFactorAll[[2]]) + 1,
                           dimnames = list(c(),
                                           c(colnames(scalingFactorAll[[2]]), 
                                             'vssi_Cor')))
    
    #Prepare vssi data for the time sequence analysed
    seasonvssiVec <- approx(x = vssiBW[, 1],
                            y = vssiBW[, 2],
                            xout = seasonUACSyn[, 1])[[2]]
    
    #Fill the matrix
    seasonCorMat[,1:3] <- as.matrix(scalingFactorAll[[2]])
    loopI <- 1
    while (loopI <= nrow(seasonCorMat)) {
      
      seasonCorMat[loopI, 4] <- cor(seasonUACSyn[, loopI + 1], seasonvssiVec,
                                    method = 'pearson',
                                    use = 'pairwise.complete.obs')
      
      loopI <- loopI + 1
    }
    
    #Add month information on correlation results
    seasonvssiVecInfo <- cbind(scalingFactorAll[[1]][-1:-2,], seasonCorMat)
  }
  
  #Plot triangle diagram
  {
    pointFactor <- 10
    #Season weighted UACs
    ggtern() +
      geom_point(data = as.data.frame(seasonCorMat[which(seasonCorMat[, 4] <= -0.3251),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = -seasonCorMat[which(seasonCorMat[, 4] <= -0.3251),4] * pointFactor,
                 color = 'red',
                 alpha = 1) +
      # geom_point(data = as.data.frame(seasonCorMat[which(seasonCorMat[, 4] <= 0.01),]),
      #            aes(x = Sphagnum,y = Alnus, z = Calluna),
      #            size = seasonCorMat[which(seasonCorMat[, 4] <= 0.01),4] * pointFactor,
      #            color = 'blue',
      #            alpha = 1) +
      geom_point(data = as.data.frame(seasonCorMat[which((seasonCorMat[, 4] > -0.3251)),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = -seasonCorMat[which((seasonCorMat[, 4] > -0.3251)),4] * pointFactor,
                 shape = 21,
                 color = 'black',
                 alpha = 0.01) +
      scale_size(name = "Pearson correlation",
                 range = c(0.0,0.4) * pointFactor,
                 breaks = c(0.0, 0.1, 0.2, 0.3, 0.5) * pointFactor,
                 labels = -c(0.0, 0.1, 0.2, 0.3, 0.5)) +
      labs(title="Season weighting factors") +
      theme_rgbw()
  }
}

#WMI
{
  #Compare the scaled UACs with WMI
  {
    #Prepare a matrix for correlation statistics
    seasonCorMat <- matrix(data = NA,
                           nrow = nrow(scalingFactorAll[[2]]),
                           ncol = ncol(scalingFactorAll[[2]]) + 1,
                           dimnames = list(c(),
                                           c(colnames(scalingFactorAll[[2]]), 
                                             'WMI_Cor')))
    
    #Prepare WMI data for the time sequence analysed
    seasonWMIVec <- approx(x = WMIBW[, 1],
                            y = WMIBW[, 2],
                            xout = seasonUACSyn[, 1])[[2]]
    
    #Fill the matrix
    seasonCorMat[,1:3] <- as.matrix(scalingFactorAll[[2]])
    loopI <- 1
    while (loopI <= nrow(seasonCorMat)) {
      
      seasonCorMat[loopI, 4] <- cor(seasonUACSyn[, loopI + 1], seasonWMIVec,
                                    method = 'pearson',
                                    use = 'pairwise.complete.obs')
      
      loopI <- loopI + 1
    }
    
    #Add month information on correlation results
    seasonWMIVecInfo <- cbind(scalingFactorAll[[1]][-1:-2,], seasonCorMat)
  }
  
  #Plot triangle diagram
  {
    pointFactor <- 10
    #Season weighted UACs
    ggtern() +
      geom_point(data = as.data.frame(seasonCorMat[which(seasonCorMat[, 4] >= 0.6873),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = seasonCorMat[which(seasonCorMat[, 4] >= 0.6873),4] * pointFactor,
                 color = 'red',
                 alpha = 1) +
      geom_point(data = as.data.frame(seasonCorMat[which(seasonCorMat[, 4] <= 0.01),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = seasonCorMat[which(seasonCorMat[, 4] <= 0.01),4] * pointFactor,
                 color = 'blue',
                 alpha = 1) +
      geom_point(data = as.data.frame(seasonCorMat[which((seasonCorMat[, 4] < 0.6873) &
                                                           (seasonCorMat[, 4] > 0.01)),]),
                 aes(x = Sphagnum,y = Alnus, z = Calluna),
                 size = seasonCorMat[which((seasonCorMat[, 4] < 0.6873) &
                                             (seasonCorMat[, 4] > 0.01)),4] * pointFactor,
                 shape = 21,
                 color = 'black',
                 alpha = 0.01) +
      scale_size(name = "Pearson correlation",
                 range = c(0.2,0.7) * pointFactor,
                 breaks = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7) * pointFactor,
                 labels = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7)) +
      labs(title="Season weighting factors") +
      theme_rgbw()
  }
}