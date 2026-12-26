options(scipen = 999)

############################################################
## MICE–AFT
## Simulation Version
## Updated to include outcome Y as MICE predictor
## Corrected AFT T = -Z transformation
############################################################

library(mice)
library(survival)
library(truncnorm)
library(tmvtnorm)


############################################################
## 1. MICE-AFT FUNCTION
############################################################

MICE_AFT <- function(dat, BDL, LOD, M = 10, burnin = 10, thin = 20, n.inner = 20, seed = 9999) {
  
  set.seed(seed)
  
  ##########################################################
  ## SETTINGS
  ##########################################################
  
  ## LOD is supplied on original concentration scale.
  ## Simulation exposures Z1-Z8 are already on log scale.
  logLOD <- log(LOD)
  
  Y.names <- grep("^Z[0-9]+$", names(dat), value = TRUE)
  Y.log.names <- paste0(Y.names, ".log")
  
  vars.cont <- "X1"
  vars.bin <- "X2"
  outcome <- "Y"
  
  T.outer <- burnin + thin * M
  BDL <- as.matrix(BDL)
  
  ## OBS = measured exposure values
  ## MCAR = truly missing exposure values that are not BDL
  OBS <- !is.na(dat[, Y.names, drop = FALSE]) & !BDL
  MCAR <- is.na(dat[, Y.names, drop = FALSE]) & !BDL
  
  stopifnot(
    all(dim(BDL) == dim(dat[, Y.names, drop = FALSE])),
    length(LOD) == length(Y.names)
  )
  
  
  ##########################################################
  ## 2. CREATE WORKING LOG-SCALE EXPOSURES
  ##########################################################
  
  dat.init <- dat
  
  for (j in seq_along(Y.names)) {
    y <- Y.names[j]
    ylog <- Y.log.names[j]
    
    dat.init[[ylog]] <- NA
    dat.init[[ylog]][OBS[, j]] <- dat[[y]][OBS[, j]]
  }
  
  
  ##########################################################
  ## 3. INITIALIZATION AT t = 0
  ##########################################################
  
  ## True missing exposure values
  for (j in seq_along(Y.names)) {
    ylog <- Y.log.names[j]
    dat.init[[ylog]][MCAR[, j]] <- mean(dat.init[[ylog]][OBS[, j]], na.rm = TRUE)
  }
  
  ## Below-LOD exposure values
  for (j in seq_along(Y.names)) {
    ylog <- Y.log.names[j]
    dat.init[[ylog]][BDL[, j]] <- runif(sum(BDL[, j]), min = -10, max = logLOD[j])
  }
  
  ## Continuous covariate
  if (any(is.na(dat.init$X1))) {
    dat.init$X1[is.na(dat.init$X1)] <- median(dat.init$X1, na.rm = TRUE)
  }
  
  ## Binary covariate
  if (any(is.na(dat.init$X2))) {
    p.x2 <- mean(dat.init$X2 == 1, na.rm = TRUE)
    dat.init$X2[is.na(dat.init$X2)] <- rbinom(sum(is.na(dat.init$X2)), size = 1, prob = p.x2)
  }
  
  
  ##########################################################
  ## 4. STORAGE OBJECTS
  ##########################################################
  
  dat.cur <- dat.init
  imp.list <- vector("list", M)
  
  trace.mu <- matrix(NA, nrow = M, ncol = length(Y.names))
  colnames(trace.mu) <- Y.names
  
  k <- 1
  
  
  ##########################################################
  ## 5. OUTER LOOP
  ##########################################################
  
  for (t in 1:T.outer) {
    
    cat("Outer iteration:", t, "\n")
    
    
    ########################################################
    ## 5.1 INNER MICE
    ########################################################
    
    for (r in 1:n.inner) {
      
      ## Include outcome Y as predictor, matching the
      ## original Newburgh implementation.
      mice.vars <- c(Y.log.names, vars.cont, vars.bin, outcome)
      dat.imp <- dat.cur[, mice.vars, drop = FALSE]
      
      ## MICE methods
      meth <- make.method(dat.imp)
      meth[Y.log.names] <- "norm"
      meth["X1"] <- "pmm"
      meth["X2"] <- "logreg"
      
      ## Outcome is predictor only; Y itself is not imputed.
      meth["Y"] <- ""
      
      ## Predictor matrix
      pred <- make.predictorMatrix(dat.imp)
      diag(pred) <- 0
      pred["Y", ] <- 0
      
      ## One MICE iteration
      imp <- mice(
        dat.imp,
        m = 1,
        maxit = 1,
        method = meth,
        predictorMatrix = pred,
        printFlag = FALSE
      )
      
      dat.cur[, mice.vars] <- complete(imp, 1)
    }
    
    
    ########################################################
    ## 5.2 AFT STEP
    ########################################################
    
    n <- nrow(dat.cur)
    p <- length(Y.names)
    
    ind.mat <- 1 - BDL
    mu.mat <- matrix(NA, nrow = n, ncol = p)
    resi.mat <- matrix(NA, nrow = n, ncol = p)
    
    
    ########################################################
    ## FIT AFT MODEL FOR EACH EXPOSURE
    ########################################################
    
    for (j in seq_along(Y.names)) {
      
      ylog <- Y.log.names[j]
      
      ## AFT transformation: T = -Z
      TT <- -dat.cur[[ylog]]
      
      ## For BDL observations, Z < logLOD.
      ## Therefore T = -Z > -logLOD.
      ## exp(-logLOD) is the censoring boundary on AFT time scale.
      time <- exp(TT)
      time[BDL[, j]] <- exp(-logLOD[j])
      
      aft.dat <- data.frame(
        time = time,
        delta = ind.mat[, j],
        X1 = dat.cur$X1,
        X2 = dat.cur$X2
      )
      
      fit <- tryCatch(
        survreg(
          Surv(time, delta) ~ X1 + X2,
          data = aft.dat,
          dist = "lognormal"
        ),
        error = function(e) NULL
      )
      
      if (is.null(fit)) {
        mu.mat[, j] <- mean(TT, na.rm = TRUE)
        resi.mat[, j] <- TT - mu.mat[, j]
        next
      }
      
      mu.mat[, j] <- as.numeric(predict(fit, newdata = aft.dat, type = "lp"))
      resi.mat[, j] <- TT - mu.mat[, j]
    }
    
    
    ########################################################
    ## RESIDUAL COVARIANCE
    ########################################################
    
    residual_for_cov <- resi.mat
    
    ## Only truly measured exposure values contribute
    ## to covariance estimation.
    residual_for_cov[!OBS] <- NA
    
    Sigma <- cov(residual_for_cov, use = "pairwise.complete.obs")
    
    
    ########################################################
    ## IMPUTE BELOW-LOD VALUES
    ########################################################
    
    for (i in 1:n) {
      
      obs.idx <- which(ind.mat[i, ] == 1)
      bdl.idx <- which(ind.mat[i, ] == 0)
      
      if (length(obs.idx) == 0 || length(bdl.idx) == 0) next
      
      Sigma11 <- Sigma[obs.idx, obs.idx, drop = FALSE]
      Sigma22 <- Sigma[bdl.idx, bdl.idx, drop = FALSE]
      Sigma21 <- Sigma[bdl.idx, obs.idx, drop = FALSE]
      Sigma12 <- Sigma[obs.idx, bdl.idx, drop = FALSE]
      
      Sigma11.inv <- tryCatch(solve(Sigma11), error = function(e) NULL)
      
      if (is.null(Sigma11.inv)) next
      
      mu.cond <- Sigma21 %*% Sigma11.inv %*% resi.mat[i, obs.idx]
      
      Sigma.cond <- Sigma22 -
        Sigma21 %*% Sigma11.inv %*%
        Sigma12
      
      ## Since T = -Z and BDL means Z < logLOD:
      ## T > -logLOD.
      ## Therefore residual T - mu is left-truncated at:
      ## -logLOD - mu.
      lower <- -logLOD[bdl.idx] - mu.mat[i, bdl.idx]
      
      for (kk in seq_along(bdl.idx)) {
        
        Sigma.cond[kk, kk] <- max(Sigma.cond[kk, kk], 1e-8)
        
        resi.mat[i, bdl.idx[kk]] <- rtruncnorm(
          n = 1,
          a = lower[kk],
          b = Inf,
          mean = mu.cond[kk],
          sd = sqrt(Sigma.cond[kk, kk])
        )
      }
    }
    
    
    ########################################################
    ## UPDATE EXPOSURE VALUES
    ########################################################
    
    ## mu + residual reconstructs T.
    ## Because T = -Z, convert back to simulation Z scale.
    for (j in seq_along(Y.names)) {
      dat.cur[[Y.log.names[j]]] <- -(mu.mat[, j] + resi.mat[, j])
    }
    
    
    ########################################################
    ## SAVE POST-BURN-IN IMPUTATIONS
    ########################################################
    
    if (t > burnin && ((t - burnin) %% thin == 0)) {
      
      dat.save <- dat.cur
      
      for (j in seq_along(Y.names)) {
        dat.save[[Y.names[j]]] <- dat.save[[Y.log.names[j]]]
        trace.mu[k, j] <- mean(dat.cur[[Y.log.names[j]]], na.rm = TRUE)
      }
      
      cat("Saving imputation", k, "at outer iteration", t, "\n")
      
      imp.list[[k]] <- dat.save
      k <- k + 1
    }
  }
  
  
  ##########################################################
  ## 6. RETURN
  ##########################################################
  
  cat("Final k =", k, "\n")
  
  return(
    list(
      imp.list = imp.list,
      trace.mu = trace.mu
    )
  )
}


############################################################
## 7. RUN FUNCTION WITH CHECKPOINTING
############################################################

run_MICE_AFT <- function(scenario, outfile, checkpoint_every = 10) {
  
  checkpoint <- sub("\\.rds$", "_checkpoint.rds", outfile)
  
  
  ##########################################################
  ## RESUME FROM CHECKPOINT IF PRESENT
  ##########################################################
  
  if (file.exists(checkpoint)) {
    
    cat("Checkpoint found:", checkpoint, "\n")
    
    chk <- readRDS(checkpoint)
    out <- chk$out
    start <- chk$last_completed + 1
    
    cat("Resuming from dataset", start, "\n")
    
  } else {
    
    out <- vector("list", length(scenario))
    start <- 1
  }
  
  
  ##########################################################
  ## RUN DATASETS
  ##########################################################
  
  if (start <= length(scenario)) {
    
    for (i in start:length(scenario)) {
      
      cat("\nDataset", i, "of", length(scenario), "\n")
      
      out[[i]] <- tryCatch(
        
        MICE_AFT(
          dat = scenario[[i]]$data,
          BDL = scenario[[i]]$BDL,
          LOD = scenario[[i]]$LOD,
          seed = 9999 + i
        ),
        
        error = function(e) {
          
          cat("\n******** ERROR ********\n")
          cat("Dataset:", i, "\n")
          cat("Message:", conditionMessage(e), "\n")
          cat("************************\n\n")
          
          NULL
        }
      )
      
      
      ######################################################
      ## CHECKPOINT EVERY 10 DATASETS
      ######################################################
      
      if (i %% checkpoint_every == 0) {
        
        saveRDS(
          list(
            out = out,
            last_completed = i
          ),
          checkpoint
        )
        
        cat("Checkpoint saved at dataset", i, "\n")
      }
    }
  }
  
  
  ##########################################################
  ## FINAL SAVE
  ##########################################################
  
  saveRDS(out, outfile)
  
  if (file.exists(checkpoint)) {
    file.remove(checkpoint)
  }
  
  cat("Finished:", outfile, "\n")
  
  return(out)
}


############################################################
## 8. RUN ALL SIX SCENARIOS
############################################################

MICEAFT_1A <- run_MICE_AFT(scenario1A_1000, "MICEAFT_1A.rds")
MICEAFT_1B <- run_MICE_AFT(scenario1B_1000, "MICEAFT_1B.rds")
MICEAFT_1C <- run_MICE_AFT(scenario1C_1000, "MICEAFT_1C.rds")

MICEAFT_2A <- run_MICE_AFT(scenario2A_1000, "MICEAFT_2A.rds")
MICEAFT_2B <- run_MICE_AFT(scenario2B_1000, "MICEAFT_2B.rds")
MICEAFT_2C <- run_MICE_AFT(scenario2C_1000, "MICEAFT_2C.rds")