###R packages for use
rpackage.list <- c("corrplot","ggplot2","kableExtra","nlme","MASS","Matrix","mgcv",
                   "qgam","quantreg","splines2","tableone","dplyr","gWQS","gglasso",
                   "qgcomp","bkmr","glmnet","caret","mice","bootImpute","tmvtnorm","tidyverse",
                   "devtools","janitor","Hmisc","Matrix","mvtnorm","magic","truncnorm","ranger",
                   "tmvtnorm","haven","boot","rsample","miWQS","bkmr","bkmrhat","coda","rstan",
                   "condMVNorm", "glm2", "invgamma", "matrixNormal", "MCMCpack", "tmvmixnorm",
                   "survival", "miceadds", "glmnet", "carnet")

lapply(rpackage.list, require, character.only = TRUE)

#######################Create storage lists######################
if (!dir.exists("simulation_results")) {
  dir.create("simulation_results")
  message("Created 'simulation_results' directory.")
}

dir.create("simulation_outputs", showWarnings = FALSE)

for (i in 1:1000) {
  if ((i - 1) %% 50 == 0) {
    gold.list     <- vector("list", 50)
    loggold.list  <- vector("list", 50)
    sqrt2.list    <- vector("list", 50)
    aft.list      <- vector("list", 50)
    truncMI.list  <- vector("list", 50)
  }

  success <- FALSE
  max.attempts <- 5
  attempts <- 0
  
  repeat {
    attempts <- attempts + 1
    this.seed <-  99999 + (i - 1) * max.attempts + attempts
    set.seed(this.seed)
    cat("Generating dataset:", i, "Attempt:", attempts, "Seed:", this.seed, "\n")
    
    result <- tryCatch({
  
########################Simulation process########################
#start.time <- Sys.time()
#set.seed(99999+40)
###True & simulation setting
#x <- covariates for age/gender/smoking/BMI
#z <- covariates for seven PFAS
#y <- outcome for cancer
s <- 161 #sample size
p <- 7 #number of exposures
q <- 4 #number of control variables
lod.cut <- 0.5 #LOD value
log.lod.cut <- log(lod.cut)
lod.imput <- lod.cut/sqrt(2)
log.lod.imput <- log(lod.imput)
lod.p.bmi <- 0.04 #Percentage of BMI missingness
lod.p.pfna <- 0.3 #Percentage of PFAS missingness due to LOD in true data
lod.p.pfoa <- 0.01
lod.p.pfdea <- 0.91 
lod.p.mepfosa <- 0.92
lod.p.pfua <- 0.91

#True beta: Based on betas from logistic regression 
#Order: Intercept/Age/Smoking/Gender/BMI/PFOS/PFHxS/PFNA/PFOA/PFDeA/MePFOSA/PFUA
true.beta <- c(0.096, -0.044, 1.204, 1.062, 0.258, -0.378, -0.381, 1.524, -1.585, 0.508, -13.369, 0.561)

#Correlation between exposures within a group
corr1 <- 0.80 #group1: PFOS/PFHxS
corr2 <- 0.75 #group2: PFNA/PFOA
corr3 <- 0.15 #group3: PFDeA/MePFOSA/PFUA
sig.lr <- 0.119 #variance of residuals

#True alpha: 7 columns for PFAS; 5 rows for intercept and 4 covariates x for control variables
true.alpha <- matrix(c(-3.135, -2.919, -1.569, -1.259,  1.297, -1.149,  0.956,
                        0.020,  0.021,  0.013,  0.013,  0.002,  0.000,  0.001,
                        0.001,  0.005, -0.007, -0.008, -0.001, -0.001, -0.006,
                       -0.187, -0.263, -0.035, -0.110,  0.003, -0.041,  0.009,
                        0.031,  0.052,  0.068,  0.023, -0.013,  0.133,  0.011), ncol=7, byrow=T)

##

###Data Generation
#Covariates X & error terms generation
mat1 <- matrix(corr1, ncol=2, nrow=2)
mat2 <- matrix(corr2, ncol=2, nrow=2)
mat3 <- matrix(corr3, ncol=3, nrow=3)
diag(mat1) <- diag(mat2) <- diag(mat3) <- 1
mat.t <- adiag(mat1, mat2, mat3);mat.t
ee1 <- rmvnorm(s, sigma=sig.lr*mat1)
ee2 <- rmvnorm(s, sigma=sig.lr*mat2)
ee3 <- rmvnorm(s, sigma=sig.lr*mat3)
ee.t <- cbind(ee1, ee2, ee3) #error 

#Generate covariates x: control variables
#x1 <- rnorm(s, mean=45.29, sd=10.32) #age
#x2 <- rbinom(s, 1, prob=0.40) #smoking: Smoker=1
#x3 <- rbinom(s, 1, prob=0.40) #gender: Male=1
#x4 <- rnorm(s, mean=20.69, sd=3.29) #BMI
mu <- c(45.29, 20.69) # means for x1, x4
sigma <- c(10.32, 3.29) # sds
cov.x1x4 <- 0.04 * prod(sigma)
Sigma <- matrix(c(sigma[1]^2, cov.x1x4,
                  cov.x1x4, sigma[2]^2), ncol=2)
cont <- MASS::mvrnorm(s, mu=mu, Sigma=Sigma)
x1 <- cont[,1]
x4 <- cont[,2]

logit.x2 <- -5 + 0.12*x1 + 0.03*x4
p.x2 <- 1/(1+exp(-logit.x2))
x2 <- rbinom(s, 1, p.x2)

logit.x3 <- 0.2 - 0.01*x1 - 0.08*x4 - 0.5*x2
p.x3 <- 1/(1+exp(-logit.x3))
x3 <- rbinom(s, 1, p.x3)

x.t <- cbind(rep(1,s), x1, x2, x3, x4) #covariates X including intercept
cor(x.t)

#Generate covariates Z: PFAS exposures
gen.t <- x.t %*% true.alpha + ee.t
true.z <- exp(-gen.t)
cor(true.z)

#Generate outcome Y: Cancer
gen.xb <- cbind(x.t, true.z) %*% as.matrix(true.beta)
gen.p <- 1/(1+exp(-gen.xb))
gen.y <- rbinom(s, size=1, prob=gen.p) #cancer:1

##

#Indicator for BMI 4% missing
ind.x <- matrix(1, ncol=q, nrow=s)
ind.x[,4] <-rbinom(s, 1, prob=0.96)

gen.x <- cbind(x1, x2, x3, x4)
gen.x[,1] <- ifelse(ind.x[,1]==0, NA, gen.x[,1])
gen.x[,2] <- ifelse(ind.x[,2]==0, NA, gen.x[,2])
gen.x[,3] <- ifelse(ind.x[,3]==0, NA, gen.x[,3])
gen.x[,4] <- ifelse(ind.x[,4]==0, NA, gen.x[,4])

#Mark NA for values < LOD
gen.z <- log(true.z)
gen.z[,1] <- ifelse(gen.z[,1]<=log.lod.cut, NA, gen.z[,1])
gen.z[,2] <- ifelse(gen.z[,2]<=log.lod.cut, NA, gen.z[,2])
gen.z[,3] <- ifelse(gen.z[,3]<=log.lod.cut, NA, gen.z[,3])
gen.z[,4] <- ifelse(gen.z[,4]<=log.lod.cut, NA, gen.z[,4])
gen.z[,5] <- ifelse(gen.z[,5]<=log.lod.cut, NA, gen.z[,5])
gen.z[,6] <- ifelse(gen.z[,6]<=log.lod.cut, NA, gen.z[,6])
gen.z[,7] <- ifelse(gen.z[,7]<=log.lod.cut, NA, gen.z[,7])

##

##generate datasets: gold.data and gen.data
#Original simulation data with no missingness and log-transformed: gold.data
#Log-tranformed Data for imputation: gen.data

#Original data
gold.data <- data.frame(y=gen.y, x=x.t[,-1], z=true.z)
colnames(gold.data) <- c("y",
                         "x1","x2","x3","x4",
                         "z1","z2","z3","z4","z5","z6","z7")

#Apply log-transformed on all z1-z7
log.gold.data <- gold.data; 
log.gold.data[, paste0("z", 1:7)] <- log(log.gold.data[, paste0("z", 1:7)])

#Generated data with NA as missingness
gen.data <- data.frame(y=gen.y, x=gen.x, z=gen.z)
colnames(gen.data) <- c("y",
                        "x1","x2","x3","x4",
                        "z1","z2","z3","z4","z5","z6","z7")
covariate.names <- c("x1","x2","x3","x4","z1","z2","z3","z4","z5","z6","z7")


##
###################BMI imputation before LOD value######################
genx.data <- data.frame(y=gen.y, x=gen.x)
colnames(genx.data) <- c("y",
                        "x1","x2","x3","x4")
covariatex.names <- c("x1","x2","x3","x4")

imputx.data <- genx.data
temp.imputx.data <- as.matrix(imputx.data[,c(covariatex.names,"y")])
imputx.data <- mice(temp.imputx.data, m=5, maxit=100, method="norm.boot", seed=12345, printFlag = FALSE)
longx.data <- complete(imputx.data, "long", inc = TRUE) # get all imputations in long format
x4.avg <- aggregate(x4 ~ .id, data = longx.data, FUN = mean) # compute the mean of x4 across imputations
imputgenx.data <- genx.data # extract original values for all variables
imputgenx.data$x4 <- x4.avg$x4 # replace x4 with its averaged values

##
#Dataset with imputed BMI (x4): imputgenx.data
##

####################Single imputation using sqrt2######################
#Fill in data with log(lod.cut/sqrt2) value
gen.sqrt2 <- log(true.z)
gen.sqrt2[,1] <- ifelse(gen.sqrt2[,1]<=log.lod.cut, log.lod.imput, gen.z[,1])
gen.sqrt2[,2] <- ifelse(gen.sqrt2[,2]<=log.lod.cut, log.lod.imput, gen.z[,2])
gen.sqrt2[,3] <- ifelse(gen.sqrt2[,3]<=log.lod.cut, log.lod.imput, gen.z[,3])
gen.sqrt2[,4] <- ifelse(gen.sqrt2[,4]<=log.lod.cut, log.lod.imput, gen.z[,4])
gen.sqrt2[,5] <- ifelse(gen.sqrt2[,5]<=log.lod.cut, log.lod.imput, gen.z[,5])
gen.sqrt2[,6] <- ifelse(gen.sqrt2[,6]<=log.lod.cut, log.lod.imput, gen.z[,6])
gen.sqrt2[,7] <- ifelse(gen.sqrt2[,7]<=log.lod.cut, log.lod.imput, gen.z[,7])

#Generated dataset for single imputation
gensqrt2.data <- data.frame(imputgenx.data, z=gen.sqrt2)
colnames(gensqrt2.data) <- c("y",
                           "x1","x2","x3","x4",
                           "z1","z2","z3","z4","z5","z6","z7")
##

########################Truncated MI imputation process start########################
gen.imput.data <-data.frame(imputgenx.data, z=gen.z)
colnames(gen.imput.data) <- c("y",
                        "x1","x2","x3","x4",
                        "z1","z2","z3","z4","z5","z6","z7")

#Stage 1: impute z3-z5
imput.data <- gen.imput.data
temp.imput.data <- as.matrix(imput.data[,c(covariate.names,"y")])
meth1 <- make.method(temp.imput.data)
meth1[] <- ""
meth1[c("z3", "z4", "z5")] <- "pmm"      
meth1[c("z6", "z7")] <- "" 
pred1 <- quickpred(temp.imput.data, mincor = 0.05, include = c("x1", "x2", "x3", "x4", "y"))
pred1["y", ] <- 0
pred1[ , "y"] <- 1
imput.partial <- mice(temp.imput.data, m=20, maxit=100, predictorMatrix = pred1, Method = meth1, seed=12345, printFlag = FALSE)
#plot(imput.data)

#Stage 2: impute z6-z7
completed.list <- lapply(1:20, function(j) {
  temp.data <- complete(imput.partial, j)
  meth2 <- make.method(temp.data)
  meth2[] <- ""
  meth2[c("z6", "z7")] <- "cart"
  pred2 <- quickpred(temp.data, mincor = 0.05)
  imput.z.only <- mice(temp.data, method = meth2, predictorMatrix = pred2,
                       m = 20, maxit = 100, seed = 12345 + j)
  z6z7.imputed <- complete(imput.z.only, 1)[, c("z6", "z7")]
  temp.data$z6 <- z6z7.imputed$z6
  temp.data$z7 <- z6z7.imputed$z7
  return(temp.data)
})

#Stage 3: regenerate complete list
imput.data <- datlist2mids(completed.list)

##

###Indicator for imputation value
#0 if missing, 1 if observed
ind.z <- matrix(1, ncol=5, nrow=161)
ind.z[,1] <- ifelse(is.na(gen.imput.data[,8]), 0, 1) #PFDeA
ind.z[,2] <- ifelse(is.na(gen.imput.data[,9]), 0, 1) #PFNA
ind.z[,3] <- ifelse(is.na(gen.imput.data[,10]), 0, 1) #PFOA
ind.z[,4] <- ifelse(is.na(gen.imput.data[,11]), 0, 1) #Me_PFOSA_AcOH
ind.z[,5] <- ifelse(is.na(gen.imput.data[,12]), 0, 1) #PFUA
colnames(ind.z) <- c("ind1","ind2","ind3","ind4","ind5")

##

###truncated MI
ind.data <- ind.z
imput.trunc.data <- list()
loop.num <- c(7, 8, 9, 10, 11)  # Variables z3 to z7

for (kk in 1:20) {
  imput.trunc.data[[kk]] <- complete(imput.data, kk)
  imput.trunc.data[[kk]] <- cbind(imput.trunc.data[[kk]], ind.data)
  
  for (bb in 1:100) {
    for (k in loop.num) {
      mis.rows <- imput.trunc.data[[kk]][, k + 6] == 0
      if (any(mis.rows)) {
        df.k <- imput.trunc.data[[kk]]
        
        formula.k <- imput.data$formulas[[k]]
        cat("kk =", kk, ", bb =", bb, ", k =", k, "\n")
        print(paste("Original formula:", deparse(formula.k)))
        
        is_formula_valid <- tryCatch({
          model.frame(formula.k, data = df.k)
          TRUE
        }, error = function(e) FALSE)
        
        if (!is_formula_valid) {
          var.name <- paste0("z", k - 6)
          fallback.vars <- setdiff(c("x1", "x2", "x3", "x4", "z1", "z2", "z3", "z4", "z5", "y"), var.name)
          formula.k <- as.formula(paste(var.name, "~", paste(fallback.vars, collapse = " + ")))
          message("using fallback formula for ", var.name, ": ", deparse(formula.k))
        }
        
        complete.rows <- complete.cases(model.frame(formula.k, data = df.k))
        if (any(complete.rows)) {
          fit.temp <- lm(formula.k, data = df.k)
          predicted_vals <- fit.temp$fitted.values[mis.rows]
          
          if (any(is.na(predicted_vals))) {
            warning(paste("Skipped rtruncnorm due to NA in predicted values for z", k - 6, " at kk =", kk, " bb =", bb))
          } else if (is.null(log.lod.cut) || is.na(log.lod.cut)) {
            warning(paste("Skipped rtruncnorm due to invalid log.lod.cut at kk =", kk, " bb =", bb))
          } else {
            imput.trunc.data[[kk]][, k][mis.rows] <- rtruncnorm(
              sum(mis.rows),
              a = -Inf,
              b = log.lod.cut,
              mean = predicted_vals,
              sd = sd(fit.temp$residuals)
            )
          }
        } else {
          warning(paste("No complete rows for regression on variable z", k - 1))
        }
      }  # <-- This closes if (any(mis.rows))
    }  # end k
    cat(paste0(bb, "th iteration at ", kk, "\n"))
  }  # end bb
}
cat("Truncated MI finished")

########################AFT imputation process start########################
#Indicator for imputation value
#0 if missing, 1 if observed
ind.aft <- matrix(1, ncol=p, nrow=s)
ind.aft[,1] <- ifelse(is.na(gen.z[,1]), 0, 1) #PFOS
ind.aft[,2] <- ifelse(is.na(gen.z[,2]), 0, 1) #PFHxS
ind.aft[,3] <- ifelse(is.na(gen.z[,3]), 0, 1) #PFDeA
ind.aft[,4] <- ifelse(is.na(gen.z[,4]), 0, 1) #PFNA
ind.aft[,5] <- ifelse(is.na(gen.z[,5]), 0, 1) #PFOA
ind.aft[,6] <- ifelse(is.na(gen.z[,6]), 0, 1) #Me_PFOSA_AcOH
ind.aft[,7] <- ifelse(is.na(gen.z[,7]), 0, 1) #PFUA
colnames(ind.aft) <- c("ind1","ind2","ind3","ind4","ind5","ind6","ind7")

#Fill in data with LOD value by truncated normal
set.seed(12345)
gen.aft <- log(true.z)
lod.scale <-0.2
for (jj in 1:7) {
  below.lod <- which(gen.aft[, jj] <= log.lod.cut)
  n.mis <- length(below.lod)
  if (n.mis > 0) {
    sd.j <- lod.scale * abs(log.lod.cut)
    imputed.vals <- rtruncnorm(n = n.mis,
                               a = -Inf,
                               b = log.lod.cut,
                               mean = log.lod.cut,
                               sd = sd.j)
    gen.aft[below.lod, jj] <- imputed.vals
  }
}

#Generated dataset for AFT imputation
genaft.data <- data.frame(imputgenx.data, z=gen.aft, ind=ind.aft)
colnames(genaft.data) <- c("y",
                        "x1","x2","x3","x4",
                        "z1","z2","z3","z4","z5","z6","z7",
                        "ind1","ind2","ind3","ind4","ind5","ind6","ind7")
covariate.names <- c("x1","x2","x3","x4","z1","z2","z3","z4","z5","z6","z7")

#AFT without outcome
aft.data <- genaft.data
aft.data[,covariate.names[c(7:11)]] <-  exp(aft.data[,covariate.names[c(7:11)]])
lod.var.names <- c("z3","z4","z5","z6","z7")
lod.n <- 5
lod.values <- lod.cut

#AFT model fit
n <- s
aft.coef.mat <- matrix(NA, ncol=7, nrow=lod.n)
aft.resi.mat <- matrix(NA, ncol=lod.n, nrow=n)
aft.mean.mat <- matrix(NA, ncol=lod.n, nrow=n)
lod.var.num <- c(3, 4, 5, 6, 7)

for (k in lod.var.num) {
  z.var <- paste0("z", k)
  ind.var <- paste0("ind", k)
  observed.vals <- aft.data[[z.var]][aft.data[[ind.var]] == 1]
  
  if (length(unique(observed.vals)) <= 1 || sd(observed.vals, na.rm = TRUE) < 1e-4) {
    warning(paste0("Skipping survreg for ", z.var, " due to low variability."))
    next
  }
  TT <- -log(aft.data[[z.var]])
  delta <- aft.data[[ind.var]]
  tryCatch({
    aft.reg <- survreg(Surv(exp(TT), delta) ~ x1 + x2 + x3 + x4+ z1+ z2, dist = "lognormal", data = aft.data)
    idx <- which(k == lod.var.num)
    aft.coef.mat[idx, ] <- aft.reg$coefficients
    X.mat <- as.matrix(cbind(1, aft.data[, c("x1", "x2", "x3", "x4", "z1", "z2")]))
    aft.mean.mat[, idx] <- X.mat %*% matrix(aft.reg$coefficients)
    aft.resi.mat[, idx] <- TT - aft.mean.mat[, idx]
  }, error = function(e) {
    warning(paste0("AFT model failed for ", z.var, ": ", e$message))
  })
}

#estimated covariance matrix of residuals: pairwise.complete.obs setting
aft.resi.mat2 <- aft.resi.mat
observed.ind <- aft.data[, paste0("ind", 3:7)]
aft.resi.mat3 <- ifelse(observed.ind == 1, aft.resi.mat, NA)
sigma <- cov(aft.resi.mat2, use = "pairwise.complete.obs")

#imputation
imputed.res.mat <- aft.resi.mat3
delta.mat <- aft.data[,c("ind3","ind4","ind5","ind6","ind7")]
for (k in 1:n) {
  ind.delta <- delta.mat[k, ]
  ind.res <- aft.resi.mat[k, ]
  obs.d <- which(ind.delta == 1)
  mis.d <- which(ind.delta == 0)
  if (length(mis.d) == 0) next
  tryCatch({
    if (length(obs.d) == 0) {
      # All are missing
      mu.cond <- rep(0, lod.n)
      cov.cond <- sigma
    } else {
      # Partial missing
      mu.cond <- sigma[mis.d, obs.d] %*% solve(sigma[obs.d, obs.d]) %*% ind.res[obs.d]
      cov.cond <- sigma[mis.d, mis.d] - sigma[mis.d, obs.d] %*% solve(sigma[obs.d, obs.d]) %*% sigma[obs.d, mis.d]
    }
    # Ensure no NA in lower bound, use -Inf if needed
    lower.bound <- ind.res[mis.d]
    lower.bound[is.na(lower.bound)] <- -Inf
    tmu.cond <- mtmvnorm(mean = c(mu.cond), sigma = cov.cond, lower = lower.bound)$tmean
    # Fallback: if mtmvnorm returns NA, use original residual
    tmu.cond[is.na(tmu.cond)] <- ind.res[mis.d][is.na(tmu.cond)]
    imputed.res.mat[k, mis.d] <- tmu.cond
  }, error = function(e) {
    warning(paste0("Imputation failed at row ", k, ": ", e$message))
    # Optional fallback: use original residual
    imputed.res.mat[k, mis.d] <- ind.res[mis.d]
  })
}
imputed.Z <- exp(-(aft.mean.mat + imputed.res.mat))
aft.data[,lod.var.names] <- imputed.Z
aft.data[,covariate.names[c(7:11)]] <- log(aft.data[,covariate.names[c(7:11)]])
print("AFT finished")

if (anyNA(aft.data[, lod.var.names])) {
  stop("NA detected in imputed AFT results.")
}

#exp.aft.data <- aft.data
#exp.aft.data[, paste0("z", 1:7)] <- exp(aft.data[, paste0("z", 1:7)])

#end.time <- Sys.time()
#time.taken <- end.time - start.time
#time.taken

##
#Final datasets
# gold.data/log.gold.data: full data
# gensqrt2.data: single imputation data
# imput.trunc.data: Truncated MI data
# aft.data: AFT data

#################Store outputs###################

success <- TRUE

# Return all necessary outputs for storage
list(
  gold = gold.data,
  loggold = log.gold.data,
  sqrt2 = gensqrt2.data,
  aft = aft.data,
  truncMI = imput.trunc.data
)
    }, error = function(e) {
      message("Error in iteration ", i, " attempt ", attempts, ": ", e$message)
      return(NULL)
    })
    if (success || attempts >= max.attempts) break
  }
  
  if (!success) {
    warning("Simulation ", i, " failed after ", max.attempts, " attempts.")
    next  # skip saving this iteration
  }
  
idx <- ((i - 1) %% 50) + 1
gold.list[[idx]]     <- gold.data
loggold.list[[idx]]  <- log.gold.data
sqrt2.list[[idx]]    <- gensqrt2.data
aft.list[[idx]]      <- aft.data
truncMI.list[[idx]]  <- imput.trunc.data

if (i %% 50 == 0 || i == 1000) {
  batch_id <- ceiling(i / 50)
  saveRDS(gold.list,     paste0("simulation_results/gold_batch_", batch_id, ".rds"))
  saveRDS(loggold.list,  paste0("simulation_results/loggold_batch_", batch_id, ".rds"))
  saveRDS(sqrt2.list,    paste0("simulation_results/sqrt2_batch_", batch_id, ".rds"))
  saveRDS(aft.list,      paste0("simulation_results/aft_batch_", batch_id, ".rds"))
  saveRDS(truncMI.list,  paste0("simulation_results/truncMI_batch_", batch_id, ".rds"))
  message("Saved batch ", batch_id, " at iteration ", i)
  }
}

################Combine output###############################
loggold.all <- list()
sqrt2.all <- list()
aft.all <- list()
truncMI.all <- list()

for (i in 1:20) {
  loggold.all <- c(loggold.all, readRDS(paste0("simulation_results/loggold_batch_", i, ".rds")))
  sqrt2.all   <- c(sqrt2.all,   readRDS(paste0("simulation_results/sqrt2_batch_", i, ".rds")))
  aft.all     <- c(aft.all,     readRDS(paste0("simulation_results/aft_batch_", i, ".rds")))
  truncMI.all <- c(truncMI.all, readRDS(paste0("simulation_results/truncMI_batch_", i, ".rds")))
}

saveRDS(loggold.all,  "simulation_outputs/loggold.all.rds")
saveRDS(sqrt2.all,    "simulation_outputs/sqrt2.all.rds")
saveRDS(aft.all,      "simulation_outputs/aft.all.rds")
saveRDS(truncMI.all,  "simulation_outputs/truncMI.all.rds")
########################################################################################
##
##
#####################################Analysis############################################

# Load all datasets
loggold.all <- readRDS("loggold.all.rds")
aft.all     <- readRDS("aft.all.rds")
sqrt2.all   <- readRDS("sqrt2.all.rds")
truncMI.all <- readRDS("truncMI.all.rds")

##############################################################
##
##############################################################
# Elastic net Regression
run_elnet <- function(test.data) {
  x <- as.matrix(test.data[, paste0("x", 1:4)])    # unpenalized covariates
  z <- as.matrix(test.data[, paste0("z", 1:7)])    # penalized exposures
  xz <- cbind(z, x)  # exposures first
  y <- as.factor(test.data$y)  # binary outcome as factor
  
  penalty <- c(rep(1, 7), rep(0, 4))  # 7 exposures penalized, 4 covariates
  
  cv.lambda <- cv.glmnet(xz, y,
                         family = "binomial",
                         penalty.factor = penalty,
                         type.measure = "deviance",
                         alpha = 0.5)
  
  grid <- expand.grid(alpha = (1:10) * 0.1,
                      lambda = cv.lambda$lambda)
  
  control <- trainControl(method = "cv", number = 5)
  
  suppressMessages({
    elnetFit <- train(x = xz, y = y,
                      method = "glmnet",
                      family = "binomial",
                      penalty.factor = penalty,
                      tuneGrid = grid,
                      trControl = control)
  })
  
  cv.final <- cv.glmnet(xz, y,
                        penalty.factor = penalty,
                        type.measure = "deviance",
                        family = "binomial",
                        alpha = elnetFit$bestTune$alpha)
  
  final.mod <- glmnet(xz, y,
                      family = "binomial",
                      penalty.factor = penalty,
                      alpha = elnetFit$bestTune$alpha,
                      lambda = cv.final$lambda.min)
  
  return(as.matrix(coef(final.mod)))
}

run_elnet_on_list <- function(data.list, is_multiple_imputation = FALSE) {
  if (is_multiple_imputation) {
    N <- length(data.list)  #1000 datasets
    result <- vector("list", N)
    for (i in 1:N) {
      message("Running dataset ", i)
      result[[i]] <- vector("list", length(data.list[[i]]))  #20 imputations per dataset
      for (m in seq_along(data.list[[i]])) {
        result[[i]][[m]] <- tryCatch(run_elnet(data.list[[i]][[m]]), error = function(e) NA)
      }
    }
  } else {
    result <- vector("list", length(data.list))  #1000
    for (i in seq_along(data.list)) {
      message("Running dataset ", i)
      result[[i]] <- tryCatch(run_elnet(data.list[[i]]), error = function(e) NA)
    }
  }
  return(result)
}

# Pre-allocate result lists
loggold.coefs <- run_elnet_on_list(loggold.all)
aft.coefs     <- run_elnet_on_list(aft.all)
sqrt2.coefs   <- run_elnet_on_list(sqrt2.all)
truncMI.coefs <- run_elnet_on_list(truncMI.all, is_multiple_imputation = TRUE)

saveRDS(loggold.coefs, "loggold.elnet.coefs.rds")
saveRDS(aft.coefs,     "aft.elnet.coefs.rds")
saveRDS(sqrt2.coefs,   "sqrt2.elnet.coefs.rds")
saveRDS(truncMI.coefs, "truncMI.elnet.coefs.rds")

########################################################################
##
##
########################################################################
###WQS Regression
##
z.vars <- paste0("z", 1:7)
formula <- as.formula("y ~ wqs + x1 + x2 + x3 + x4")

run_wqs_simple <- function(data.list, name, seed = 1234) {
  results <- vector("list", length(data.list))
  for (i in seq_along(data.list)) {
    cat("Running WQS:", name, "Dataset", i, "\n")
    results[[i]] <- tryCatch({
      gwqs(formula,
           mix_name = z.vars,
           data = data.list[[i]],
           q = 10, validation = 0.6, b = 5,
           b1_pos = TRUE, rh = 5,
           b_constr = FALSE, family = "binomial",
           seed = seed + i)
    }, error = function(e) {
      warning(paste("WQS failed on", name, "dataset", i, ":", e$message))
      return(NULL)
    })
  }
  saveRDS(results, paste0("wqs.results.", name, ".rds"))
  invisible(results)
}

# Run WQS for each of the 3 non-imputed datasets
wqs.loggold <- run_wqs_simple(loggold.all, "loggold")
wqs.aft     <- run_wqs_simple(aft.all, "aft")
wqs.sqrt2   <- run_wqs_simple(sqrt2.all, "sqrt2")

# Truncated MI: loop through each of the 20 imputation replicates
run_wqs_truncMI <- function(truncMI.all) {
  n_sim <- length(truncMI.all)     # should be 1000
  m_imp <- length(truncMI.all[[1]])  # should be 20
  
  results <- vector("list", n_sim)
  for (i in 1:n_sim) {
    cat("Running WQS: truncMI dataset", i, "\n")
    results[[i]] <- vector("list", m_imp)
    for (j in 1:m_imp) {
      results[[i]][[j]] <- tryCatch({
        gwqs(formula,
             mix_name = z.vars,
             data = truncMI.all[[i]][[j]],
             q = 10, validation = 0.6, b = 5,
             b1_pos = TRUE, rh = 5,
             b_constr = FALSE, family = "binomial",
             seed = 10000 + i + j)
      }, error = function(e) {
        warning(paste("WQS failed on truncMI dataset", i, "imp", j, ":", e$message))
        return(NULL)
      })
    }
  }
  return(results)
}

wqs.truncMI.all <- run_wqs_truncMI(truncMI.all)
saveRDS(wqs.truncMI.all, "wqs.results.truncMI.all.rds")

########################################################################
##
##
########################################################################
###BKMR Regression
run_bkmr <- function(data.list, name, iter = 5000) {
  set.seed(12345)
  results <- vector("list", length(data.list))
  
  for (i in seq_along(data.list)) {
    message("Running BKMR on ", name, " dataset ", i)
    test.data <- data.list[[i]]
    
    y <- test.data$y
    Z <- as.matrix(test.data[, paste0("z", 1:7)])
    X <- as.matrix(test.data[, paste0("x", 1:4)])
    
    tryCatch({
      fit <- kmbayes(y = y, Z = Z, X = X,
                     iter = iter, family = "binomial",
                     varsel = TRUE, verbose = FALSE)
      results[[i]] <- fit
    }, error = function(e) {
      warning("BKMR failed on ", name, " dataset ", i, ": ", e$message)
      results[[i]] <- NULL
    })
  }
  
  saveRDS(results, paste0("bkmr.results.", name, ".rds"))
  invisible(results)
}

bkmr.loggold <- run_bkmr(loggold.all, "loggold")
bkmr.aft     <- run_bkmr(aft.all, "aft")
bkmr.sqrt2   <- run_bkmr(sqrt2.all, "sqrt2")
##
##
##
##
run_bkmr_pooledMI <- function(data.list, name,
                              sim_start = 1, sim_end = length(data.list),
                              iter = 5000, family = "binomial",
                              use_imputations = 10,
                              log_file = "bkmr_skipped_due_to_NA.csv") {
  
  # Validate range
  if (sim_start < 1 || sim_end > length(data.list) || sim_start > sim_end) {
    stop("Invalid simulation range.")
  }
  
  results <- vector("list", length = sim_end - sim_start + 1)
  skipped <- data.frame(simulation = integer(), imputation = integer(), reason = character(), stringsAsFactors = FALSE)
  
  set.seed(12345 + sim_start)  # offset seed so different chunks differ
  
  for (i_idx in seq_along(results)) {
    i <- sim_start + i_idx - 1
    message("Running pooled BKMR on ", name, " simulation ", i, " of ", length(data.list))
    
    imputations <- data.list[[i]][1:use_imputations]
    K <- length(imputations)
    fit_list <- vector("list", K)
    
    for (m in seq_len(K)) {
      dat <- imputations[[m]]
      y <- dat$y
      Z <- as.matrix(dat[, paste0("z", 1:7)])
      X <- as.matrix(dat[, paste0("x", 1:4)])
      
      # Check for missing values in Z
      if (anyNA(Z) || any(!is.finite(Z))) {
        warning("Skipping simulation ", i, ", imputation ", m, ": NA/Inf in Z")
        skipped <- rbind(skipped, data.frame(simulation = i,
                                             imputation = m,
                                             reason = "NA/Inf in Z"))
        fit_list[[m]] <- NA
        next
      }
      
      fit_list[[m]] <- tryCatch(
        kmbayes(
          y = y, Z = Z, X = X,
          iter = iter, verbose = FALSE,
          varsel = TRUE, family = family, est.h = "True"
        ),
        error = function(e) {
          skipped <- rbind(skipped, data.frame(simulation = i,
                                               imputation = m,
                                               reason = paste("Error:", conditionMessage(e))))
          return(NA)
        }
      )
    }
    
    results[[i_idx]] <- fit_list
  }
  
  # Save skipped log if any
  if (nrow(skipped) > 0) {
    write.csv(skipped, log_file, row.names = FALSE)
    message("Skipped ", nrow(skipped), " fits due to NA/Inf in Z. Logged to ", log_file)
  }
  
  return(results)
}

## ---- set parameters & run ----
sim_start <- 301
sim_end <- 400
use_imputations <- 5

bkmr.truncMI_chunk <- run_bkmr_pooledMI(
  data.list = truncMI.all,
  name = "truncMI",
  sim_start = sim_start,
  sim_end = sim_end,
  iter = 5000,
  family = "binomial",
  use_imputations = use_imputations,
  log_file = paste0("skipped_", sim_start, "_", sim_end, ".csv")
)

save(bkmr.truncMI_chunk,
     file = paste0("bkmr_truncMI_", use_imputations, "imp_fits_",
                   sim_start, "_", sim_end, ".RData"))

setwd("C:/Users/woohy/Desktop/Research/WH/WH LOD Imputation/simulation_outputs")
truncMI.all <- readRDS("truncMI.all.rds")

