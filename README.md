# LOD-Imputation-Codes
One-Loop MICE–AFT: Imputation of Missing and Below-Detection-Limit Data

Methodological Developer: Yichun (Judy) Liu
This repository contains R code implementing a one-loop imputation approach that integrates Multiple Imputation by Chained Equations (MICE) and Accelerated Failure Time (AFT) models to address truly missing values and measurements below the limit of detection (LOD).

This repository contains R code implementing a one-loop imputation approach that integrates Multiple Imputation by Chained Equations (MICE) and Accelerated Failure Time (AFT) models to address truly missing values and measurements below the limit of detection (LOD).

Overview
Environmental biomonitoring datasets frequently contain both truly missing observations and exposure measurements below laboratory detection limits. These two types of incomplete data require different approaches, as below-LOD measurements are subject to known censoring thresholds.
The proposed one-loop MICE–AFT approach updates both types of incomplete data within the same iterative process. MICE is used to impute truly missing exposure and covariate values, while AFT-based imputation accounts for below-LOD measurements and correlations among multiple exposures.

Simulation Study
The accompanying study evaluates the proposed approach under different simulation conditions, including:
Correlated exposure measurements
Varying proportions of below-LOD measurements
Different levels of true missingness
Homogeneous and heterogeneous exposure effects
The proposed method is compared with two sequential approaches: MICE followed by AFT imputation (MICE→AFT) and LOD substitution followed by MICE (LOD→MICE).

Statistical Analyses
The simulation study evaluates the performance of the imputation approaches using:
Logistic regression: Estimation of individual exposure effects.
Quantile g-computation (qgcomp): Estimation of overall mixture effects.
Bayesian Kernel Machine Regression (BKMR): Evaluation of mixture effects and individual exposure importance.

Performance is assessed using measures including absolute bias, root mean squared error (RMSE), and confidence interval coverage.
