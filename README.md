# WBE Systematic Review: Latent Variable and Data Fusion
Reproducible code to construct the illustrative example from the systematic review by Torres et al. 
The code is modified from the GitHub https://github.com/Hiroki-Ando1998/202410_WBE_censored_data based on "Handling left-censored wastewater surveillance data at the city level: A state-space model incorporating a logistic function" by Ando and Reynolds, 2026.

## A Brief Guide
This code was originally run in R 4.6.2 with the packages dplyr, ggplot2, cmdstanr, posterior, bayesplot and RColorBrewer. The main files needed to run the example are the 20240820_FL.csv and the R script. Follow the code sequentially to run the example. Certain parts of the example can be lengthy to run so additional .RDS files are provided if the user wishes to skip computation and instead load results.

## Sampling and Script Maintenance
Note that sampling initialisation is random, but has been constrained to assist sampling. If you use default or other initialisations then you may have much slower sampling. The script maintenance depends on maintenance of associated packages, specifically cmdstanr.
