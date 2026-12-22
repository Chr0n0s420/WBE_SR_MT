#Remember to set your working directory to contain the .csv

library(dplyr)
library(ggplot2)
library(cmdstanr)
library(posterior)
library(bayesplot)

#Only using Florida dataset
#data_CA <- read.csv("20240820_CA.csv")
#data_CO <- read.csv("20240820_CO.csv")
data_FL <- read.csv("20240820_FL.csv")

data <- data_FL
data_IAV <- data %>% select(collection_date, Count_IAV, Positive_IAV,
                            Concentration_IAV, Concentration_sub_IAV, Concentration_PMMoV)
colnames(data_IAV) <- c("date", "count", "positive", "concentration", "substitution", "PMMoV")

threshold <- 0.8 #threshold to selecting data on quantified concentration 


#state-spce model with logistic
data_stan <- data_IAV
data_stan <- data_stan %>% mutate(positive_rate = positive/count)
sample_size <- nrow(data_stan)

#vector of row number used for the analysis
data_row_D <- data.frame(true = which((data_stan$positive_rate >= threshold))) #pick row numbers for censored data
sample_size_D <- nrow(data_row_D)
data_row_CD <- data.frame(true = which(data_stan$count > 0)) #pick row numbers for censored data
sample_size_CD <- nrow(data_row_CD)

#vector of concentration and positive data for the analysis
data_ww <- data_stan %>% filter(positive_rate >= threshold)
ww <- data_ww$concentration
print(1-nrow(data_ww)/nrow(data_row_CD)) #about 69% censoring

data_nd <- data_stan %>% filter(count > 0)
ND <- data_nd$positive
count <- data_nd$count
PMMoV <- data_nd$PMMoV

PMMoV_ave <- mean(data_IAV$PMMoV, na.rm = TRUE)

data_list_ww <- list(n_all = sample_size, n_cd = sample_size_CD, n_d = sample_size_D,
                     ww = ww, nd = ND, row_cd = data_row_CD$true,
                     row_d = data_row_D$true, n_count = count, ww_ind = PMMoV, mu_ind_ave = PMMoV_ave)
## Disclaimer: Sampling can be slow. You can load my MCMC samples using
## readRDS("mcmc2stanfast.RDS") and readRDS("CorrectedMCMC.RDS")

#first model
first_mod <- cmdstan_model("state_space_model_with_logistic_highspeed.stan")

#initial values are already in the .stan script

mcmc_first <- first_mod$sample(
  data = data_list_ww,
  seed = 123,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 2000,
  iter_sampling = 8000,
  thin = 2,
  adapt_delta = 0.95,
  max_treedepth = 15
)

#verbose summary
#fit_summary <- mcmc$summary()
#print(fit_summary)
mcmc_first$summary(variables = c("s1","s2","c1","c2"))

# 3. Plotting traceplots
mcmc_trace(mcmc_first$draws(c("s1", "s2", "c1", "c2")))

# 4. Posterior density plots
mcmc_areas(mcmc_first$draws(c("s1", "s2")))
mcmc_areas(mcmc_first$draws(c("c1", "c2")))

#Modified Code
# 1. Extract draws for "mu" as a matrix (iterations across chains x variables)
mu_draws <- mcmc_first$draws("mu", format = "matrix")
result_7_a <- data.frame(t(apply(
  X = mu_draws,
  MARGIN = 2,
  FUN = quantile,
  probs = c(0.025, 0.5, 0.975)
)))
colnames(result_7_a) <- c("low_7_a", "med_7_a", "upr_7_a")


# 3. Combine with original dataset
data_concentration <- cbind(data_IAV,result_7_a)

# 4. Extract full posterior draws data frame
data_ef <- as.data.frame(mu_draws)
#

#modified plots
#plot for mu (wastewater raw)
data_concentration$date <- as.Date(data_concentration$date,format="%Y/%m/%d")
data_concentration$Data <- rep("Observed",nrow(data_concentration))
data_concentration$Data[is.na(data_concentration$concentration)] <- "Censored"
plot <- ggplot(data_concentration,aes(x=date,y=med_7_a))+
  geom_line(color="steelblue",linewidth=1)+xlab("Date")+
  ylab(expression("Wastewater Concentration"~log[10]("copies/g")))+
  theme( axis.title = element_text(size = 14),
         axis.text = element_text(size = 12),legend.title = element_text(size=10),
         legend.text = element_text(size=9)) +
  geom_ribbon(aes(ymin=low_7_a,ymax=upr_7_a),fill="blue",alpha=0.3)+
  geom_point(aes(x=date,y=substitution,colour = Data))
#+
#  geom_ribbon(aes(ymin = low_7_ind,ymax = upr_7_ind),fill="pink",alpha=0.3)
plot <- plot+ylim(c(0.35,4.75))
plot
ggsave("WWConcRaw.pdf",plot,device = "pdf")


#correct model
corrected_mod <- cmdstan_model("modified_state_space_model_with_logistic_highspeed.stan")

#initial values to assist sampling - matches closely with those in the original
init_fn <- function() {
  list(
    mu1 = rnorm(1,3.5,1.5),
    slope1 = rnorm(1,0.01,0.005),
    z = rnorm(data_list_ww$n_all-2),
    s1 = exp(rnorm(1)-2),
    s2 = exp(rnorm(1)-2),
    c1 = rnorm(1,-22,5),
    c2 = exp(1+rnorm(1))
    #old inits
    #z = rep(0,data_list_ww$n_all-2),
    #s1 = abs(rnorm(1,0.01,0.001)),
    #s2 = abs(rnorm(1,0.2,0.05)),
    #c2 = abs(rnorm(1,5,3))
  )
}

mcmc_correct <- corrected_mod$sample(
  data = data_list_ww,
  seed = 123,
  init = init_fn,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 2000,
  iter_sampling = 8000,
  thin = 2,
  adapt_delta = 0.95,
  max_treedepth = 15
)
#

#verbose summary
#fit_summary <- mcmc$summary()
#print(fit_summary)
mcmc_correct$summary(variables=c("s1","s2","c1","c2"))

# 3. Plotting traceplots
mcmc_trace(mcmc_correct$draws(c("s1", "s2", "c1", "c2")))

# 4. Posterior density plots
mcmc_areas(mcmc_correct$draws(c("s1", "s2")))
mcmc_areas(mcmc_correct$draws(c("c1", "c2")))

#Modified Code
# 1. Extract draws for "mu" as a matrix (iterations across chains x variables)
mu_draws <- mcmc_correct$draws("mu", format = "matrix")
result_7_a <- data.frame(t(apply(
  X = mu_draws,
  MARGIN = 2,
  FUN = quantile,
  probs = c(0.025, 0.5, 0.975)
)))
colnames(result_7_a) <- c("low_7_a", "med_7_a", "upr_7_a")


# 3. Combine with original dataset
data_concentration <- cbind(data_IAV,result_7_a)

# 4. Extract full posterior draws data frame
data_ef <- as.data.frame(mu_draws)
#

#modified plots
#plot for mu (wastewater raw)
data_concentration$date <- as.Date(data_concentration$date,format="%Y/%m/%d")
data_concentration$Data <- rep("Observed",nrow(data_concentration))
data_concentration$Data[is.na(data_concentration$concentration)] <- "Censored"
plot <- ggplot(data_concentration,aes(x=date,y=med_7_a))+
  geom_line(color="steelblue",linewidth=1)+xlab("Date")+
  ylab(expression("Wastewater Concentration"~log[10]("copies/g")))+
         theme( axis.title = element_text(size = 14),
    axis.text = element_text(size = 12),legend.title = element_text(size=10),
    legend.text = element_text(size=9)) +
  geom_ribbon(aes(ymin=low_7_a,ymax=upr_7_a),fill="blue",alpha=0.3)+
  geom_point(aes(x=date,y=substitution,colour = Data))

plot <- plot+ylim(c(0.35,4.75))
plot
ggsave("WWConcRaw.pdf",plot,device = "pdf")


# Effective reproduction number
#this code can take some time. If you want to skip then use
#readRDS("WastewaterRt.RDS")
gamma_function <- function(x, shape, rate) {
  return((rate^shape) * (x^(shape - 1)) * exp(-rate * x) / gamma(shape))
}
gamma_probability <- function(lower, upper, shape, rate) {
  integrate(gamma_function, lower = lower, upper = upper, shape = shape, rate = rate)$value
}
shape <- 3  # ガンマ関数の形状パラメータ
rate <- 1   # ガンマ関数のレートパラメータ
prob <- NULL
for(i in 0:7){
  probability <- gamma_probability(i, i + 1, shape, rate)
  prob <- c(prob, probability) 
}
gamma_prob <- data.frame(prob)

sample_size_2 <- nrow(data_ef)
summary_2_A <- NULL
summary_2_B <- NULL
summary_2_C <- NULL
for (i in 8:nrow(data_stan)){
  p_estimate_2 <- NULL   
  for(m in 1:sample_size_2){
    IAV <- 10^(data_ef[m,i]) #m行目i列目
    IAV_1 <- 10^(data_ef[m,i-1])
    IAV_2 <- 10^(data_ef[m,i-2])
    IAV_3 <- 10^(data_ef[m,i-3])
    IAV_4 <- 10^(data_ef[m,i-4])
    IAV_5 <- 10^(data_ef[m,i-5])
    IAV_6 <- 10^(data_ef[m,i-6])
    IAV_7 <- 10^(data_ef[m,i-7])
    
    p_estimate <- IAV/(IAV_1*gamma_prob$prob[1] + IAV_2*gamma_prob$prob[2] + IAV_3*gamma_prob$prob[3] +
                         IAV_4*gamma_prob$prob[4] + IAV_5*gamma_prob$prob[5] + IAV_6*gamma_prob$prob[6] + IAV_7*gamma_prob$prob[7])
    p_estimate_2 <- c(p_estimate_2, p_estimate)
  }
  summary <- quantile(p_estimate_2, probs = c(0.025, 0.5, 0.975))
  summary_A <- quantile(p_estimate_2, probs = c(0.025))
  summary_B <- quantile(p_estimate_2, probs = c(0.5))
  summary_C <- quantile(p_estimate_2, probs = c(0.975))
  
  summary_2_A <- c(summary_2_A, summary_A)
  summary_2_B <- c(summary_2_B, summary_B)
  summary_2_C <- c(summary_2_C, summary_C)
}
data_result <- data.frame(A = summary_2_A, B = summary_2_B, C = summary_2_C)
colnames(data_result) <- c("lower", "median", "upper")

data_Date <- data_stan[8:nrow(data_stan),] %>% select(date)
data_eff_fig <- cbind(data_Date, data_result)
saveRDS(data_eff_fig,"WastewaterRtCor.RDS")

library(RColorBrewer) #for plot colour
cols <- brewer.pal(7,"Purples")
data_eff_fig$date <- as.Date(data_eff_fig$date,format="%Y/%m/%d")
plot <- ggplot(data_eff_fig,aes(x=date,y=median))+
  geom_ribbon(aes(ymin=lower,ymax=upper),fill=cols[6],alpha=0.3)+
  geom_line(color=cols[7],linewidth=1)+xlab("Date")+
  ylab("Effective Reproductive Number")+
  theme( axis.title = element_text(size = 14),
  axis.text = element_text(size = 12))
plot
ggsave("RepNumber.pdf",plot,device="pdf")

#There is more code in Ando's script but we don't use it so I have removed it
