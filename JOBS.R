source("functions.R")
library(tidyverse)

##--------------------------------------------------------------------------------------------------------
#load data
data <- get(load("Jobs-NoMiss-cont.RData"))
data_treated <- data[which(data$treat=="exp"),]
dim(data_treated)

X <- data_treated[,-c(1,12,14)]
Y <- data_treated$depress2

#data preprocessing
X = mutate(X, new_col = rep(1,dim(X)[1]))
X <- pivot_wider(X, names_from = c("occp"), values_from="new_col")
X = mutate(X, new_col = rep(1,dim(X)[1]))
X <- pivot_wider(X, names_from = c("marital"), values_from="new_col")
X <- mutate(X, educ = recode(educ, "lt-hs"=0, "highsc"=1, "somcol"=2, "bach" = 3, "gradwk" = 4))
X <- mutate(X, nonwhite = recode(nonwhite, "white0"=0, "non.white1"=1))
X <- mutate(X, income = recode(income, "lt15k"=0, "15t24k"=1, "25t39k"=2, "40t49k" = 3, "50k+" = 4))
X <- mutate(X, job_disc = recode(job_disc, "Low-Med"=0, "Medium"=1, "Med-High"=2, "High" = 3))
X <- X %>% mutate_all(~ifelse(is.na(.), 0, .))
X <- as.matrix(X)
X <- X[,-c(10,11)]
head(X)

##--------------------------------------------------------------------------------------------------------
#generate train & calibration data with data splitting
set.seed(1234)
n <- dim(X)[1]
n_train <- 379
n_cal <- n-n_train #500
ind_train <- sort(sample(1:n,n_train,replace=F))
ind_cal <- setdiff(1:n,ind_train)
X_train <- X[ind_train,]
Y_train <- Y[ind_train]
X_cal <- X[ind_cal,]
Y_cal <- Y[ind_cal]

#simulate missingness
#beta_true <- c(-0.05,0.05,-0.05,0.03,0.03,-0.1,-0.1,-0.1,0.03,0.05,0.03,0.05,-0.1,-0.1,0.05,-0.1,0.1,-0.1,-0.1,-0.1,-0.2,-0.1,-0.2)
beta_true <- c(-0.05,0.05,-0.05,0.03,0.03,-0.1,-0.1,-0.1,0.03,0.05,-0.1,-0.1,0.05,-0.1,0.1,-0.1,-0.1,-0.1,-0.2,-0.1,-0.2)
beta0_true <- 1
p_A_train <- exp(beta0_true+X_train%*%beta_true)/(1+exp(beta0_true+X_train%*%beta_true))

mean(p_A_train)
max(p_A_train)
A_train <- rbinom(n_train,1,p_A_train)
plot(sort(p_A_train),ylim=c(0.4,1))

p_A <- exp(beta0_true+X_cal%*%beta_true)/(1+exp(beta0_true+X_cal%*%beta_true))

#construct and compute nonconformity score
library(randomForest)
rf <- randomForest(X_train[which(A_train==1),],Y_train[which(A_train==1)])
muhat <- unname(predict(rf,X_cal))
score <- abs(Y_cal - muhat)

#estimate propensity score
rf_propensity <- randomForest(X_train,as.factor(A_train))
p_hat <- predict(rf_propensity,X_cal,type="prob")[,2]

##--------------------------------------------------------------------------------------------------------
#run procedures
alpha <- 0.2
eps <- 0.1
n_trial <- 50

X_discretized_true <- floor(log(p_A/(1-p_A))/log(1+eps))
X_discretized_est <- floor(log(p_hat/(1-p_hat))/log(1+eps))

K <- 50 #partition size 14
U <- list()
for(j in 1:ceiling(n_cal/K))
{
  U[[j]] <- ((j-1)*K+1):min(j*K,n_cal)
}

coverage_true_pro <- rep(0,n_trial)
coverage_true_wc <- rep(0,n_trial)
width_true_pro <- rep(0,n_trial)
width_true_wc <- rep(0,n_trial)
coverage_pro <- rep(0,n_trial)
coverage_wc <- rep(0,n_trial)
width_pro <- rep(0,n_trial)
width_wc <- rep(0,n_trial)

pb <- txtProgressBar(min = 0, max = n_trial, style = 3,  width = 50, char = "=")
for(i in 1:n_trial)
{
  A <- rbinom(n_cal,1,p_A)
  score_observed <- score*A
  
  prep_true <- pro_CP_U_prepare(X_discretized_true,A,U)
  q_pro_true <- pro_CP_U_main(prep_true,score_observed,alpha)
  q_wc_true <- weighted_conformal(A,score,alpha,p_A)
  
  prep_est <- pro_CP_U_prepare(X_discretized_est,A,U)
  q_pro_est <- pro_CP_U_main(prep_est,score_observed,alpha)
  q_wc_est <- weighted_conformal(A,score,alpha,p_hat)
  
  score_missing <- score[which(A==0)]
  
  coverage_true_pro[i] <- mean(score_missing <= q_pro_true)
  width_true_pro[i] <- 2*median(q_pro_true)
  coverage_true_wc[i] <- mean(score_missing <= q_wc_true)
  width_true_wc[i] <- 2*median(q_wc_true)
  coverage_pro[i] <- mean(score_missing <= q_pro_est)
  width_pro[i] <- 2*median(q_pro_est)
  coverage_wc[i] <- mean(score_missing <= q_wc_est)
  width_wc[i] <- 2*median(q_wc_est)
  
  setTxtProgressBar(pb, i)
}

result_true <- cbind(coverage_true_pro,coverage_true_wc,width_true_pro,width_true_wc)
result_est <- cbind(coverage_pro,coverage_wc,width_pro,width_wc)

#write.table(result_true,"sim_JOBS_true.txt")
#write.table(result_est,"sim_JOBS_est.txt")

##--------------------------------------------------------------------------------------------------------
#histograms

col1 <- rgb(135/255, 206/255, 250/255,alpha=0.7)
col_wc <- rgb(1, 224/255, 197/255,alpha=0.5)
legend1 <- "pro-CP"
legend2 <- "weighted conformal"

par(mfrow=c(2,2),mgp = c(3.5, 1, 0),cex.lab = 1.7, cex.axis=1.7,mar=c(3,5,2,0),oma = c(3, 1, 0, 18),xpd=NA)

hist(coverage_true_pro, breaks = seq(0.67,1,0.0075), col = col1, main = "", xlab = "", ylab = expression(paste("Known ", P[A~"|"~X])), xlim=c(0.67,1), freq=F, ylim=c(0,20))
hist(coverage_true_wc, breaks = seq(0.67,1,0.0075), col = col_wc, freq=F, add = TRUE)
lines(x = c(0.8, 0.8), y = c(0, 20), col = "black", lty = 2, lwd = 2) 
hist(width_true_pro, breaks = seq(1.1,2,0.02), col = col1, main = "", xlab = "", ylab = "", xlim=c(1.1,2), freq=F,ylim=c(0,17))
hist(width_true_wc, breaks = seq(1.1,2,0.02), col = col_wc, freq=F, add = TRUE)

hist(coverage_pro, breaks = seq(0.67,1,0.0075), col = col1, main = "", xlab = "Coverage proportion", ylab = expression(paste("Unknown ", P[A~"|"~X])), xlim=c(0.67,1), freq=F, ylim=c(0,20))
hist(coverage_wc, breaks = seq(0.67,1,0.0075), col = col_wc, freq=F, add = TRUE)
lines(x = c(0.8, 0.8), y = c(0, 20), col = "black", lty = 2, lwd = 2) 
hist(width_pro, breaks = seq(1.1,2,0.02), col = col1, main = "", xlab = "Median width", ylab = "", xlim=c(1.1,2), freq=F,ylim=c(0,17))
hist(width_wc, breaks = seq(1.1,2,0.02), col = col_wc, freq=F, add = TRUE)

legend(2.1,22, legend = c(legend1, legend2), fill = c(col1,col_wc),box.lty=0,cex=1.7)


##Table

#Mean coverage/width
print(c(mean(coverage_true_pro),mean(coverage_pro),mean(coverage_true_pro >= 0.8),mean(coverage_pro >= 0.8),mean(width_true_pro),mean(width_pro)))
print(c(mean(coverage_true_wc),mean(coverage_wc),mean(coverage_true_wc >= 0.8),mean(coverage_wc >= 0.8),mean(width_true_wc),mean(width_wc)))
#standard error
print(c(sd(coverage_true_pro),sd(coverage_pro),sd(coverage_true_pro >= 0.8),sd(coverage_pro >= 0.8),sd(width_true_pro),sd(width_pro))/sqrt(n_trial),3)
print(c(sd(coverage_true_wc),sd(coverage_wc),sd(coverage_true_wc >= 0.8),sd(coverage_wc >= 0.8),sd(width_true_wc),sd(width_wc))/sqrt(n_trial),3)


#data summary

df <- as.data.frame(X)

cont_idx <- c(1,2,4,8,9)

get_summary <- function(x, is_cont) {
  ux <- sort(unique(x[!is.na(x)]))
  
  if (is_cont) {
    c(
      type = "continuous",
      mean = mean(x, na.rm = TRUE),
      var = var(x, na.rm = TRUE),
      min = min(x, na.rm = TRUE),
      max = max(x, na.rm = TRUE)
    )
  } else if (length(ux) == 2 && all(ux %in% c(0,1))) {
    # binary dummy → non-ordinal
    c(
      type = "categorical (binary)",
      mean = NA,
      var = NA,
      min = NA,
      max = NA
    )
  } else {
    # ordinal categorical
    c(
      type = "categorical (ordinal)",
      mean = mean(x, na.rm = TRUE),
      var = var(x, na.rm = TRUE),
      min = min(x, na.rm = TRUE),
      max = max(x, na.rm = TRUE)
    )
  }
}

res <- t(sapply(seq_along(df), function(j) {
  get_summary(df[[j]], j %in% cont_idx)
}))

res <- as.data.frame(res)
rownames(res) <- colnames(df)


print(res)


