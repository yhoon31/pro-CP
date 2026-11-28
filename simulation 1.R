source("functions.R")

#generate training data
beta0 <- 0
beta1 <- 1
f_X <- f_X_unif
n_train <- 500
X_train <- f_X(n_train)
p_X_train <- 1-0.1-0.02*X_train
#p_X_train <- 1-0.2-0.1*(1+0.1*X_train)*sin(3*X_train)
mu_train = beta0+beta1*X_train
sd_train <- 3+X_train
Y_train <- f_Y_norm(n_train,mu_train,sd_train)
A_train <- rbinom(n_train,1,p_X_train)

alpha <- 0.2

library(quantreg)
qr_1 <- rq(Y_train[A_train==1]~X_train[A_train==1],tau=alpha/2)$coefficients
qr_2 <- rq(Y_train[A_train==1]~X_train[A_train==1],tau=1-alpha/2)$coefficients

##conditional coverage rates of pro-CP and weighted conformal
n <- 500
n_trial <- 500
n_trial_cond <- 100
eps <- 0.1
K <- 50

#generate partition
U <- list()
for(j in 1:ceiling(n/K))
{
  U[[j]] <- ((j-1)*K+1):min(j*K,n)
}

#run procedures
library(pbapply)
library(parallel)

#parallel computing setup
n_cores <- max(1, detectCores() - 2)
cl <- makeCluster(n_cores)

clusterEvalQ(cl, {source("functions.R")})

clusterExport(cl, varlist = c(
  "f_X", "n", "beta0", "beta1",
  "qr_1", "qr_2", "alpha", "eps", "U",
  "n_trial_cond"
))

#random seed for parallel computing
clusterSetRNGStream(cl, iseed = 123)

#run simulation
results <- pblapply(1:n_trial, function(t)
{
  X <- f_X(n)
  p_X <- 1-0.1-0.02*X
  A <- rbinom(n,1,p_X)
  mu_X <- beta0+beta1*X
  sd_X <- 3+X
  
  qhat_1 <- qr_1[1] + qr_1[2]*X
  qhat_2 <- qr_2[1] + qr_2[2]*X
  
  X_discretized_true <- floor(log(p_X/(1-p_X))/log(1+eps))
  prep <- pro_CP_U_prepare(X_discretized_true,A,U)
  
  pro_CP_bin_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  weighted_conformal_bin_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  pro_CP_X_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  weighted_conformal_X_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  
  lower <- (1/0.02)*(0.9-((1+eps)^(X_discretized_true+1))/
                       (1+(1+eps)^(X_discretized_true+1)))
  
  upper <- (1/0.02)*(0.9-((1+eps)^(X_discretized_true))/
                       (1+(1+eps)^(X_discretized_true)))
  
  for(j in 1:n_trial_cond)
  {
    X_trial <- runif(n)
    X_trial <- (upper-lower)*X_trial + lower
    p_X_trial <- 1-0.1-0.02*X_trial
    mu_trial <- beta0+beta1*X_trial
    sd_trial <- 3+X_trial
    Y_bin <- f_Y_norm(n,mu_trial,sd_trial)
    
    qhat_trial_1 <- qr_1[1] + qr_1[2]*X_trial
    qhat_trial_2 <- qr_2[1] + qr_2[2]*X_trial
    score_trial <- pmax(qhat_trial_1 - Y_bin, Y_bin - qhat_trial_2)
    
    q_1_true <- pro_CP_U_main(prep,score_trial,alpha)
    q_weighted_conformal_true <- weighted_conformal(A,score_trial,alpha,p_X_trial)
    
    pro_CP_bin_trial[j,] <- c(
      mean(score_trial[A==0] <= q_1_true),
      2*median(q_1_true)
    )
    
    weighted_conformal_bin_trial[j,] <- c(
      mean(score_trial[A==0] <= q_weighted_conformal_true),
      2*median(q_weighted_conformal_true)
    )
    
    Y <- f_Y_norm(n,mu_X,sd_X)
    
    score <- pmax(qhat_1 - Y, Y - qhat_2)

    q_1_X <- pro_CP_U_main(prep,score,alpha)
    q_weighted_conformal_X <- weighted_conformal(A,score,alpha,p_X)
    
    pro_CP_X_trial[j,] <- c(
      mean(score[A==0] <= q_1_X),
      2*median(q_1_X)
    )
    
    weighted_conformal_X_trial[j,] <- c(
      mean(score[A==0] <= q_weighted_conformal_X),
      2*median(q_weighted_conformal_X)
    )
  }
  
  return(list(
    pro_CP_bin = colMeans(pro_CP_bin_trial),
    weighted_conformal_bin = colMeans(weighted_conformal_bin_trial),
    pro_CP_X = colMeans(pro_CP_X_trial),
    weighted_conformal_X = colMeans(weighted_conformal_X_trial)
  ))
  
}, cl = cl)

stopCluster(cl)

#combine results
pro_CP_bin <- do.call(rbind, lapply(results, function(x) x$pro_CP_bin))
weighted_conformal_bin <- do.call(rbind, lapply(results, function(x) x$weighted_conformal_bin))
pro_CP_X <- do.call(rbind, lapply(results, function(x) x$pro_CP_X))
weighted_conformal_X <- do.call(rbind, lapply(results, function(x) x$weighted_conformal_X))

#histograms (Figure 2)
cov_breaks <- seq(0.75,0.88,0.003)
len_breaks <- seq(20,28,0.2)

col1 <- rgb(135/255, 206/255, 250/255,alpha=0.5)
col_wc <- rgb(1, 224/255, 197/255,alpha=0.5)

legend1 <- "pro-CP"
legend2 <- "weighted conformal"

par(mfrow=c(1,2), cex.lab = 1.5, cex.axis=1.5,mar=c(5,5,2,0),oma = c(0, 0, 0, 14.5),xpd=NA)
hist(pro_CP_bin[,1], breaks = cov_breaks, col = col1, main = "", xlab = "Bin-conditional coverage rate", ylab = "", xlim=c(0.73,0.9), freq=F, ylim=c(0,80))
hist(weighted_conformal_bin[,1], breaks = cov_breaks, col = col_wc, freq=F, add = TRUE)
lines(x = c(0.8, 0.8), y = c(0, 80), col = "black", lty = 2, lwd = 2) 

hist(pro_CP_X[,1], breaks = cov_breaks, col = col1, main = "", xlab = "Feature-conditional coverage rate", ylab = "", xlim=c(0.73,0.9), freq=F, ylim=c(0,80))
hist(weighted_conformal_X[,1], breaks = cov_breaks, col = col_wc, freq=F, add = TRUE)
lines(x = c(0.8, 0.8), y = c(0, 80), col = "black", lty = 2, lwd = 2)
legend(0.915,45, legend = c(legend1, legend2), fill = c(col1,col_wc),box.lty=0,cex=1.3,bg="transparent", ncol = 1)





##--------------------------------------------------------------------------------------------------------


library(quantreg)
library(pbapply)
library(parallel)

##feature-conditional coverage and width of pro-CP and weighted conformal

#generate training data
set.seed(1234)
alpha <- 0.2
beta0 <- 0
beta1 <- 1
f_X <- f_X_unif
f_prop <- f_prop_1
n_train <- 500
X_train <- f_X(n_train)
p_X_train <- f_prop(X_train)
mu_train = beta0+beta1*X_train
sd_train <- 3+X_train
Y_train <- f_Y_norm(n_train,mu_train,sd_train)
A_train <- rbinom(n_train,1,p_X_train)

#fit regression to construct nonconformity score
qr_1 <- rq(Y_train[A_train==1]~X_train[A_train==1],tau=alpha/2)$coefficients
qr_2 <- rq(Y_train[A_train==1]~X_train[A_train==1],tau=1-alpha/2)$coefficients

#scatter plot
train_data <- cbind(X_train,Y_train)
xxx <- seq(0,10,0.05)
p_linear <- 1-0.1-0.02*xxx
p_sin <- 1-0.2-0.1*(1+0.1*xxx)*sin(3*xxx)

par(mfrow=c(1,2),mar=c(3,6,2,2))
plot(train_data,xlab="x",ylab="y",pch=16,cex=0.8)
matplot(xxx,cbind(p_linear,p_sin),type="l",lty=c(1,2),lwd=c(3,3),xlab="x", ylab=expression(p["A|X"](x)),ylim=c(0.58,1.05))
legend("topleft",c("Setting 1", "Setting 2"), lty=c(1,2),lwd=c(2,2),cex=1.8,bty="n")


#run procedures
n <- 500
n_trial <- 500
n_trial_cond <- 100
alpha <- 0.2
eps <- 0.1
K <- 50

#generate partition
U <- list()
for(j in 1:ceiling(n/K))
{
  U[[j]] <- ((j-1)*K+1):min(j*K,n)
}

#parallel computing setup
n_cores <- min(8,max(1,detectCores()-2))
cl <- makeCluster(n_cores)

clusterEvalQ(cl, {  source("functions.R")
})

clusterExport(cl, varlist = c(
  "f_X", "f_prop", "n", "beta0", "beta1",
  "qr_1", "qr_2", "alpha", "eps", "U",
  "n_trial_cond"
))

clusterSetRNGStream(cl, iseed = 1234)

pboptions(type="txt",nout=10,use_lb=TRUE)

results <- pblapply(1:n_trial,function(t)
{
  X <- f_X(n)
  p_X <- f_prop(X)
  A <- rbinom(n,1,p_X)
  mu_t = beta0+beta1*X
  sd_t <- 3+X
  qhat_1 <- qr_1[1] + qr_1[2]*X
  qhat_2 <- qr_2[1] + qr_2[2]*X

  X_discretized_true <- floor(log(p_X/(1-p_X))/log(1+eps))
  
  #prepare weights for pro-CP
  prep <- pro_CP_U_prepare(X_discretized_true,A,U)
  
  index_missing <- which(A==0)
  base_width <- qhat_2[index_missing]-qhat_1[index_missing]
  
  pro_CP_conditional_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  weighted_conformal_conditional_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  
  for(j in 1:n_trial_cond)
  {
    Y <- f_Y_norm(n,mu_t,sd_t)
    
    score <- pmax(qhat_1 - Y, Y - qhat_2)

    q_1_true <- pro_CP_U_main(prep,score,alpha)
    q_weighted_conformal_true <- weighted_conformal(A,score,alpha,p_X)
    
    pro_CP_conditional_trial[j,] <- c(
      mean(score[index_missing] <= q_1_true),
      median(base_width+2*q_1_true)
    )
    
    weighted_conformal_conditional_trial[j,] <- c(
      mean(score[index_missing] <= q_weighted_conformal_true),
      median(base_width+2*q_weighted_conformal_true)
    )
  }
  
  return(list(
    pro_CP_conditional = colMeans(pro_CP_conditional_trial),
    weighted_conformal_conditional = colMeans(weighted_conformal_conditional_trial)
  ))
  
},cl=cl)

stopCluster(cl)

#combine results
pro_CP_conditional <- do.call(rbind,lapply(results,function(x) x$pro_CP_conditional))

weighted_conformal_conditional <- do.call(rbind,lapply(results,function(x) x$weighted_conformal_conditional))

res <- cbind(pro_CP_conditional[,1], weighted_conformal_conditional[,1], pro_CP_conditional[,2], weighted_conformal_conditional[,2])
#write.table(res,"setting_1.txt")

#histograms
col1 <- rgb(135/255, 206/255, 250/255,alpha=0.5)
col_wc <- rgb(1, 224/255, 197/255,alpha=0.5)

legend1 <- "pro-CP"
legend2 <- "Weighted conformal"

par(mfrow=c(1,2), cex.lab = 1.5, cex.axis=1.5,mar=c(5,5,2,0),oma = c(0, 0, 0, 15),xpd=NA)

hist(pro_CP_conditional[,1], breaks = seq(0.6,1,0.005), col = col1, main = "", xlab = "Conditional coverage rate", ylab = "", xlim=c(0.75,0.9),freq=F, ylim=c(0,70))
hist(weighted_conformal_conditional[,1], breaks = seq(0.6,1,0.005), col = col_wc, freq=F, add = TRUE)
lines(x = c(0.8, 0.8), y = c(0, 50), col = "black", lty = 2, lwd = 2) 

hist(pro_CP_conditional[,2], breaks = seq(20,30,0.25), col = col1, main = "", xlab = "Prediction interval width", ylab = "", freq=F, xlim=c(20,30),ylim=c(0,0.4))
hist(weighted_conformal_conditional[,2], breaks = seq(20,30,0.25), col = col_wc, freq=F, add = TRUE)
legend(30.2,0.24, legend = c(legend1, legend2), fill = c(col1,col_wc),box.lty=0,cex=1.5,bg="transparent", ncol = 1)



#Figure
sim_1 <- read.table("setting_1.txt")
sim_2 <- read.table("setting_2.txt")

col1 <- rgb(135/255, 206/255, 250/255,alpha=0.5)
col_wc <- rgb(1, 224/255, 197/255,alpha=0.5)

par(mfrow=c(2,2),mgp = c(3.5, 1, 0),cex.lab = 1.7, cex.axis=1.7,mar=c(3,5,2,0),oma = c(3, 1, 0, 19),xpd=NA)

hist(sim_1[,1], breaks = seq(0.73,0.9,0.004), col = col1, main = "", xlab = "", ylab = "Setting 1", xlim=c(0.73,0.9), freq=F, ylim=c(0,80))
hist(sim_1[,2], breaks = seq(0.73,0.9,0.004), col = col_wc, freq=F, add = TRUE)
lines(x = c(0.8, 0.8), y = c(0, 30), col = "black", lty = 2, lwd = 2) 
hist(sim_1[,3], breaks = seq(20,36,0.4), col = col1, main = "", xlab = "", ylab = "", xlim=c(20,36), freq=F, ylim=c(0,0.5))
hist(sim_1[,4], breaks = seq(20,36,0.4), col = col_wc, freq=F, add = TRUE)

hist(sim_2[,1], breaks = seq(0.73,0.92,0.004), col = col1, main = "", xlab = "Conditional coverage rate", ylab = "Setting 2", xlim=c(0.73,0.92), freq=F, ylim=c(0,80))
hist(sim_2[,2], breaks = seq(0.73,0.92,0.004), col = col_wc, freq=F, add = TRUE)
lines(x = c(0.8, 0.8), y = c(0, 30), col = "black", lty = 2, lwd = 2) 
hist(sim_2[,3], breaks = seq(15,30,0.4), col = col1, main = "", xlab = "Conditional expectation of median width", ylab = "", xlim=c(15,30), freq=F, ylim=c(0,0.5))
hist(sim_2[,4], breaks = seq(15,30,0.4), col = col_wc, freq=F, add = TRUE)

legend(32,0.625, legend = c(legend1, legend2), fill = c(col1,col_wc),box.lty=0,cex=1.7)

