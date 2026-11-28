library(randomForest)
library(MASS)
library(glmnet)
library(pbapply)
library(parallel)
source("functions.R")

#generate training data
set.seed(1234)
p <- 30
mu <- rep(1,p)
sigma <- diag(1,p)
beta0 <- 5
beta <- runif(p,-2,2)
n_train <- 500
X_train <- mvrnorm(n_train,mu,sigma)
beta_propensity <- rep(0,p)
beta_propensity[1:3] <- c(0.2,-0.3,0.2)
beta0_propensity <- 1.2
p_X_train <- exp(beta0_propensity+X_train%*%beta_propensity)/(1+exp(beta0_propensity+X_train%*%beta_propensity))
mean(p_X_train) #~23% missingness
mu_train = beta0+X_train%*%beta
sd_train <- rowMeans(X_train^2)
Y_train <- f_Y_norm(n_train,mu_train,sd_train)
A_train <- rbinom(n_train,1,p_X_train)

#estimate conditional mean
betahat <- lm(Y_train[A_train==1]~X_train[A_train==1,])$coefficients

#estimate propensity score
lam <- cv.glmnet(X_train,A_train,family="binomial",alpha=1)$lambda.min
prop_fit <- glmnet(X_train,A_train,family="binomial",alpha=1,lambda=lam)

##conditional coverage rates of pro-CP and weighted conformal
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
clusterEvalQ(cl,{
  library(MASS)
  library(glmnet)
})
clusterExport(cl,varlist=c("f_Y_norm","weighted_quantile","weighted_conformal","pro_CP_U_prepare","pro_CP_U_main","n","n_trial_cond","alpha","eps","U","mu","sigma","beta0","beta","beta0_propensity","beta_propensity","betahat","prop_fit"))
clusterSetRNGStream(cl,iseed=1234)
pboptions(type="txt",nout=10,use_lb=TRUE)

#main simulation
results <- pblapply(1:n_trial,function(t)
{
  X <- mvrnorm(n,mu,sigma)
  p_X <- exp(beta0_propensity+X%*%beta_propensity)/(1+exp(beta0_propensity+X%*%beta_propensity))
  p_hat <- predict(prop_fit,newx=X,type="response")
  A <- rbinom(n,1,p_X)
  mu_X = beta0+X%*%beta
  sd_X <- rowMeans(X^2)
  muhat <- betahat[1]+X%*%betahat[-1]
  X_discretized_true <- floor(log(p_X/(1-p_X))/log(1+eps))
  X_discretized_est <- floor(log(p_hat/(1-p_hat))/log(1+eps))
  
  prep_true <- pro_CP_U_prepare(X_discretized_true,A,U)
  prep_est <- pro_CP_U_prepare(X_discretized_est,A,U)
  index_missing <- which(A==0)
  
  pro_CP_X_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  weighted_conformal_X_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  pro_CP_X_est_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  weighted_conformal_X_est_trial <- matrix(0,nrow=n_trial_cond,ncol=2)
  
  for(j in 1:n_trial_cond)
  {
    Y <- f_Y_norm(n,mu_X,sd_X)
    score <- abs(Y-muhat)
    
    q_1_X <- pro_CP_U_main(prep_true,score,alpha)
    q_weighted_conformal_X <- weighted_conformal(A,score,alpha,p_X)
    q_1_X_est <- pro_CP_U_main(prep_est,score,alpha)
    q_weighted_conformal_X_est <- weighted_conformal(A,score,alpha,p_hat)
    
    pro_CP_X_trial[j,] <- c(mean(score[index_missing] <= q_1_X),2*median(q_1_X))
    weighted_conformal_X_trial[j,] <- c(mean(score[index_missing] <= q_weighted_conformal_X),2*median(q_weighted_conformal_X))
    pro_CP_X_est_trial[j,] <- c(mean(score[index_missing] <= q_1_X_est),2*median(q_1_X_est))
    weighted_conformal_X_est_trial[j,] <- c(mean(score[index_missing] <= q_weighted_conformal_X_est),2*median(q_weighted_conformal_X_est))
  }
  
  return(list(pro_CP_X=colMeans(pro_CP_X_trial),weighted_conformal_X=colMeans(weighted_conformal_X_trial),pro_CP_X_est=colMeans(pro_CP_X_est_trial),weighted_conformal_X_est=colMeans(weighted_conformal_X_est_trial)))
},cl=cl)

stopCluster(cl)

#combine results
pro_CP_X <- do.call(rbind,lapply(results,function(x) x$pro_CP_X))
weighted_conformal_X <- do.call(rbind,lapply(results,function(x) x$weighted_conformal_X))
pro_CP_X_est <- do.call(rbind,lapply(results,function(x) x$pro_CP_X_est))
weighted_conformal_X_est <- do.call(rbind,lapply(results,function(x) x$weighted_conformal_X_est))

#histograms
legend1 <- "pro-CP"
legend2 <- "Weighted conformal"

col1 <- rgb(135/255,206/255,250/255,alpha=0.7)
col_wc <- rgb(1,224/255,197/255,alpha=0.75)

cov_breaks <- seq(0.75,0.925,0.005)
len_all <- c(pro_CP_X[,2],weighted_conformal_X[,2],pro_CP_X_est[,2],weighted_conformal_X_est[,2])
len_breaks <- seq(floor(min(len_all)),ceiling(max(len_all)),by=0.05)

par(mfrow=c(2,2),mgp=c(3.5,1,0),cex.lab=1.7,cex.axis=1.7,mar=c(3,5,2,0),oma=c(3,1,0,18),xpd=NA)

#known propensity score
hist(pro_CP_X[,1],breaks=cov_breaks,col=col1,main="",xlab="",ylab="Known propensity score",xlim=c(0.75,0.925),freq=F,ylim=c(0,45))
hist(weighted_conformal_X[,1],breaks=cov_breaks,col=col_wc,freq=F,add=TRUE)
lines(x=c(0.8,0.8),y=c(0,25),col="black",lty=2,lwd=2)

hist(pro_CP_X[,2],breaks=len_breaks,col=col1,main="",xlab="",ylab="",xlim=range(len_breaks),freq=F,ylim=c(0,6.5))
hist(weighted_conformal_X[,2],breaks=len_breaks,col=col_wc,freq=F,add=TRUE)

#unknown propensity score
hist(pro_CP_X_est[,1],breaks=cov_breaks,col=col1,main="",xlab="Feature-conditional coverage rate",ylab="Unknown propensity score",xlim=c(0.75,0.925),freq=F,ylim=c(0,45))
hist(weighted_conformal_X_est[,1],breaks=cov_breaks,col=col_wc,freq=F,add=TRUE)
lines(x=c(0.8,0.8),y=c(0,25),col="black",lty=2,lwd=2)

hist(pro_CP_X_est[,2],breaks=len_breaks,col=col1,main="",xlab="Median width",ylab="",xlim=range(len_breaks),freq=F,ylim=c(0,6.5))
hist(weighted_conformal_X_est[,2],breaks=len_breaks,col=col_wc,freq=F,add=TRUE)

legend(8.15,8.3,legend=c(legend1,legend2),fill=c(col1,col_wc),box.lty=0,cex=1.7,bg="transparent",ncol=1)


#boxplots
col1 <- rgb(135/255,206/255,250/255,alpha=0.7)
col_wc <- rgb(1,224/255,197/255,alpha=0.5)

legend1 <- "pro-CP"
legend2 <- "Weighted conformal"

par(mfrow=c(1,2),cex.lab=1.7,cex.axis=1.7,cex.main=1.7,mar=c(5,5,3,1),oma=c(0,0,0,1))

boxplot(pro_CP_X[,1],weighted_conformal_X[,1],names=c(legend1,legend2),col=c(col1,col_wc),main="Feature-conditional coverage rate",ylab="",xlab="")
segments(x0=0.5,y0=0.8,x1=2.5,y1=0.8,lty=2,lwd=2)

boxplot(pro_CP_X[,2],weighted_conformal_X[,2],names=c(legend1,legend2),col=c(col1,col_wc),main="Median width",ylab="",xlab="",ylim=c(4.5,8))


##check conservativeness
set.seed(1234)
n <- 500
n_trial <- 100
eps <- 0.1
K <- 50

#generate partition
U <- list()
for(j in 1:ceiling(n/K))
{
  U[[j]] <- ((j-1)*K+1):min(j*K,n)
}

alpha_set <- seq(0.1,0.5,by=0.02)

#parallel computing setup
n_cores <- min(8,max(1,detectCores()-2))
cl <- makeCluster(n_cores)
clusterEvalQ(cl,library(MASS))
clusterExport(cl,varlist=c("f_Y_norm","weighted_quantile","weighted_conformal","pro_CP_U_prepare","pro_CP_U_main","n","eps","U","alpha_set","mu","sigma","beta0","beta","beta0_propensity","beta_propensity","betahat"))
clusterSetRNGStream(cl,iseed=1234)
pboptions(type="txt",nout=10,use_lb=TRUE)

results <- pblapply(1:n_trial,function(t)
{
  X <- mvrnorm(n,mu,sigma)
  p_X <- exp(beta0_propensity+X%*%beta_propensity)/(1+exp(beta0_propensity+X%*%beta_propensity))
  A <- rbinom(n,1,p_X)
  mu_X = beta0+X%*%beta
  sd_X <- rowMeans(X^2)
  muhat <- betahat[1]+X%*%betahat[-1]
  X_discretized_true <- floor(log(p_X/(1-p_X))/log(1+eps))
  prep <- pro_CP_U_prepare(X_discretized_true,A,U)
  index_missing <- which(A==0)
  
  Y <- f_Y_norm(n,mu_X,sd_X)
  score <- abs(Y-muhat)
  q_pro <- sapply(alpha_set,function(alpha) median(pro_CP_U_main(prep,score,alpha)))
  q_wc <- sapply(alpha_set,function(alpha) median(weighted_conformal(A,score,alpha,p_X)))
  
  pro_CP_cov_t <- sapply(q_pro,function(q) mean(score[index_missing] <= q))
  weighted_conformal_cov_t <- sapply(q_wc,function(q) mean(score[index_missing] <= q))
  pro_CP_width_t <- 2*q_pro
  weighted_conformal_width_t <- 2*q_wc
  
  return(list(pro_CP_cov=pro_CP_cov_t,weighted_conformal_cov=weighted_conformal_cov_t,pro_CP_width=pro_CP_width_t,weighted_conformal_width=weighted_conformal_width_t))
},cl=cl)

stopCluster(cl)

pro_CP_cov <- do.call(rbind,lapply(results,function(x) x$pro_CP_cov))
weighted_conformal_cov <- do.call(rbind,lapply(results,function(x) x$weighted_conformal_cov))
pro_CP_width <- do.call(rbind,lapply(results,function(x) x$pro_CP_width))
weighted_conformal_width <- do.call(rbind,lapply(results,function(x) x$weighted_conformal_width))

col_pro <- rgb(0/255,102/255,204/255,alpha=1)
col_wc <- rgb(0/255,153/255,136/255,alpha=1)

legend1 <- "pro-CP"
legend2 <- "weighted conformal"

par(mfrow=c(1,1),cex.lab=2,cex.axis=2,mar=c(5,5,2,0),cex.main=2,oma=c(1,1,1,6),xpd=NA)

plot(colMeans(pro_CP_cov)[-(1:2)],colMeans(pro_CP_width)[-(1:2)],type="l",lwd=3,lty=1,col=col_pro,xlim=c(0.5,0.95),ylim=c(2,9),xlab="Coverage rate",ylab="Width")
points(colMeans(weighted_conformal_cov),colMeans(weighted_conformal_width),type="l",lwd=3,lty=2,col=col_wc)
legend("topleft",legend=c(legend1,legend2),lty=c(1,2),col=c(col_pro,col_wc),lwd=3,cex=1.5)


##Comparison with binned WCP
library(pbapply)
library(parallel)
source("functions.R")
set.seed(1234)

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
clusterEvalQ(cl,library(MASS))
clusterExport(cl,varlist=c("f_Y_norm","weighted_quantile","weighted_conformal","binned_weighted_conformal","pro_CP_U_prepare","pro_CP_U_main","n","n_trial_cond","alpha","eps","U","mu","sigma","beta0","beta","beta0_propensity","beta_propensity","betahat"))
clusterSetRNGStream(cl,iseed=1234)
pboptions(type="txt",nout=10,use_lb=TRUE)

#main simulation
results <- pblapply(1:n_trial,function(t)
{
  X <- mvrnorm(n,mu,sigma)
  p_X <- exp(beta0_propensity+X%*%beta_propensity)/(1+exp(beta0_propensity+X%*%beta_propensity))
  A <- rbinom(n,1,p_X)
  mu_X = beta0+X%*%beta
  sd_X <- rowMeans(X^2)
  muhat <- betahat[1]+X%*%betahat[-1]
  X_discretized_true <- floor(log(p_X/(1-p_X))/log(1+eps))
  prep <- pro_CP_U_prepare(X_discretized_true,A,U)
  index_missing <- which(A==0)
  
  pro_CP_X_trial <- matrix(0,nrow=n_trial_cond,ncol=3)
  binned_wc_X_trial <- matrix(0,nrow=n_trial_cond,ncol=3)
  
  for(j in 1:n_trial_cond)
  {
    Y <- f_Y_norm(n,mu_X,sd_X)
    score <- abs(Y-muhat)
    
    q_pro <- pro_CP_U_main(prep,score,alpha)
    q_binned_wc <- binned_weighted_conformal(X_discretized_true,A,score,alpha,p_X)
    
    pro_CP_X_trial[j,] <- c(mean(score[index_missing] <= q_pro),2*median(q_pro),mean(q_pro>=1000000))
    binned_wc_X_trial[j,] <- c(mean(score[index_missing] <= q_binned_wc),2*median(q_binned_wc),mean(q_binned_wc>=1000000))
  }
  
  return(list(pro_CP_X=colMeans(pro_CP_X_trial),binned_wc_X=colMeans(binned_wc_X_trial)))
},cl=cl)

stopCluster(cl)

#combine results
pro_CP_X <- do.call(rbind,lapply(results,function(x) x$pro_CP_X))
binned_wc_X <- do.call(rbind,lapply(results,function(x) x$binned_wc_X))

colnames(pro_CP_X) <- c("coverage","width","infinite")
colnames(binned_wc_X) <- c("coverage","width","infinite")


#mean coverage, median width and proportion of infinite intervals
rbind("pro-CP"=colMeans(pro_CP_X),"Binned wCP"=colMeans(binned_wc_X))

#standard errors
rbind("pro-CP"=apply(pro_CP_X,2,sd)/sqrt(n_trial),"Binned wCP"=apply(binned_wc_X,2,sd)/sqrt(n_trial))


col1 <- rgb(135/255,206/255,250/255,alpha=0.7)
col_wc <- rgb(1,224/255,197/255,alpha=0.5)

legend1 <- "pro-CP"
legend2 <- "Binned wCP"

par(mfrow=c(1,2),cex.lab=1.7,cex.axis=1.7,cex.main=1.7,mar=c(5,5,3,1),oma=c(0,0,0,1))

boxplot(pro_CP_X[,1],binned_wc_X[,1],names=c(legend1,legend2),col=c(col1,col_wc),main="Feature-conditional coverage rate",ylab="",xlab="",ylim=c(0.78,0.95))
segments(x0=0.5,y0=0.8,x1=2.5,y1=0.8,lty=2,lwd=2)

boxplot(pro_CP_X[,3],binned_wc_X[,3],names=c(legend1,legend2),col=c(col1,col_wc),main="Proportion of infinite intervals",ylab="",xlab="",ylim=c(0,0.2))

