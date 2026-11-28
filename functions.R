##--------------------------------------------------------------------------------------------------------
##functions for data generation

#X : Unif[0,10] distribution
f_X_unif <- function(n)
{
  return(runif(n,0,10))
}

#Y|X : normal distribution
f_Y_norm <- function(n,mu,sigma)
{
  return(rnorm(n,mu,sigma))
}

#propensity score - setting 1
f_prop_1 <- function(X)
{
  return(1-0.1-0.02*X)
}

#propensity score - setting 2
f_prop_2 <- function(X)
{
  return(1-0.2-0.1*(1+0.1*X)*sin(3*X))
}

##--------------------------------------------------------------------------------------------------------

#function for the computation of weighted quantile
weighted_quantile <- function(probs,values,alpha)
{
  ord <- order(values)
  values_sorted <- values[ord]
  probs_sorted <- probs[ord]
  
  ind <- which(cumsum(probs_sorted)>=1-alpha)[1]
  
  if(is.na(ind)) return(Inf)
  
  return(values_sorted[ind])
}

#normal kernel
ker <- function(x,y,h)
{
  return(exp(-0.5*sum(((x-y)/h)^2)))
}
ker <- Vectorize(ker)

##--------------------------------------------------------------------------------------------------------

# Kernel regression function (with Gaussian kernel)
gaussian_kernel <- function(u)
{
  return((1/sqrt(2*pi)) * exp(-(u^2)/2))
}

kernel_regression <- function(X, y, X_pred, bandwidth) {
  n <- nrow(X)
  m <- nrow(X_pred)
  y_pred <- rep(0,m)
  
  for (i in 1:m) 
  {
    weights <- apply(X, 1, function(x_i) gaussian_kernel(sqrt(sum(((x_i - X_pred[i, ])/bandwidth)^2) )))
    y_pred[i] <- sum(weights * y) / sum(weights)
  }
  
  return(y_pred)
}

##--------------------------------------------------------------------------------------------------------
#function for pro-CP
pro_CP <- function(bin,A,score,alpha)
{
  ##inputs
  #-bin : vector of discretized features / bin labels
  #-A : vectore of missingness indicators
  #-score : vector of nonconformity scores
  #alpha : target level
  
  ##output
  #(1-alpha)-bound for score, i.e., the (1-alpha)-prediction set C(x) is given by {y : s(x,y) <= output}
  
  bin_unique <- sort(unique(bin))
  n_unique <- length(bin_unique)
  N <- sapply(bin_unique,function(x) sum(bin==x))
  N1 <- sapply(bin_unique,function(x) sum((bin==x)*(A==1)))
  N0 <- sapply(bin_unique,function(x) sum((bin==x)*(A==0)))
  
  bin_observed <- sapply(bin[A==1], function(x) which(bin_unique==x))
  prob_vec <- N0[bin_observed]/(sum(N0)*(N1[bin_observed]+1))
  prob_vec <- c(prob_vec, 1-sum(prob_vec))
  score_vec <- c(score[A==1],1000000)
  return(weighted_quantile(prob_vec,score_vec,alpha))
}

#function for pro-CP with partitioning
pro_CP_U_prepare <- function(bin,A,U)
{
  index_observed <- which(A==1)
  index_missing <- which(A==0)
  n_U <- length(U)
  
  bin_unique <- sort(unique(bin))
  bin_id <- match(bin,bin_unique)
  n_unique <- length(bin_unique)
  
  N1 <- tabulate(bin_id[index_observed],nbins=n_unique)
  bin_observed <- bin_id[index_observed]
  
  prob_list <- vector("list",n_U)
  index_list <- vector("list",n_U)
  
  for(j in 1:n_U)
  {
    index_missing_j <- intersect(index_missing,U[[j]])
    index_list[[j]] <- index_missing_j
    
    if(length(index_missing_j)==0) next
    
    N0 <- tabulate(bin_id[index_missing_j],nbins=n_unique)
    
    prob_vec <- N0[bin_observed]/
      (sum(N0)*(N1[bin_observed]+1))
    
    prob_list[[j]] <- c(prob_vec,1-sum(prob_vec))
  }
  
  return(list(
    index_observed = index_observed,
    index_missing = index_missing,
    index_list = index_list,
    prob_list = prob_list,
    n_U = n_U,
    n = length(A)
  ))
}

pro_CP_U_main <- function(prep,score,alpha)
{
  q_vec <- rep(0,prep$n)
  score_vec <- c(score[prep$index_observed],1000000)
  
  for(j in 1:prep$n_U)
  {
    index_missing_j <- prep$index_list[[j]]
    
    if(length(index_missing_j)==0) next
    
    q_j <- weighted_quantile(
      prep$prob_list[[j]],score_vec,alpha
    )
    
    q_vec[index_missing_j] <- q_j
  }
  
  return(q_vec[prep$index_missing])
}


##--------------------------------------------------------------------------------------------------------
#function for weighted split conformal prediction

weighted_conformal <- function(A,score,alpha,propensity)
{
  ##inputs
  #-A : vectore of missingness indicators
  #-score : vector of nonconformity scores
  #-alpha : target level
  #-propensity : true / estimated propensity score
  
  ##output
  #score bound
  index_observed <- which(A==1)
  index_missing <- which(A==0)
  
  w <- (1-propensity)/propensity
  
  score_observed <- score[index_observed]
  w_observed <- w[index_observed]
  w_missing <- w[index_missing]
  
  ord <- order(score_observed)
  score_sorted <- score_observed[ord]
  w_sorted <- w_observed[ord]
  
  cum_w <- cumsum(w_sorted)
  total_w <- sum(w_observed)
  
  threshold <- (1-alpha)*(total_w+w_missing)
  
  bound <- sapply(threshold,function(x)
  {
    ind <- which(cum_w>=x)[1]
    
    if(is.na(ind)) return(1000000)
    
    return(score_sorted[ind])
  })
  
  return(bound)
}

##binned WCP

binned_weighted_conformal <- function(bin,A,score,alpha,propensity)
{
  index_missing <- which(A==0)
  bin_unique <- unique(bin[index_missing])
  q_vec <- rep(0,length(A))
  
  for(k in bin_unique)
  {
    index_k <- which(bin==k)
    index_missing_k <- index_k[A[index_k]==0]
    
    q_vec[index_missing_k] <- weighted_conformal(A[index_k],score[index_k],alpha,propensity[index_k])
  }
  
  return(q_vec[index_missing])
}