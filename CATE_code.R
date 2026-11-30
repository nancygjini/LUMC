\begin{minted}[breaklines, breakanywhere]{python}
library(mvtnorm)

rm(list = ls())
set.seed(26)

#### --------- Model selection using pseudo-outcomes 

## Initialize cases
correct_both = correct_mu = correct_pi = balanced = FALSE

## Choose nuisance specification case

# balanced = TRUE # for all pi's to be 0.5
# correct_both = TRUE
# correct_mu = TRUE
# correct_pi = TRUE

# Pseudo-outcome functions
IPW = function(a,y,pi1,pi0){return(a*y/pi1 - (1-a)*y/pi0)}
DR  = function(a,y,pi1,pi0,mu1,mu0){return((a/pi1 - (1-a)/pi0)*y + (1-a/pi1)*mu1 - (1- (1-a)/pi0)*mu0)}
U   = function(a,y,pi1,mu1,mu0){return((y - mu0 + pi1*(mu1 - mu0))/(a-pi1))}


# ----- True nuisance models

mu0_x = function(x){return(3 + 0.2*x)}
mu1_x = function(x){return(5.5 - 2.1*x)}
tau_x = function(x){mu1_x(x) - mu0_x(x)} # here: 2.5-2.3*X

pi1_x = function(x){return(pnorm(-0.2 + 0.5*x))}

# Simulating the DGP
R2_vals = c(0.05, 0.2, 0.6)
x_low   = -2.5
x_high  = 2.5
corr    = 0.1 

var_X   = (x_high - x_low)^2 / 12 # variance of uniform
var_tau = 2.3^2 * var_X


# Estimated nuisance models

if (correct_pi || correct_both || balanced) {
  pi1_tilde_x = pi1_x
  if (balanced) {
    pi1_x = pi1_tilde_x = function(x){rep(0.5, length(x))}
  }} else {
    pi1_tilde_x = function(x){return(pnorm(-0.3 + 0.3*x))}
  }

if (correct_mu || correct_both) {
  mu0_tilde_x = mu0_x 
  mu1_tilde_x = mu1_x
} else {
  mu0_tilde_x = function(x){return(2.7 + 0.1*x)}
  mu1_tilde_x = function(x){return(5 - 0.05*x)}
  # mu1_tilde_x = function(x){return(15 - 3.5*x)} # very bad mu
  
}


# Candidate CATE models 
tau_hat1_x = tau_x # Good model 2.5-2.3*X
tau_hat2_x = function(x){return(3.5 - 1.3*x)} # tau2
# tau_hat2_x = function(x){return(6.5 - 3.3*x)} # tau3
# tau_hat2_x = function(x){return(3.5 - 0.3*x)} # tau4


## ------- Simulation

nsims = 10000
n_values = c(50, 100, 1000, 10000)

p_IPW = p_DR = p_U = matrix(NA, nrow = length(n_values), ncol = length(R2_vals))

mean_mse_1_IPW = mean_mse_2_IPW = mean_mse_1_DR = mean_mse_2_DR =
  mean_mse_1_U = mean_mse_2_U = mean_pehe_1 = mean_pehe_2 = 
  matrix(NA, nrow = length(n_values), ncol = length(R2_vals))

if(TRUE){
  for(k in 1:length(R2_vals)){
    
    R2 = R2_vals[k]
    
    var_error = var_tau * (1/R2 - 1)
    sigma02 = sigma12 = var_error/(2*(1-corr)) # same sigmas, var_error = 2sigma^2 - 2*corr*sigma^2
    
    cov_mat = matrix(
      c(sigma02, corr*sqrt(sigma02*sigma12),
        corr*sqrt(sigma02*sigma12), sigma12),
      ncol = 2,
      byrow = TRUE)
    
    for(j in 1:length(n_values)){
      
      n = n_values[j]
      n_val = n
      
      mse_1_IPW = mse_2_IPW = mse_1_DR = mse_2_DR = mse_1_U = mse_2_U = numeric(nsims)
      pehe_1 = pehe_2 = numeric(nsims)
      correct_selection_IPW = correct_selection_DR = correct_selection_U = logical(nsims)
      
      for(i in 1:nsims){
        
        ## -------- Validation phase
        
        X_val = runif(n_val, min = x_low, max = x_high)
        
        mu0 = mu0_x(X_val)
        mu1 = mu1_x(X_val)
        tau = mu1 - mu0
        
        pi1 = pi1_x(X_val)
        pi0 = 1 - pi1
        
        
        ## Neyman-Rubin model
        
        epsilon = rmvnorm(n_val, sigma = cov_mat)
        
        a  = rbinom(n_val, 1, pi1)
        y0 = mu0 + epsilon[,1]
        y1 = mu1 + epsilon[,2]
        y  = a*y1 + (1-a)*y0
        
        ## Estimated nuisance values
        
        mu0_tilde = mu0_tilde_x(X_val)
        mu1_tilde = mu1_tilde_x(X_val)
        
        pi1_tilde = pi1_tilde_x(X_val)
        pi0_tilde = 1 - pi1_tilde
        
        
        ## Pseudo-outcomes
        
        z_IPW = IPW(a,y,pi1_tilde,pi0_tilde)
        z_DR  = DR(a,y,pi1_tilde,pi0_tilde,mu1_tilde,mu0_tilde)
        z_U   = U(a,y,pi1_tilde,mu1_tilde,mu0_tilde)
        
        ## -------- CATE estimation models
        
        # Candidate 1: good model
        tau_hat1 = tau_hat1_x(X_val)
        
        ## Candidate 2: estimated INDEPENDENTLY from training sample
        tau_hat2 = tau_hat2_x(X_val) # fixed
        
        
        ## -------- Model selection
        
        
        ## MSEs using pseudo-outcomes
        mse_1_IPW[i] = mean((tau_hat1 - z_IPW)^2) # per simulation
        mse_2_IPW[i] = mean((tau_hat2 - z_IPW)^2)
        
        mse_1_DR[i] = mean((tau_hat1 - z_DR)^2)
        mse_2_DR[i] = mean((tau_hat2 - z_DR)^2)
        
        mse_1_U[i] = mean((tau_hat1 - z_U)^2)
        mse_2_U[i] = mean((tau_hat2 - z_U)^2)
        
        
        ## True PEHE
        pehe_1[i] = mean((tau_hat1 - tau)^2) # per simulation
        pehe_2[i] = mean((tau_hat2 - tau)^2)
        
        
        ## Count of correct PEHE order
        correct_selection_IPW[i] =(mse_1_IPW[i] < mse_2_IPW[i]) ==(pehe_1[i] < pehe_2[i]) # per simulation
        correct_selection_DR[i]  =(mse_1_DR[i] < mse_2_DR[i]) ==(pehe_1[i] < pehe_2[i])
        correct_selection_U[i]   =(mse_1_U[i] < mse_2_U[i]) ==(pehe_1[i] < pehe_2[i])
        
      }
      
      ## MSEs
      mean_mse_1_IPW[j,k] = mean(mse_1_IPW) # per R2 and n
      mean_mse_2_IPW[j,k] = mean(mse_2_IPW)
      
      mean_mse_1_DR[j,k] = mean(mse_1_DR)
      mean_mse_2_DR[j,k] = mean(mse_2_DR)
      
      mean_mse_1_U[j,k] = mean(mse_1_U)
      mean_mse_2_U[j,k] = mean(mse_2_U)
      
      
      ## PEHEs
      mean_pehe_1[j,k] = mean(pehe_1) # per R2 and n
      mean_pehe_2[j,k] = mean(pehe_2)
      
      
      # Probability of correct selection 
      p_IPW[j,k] = mean(correct_selection_IPW) # per R2 and n
      p_DR[j,k]  = mean(correct_selection_DR)
      p_U[j,k]   = mean(correct_selection_U)
    }
  }
}

## --- True PEHE
X_large = runif(100000, x_low, x_high)
PEHE2_true = mean((tau_hat2_x(X_large) - tau_x(X_large))^2)
# PEHE2_true = 18.148 # the above gives this
# PEHE2_true = 3.084 # the above gives 3.084

#### --------- Results

results = data.frame(
  R2 = rep(R2_vals, each = length(n_values))
  ,n = rep(n_values, times = length(R2_vals))
  ,MSE1_IPW = round(as.vector(mean_mse_1_IPW), 3)
  ,MSE2_IPW = round(as.vector(mean_mse_2_IPW), 3)
  ,MSE1_DR = round(as.vector(mean_mse_1_DR), 3)
  ,MSE2_DR = round(as.vector(mean_mse_2_DR), 3)
  ,MSE1_U = round(as.vector(mean_mse_1_U), 3)
  ,MSE2_U = round(as.vector(mean_mse_2_U), 3)
  ,PEHE1 = round(as.vector(mean_pehe_1), 3)
  ,PEHE2 = round(PEHE2_true, 3)
  ,IPW = round(as.vector(p_IPW), 3)
  ,DR = round(as.vector(p_DR), 3)
  ,U = round(as.vector(p_U), 3 )
)
print(results)

#### --------- Theoretical bias and variance

N_theory = 1000000

theory_results = matrix(
  NA,
  nrow = length(R2_vals),
  ncol = 7
)

colnames(theory_results) = c(
  "R2",
  "BiasSq_IPW", "Var_IPW",
  "BiasSq_DR",  "Var_DR",
  "BiasSq_U",   "Var_U"
)

for(k in 1:length(R2_vals)) {
  
  R2 = R2_vals[k]
  
  var_error = var_tau * (1/R2 - 1)
  sigma02 = sigma12 = var_error/(2*(1-corr))
  
  X = runif(N_theory, min = x_low, max = x_high)
  
  ## True nuisance models
  
  mu0 = mu0_x(X)
  mu1 = mu1_x(X)
  
  pi1 = pi1_x(X)
  pi0 = 1 - pi1
  
  
  ## Estimated nuisance models
  
  mu0_tilde = mu0_tilde_x(X)
  mu1_tilde = mu1_tilde_x(X)
  
  pi1_tilde = pi1_tilde_x(X)
  pi0_tilde = 1 - pi1_tilde
  
  delta1 = mu1 - mu1_tilde
  delta0 = mu0 - mu0_tilde
  
  ## ---------- IPW
  
  bias_IPW_cond = (pi1 - pi1_tilde) * (mu1/pi1_tilde + mu0/pi0_tilde)
  var_IPW_cond  =  pi1 * sigma12 / pi1_tilde^2 + pi0 * sigma02 / pi0_tilde^2 + pi1*pi0 *(mu1/pi1_tilde + mu0/pi0_tilde)^2
  
  ## ---------- DR
  
  bias_DR_cond  = (pi1 - pi1_tilde) *  (delta1/pi1_tilde + delta0/pi0_tilde)
  var_DR_cond   =  pi1*sigma12/pi1_tilde^2 + pi0*sigma02/pi0_tilde^2 + pi1*pi0 *(delta1/pi1_tilde + delta0/pi0_tilde)^2
  
  ## ---------- U
  
  bias_U_cond   = (pi1 - pi0_tilde) * (delta1/pi0_tilde + delta0/pi1_tilde)
  var_U_cond    =  pi1*sigma12/pi0_tilde^2 + pi0*sigma02/pi1_tilde^2 + pi1*pi0*(delta1/pi0_tilde + delta0/pi1_tilde)^2
  
  theory_results[k,] = c(
    R2,
    mean(bias_IPW_cond^2),
    mean(var_IPW_cond),
    mean(bias_DR_cond^2),
    mean(var_DR_cond),
    mean(bias_U_cond^2),
    mean(var_U_cond)
  )
}

theory_results = data.frame(
  R2              = round(theory_results[,1], 3),
  BiasSq_IPW      = round(theory_results[,2], 3),
  Var_IPW         = round(theory_results[,3], 3),
  BiasSq_DR       = round(theory_results[,4], 3),
  Var_DR          = round(theory_results[,5], 3),
  BiasSq_U        = round(theory_results[,6], 3),
  Var_U           = round(theory_results[,7], 3)
)

print(theory_results)

# ---- Plot of CATE models
X_grid <- seq(x_low, x_high, length.out = 500)

tau_hat2_x <- function(x) 3.5 - 1.3*x
tau_hat4_x <- function(x) 6.5 - 3.3*x
tau_hat3_x <- function(x) 3.5 - 0.3*x

ylim_range <- range(
  tau_x(X_grid),
  tau_hat2_x(X_grid),
  tau_hat3_x(X_grid),
  tau_hat4_x(X_grid)
)

plot(
  X_grid, tau_x(X_grid),
  type = "l",
  lwd = 3,
  col = "black",
  ylim = ylim_range,
  xlab = "Covariate X",
  ylab = expression(tau(x)),
  bty = "l",
  las = 1,
  cex.lab = 1.2,
  cex.axis = 1.1
)

grid(col = "grey90")

lines(X_grid, tau_hat2_x(X_grid), lwd = 3, col = "red", lty = 2)  # orange
lines(X_grid, tau_hat3_x(X_grid), lwd = 3, col = "#009E73", lty = 2)  # bluish green
lines(X_grid, tau_hat4_x(X_grid), lwd = 3, col = "#0072B2", lty = 2)  # blue

legend("topright",legend = c(
  expression(tau(x)),
  expression(hat(tau)[2](x)),
  expression(hat(tau)[3](x)),
  expression(hat(tau)[4](x))
),
col = c("black","red","#009E73","#0072B2"),
lwd = c(3, 3, 3, 3),
lty = c(1, 2, 2, 2),
bty = "n",
cex = 1.1
)
\end{minted}