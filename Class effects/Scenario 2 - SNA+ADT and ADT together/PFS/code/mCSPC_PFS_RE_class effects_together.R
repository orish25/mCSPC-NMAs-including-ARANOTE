# Based on P Orishaba proportional hazards NMA script for FE OS
# Adapted to include correlation between STAMPEDE hazard ratios
# Howard Thom 30-Dec-2023


# Load the R2OpenBUGS package
library(R2OpenBUGS)
library(readxl)

#Load data
mCSPC_PFS_class_effects_together <- read_excel("Class effects/Scenario 2 - SNA+ADT and ADT together/PFS/data/mCSPC PFS class effects together.xlsx")

# Random effects model
model_normal_identity_re <- function()
{
  for(i in 1:ns){ # LOOP THROUGH STUDIES
    
    var[i] <- pow(se[i,2],2) # calculate variances
    prec[i] <- 1/var[i] # set precisions
    y[i,2] ~ dnorm(theta[i],prec[i]) # normal likelihood
    theta[i] <- delta[i] # model for linear predictor
    dev[i] <- (y[i,2]-theta[i])*(y[i,2]-theta[i])*prec[i] #Deviance contribution
    
    delta[i] ~ dnorm(md[i], tau) # trial-specific LOR distributions
    md[i] <- d[t[i,2]] - d[t[i,1]] # mean of treat effects distributions (with multi-arm trial correction)
  }
  totresdev <- sum(dev[]) #Total Residual Deviance
  
 
  d[1] <- 0 # ADT remains reference and on its own
 
  
  # Link doublet and triplet treatment effects to their classes
  for (k in 1:n_doublets) {
    d[doublet_indices[k]] ~ dnorm(doublet_mean, doublet_tau)
  }
  for (k in 1:n_triplets) {
    d[triplet_indices[k]] ~ dnorm(triplet_mean, triplet_tau)
  } 
  for (k in 1:n_doc) {
    d[doc_indices[k]] ~ dnorm(doc_mean, doc_tau)
  } 
  for (k in 1:n_adt) {
    d[adt_indices[k]] ~ dnorm(adt_mean, adt_tau)
  }
  
  
  # Informative prior on heterogeneity variance - LN(−3.52, 1.61^2 ) Turner 2019 - composite (mortality or morbidity)
  het.var.prec <- pow(1.61, -2) # code for 1/(1.41*1.41)
  het.var ~ dlnorm(-3.52, het.var.prec) #lognormal distribution
  tau <- pow(het.var, -1)
  
  
  # Define priors for the class effects
  doublet_mean ~ dnorm(0, 0.0001)
  triplet_mean ~ dnorm(0, 0.0001)
  doc_mean ~ dnorm(0, 0.0001)
  adt_mean ~ dnorm(0, 0.0001)
  doublet_tau <- pow(doublet_sd, -2) 
  doublet_sd ~ dunif(0, 5) 
  triplet_tau <- pow(triplet_sd, -2) 
  triplet_sd ~ dunif(0, 5) 
  doc_tau <- pow(doc_sd, -2) 
  doc_sd ~ dunif(0, 5) 
  adt_tau <- pow(adt_sd, -2) 
  adt_sd ~ dunif(0, 5)
  
  
  # ranking on relative scale                  
  for (k in 1:nt) {
    rk[k] <- nt+1-rank(d[],k) # assumes events are "good"
    #rk[k] <- rank(d[],k) # assumes events are "bad"
    best[k] <- equals(rk[k],1) #calculate probability that treat k is best
    for (h in 1:nt){ prob[h,k] <- equals(rk[k],h) } # calculates probability that treat k is h-th best
  }
}

# Normal likelihood, identity link, fixed effects
# With adjustment for Multiarm multistage (MAMS) design
# Assumes only a single MAMS trial with na_mams arms
# Data are
# y_mams
# prec_mams (precision matrix for all arms of MAMS trial)
# t_mams
# na_mams (number of arms in the MAMS trial)


model_mams_adjust_re <- function()
{
  # Non-MAMS designs analysed as usual
  for(i in 1:ns){ # LOOP THROUGH STUDIES
    
    var[i] <- pow(se[i,2],2) # calculate variances
    prec[i] <- 1/var[i] # set precisions
    y[i,2] ~ dnorm(theta[i],prec[i]) # normal likelihood
    theta[i] <- delta[i] # model for linear predictor
    dev[i] <- (y[i,2]-theta[i])*(y[i,2]-theta[i])*prec[i] #Deviance contribution
    
    delta[i] ~ dnorm(md[i], tau) # trial-specific LOR distributions
    md[i] <- d[t[i,2]] - d[t[i,1]] # mean of treat effects distributions (with multi-arm trial correction)
  }
  
  
  # MAMS designs
  y_mams[1:na_mams] ~ dmnorm(theta_mams[], prec_mams[ , ])
  for(k in 1:na_mams) {
    theta_mams[k] <- delta_mams[k]
      delta_mams[k] ~ dnorm(md_mams[k], tau)
      md_mams[k] <- d[t_mams[k,2]]-d[t_mams[k,1]]
    dev_mams[k] <-
      (y_mams[k]-theta_mams[k]) * (y_mams[k]-theta_mams[k]) * prec_mams[k, k] #Deviance contribution
  }
  
  # Total residual deviance is sum of non-MAMS and MAMS contributions
  totresdev <- sum(dev[]) + sum(dev_mams[])
  
  
  d[1] <- 0 # ADT remains reference and on its own
  
  
  for (k in 1:n_doublets) {
    d[doublet_indices[k]] ~ dnorm(doublet_mean, doublet_tau)
  }
  for (k in 1:n_triplets) {
    d[triplet_indices[k]] ~ dnorm(triplet_mean, triplet_tau)
  } 
  for (k in 1:n_doc) {
    d[doc_indices[k]] ~ dnorm(doc_mean, doc_tau)
  } 
  for (k in 1:n_adt) {
    d[adt_indices[k]] ~ dnorm(adt_mean, adt_tau)
  }
  
  # Informative prior on heterogeneity variance - LN(−3.52, 1.61^2 ) Turner 2019 - composite (mortality or morbidity)
  het.var.prec <- pow(1.61, -2) # code for 1/(1.41*1.41)
  het.var ~ dlnorm(-3.52, het.var.prec) #lognormal distribution
  tau <- pow(het.var, -1)
  
  
  # Define priors for the class effects
  doublet_mean ~ dnorm(0, 0.0001)
  triplet_mean ~ dnorm(0, 0.0001)
  doc_mean ~ dnorm(0, 0.0001)
  adt_mean ~ dnorm(0, 0.0001)
  doublet_tau <- pow(doublet_sd, -2) 
  doublet_sd ~ dunif(0, 5) 
  triplet_tau <- pow(triplet_sd, -2) 
  triplet_sd ~ dunif(0, 5) 
  doc_tau <- pow(doc_sd, -2) 
  doc_sd ~ dunif(0, 5) 
  adt_tau <- pow(adt_sd, -2) 
  adt_sd ~ dunif(0, 5)
  
  # ranking on relative scale                  
  for (k in 1:nt) {
    rk[k] <- nt+1-rank(d[],k) # assumes events are "good"
    #rk[k] <- rank(d[],k) # assumes events are "bad"
    best[k] <- equals(rk[k],1) #calculate probability that treat k is best
    for (h in 1:nt){ prob[h,k] <- equals(rk[k],h) } # calculates probability that treat k is h-th best
  }
}



# Function to generate summary statistics using coda from MCMC simulations
summary_stats <- function(x, n_digits = 2, med = FALSE)
{
  if(med){
    return(paste0(format(median(x), digits = n_digits, nsmall = n_digits), " (", 
                  format(quantile(x, probs = c(0.025)), digits = n_digits, nsmall = n_digits), ", ", 
                  format(quantile(x, probs = c(0.975)), digits = n_digits, nsmall = n_digits), ")"))
  }else{
    return(paste0(format(mean(x), digits = n_digits, nsmall = n_digits)," (",
                  format(quantile(x, probs = c(0.025)), digits = n_digits, nsmall = n_digits),", ",
                  format(quantile(x, probs = c(0.975)), digits = n_digits, nsmall = n_digits),")"))
  }
}

# Function to generate cross relative treatment effects comparison table
# using the d (e.g. log odds, mean differences) from R2OpenBUGS NMA models
cross_effect <- function(bugs_object, t_names, med = FALSE, exp = TRUE)
{
  effect_table <- matrix(NA, nrow = length(t_names), ncol = length(t_names))
  rownames(effect_table) <- colnames(effect_table) <- t_names
  for(i in 2:length(t_names))
  {
    # If the results need to be exponentiated (e.g. for odds ratios or hazard ratios)
    if(exp) {
      # Comparisons with reference
      effect_table[i, 1] <- summary_stats(exp(bugs_object$sims.array[, , 
                                                                     grep("d", rownames(bugs_object$summary))[i - 1]]), med = med)
      effect_table[1, i] <- summary_stats(exp(-bugs_object$sims.array[, , 
                                                                      grep("d", rownames(bugs_object$summary))[i - 1]]), med = med)
      for(j in 2:length(t_names))
      {
        effect_table[i, j] <- summary_stats(exp(
          bugs_object$sims.array[, , grep("d", rownames(bugs_object$summary))[i - 1]]-
            bugs_object$sims.array[, , grep("d", rownames(bugs_object$summary))[j - 1]]
        ), med = med)			
      }  
    } else {
      # If results do not need to be exponentiated (e.g. for mean differences)
      effect_table[i, 1] <- summary_stats(bugs_object$sims.array[, , 
                                                                 grep("d", rownames(bugs_object$summary))[i - 1]], med = med)
      effect_table[1, i] <- summary_stats(-bugs_object$sims.array[, , 
                                                                  grep("d", rownames(bugs_object$summary))[i - 1]], med = med)
      for(j in 2:length(t_names))
      {
        effect_table[i, j] <- summary_stats(
          bugs_object$sims.array[, , grep("d", rownames(bugs_object$summary))[i - 1]]-
            bugs_object$sims.array[, , grep("d", rownames(bugs_object$summary))[j - 1]]
          , med = med)			
      }
    }
    
  }
  for(i in 1:length(t_names))effect_table[i, i] <- t_names[i]
  
  return(effect_table)
}

draw.rankogram<-function(bugs.object, bugs.data, t.names, cumulative=FALSE)
{
  # Ranking probability indices
  prob.indices<-grep("prob",rownames(bugs.object$summary))
  
  # Probability that each treatment takes each rank plus cumulative
  rank.probs<-rank.cumprobs<-matrix(NA,nrow=bugs.data$nt,ncol=bugs.data$nt)
  # SUCRA	
  sucra<-rep(NA,bugs.data$nt)
  names(sucra)<-rownames(rank.cumprobs)<-rownames(rank.probs)<-t.names
  colnames(rank.cumprobs)<-colnames(rank.probs)<-paste("Rank",c(1:bugs.data$nt))
  plot(c(0,0),col=0,xlim=c(1,bugs.data$nt),ylim=c(0,1),xlab="Rank",ylab="Probability")
  
  for(i in 1:bugs.data$nt)
  {
    # prob[k,i] is probability treatment i is kth best
    rank.probs[i,]<-bugs.object$summary[prob.indices,"mean"][c(0:(bugs.data$nt-1))*bugs.data$nt+i]
    rank.cumprobs[i,]<-cumsum(rank.probs[i,])
    sucra[i]<-(1/(bugs.data$nt-1))*sum(rank.cumprobs[i,1:bugs.data$nt-1])
    if(!cumulative){
      lines(rank.probs[i,],col=i,lty=i,lwd=3)
    }
    if(cumulative){
      lines(rank.cumprobs[i,],col=i,lty=i,lwd=2)
    }
  }
  if(!cumulative){
    legend("topright",legend=t.names,lwd=3,col=c(1:bugs.data$nt),lty=c(1:bugs.data$nt), cex = 0.3)
  }
  if(cumulative){	
    legend("bottomright",legend=t.names,lwd=2,col=c(1:bugs.data$nt),lty=c(1:bugs.data$nt), cex = 0.3)
  }
  
  return("sucra"=sucra)
}



calculate_sucra <- function(bugs_object, bugs_data, t_names)
{
  # Ranking probability indices
  prob.indices <- grep("prob", rownames(bugs_object$summary))
  
  # Probability that each treatment takes each rank plus cumulative
  rank_probs <- rank_cumprobs <- matrix(NA, nrow = bugs_data$nt, ncol = bugs_data$nt)
  # SUCRA	
  sucra <- rep(NA, bugs_data$nt)
  names(sucra) <- rownames(rank_cumprobs) <- rownames(rank_probs) <- t_names
  colnames(rank_cumprobs) <- colnames(rank_probs) <- paste("Rank", c(1:bugs_data$nt))
  for(i in 1:bugs_data$nt)
  {
    # prob[k, i] is probability treatment i is kth best
    rank_probs[i, ] <- bugs_object$summary[prob.indices, "mean"][c(0:(bugs_data$nt - 1))*bugs_data$nt+i]
    rank_cumprobs[i, ] <- cumsum(rank_probs[i, ])
    sucra[i] <- (1/(bugs_data$nt - 1))*sum(rank_cumprobs[i, 1:bugs_data$nt - 1])
  }
  
  return("sucra" = sucra)
}

# Number of MCMC chains and samples
n_chains <- 3
num_sims <- 50000 * n_chains 
burn_in <- 50000 * n_chains	

# Define the bugs data 
# also, to get the correct number of dimensions is good to use a "comparator" arm with 0 for the lhr and the se
ns <- nrow(mCSPC_PFS_class_effects_together)
t  <- array(c(mCSPC_PFS_class_effects_together$t1, mCSPC_PFS_class_effects_together$t2), dim = c(ns, 2)) 
nt <- max(t) 
y  <- array(c(rep(0, ns), mCSPC_PFS_class_effects_together$y), dim = c(ns, 2))
se <- array(c(rep(0, ns), mCSPC_PFS_class_effects_together$se), dim = c(ns, 2))

study_names <- gsub("#", "", mCSPC_PFS_class_effects_together$`#ID`)
rownames(t) <- rownames(y) <- rownames(se) <- study_names


# Separate out the STAMPEDE/MAMS studies
mams_indices <- grep("STAMPEDE", rownames(y))
# Data for the MAMS trials
y_mams <- y[mams_indices, 2]
se_mams <- se[mams_indices, ] # Not used as SE may not be correct and need covariance
t_mams <- t[mams_indices, ]
na_mams <- length(y_mams)
# Data for the non-MAMS trials (analysed as usual)
y_non_mams <- y[-mams_indices, ]
se_non_mams <- se[-mams_indices, ]
t_non_mams <- t[-mams_indices, ] 
ns_non_mams <- dim(y_non_mams)[1]

# Covariance matrix for the MAMS trial
# From Section 4.3 of the SAP (FFS/PFS can be found there as well)
var_mams <- matrix(c(0.00810098, 0.00296, 0.00342,
                     0.00296, 0.00538584, 0.00131,
                     0.00342, 0.00131, 0.01905604),
                   nrow = 3)
# Inverse of covariance matrix is precision
prec_mams <- solve(var_mams)


# Bugs data for unadjusted model
bugs_data <- list(
  y = y,
  se = se,
  t = t,
  ns = ns, 
  nt = nt,
  doublet_indices = c(2, 5, 6, 7),
  triplet_indices = c(3, 9, 10),
  doc_indices = c(4, 11),
  adt_indices = c(1, 8),
  n_doublets = 4,
  n_triplets = 3,
  n_doc = 2,
  n_adt = 2)

# Bugs data for adjusted model
bugs_data_mams <- list(
  y = y_non_mams,
  se = se_non_mams,
  t = t_non_mams,
  ns = ns_non_mams, 
  y_mams = y_mams,
  prec_mams = prec_mams,
  t_mams = t_mams,
  na_mams = na_mams,
  nt = nt,
  doublet_indices = c(2, 5, 6, 7),
  triplet_indices = c(3, 9, 10),
  doc_indices = c(4, 11),
  adt_indices = c(1, 8),
  n_doublets = 4,
  n_triplets = 3,
  n_doc = 2,
  n_adt = 2)

# Create initial values for MCMC simulation 
# initial values according to the number of parameters
# These are the same for both adjusted and unadjusted models
inits1 <- list(d=c( NA, rep(0, nt - 1)), het.var= 1,
               doublet_sd = 0.5,
               triplet_sd = 0.5,
               doc_sd = 0.5,
               adt_sd = 0.5,
               doublet_mean = 0,
               triplet_mean = 0,
               doc_mean = 0,
               adt_mean = 0)
inits2 <- list(d=c( NA, rep(-1, nt - 1)), het.var = 2,
               doublet_sd = 0.1,
               triplet_sd = 0.1,
               doc_sd = 0.1,
               adt_sd = 0.1,
               doublet_mean = -1,
               triplet_mean = -1,
               doc_mean = -1,
               adt_mean = -1)
inits3 <- list(d=c( NA, rep(2, nt - 1)), het.var = 0.5,
               doublet_sd = 1,
               triplet_sd = 1,
               doc_sd = 1,
               adt_sd = 1,
               doublet_mean = 2,
               triplet_mean = 2,
               doc_mean = 2,
               adt_mean = 2)
bugs_inits <- list(inits1, inits2, inits3)

# Call OpenBUGS

bugs_object_re <- bugs(data = bugs_data, inits = bugs_inits,
                       parameters.to.save = c("d", "totresdev", "doublet_mean", "triplet_mean", "doc_mean", "adt_mean","doublet_sd", "triplet_sd", "doc_sd", "adt_sd", "rk", "best", "prob"),
                       model = model_normal_identity_re, clearWD = TRUE, 
                       summary.only = FALSE,
                       n.iter = (num_sims + burn_in), n.burnin = burn_in,
                       n.chains = n_chains, bugs.seed = 1 ,debug = FALSE)

bugs_object_re_mams <- bugs(data = bugs_data_mams, inits = bugs_inits,
                            parameters.to.save = c("d", "totresdev", "doublet_mean", "triplet_mean", "doc_mean", "adt_mean", "doublet_sd", "triplet_sd", "doc_sd", "adt_sd", "rk", "best", "prob"),
                            model = model_mams_adjust_re, clearWD = TRUE, 
                            summary.only = FALSE,
                            n.iter = (num_sims + burn_in), n.burnin = burn_in,
                            n.chains = n_chains, bugs.seed = 1 ,debug = FALSE)


# Look at the raw bugs_object
bugs_object_re$DIC
# There is a difference but it is not huge
# Not that totresdev and DIC can't be compared as data are different
bugs_object_re$summary[, c("mean", "2.5%", "97.5%")]
bugs_object_re_mams$summary[, c("mean", "2.5%", "97.5%")]

# Format the odds ratios
cross_meandiff_re_pfs_all_merged <- cross_effect(bugs_object = bugs_object_re_mams, t_names = c("ADT", "DAR+ADT", "DAR+DOC+ADT", "DOC+ADT", "ENZ+ADT", "ABI+ADT", "APA+ADT", "SNA+ADT", "ABI+DOC+ADT", "ENZ+DOC+ADT", "SNA+DOC+ADT"), med = TRUE, exp = TRUE)

#Save output files------------------------
library(openxlsx)
t_names <- c("ADT", "DAR+ADT", "DAR+DOC+ADT", "DOC+ADT", "ENZ+ADT", "ABI+ADT", 
             "APA+ADT", "SNA+ADT", "ABI+DOC+ADT", "ENZ+DOC+ADT", "SNA+DOC+ADT")

# Helper: pull one row of the bugs summary by parameter name -----------------
get_par <- function(bugs_object, par) bugs_object$summary[par, , drop = FALSE]

export_bugs_results <- function(bugs_object, bugs_data, t_names, cross_table,
                                file_stem, outcome_label = "PFS") {
  
  nt  <- bugs_data$nt
  sm  <- bugs_object$summary
  fmt <- function(x, d = 3) formatC(x, format = "f", digits = d)
  
  # 1. Save the entire bugs object (reload later with readRDS) --------------
  saveRDS(bugs_object, file = paste0(file_stem, "_bugs_object.rds"))
  
  # Sheet 1: cross effects table (kept exactly as before)
  sheet_cross <- as.data.frame(cross_table)
  sheet_cross <- cbind(Treatment = rownames(sheet_cross), sheet_cross)
  
  # Sheet 2: model fit and run settings
  sheet_fit <- data.frame(
    Metric = c("DIC", "pD", "Mean deviance", "Total residual deviance (mean)",
               "Number of chains", "Iterations per chain (incl. burn-in)",
               "Burn-in per chain", "Posterior samples saved"),
    Value = c(bugs_object$DIC, bugs_object$pD, bugs_object$mean$deviance,
              sm["totresdev", "mean"], bugs_object$n.chains, bugs_object$n.iter,
              bugs_object$n.burnin, bugs_object$n.sims)
  )
  
  # Sheet 3: relative effects vs reference (log scale and HR scale)
  d_names <- paste0("d[", 2:nt, "]")
  d_sm <- sm[d_names, , drop = FALSE]
  sheet_rel <- data.frame(
    Treatment = t_names[2:nt],
    Comparator = t_names[1],
    `log HR mean` = d_sm[, "mean"],
    `log HR sd`   = d_sm[, "sd"],
    `log HR 2.5%` = d_sm[, "2.5%"],
    `log HR 97.5%` = d_sm[, "97.5%"],
    `HR median` = exp(d_sm[, "50%"]),
    `HR 2.5%`   = exp(d_sm[, "2.5%"]),
    `HR 97.5%`  = exp(d_sm[, "97.5%"]),
    `HR (95% CrI)` = paste0(fmt(exp(d_sm[, "50%"]), 2), " (",
                            fmt(exp(d_sm[, "2.5%"]), 2), ", ",
                            fmt(exp(d_sm[, "97.5%"]), 2), ")"),
    Rhat = d_sm[, "Rhat"],
    n.eff = d_sm[, "n.eff"],
    check.names = FALSE, row.names = NULL
  )
  
  # Sheet 4: ranks and SUCRA
  sucra <- calculate_sucra(bugs_object, bugs_data, t_names)
  rk <- sm[paste0("rk[", 1:nt, "]"), , drop = FALSE]
  best <- sm[paste0("best[", 1:nt, "]"), "mean"]
  
  sheet_rank <- data.frame(
    Treatment = t_names,
    SUCRA = as.numeric(sucra),
    `Mean rank` = rk[, "mean"],
    `Median rank` = rk[, "50%"],
    `Rank 2.5%` = rk[, "2.5%"],
    `Rank 97.5%` = rk[, "97.5%"],
    `Mean rank (95% CrI)` = paste0(fmt(rk[, "mean"]), " (", fmt(rk[, "2.5%"]), ", ",
                                   fmt(rk[, "97.5%"]), ")"),
    `P(best)` = best,
    Rhat = rk[, "Rhat"],
    check.names = FALSE, row.names = NULL
  )
  sheet_rank <- sheet_rank[order(-sheet_rank$SUCRA), ]
  
  # Sheet 5: rank probability matrix (rows = treatments, columns = rank)
  rank_probs <- sapply(1:nt, function(h)
    sapply(1:nt, function(k) sm[paste0("prob[", h, ",", k, "]"), "mean"]))
  rownames(rank_probs) <- t_names
  colnames(rank_probs) <- paste("Rank", 1:nt)
  sheet_probs <- cbind(Treatment = t_names, as.data.frame(rank_probs))
  
  # Sheet 6: complete bugs summary (all monitored parameters)
  sheet_full <- cbind(Parameter = rownames(sm), as.data.frame(sm))
  
  wb_list <- list(
    "Cross effects (HR)"    = sheet_cross,
    "Model fit"             = sheet_fit,
    "Relative effects"      = sheet_rel,
    "Ranks and SUCRA"       = sheet_rank,
    "Rank probabilities"    = sheet_probs,
    "Full bugs summary"     = sheet_full
  )
  
  write.xlsx(wb_list, file = paste0(file_stem, "_results.xlsx"),
             colWidths = "auto", headerStyle = createStyle(textDecoration = "bold"))
  
  invisible(wb_list)
}

# Run for the base case (MAMS-adjusted) model --------------------------------
export_bugs_results(
  bugs_object = bugs_object_re_mams,
  bugs_data   = bugs_data_mams,
  t_names     = t_names,
  cross_table = cross_meandiff_re_pfs_all_merged,
  file_stem   = "Class effects/Scenario 2 - SNA+ADT and ADT together/PFS/output/cross_meandiff_re_pfs_all_merged"
)


calculate_sucra(bugs_object = bugs_object_re, bugs_data = bugs_data, t_names = c("ADT", "DAR+ADT", "DAR+DOC+ADT", "DOC+ADT", "ENZ+ADT", "ABI+ADT", "APA+ADT", "SNA+ADT", "ABI+DOC+ADT", "ENZ+DOC+ADT", "SNA+DOC+ADT"))
calculate_sucra(bugs_object = bugs_object_re_mams, bugs_data = bugs_data_mams, t_names = c("ADT", "DAR+ADT", "DAR+DOC+ADT", "DOC+ADT", "ENZ+ADT", "ABI+ADT", "APA+ADT", "SNA+ADT", "ABI+DOC+ADT", "ENZ+DOC+ADT", "SNA+DOC+ADT"))

# Define your treatment names
treatment_names <- c("ADT", "DAR+ADT", "DAR+DOC+ADT", "DOC+ADT", "ENZ+ADT", "ABI+ADT", "APA+ADT", "SNA+ADT", "ABI+DOC+ADT", "ENZ+DOC+ADT", "SNA+DOC+ADT")

# Call the function to draw rankograms
sucra_values <- draw.rankogram(bugs_object_re, bugs_data, treatment_names, cumulative = TRUE)
sucra_values_mams <- draw.rankogram(bugs_object_re_mams, bugs_data_mams, treatment_names, cumulative = TRUE)


print(sucra_values_mams)




# Extract the samples for the desired parameters
samples <- bugs_object_re_mams$sims.array[, , c("triplet_mean", "doublet_mean", 
                                                "doc_mean", "adt_mean", "doublet_sd", 
                                                "triplet_sd", "doc_sd", "adt_sd")]

# Flatten the samples into a matrix with 1000 rows (randomly sampling if needed)
set.seed(123)  # For reproducibility
sample_indices <- sample(1:dim(samples)[1], size = 1000, replace = FALSE)
#samples_flattened <- samples[sample_indices, , drop = TRUE]

samples_flattened <- samples[sample_indices, , ]


# Save the samples to a CSV file
write.csv(samples_flattened, file = "Class effects/Scenario 2 - SNA+ADT and ADT together/PFS/output/MCMC_samples_scenario2_PFS_RE.csv", row.names = FALSE)



# Extract the posterior samples for treatment effects (log hazard ratios)
samples_d <- bugs_object_re_mams$sims.array[, , grep("^d\\[", rownames(bugs_object_re_mams$summary))]

# Flatten the samples into a matrix with 1000 rows (randomly sampling if needed)
set.seed(123)  # For reproducibility
sample_indices_d <- sample(1:dim(samples_d)[1], size = 1000, replace = FALSE)

samples_flattened_d <- samples_d[sample_indices_d, , ]


# Save the samples to a CSV file
write.csv(samples_flattened_d, file = "Class effects/Scenario 2 - SNA+ADT and ADT together/PFS/output/MCMC_samples_scenario2_PFS_RE_d.csv", row.names = FALSE)


