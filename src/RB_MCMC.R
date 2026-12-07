require(here)
source(here("src/Packages.R"), keep.source = TRUE)
source(here("src/Utils.R"), keep.source = TRUE)
source(here("src/sample_tau.R"), keep.source = TRUE)
source(here("src/sample_thetas.R"), keep.source = TRUE)
source(here("src/sample_lambdas.R"), keep.source = TRUE)
source(here("src/sample_Sigma.R"), keep.source = TRUE)
source(here("src/sample_alphas.R"), keep.source = TRUE)
source(here("src/sample_betas.R"), keep.source = TRUE)
source(here("src/sample_eta.R"), keep.source = TRUE)
source(here("src/sample_psi.R"), keep.source = TRUE)
source(here("src/sample_sigma2.R"), keep.source = TRUE)
total_iter = 1000
burnin = 1
thinning  = 10
par(mfrow = c(1, 3))
# MCMC Sampler for all the parameters -----
RB_MCMC <- function(total_iter, burnin, thinning, 
                    X, init, hyper, plot_file = "mcmc.pdf"){
  # total_iter : --> total number of iterations for the sampler
  # burnin : --> burnin for the chain
  # thinning: --> how much thinning do we apply
  # X: --> array of size K x p x n (where K is the number of lanmdarks, p the dimension and n the number of observations)
  # init_param --> starting values for the parameters (it depends on how we decide to build the order)
  # hyper --> list of all the hyperparameters 
  
  init_env <- as.environment(init)
  hyper_env <- as.environment(hyper)
  hyper_env$Sigma_gamma_inv <-  (1/init_env$tau[1])*hyper_env$K_gamma1 + 
    (1/init_env$tau[2])*hyper_env$K_gamma2
  hyper_env$U_lambda <- t(chol(hyper_env$Sigma_gamma_inv))
  #init_env$gammas <- hyper_env$A_bar %*% init_env$betas
  mcmc_iter <- floor((total_iter - burnin)/thinning) # how many iterations do we need to save?
  total_steps <- burnin + (mcmc_iter - 1) * thinning
  #pbar <- cli_progress_bar(total = total_steps)
  k_l <- dim(X)[1] # number of landmarks
  n <- init$n
  output <- create_output(mcmc_iter, k_l, init$n, hyper$degree + hyper$n_basis) # create the output list
  # pb <- txtProgressBar(min = 1, max = mcmc_iter, style = 3, char = "*")
  pbar <- cli_progress_bar(
    name = "MCMC Sampler",
    total = total_steps,
    type = "iterator",
    format = "{cli::pb_name} {cli::pb_bar} {cli::pb_percent} | ETA: {cli::pb_eta} | Time Elapsed: {cli::pb_elapsed}"
  )
  thin <- burnin
  mean_constructor(hyper_env$n_basis, hyper_env$degree, init_env, hyper_env, X) # construct the mean configuration

  burn  = TRUE
  hyper_env$B_sim <- Basis_Construction(init_env$thetas, hyper_env$n_basis, hyper_env$degree)
  hyper_env$log_lik <- log_density(init_env)
  if (!is.null(dev.list())) {
    dev.off() 
  }
  par(mfrow = c(1, 3))
  #init_env$z <- 1
  # z_temp <- numeric(thin)
  candidate <- list()
  candidate$B_cand <- hyper_env$B_sim
  candidate$r_cand <- init_env$r
  candidate$mean_cand <- init_env$mean
  candidate$S_mat_cand <- hyper_env$S_mat
  candidate$D_p_cand <- hyper_env$D_p
  candidate$D_P_S_cand <- candidate$S_mat_cand %*% candidate$D_p_cand
  candidate$W_cand <- init_env$W
  candidate$SW_cand <- hyper_env$SW
  candidate$app_cand <- sweep(candidate$SW_cand, MARGIN = c(1, 2), STATS = candidate$mean_cand, FUN = "+")
  candidate$val <- 0
  candidate <- as.environment(candidate)
  X_pred <- X
  for (i in 1:mcmc_iter) {
    
    for (j in 1:thin) {
      #print(j)
      hyper_env$t <- hyper_env$t + 1
      cli_progress_update(id = pbar, inc = 1)
      #print(init_env$mean)
      sample_tau(init_env, hyper_env, burn) 
      sample_beta(init_env, hyper_env,candidate,X)
      sample_theta_logit_normal(init_env, hyper_env, candidate, X)
      # sample_z(init_env, hyper_env, X)
      sample_sigma2_ig(init_env, hyper_env, X)
      sample_psi(init_env, hyper_env, X)
      # check_state(init_env, hyper_env, X, tag = "NA")
      # #sample_sigma2(init_env, hyper_env, X, burn = burn)
      # check_state(init_env, hyper_env, X, tag = "NA")
      hyper_env$log_lik <- log_density(init_env)
      
      #print(init_env$mean)
      for (indice in 1:n) {
        #sample_eta(init_env, hyper_env, indice, X) 
        sample_lambda_eta(init_env, hyper_env, indice, X, burn)
      }
      hyper_env$log_lik <- log_density(init_env)
      
      # for (y in 1:n) {
      #   hyper_env$log_lik_a[y] <- eval_log_lik_alpha(log(init_env$alphas[y]), hyper_env, init_env, k_l, X, y)$log_lik
      # 
      # }
      sample_alpha(init_env, hyper_env, X, k_l, burn)
      # hyper_env$a_sigma_post <- hyper_env$a_sigma + (k_l - 3)
      # hyper_env$b_sigma_post <- hyper_env$b_sigma + tr(t(init_env$W) %*% hyper_env$S_mat %*% init_env$W)/2
      # init_env$sigma_2 <- rinvgamma(n = 1, shape = hyper_env$a_sigma_post, scale = hyper_env$b_sigma_post)
      #sample_phi(init_env, hyper_env, X, burn = TRUE)
      sample_Sigma(init_env, hyper_env, k_l)

      if (i == 1 & j %% 100 == 0) {
        # cli_inform(paste0("\n[Burn-in - Iterazione globale: ", hyper$t, "]"))
        #print(hyper_env$a_aver_a/hyper_env$t)
        # print(init$Sigma)
        # print(init_env$tau)
        #print(init_env$betas)
        # print(hyper_env$Eigen_vector_null%*%init_env$betas)
        # print(init_env$Sigma)
        # print(init_env$alphas)
        # print(init_env$thetas)
        # print(init_env$C)
        # #print(init_env$thetas_sorted)
        # #print(init_env$lambdas)
        # #print(init_env$alphas)
        # print(hyper_env$tau_acc/j)
        # print(init_env$tau)
        print(init_env$Sigma)
        # #print(init_env$eta)
        # print(hyper_env$lambda_acc/j)
        # print(hyper_env$a_aver_a/j)
        # print(hyper_env$phi_acc/j)
        # print(init_env$phi)
        # print(paste("sigma2", init_env$sigma_2))
        # print(hyper_env$sigma_acc_cp/j)
        # print(hyper_env$sigma_acc_ncp/j)
        # print(init_env$W[,,1])
  
        
        tryCatch(plot_status(init_env, hyper_env, X, plot_file, hyper_env$t, i_unit = 1),
                 error = function(e) message("plot_status fallito: ", conditionMessage(e)))
        tryCatch(plot_status(init_env, hyper_env, X, plot_file, hyper_env$t, i_unit = 10),
                 error = function(e) message("plot_status fallito: ", conditionMessage(e)))
        # print(hyper_env$S_mat %*% hyper_env$D_p %*% solve(t(hyper_env$D_p)%*%hyper_env$S_mat %*% hyper_env$D_p) %*% 
        #                  t(hyper_env$D_p) %*% t(hyper_env$S_mat ))
        print(hyper_env$V)
        print(init_env$sigma_2)
        print(hyper_env$psi_post)
        print(hyper_env$nu_post)
        print(centroid.size(init_env$mean))

      }
    
      
      
    }
    if(i == 1){ # for the first iteration we are doing burnin, then we are doing thinning
    thin <- thinning
    burn <- FALSE
    }
    
    if (i %% 50 == 0) {
      tryCatch(plot_status(init_env, hyper_env, X, plot_file, hyper_env$t),
               error = function(e) message("plot_status fallito: ", conditionMessage(e)))
    }
    # save all the objects 
    output$tau[i,] <- init_env$tau
    output$theta[i,] <- init_env$thetas
    output$lambdas[i,] <- init_env$lambdas%%(2*pi)
    output$Sigma[i,,] <- init_env$Sigma
    output$alphas[i, ] <- init_env$alphas
    output$betas[i, ] <- init_env$betas
    output$eta[i,,] <- init_env$eta
    output$mean_i[[i]] <- init_env$mean_i
    output$mean[i, ,] <- init_env$mean
    output$gammas[i, ] <- init_env$gammas
    output$psi[[i]] <- init_env$psi
    output$W[[i]] <- init_env$W
    output$S[[i]] <- hyper_env$S_mat
    output$SW[[i]] <- hyper_env$SW
    output$sigma_2[i, ] <- init_env$sigma_2
    output$sigma_2_epurated[i,] <- init_env$sigma_2/hyper_env$V
    app <- compute_proc_dist(init_env, X, X_pred)
    output$dis[i, ] <- app$dis
    output$pred_i[[i]] <- app$X_pred
  }
  cli_progress_done(id = pbar)
  out <- list()
  out$output <- output
  out$init <- init_env
  out$hyper <- hyper_env
  return(out)
  
}
# check_state <- function(init, hyper, X, tag){
#   chk <- eval_log_lik_beta(init$gammas, init, hyper, X, init$k_l)
#   d <- c(lik    = abs((chk$log_lik - chk$val_3) - log_density(init)),
#          prior  = abs(chk$val_3 - hyper$traces),
#          mean_i = max(abs(chk$mean_i - init$mean_i)),
#          W      = max(abs(chk$W - init$W)))
#   if (any(d > 1e-6)) message(sprintf("[%s] ", tag), paste(names(d), signif(d, 3), collapse = " | "))
#   invisible(d)
# }



# hyper <- hyperparameters(2, 0.5, 8, 3, width_theta = 1, m = 6, nu = 10,
#                          psi = psi,n = dim(X)[3], a = 0.01, b = 0.01, a_phi = a_phi, b_phi = b_phi, X = X)
# load(here("Simulazioni/Hearts/little warp/sym/little_warp_sym_05.RData"))
# load(here("Simulazioni/Hearts/no warp/sym/no_warp_sym_01.RData"))
# sam$sigma_2
# sam$Sigma_e
# X <- sam$X * 100
# X <- sam$X
# X <- mat_not_demented
# X <- mat_demented/100
# X <- final_array/100
# X <- final_array
# X <- X/100
# X <- X_red/100
# # X <- sam_tanto_warping$X/100
# sam$sigma_2
# prova <- init_mu_star (X,n_basis = 12, degree = 3, start = "circle", ridge   = 1e-1, plot = TRUE,
#                        Sigma_eta = diag(10, 2))
# load(here("Simulazioni/Hearts/no warp/sym/no_warp_sym_40.RData"))
# 
# sam$Sigma_e
# sam$sigma_2
# init <- prova$init
# hyper <- prova$hyper
# init$Sigma
# hyper$psi
# hyper$a_s2
# hyper$b_s2
# init$sigma_2
# rinvgamma(n = 1, shape = hyper$a_s2, hyper$b_s2)
# #
# sam$Sigma_e
# X <- prova$X
# MCMC_samp <- RB_MCMC(total_iter = 5e4, burnin = 2e4, thinning  = 10, X = X, 
#                       init = init, hyper = hyper)
# waaRma
# MCMC_samp$output$Sigma[1,,]
# MCMC_samp$output$sigma_2
# sam$sigma_2
# sam$alphas
# centroid.size(sam$mu)
# t(Rmat(3/2 *pi))%*%sam$Sigma_e%*%Rmat(3/2 *pi) 
# MCMC_samp$output$Sigma
# sam$lambda
# X <- sam$X
# X <- X/1e5
# n <- dim(sam$X)[3]; k <- dim(sam$X)[1]
# res <- matrix(0, 2, 2)
# for (i in 1:n) {
#   R  <- Rmat(sam$lambda[i])
#   Mi <- sam$mu_i[,,i]
#   E  <- sam$X[,,i] - Mi
#   res <- res + (1 / sam$alphas[i]^2) * R %*% crossprod(E) %*% t(R)
# }
# 
# 
# 
# 
# 
# est <- replicate(1000, expr = {riwish(2404, res)})
# mean(est[1,1,])
# quantile(est[1,1,])
# sam$Sigma_e
# Identified_mean_and_variance <- function(output, pair, warp = TRUE){
#   nsamp <- dim(output$lambdas)[1]
#   k <- dim(output$theta)[2]
#   n <- dim(output$lambdas)[2]
#   mean_orig <- array(NA, c(k, 2, nsamp))
#   mean_noloc <- array(NA, c(k, 2, nsamp))
#   mean_norot <- array(NA, c(k, 2, nsamp))
#   mean_nosize <- array(NA, c(k, 2, nsamp))
#   sigma_orig <- array(NA, c(2, 2, nsamp))
#   sigma_noloc <- array(NA, c(2, 2, nsamp))
#   sigma_norot <- array(NA, c(2, 2, nsamp))
#   sigma_nosize <- array(NA, c(2, 2, nsamp))
#   krot <- pair[2]
#   ones <- matrix(1, nrow = k, ncol = 1)
#   C <- diag(1, nrow = k, ncol = k) - ones%*%t(ones)/k 
#   for (isamp in 1:nsamp){
#     mean_orig[, , isamp] <- output$mean[isamp, ,] 
#     sigma_orig[,,isamp] <- output$Sigma[isamp, , ]
#     S <- S_mat_constructor(mean_orig[, , isamp])
#     Wbar <- apply(output$W[[isamp]], c(1, 2), mean) 
#     SWbar <-S %*% Wbar
#     # Remove the mean of the Warping for every unit
#     if(warp == TRUE){
#       mean_orig[, , isamp] <- output$mean[isamp, ,]  + SWbar
#     }
#     #mean_orig[, , isamp] <- output$mean[isamp, ,] 
#     #ab <- exp(mean(log(output$alphas[isamp, ])))
#     #mean_orig[, , isamp]  <- ab * mean_orig[, , isamp]
#     #sigma_orig[,,isamp] <- ab^2 * sigma_orig[,,isamp]
#     # mean_orig[, , isamp] <- output$mean[isamp, ,]
#     # Remove Location effect 
#     mean_noloc[, , isamp] <- mean_orig[, , isamp] - matrix(mean_orig[pair[1], , isamp], nrow = k, ncol = 2, byrow = T)
#     sigma_noloc[,,isamp] <- sigma_orig[,,isamp]
#     # Remove rotation
#     angle <- atan2(mean_noloc[krot, 2, isamp], mean_noloc[krot, 1, isamp])
#     mean_norot[, , isamp] <- mean_noloc[, , isamp] %*% Rmat(angle)
#     sigma_norot[,,isamp] <- t(Rmat(angle)) %*% sigma_noloc[,,isamp] %*% Rmat(angle)
#     
#     # Remove scale effect
#     normx <- centroid.size(mean_norot[, , isamp])
#     mean_nosize[, , isamp] <- mean_norot[, , isamp] / normx
#     sigma_nosize[,,isamp] <- sigma_norot[,,isamp]/(normx^2)
#   }
#   
#   return(list(mean = mean_nosize , Sigma = sigma_nosize ))
# }
# 
# unorder_chain <- function(output, X_orig, X_used) {
#   ms  <- shapes::procGPA(X_orig, scale = TRUE)$mshape
#   th  <- atan2(ms[, 2], ms[, 1])
#   th  <- ifelse(th < 0, th + 2*pi, th)
#   ord <- order(th)                       # chain position j <-> data landmark ord[j]
#   
#   ## exact check: the sampler's X should be the data with landmarks permuted by ord
#   ok_rule <- isTRUE(all.equal(X_used[, , 1], X_orig[ord, , 1],
#                               check.attributes = FALSE))
#   if (!ok_rule) {                        # fallback: recover the permutation by matching rows
#     ord <- apply(X_used[, , 1], 1, function(rw)
#       which.min(rowSums(sweep(X_orig[, , 1], 2, rw)^2)))
#     if (anyDuplicated(ord)) stop("cannot recover the landmark permutation")
#   }
#   inv <- order(ord)                      # data landmark i -> chain position inv[i]
#   output$mean <- output$mean[, inv, , drop = FALSE]   # mean is nsamp x k x 2
#   output$W <- lapply(output$W, function(Wi) Wi[inv, , , drop = FALSE])
#   list(output = output, ms = ms, ord = ord, ok_rule = ok_rule)
# }
# 
# 
# pair <- c(7, 19)
# # pair <- c(13, 1)
# un   <- unorder_chain(MCMC_samp$output, sam$X, prova$X)
# ident <- Identified_mean_and_variance(un$output, pair, FALSE)
# app   <- mu_sigma_ident(sam$mu, sam$Sigma_e, pair = c(7, 19))
# app$Sigma
# par(mfrow = c(1,1))
# ident$Sigma
# plot(ident$Sigma[1,1,], type = "l")
# abline(h = app$Sigma[1, 1], col = "red")
# ident$Sigma[1,1, ]/app$Sigma[1,1]
# ident$Sigma[2,2, ]/app$Sigma[2,2]
# ident$Sigma[1,2, ]/app$Sigma[1,2]
# apply(MCMC_samp$output$alphas, MARGIN = 1, mean)
# norm(sam$mu, "F")
# MCMC_samp$output$sigma_2
# plot(app$mu, col = "red", pch = 16)
# for (i in 1:dim(ident$mean)[3]) {
#   points((ident$mean[,,i]), col = "black", cex = 0.1, pch = 16)
#   
# }
# 
# sam$Sigma_e
# ident$Sigma
# quantile(ident$Sigma[1,1,], probs = c(0.025, 0.975))
# app$Sigma[1,1]
# 
# app$Sigma[1,2]/sqrt(app$Sigma[1,1]*app$Sigma[2,2])
# ident$Sigma[1,2,]/sqrt(ident$Sigma[1,1,]*ident$Sigma[2,2,])
# quantile(ident$Sigma[2,2,], probs = c(0.025, 0.975))
# 
# app$Sigma[2,2]


# hyper$b_s2 <- 2# hyper$b_s2 <- 2TRUE# hyper$b_s2 <- 2TRUE# hyper$b_s2 <- 2TRUE
# hyper$a_s2 <- 2
# init$sigma_2
# hyper$a_sigma
# init$C
# hyper$nu
# init$Sigma
# init$sigma_2
# init$C
# hyper$Sigma_a
# X <- prova$X
# hyper$b_phi
# hyper$Sigma_eta_new
# hyper$a_sigma
# hyper$degree
# hyper$a_phi
# # save(sam, X, hyper, init, file = "No_warp.RData")
# # save(sam, X, hyper, init, file = "warp_indep.RData")
# load("warp.RData")
# load("pesci.RData")
# save(sam, X, hyper, init, file = "warp.RData")
# # save(X, hyper, init, file = "No_Demente.RData")
# save(X, hyper, init, file = "Demente.RData")
# save(X, hyper, init, file = "foglie.RData")
# save(X, hyper, init, file = "pesci.RData")
# load("pesci_MCMC_I.RData")
# # load("No_Demente.RData")
# # load("No_warp.RData")
# load("Warp_MCMC_I.RData")
# hyper$log_lik
# hyper$K
# hyper$L
# init$psi
# init$W
# init$sigma_2
# init$chi
# # init$alphas <- init$alphas/init$alphas[1]
# # init$lambdas <- ((init$lambdas - init$lambdas[1])%% (2*pi)) 
# # init$eta <- init$eta - matrix(init$eta[1,], nrow = n, ncol = 2, byrow = TRUE)
# # 
# # hyper <- hyperparameters(1, 5e-4, 10, 3, width_theta = 1, m = 6, nu = 4,
# #                          psi = psi,n = dim(X)[3], a = 0.01, b = 0.01, a_phi = a_phi, b_phi = b_phi, X = X)
# # plot(X[,,1])
# # for (i in 1:25) {
# #   text(X[i,1,1], X[i, 2, 1], i)
# #   
# # }
# # init <- init_param(0.01, runif(n = 100)*2*pi, sort(runif(n = 25)*2*pi),rmvnorm_rd(n = 1, mu = 0, Precision =  (1/0.01)*hyper$K, tol = 1e-6),
# #                    diag(0.01, nrow = 2),
# #                    eta_sync,rgamma(n = 100, 1, 1), n <- dim(X)[3])
# # init <- init_param(0.01, runif(n = 100)*2*pi, sam$theta,sam$betas, diag(0.01, nrow = 2),
# #                    sam$eta,rgamma(n = 100, 1, 1), n <- dim(sam$X)[3])
# hyper$a_sigma
# init$Z
# tic()
# par(mfrow = c(1, 3))
# library(profvis)
# profvis(expr = {
#   MCMC_samp <- RB_MCMC(total_iter = 10000, burnin = 1000, thinning  = 10, X = X, 
#                      init = init, hyper = hyper)
# })
# toc()
# gg_mcmc_diagnostics(MCMC_samp$output$sigma_2_epurated[,], param_name = "sigma",real_values = sam_poco_warping$sigma_2)
# 
# output <- MCMC_samp$output
# hypers <- MCMC_samp$hyper
# output
# dev.off()
# dev.list()
# options(error = NULL)
# try(visualize_results(output, hypers, X, "cuore"))
# load("risultati_new.RData")
# output <- MCMC_samp$output
# #pair <- c(1, 12)
# data(gorf.dat)
# dati <- schizophrenia.dat
# dati
# plot(dati[,,1], type = "l")
# plotshapes(dati)


# 
# ci <- function(x) quantile(x, probs = c(0.025, 0.975))
# 
# ## ---- Coverage of Sigma ----
# Sig_true <- app$Sigma
# Sig_cov  <- matrix(NA, 2, 2)
# Sig_ci   <- array(NA, c(2, 2, 2))
# for (i in 1:2) for (j in 1:2) {
#   q <- ci(ident$Sigma[i, j, ])
#   Sig_ci[i, j, ] <- q
#   Sig_cov[i, j]  <- Sig_true[i, j] >= q[1] & Sig_true[i, j] <= q[2]
# }
# Sig_cov                      # TRUE/FALSE per entry
# mean(Sig_cov[upper.tri(Sig_cov, diag = TRUE)])   # share of the 3 free entries covered
# 
# ## ---- Coverage of the mean ----
# mu_true <- app$mu
# mu_post <- apply(ident$mean, c(1, 2), mean)
# mu_lo   <- apply(ident$mean, c(1, 2), quantile, probs = 0.025)
# mu_hi   <- apply(ident$mean, c(1, 2), quantile, probs = 0.975)
# 
# mu_cov <- (mu_true >= mu_lo) & (mu_true <= mu_hi)
# mu_cov                       # k x 2 matrix of TRUE/FALSE
# mean(mu_cov)                 # overall empirical coverage of the mean
# 
# ## ---- Plot the mean ----
# par(mfrow = c(1, 2))
# 
# # (a) posterior draws of the mean landmarks vs truth
# k <- dim(ident$mean)[1]
# plot(NA, xlim = range(ident$mean[, 1, ], mu_true[, 1]),
#      ylim = range(ident$mean[, 2, ], mu_true[, 2]),
#      xlab = "x", ylab = "y", asp = 1, main = "Posterior mean shape")
# for (l in 1:k) points(ident$mean[l, 1, ], ident$mean[l, 2, ],
#                       pch = 16, cex = 0.3, col = adjustcolor("grey50", 0.3))
# points(mu_post, pch = 19, col = "red")
# points(mu_true, pch = 4, lwd = 2, col = "blue")
# lines(rbind(mu_post, mu_post[1, ]), col = "red")
# lines(rbind(mu_true, mu_true[1, ]), col = "blue", lty = 2)
# legend("topright", c("Posterior mean", "True"), col = c("red", "blue"),
#        pch = c(19, 4), lty = c(1, 2), bty = "n")
# 
# # (b) 95% CI per coordinate vs truth
# idx <- seq_len(length(mu_true))
# plot(idx, as.vector(mu_post), pch = 19, col = "red",
#      ylim = range(mu_lo, mu_hi, mu_true), xlab = "landmark/coord index",
#      ylab = "value", main = "95% CI of mean vs truth")
# segments(idx, as.vector(mu_lo), idx, as.vector(mu_hi),
#          col = ifelse(as.vector(mu_cov), "darkgreen", "orange"), lwd = 2)
# points(idx, as.vector(mu_true), pch = 4, lwd = 2, col = "blue")
# par(mfrow = c(1, 1))
# quantile(MCMC_samp$output$sigma_2, probs = c(0.025, 0.975))
# sam$sigma_2
