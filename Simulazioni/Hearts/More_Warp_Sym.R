require(here)
source(here("src/Packages.R"))
source(here("src/Utils.R"))
source(here("Simulazioni/Hearts/Hearts_Preprocessing.R"))
set.seed(1984)
###### Let's Sample the data ###### 
R_rep <- 60        # number of datasets
n     <- 100        # units per dataset
out <- here("Simulazioni/Hearts/more warp/sym/data")
mean_shape <- mean_shape/centroid.size(mean_shape)
d <- as.matrix(dist(mean_shape))
dim(d)
consecutive_dist <- numeric(dim(mean_shape)[1] - 1)
for (i in 1:(dim(mean_shape)[1] - 1)) {
  consecutive_dist[i] <- d[i, i+1]
  
}
min(consecutive_dist)/15
0.080/min(consecutive_dist)
for (r in seq_len(R_rep)) {
  set.seed(1984 + r)
  sam <- sample_from_mean(mean_shape = mean_shape, n = n, sigma_2 = min(consecutive_dist)/8)
  
  set.seed(5000 + r)                       # separate seed for the transformation
  tf     <- random_similarity(sam$X)
  sam_tr <- sam                            # same structure as `sam`
  sam_tr$X <- tf$X
  transf <- tf[c("rotation", "scale", "translation")]
  
  
  save(sam, sam_tr, transf,
       file = file.path(out, sprintf("more_warp_sym_%02d.RData", r)))
}

total_var <- numeric(R_rep)
for (r in seq_len(R_rep)) {
  load(file.path(out, sprintf("more_warp_sym_%02d.RData", r)))
  k <- dim(mean_shape)[1]
  S_mat <- S_mat_constructor(mean_shape/centroid.size(mean_shape)) # k x k matrix 
  D_p <- D_p_constructor(mean_shape/centroid.size(mean_shape), k) # k x k-3 matrix 
  Omega <- kronecker( (min(consecutive_dist)/30)*diag(2), S_mat %*% D_p %*% solve(t(D_p) %*% S_mat %*% D_p) %*% t(D_p) %*% S_mat)
  total_var[r] <- tr(Omega)/(tr(kronecker(sam$Sigma_e, diag(k))) + tr(Omega))
}
median(total_var)

##### Visualize Results ##### 
in_dir  <- here("Simulazioni/Hearts/more warp/sym")
out_dir <- file.path(in_dir, "diagnostics")
dir.create(out_dir, showWarnings = FALSE)
R_rep   <- 60
# chains_use <- c("orig_circle", "orig_gpa", "transf_gpa")  # chains entering R-hat
chains_use <- c("orig_circle", "orig_gpa")
level   <- 0.95   # credible level
n_show  <- 6      # number of worst-R-hat mu components shown in the trace plots

crea

## ---- main loop ----
summ <- list()
summ_ess <- list()
pair <- c(7, 19)

# sig2 <- 0
pdf(file.path(out_dir, "diagnostic_more_warp_sym.pdf"), width = 10, height = 7)
summ <- list(); summ_ess <- list(); summ_cov <- list()     # <- aggiunta summ_cov
sigmas <- list()
summ_cov_V <- list(); summ_frob <- list()
r <- 1
dir_data <- here("Simulazioni/Hearts/more warp/sym/ident")
in_dir_data <- here("Simulazioni/Hearts/more warp/sym/data")
for (r in seq_len(R_rep)) {
  print(r)
  fn     <- file.path(dir_data, sprintf("more_warp_sym_%02d_identified.rds", r))
  fn_bis <- file.path(in_dir_data, sprintf("more_warp_sym_%02d.RData", r))
  if (!file.exists(fn) || !file.exists(fn_bis)) { warning("missing dataset ", r); next }
  
  res <- readRDS(fn)
  load(fn_bis)
  sig2 <- sam$sigma_2
  Wbar <- apply(sam$W, c(1, 2), mean) 
  SWbar <-sam$S_mat %*% Wbar
  app   <- mu_sigma_ident(sam$mu + SWbar, sam$Sigma_e, pair = c(7, 19))
  truth <- app$mu
  sig   <- app$Sigma
  k   <- nrow(sam$mu)
  T_p <- diag(k) - matrix(1, nrow = k, ncol = 1)%*%replace(numeric(k), 7, 1)
  SD1  <- S_mat_constructor(truth) %*% D_p_constructor(truth, k)       # truth = app$mu, già allineata e a taglia 1
  Om_true <- SD1 %*% solve(crossprod(D_p_constructor(truth, k), SD1)) %*% t(SD1)
  var_mat <- kronecker(app$Sigma, T_p %*% t(T_p)) + sam$sigma_2 * kronecker(diag(2), T_p %*% Om_true %*% t(T_p))
  # # #
  nsamp <- dim(res$orig_circle$mean)[3]
  V_est <- array(NA, c(2 * k, 2 * k, nsamp))
  Omega_nosize <- array(NA, c(k, k, nsamp))
  mean_nosize <- res$orig_circle$mean
  for (i in 1:nsamp){
    # S_est <- S_mat_constructor(res$orig_circle$mean[,,i])
    # D_est <- D_p_constructor(res$orig_circle$mean[,,i], k)
    # Omega <- S_est%*%D_est %*% solve(t(D_est) %*% S_est %*% D_est) %*% t(D_est) %*% t(S_est)
    SD1_est <- S_mat_constructor(mean_nosize[, , i]) %*% D_p_constructor(mean_nosize[, , i], k)
    Omega_nosize[, , i] <- SD1_est %*% solve(crossprod(D_p_constructor(mean_nosize[, , i], k), SD1_est)) %*% t(SD1_est)
    V_est[, , i] <- kronecker(res$orig_circle$Sigma[, , i], T_p %*% t(T_p)) +
      as.numeric(res$orig_circle$sigma2[i]) * kronecker(diag(2), T_p %*% Omega_nosize[,,i] %*% t(T_p))
  }
  cm <- cmp_elem(V_est, var_mat)                                   # una riga per elemento distinto della matrice simmetrica
  summ_cov_V[[length(summ_cov_V) + 1]] <- data.frame(
    dataset = r,
    cov_all   = mean(cm$covered),
    cov_diag  = mean(cm$covered[cm$diag]),
    cov_xx = mean(cm$covered[cm$blocco == "xx"]),
    cov_yy = mean(cm$covered[cm$blocco == "yy"]),
    cov_xy = mean(cm$covered[cm$blocco == "xy"]))
  apps <- cmp_V(V_est, var_mat)
  summ_frob[[length(summ_frob) + 1]] <- data.frame(
    dataset = r,
    frob_rel_mean = apps$frob_rel)
  
  sig2  <- sam$sigma_2
  ok <- chains_use[!vapply(res[chains_use], is.null, logical(1))]
  rh <- compute_rhat(res, ok)
  es <- compute_ess(res, ok)
  cv <- compute_coverage(res, ok, rh, truth, sig, sig2 = sig2, level = level)
  es$dataset <- r; rh$dataset <- r; cv$dataset <- r
  summ[[length(summ) + 1]]         <- rh
  summ_ess[[length(summ_ess) + 1]] <- es
  summ_cov[[length(summ_cov) + 1]] <- cv
  # for (p in plot_traces(res, ok, rh, r)) print(p)
  # print(plot_means(res, ok, r, truth = truth))
}
dev.off()


rhat_all <- do.call(rbind, summ)
indices <- sapply(1:nrow(rhat_all), function(i){
  rhat_all$label[i] %in% c("mu[7,1]", "mu[7,2]", "mu[19,2]")}) 
rhat_all <- rhat_all[!indices,]
good_dataset <- sapply(seq_len(length(unique(rhat_all$dataset))),
                       function(i){all(rhat_all$rhat[rhat_all$dataset == unique(rhat_all$dataset)[i] ] < 1.05)
                         
                       }) 
sum(good_dataset)

good <- unique(rhat_all$dataset)[good_dataset]
cov_V <- do.call(rbind, summ_cov_V); frob_V <- do.call(rbind, summ_frob)
cov_V <- cov_V[cov_V[,1] %in% good,]
frob_V <- frob_V[frob_V[,1] %in% good,]

ci_direct <- function(x, level = 0.95) {
  x <- x[is.finite(x)]; a <- (1 - level) / 2; n <- length(x)
  c(media = mean(x),
    q_lo = unname(quantile(x, a)),     q_hi = unname(quantile(x, 1 - a)),
    n = n)
}

rbind(frobenius_rel  = ci_direct(frob_V$frob_rel_mean),
      copertura_V    = ci_direct(cov_V[, "cov_all"]))
ess_all <- do.call(rbind, summ_ess)
cov_all <- do.call(rbind, summ_cov)

indices <- sapply(1:nrow(ess_all), function(i){
  ess_all$label[i] %in% c("mu[7,1]", "mu[7,2]", "mu[19,2]")}) 
ess_all_reduce <- ess_all[!indices, ]

ess_all_reduce$label
tapply(ess_all_reduce$ess,
       ess_all_reduce$type, quantile, na.rm = TRUE)


tapply(cov_all$covered,
       cov_all$type, mean, na.rm = TRUE)
quantile(cov_all$pm[cov_all$type == "sigma2"], probs = c(0.025, 0.975))
mean(cov_all$pm[cov_all$type == "sigma2"])
res$orig_circle$sigma2

fixed <- c("mu[7,1]", "mu[7,2]", "mu[19,2]")


n_best <- 20

# punteggio di convergenza per dataset (parametri fissati esclusi)
rh <- subset(rhat_all, !label %in% fixed)
es <- subset(ess_all,  !label %in% fixed & ess > 1e-6)



rhat_u <- subset(rhat_all, !label %in% fixed)
rhat_u <- subset(rhat_u, dataset %in% good)
ess_u  <- subset(ess_all,  !label %in% fixed)
ess_u  <- subset(ess_u,  dataset %in% good)
cov_u  <- subset(cov_all,  !label %in% fixed)
cov_u <- subset(cov_u, dataset %in% good)

sc <- merge(aggregate(rhat ~ dataset, rhat_u, max),
            aggregate(ess ~ dataset, ess_u, min), by = "dataset")

# ranking: Rhat massimo più basso, a parità ESS minimo più alto
sc   <- sc[order(sc$rhat, -sc$ess), ]
good <- sc$dataset[seq_len(n_best)]

rhat_u <- subset(rhat_u, dataset %in% good)
ess_u  <- subset(ess_u,  dataset %in% good)
cov_u <- subset(cov_u, dataset %in% good)

cov_V <- cov_V[cov_V[,1] %in% good,]
frob_V <- frob_V[frob_V[,1] %in% good,]
rbind(frobenius_rel  = ci_direct(frob_V$frob_rel_mean),
      copertura_V    = ci_direct(cov_V[, "cov_all"]))
ess_all <- do.call(rbind, summ_ess)
cov_all <- do.call(rbind, summ_cov)




cov_u$label
by_type <- function(d, col, f)
  sapply(split(d[[col]], factor(d$type, levels = c("mu", "Sigma", "sigma2"))),
         f, na.rm = TRUE)
cov_u_bis  <- subset(cov_u,  label %in% c("Sigma[2,2]"))
by_type(cov_u_bis,  "covered", mean)
cov_u_bis  <- subset(cov_u,  label %in% c("Sigma[1,2]"))
by_type(cov_u_bis,  "covered", mean)
cov_u_bis  <- subset(cov_u,  label %in% c("Sigma[1,1]"))
by_type(cov_u_bis,  "covered", mean)
rr <- rbind(
  rhat_mean  = by_type(rhat_u, "rhat",    mean),
  rhat_max   = by_type(rhat_u, "rhat",    max),
  ess_median = by_type(ess_u,  "ess",     median),
  ess_min    = by_type(ess_u,  "ess",     min),
  cov        = by_type(cov_u,  "covered", mean),
  len        = by_type(cov_u,  "len",     mean)
)
colnames(rr) <- c("eta", "Sigma", "sigma2")
print(round(rr, 10))
##### Results ##### 
types <- c("mu", "Sigma", "sigma2")

by_type <- function(d, col, f)
  sapply(split(d[[col]], factor(d$type, levels = types)),
         function(x) f(x[is.finite(x)]))

q80 <- function(x) unname(quantile(x, 0.80))
q20 <- function(x) unname(quantile(x, 0.20))

# ESS: tolgo i casi singolari (tipo e-16)
ess_ok <- subset(ess_u, ess > 1e-6)

rr <- rbind(
  rhat_q80 = by_type(rhat_u, "rhat",    q80),
  rhat_max = by_type(rhat_u, "rhat",    max),
  ess_min  = by_type(ess_ok, "ess",     min),
  ess_q80  = by_type(ess_ok, "ess",     q80),
  cov      = by_type(cov_u,  "covered", mean),
  len      = by_type(cov_u,  "len",     mean)
)
colnames(rr) <- c("eta", "Sigma", "sigma2")

# stringhe LaTeX pronte per le celle
fmt  <- function(x, d = 3) formatC(x, format = "f", digits = d)
fmts <- function(x) {                      # notazione scientifica per Len.
  e <- floor(log10(abs(x))); m <- x / 10^e
  sprintf("$%.3f \\times 10^{%d}$", m, e)
}

cells <- data.frame(
  Rhat = sprintf("(%s, %s)", fmt(rr["rhat_q80", ]), fmt(rr["rhat_max", ])),
  ESS  = sprintf("(%s, %s)", fmt(rr["ess_min", ], 1), fmt(rr["ess_q80", ], 1)),
  Cov  = fmt(rr["cov", ]),
  Len  = fmts(rr["len", ]),
  row.names = colnames(rr)
)
print(cells)


