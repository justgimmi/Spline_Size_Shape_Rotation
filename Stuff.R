
# Source file -----
setwd("C:/Users/gmsan/Documenti/GitHub/Spline_Size_Shape_Rotation")
source("src/Packages.R")
source("src/Utils.R")




trilo %T>%                    # A toy dataset
  stack() %>%                  # Take a family picture of raw outlines
  fgProcrustes() %>%           # Full generalized Procrustes alignment
  coo_slide(ldk = 2) %T>%      # Redefine a robust 1st point between the cheeks
  stack() %>%                  # Another picture of aligned outlines
  efourier(6, norm=FALSE) %>%  # Elliptical Fourier Transforms
  PCA() %T>%                   # Principal Component Analysis
  plot_PCA(~aut) %>%           # A PC1:2 plot
  LDA(~aut) %>%                # Linear Discriminant Analysis
  plot_CV()                    # And the confusion matrix after leave one out cross validation

trilo
library(shapes); data(cortical); str(cortical)
r <- cortical$r                      # controlla se è 500 x n o n x 500
k <- 20; idx <- round(seq(1, 500, length.out = k + 1))[-(k + 1)]
th <- 2*pi*(idx - 1)/500
X <- sapply(seq_len(ncol(r)), function(i) cbind(r[idx, i]*cos(th), r[idx, i]*sin(th)),
            simplify = "array")      # k x 2 x n

install.packages("Momox")
par(mfrow = c(1,1))
plot(X[,,1], type = "l")

devtools::install_github("MomX/Momocs")

Ywx <- seq(0.0001, 0.2, by = 0.0001)
library(MASS)
?manipulate
manipulate(curve(dinvgamma(x, a, b), from = 0.0001, to = 1), a = slider(0.00001, 10), b = slider(0.0001, 10))
plot(x, dinvgamma(x, 1, 0.01))
plot(curve(dinvgamma(x, 1, 0.01), from = 0.0001, to = 1))
# install.packages("R.matlab")
# 
# # Caricamento della libreria
#
# # Lettura del file .mat
dati <- readMat("LANDMARKS.mat")
dati <- readMat("dati_happy.mat")
mat <- dati$X2
class <- readMat("class.mat")
class$class
table(class$class)
dati$imm.name
102/3
# mat <- mat[,,class$class != 3]
mat_demented <- mat[,,class$class == 1]
mat_not_demented <- mat[,,class$class == 3]
mat_demented <- mat_demented[, ,seq(3, 102, by = 3)]
mat_not_demented <- mat_not_demented[, ,seq(3, 45, by = 3)]

plot(mat_demented[,,1], type = "l")
plot(mat[,,1])
# Try stuff ----
x <- runif(50) * 2* pi
x <- c(x)
par(mfrow = c(1,1))
Basis <- Basis_Construction(x, 17)
Basis |> matplot(type = "l") # L = 10



mat <- runif(n = 10, min = 0, max = 2*pi)
r <- runif(n = 10, min = 0, max = 10) 

mu = cbind(r*cos(mat), r*sin(mat))

plot(mu)
x <- -1000:1000
values <- x%%(2*pi)
values_bis <- x - 2*pi*floor(x/(2*pi))
m <- cbind(2*cos(values), 2*sin(values))
plot(x, values)
plot(m)
?floor

# data <- read.csv("src/saraghi_final_dataset.csv")
# data|>
#   filter(species == "D.sargus") -> Sargus_data
# final_array <- array(NA, dim = c(19, 2, nrow(Sargus_data)))
# for (i in 1:nrow(Sargus_data)) {
#   row_data <- unlist(Sargus_data[i, 8:45])
#   
#   final_array[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
# }
# library(geomorph)
# raw_fish <- final_array[,,1]
# y.gpa<-gpagen(final_array[,,1:3],ProcD = F)
# raw_fish <- y.gpa$consensus
# thetas_raw <- atan2(raw_fish[,2], raw_fish[,1])
# 
# thetas_raw <- ifelse(thetas_raw < 0, thetas_raw + 2*pi, thetas_raw)
# radii_raw  <- sqrt(raw_fish[,1]^2 + raw_fish[,2]^2)
# sort_idx         <- order(thetas_raw)
# empirical_thetas <- thetas_raw[sort_idx]
# empirical_radius <- radii_raw[sort_idx]        # Fixed: Now aligns with sorted thetas
# 
# fish_sorted    <- raw_fish[sort_idx, ]



# Simulation ------
# A <- hyper$Eigen_vector_null
# base <- t(A) %*% A
# eig <- eigen(base)
# A_bar <- t(eig$vectors[, eig$values < 1e-10])
# matrice <- rbind(A, A_bar)
# det(matrice)
# inv_matrice <- solve(matrice)
# A_bar %*% t(A)
n_points <- 21
# Create evenly spaced angles from 0 to almost 2*pi
thetas <- seq(0 + 0.0001, 2 * pi - 0.0001, length.out = n_points + 1)[-(n_points + 1)]
# 
# B_sim <- Basis_Construction(empirical_thetas, L = L_intervals, degree = degree)
# tau = 0.2# smoothness
# K1 = K1_construction(n_basis)
# K2 = K2_construction(n_basis)
# #P = (1/(tau^2))*(K1 + 2*K2)
# P <- (1/(tau^2))*(K1 + 2*K2)

#### almost zero warping ##### 
n_points <- 21
thetas <- seq(0 + 0.0001, 2*pi - 0.0001, length.out = n_points + 1)[-(n_points+1)]

sam <- in_model_sample(n = 100, K_l = n_points, thetas = thetas,
                        n_int_knots = 6, degree = 3,
                        tau = c(0.05, 0.05),   # tight-ish, smooth radial profile
                        sigma_2 = 1e-8,        # effectively kills the warp
                        Sigma_e = diag(c(9e-4, 9e-4)))  # fixed, not riwish-drawn
betas <- rep(0, n_points)

sam <- in_model_sample(n = 100, K_l = n_points, thetas = thetas,
                        n_int_knots = 12, degree = 3,
                        tau = c(0.5, 0.5),   # loosen the spline
                        sigma_2 = 0.005,        # same warp level as rung 2
                        Sigma_e = diag(c(9e-5, 9e-5)), indep_error = FALSE)


R_rep <- 60        # number of datasets
n     <- 100        # units per dataset
out <- here("Simulazioni/In Model")
min(consecutive_dist)/10
# R_rep <- c(31, 32)


for (r in seq_len(R_rep)) {
  set.seed(1984 + r)
  sam <- in_model_sample(n = 100, K_l = n_points, thetas = thetas,
                         n_int_knots = 12, degree = 3,
                         tau = c(0.5, 0.5),   # loosen the spline
                         sigma_2 = 0.005,        # same warp level as rung 2
                         Sigma_e = diag(c(9e-5, 9e-5)), indep_error = FALSE)
  
  set.seed(5000 + r)                       # separate seed for the transformation
  tf     <- random_similarity(sam$X)
  sam_tr <- sam                            # same structure as `sam`
  sam_tr$X <- tf$X
  transf <- tf[c("rotation", "scale", "translation")]
  
  
  save(sam, sam_tr, transf,
       file = file.path(out, sprintf("in_model_sym_%02d.RData", r)))
}
sam_tr$
R_rep  <- 60
dir    <- "In_Model"
starts <- c("circle", "gpa")     # <- replace "start2" with your second init option

# orig: both starting points; transf: only gps
tasks <- rbind(
  expand.grid(r = 1:R_rep, version = "orig",   start = starts, stringsAsFactors = FALSE),
  expand.grid(r = 1:R_rep, version = "transf", start = "gpa",  stringsAsFactors = FALSE)
)
par(mfrow = c(1,3))
mu <- sam$mu
rot <- sam$X[,,6]
mu_i <- sam$mu_i[,,6]
sam$Sigma_e
sam$betas
# rot <- mu_mean%*%R
xlims <- c(min(range(rot[,1])[1], range(mu_i[,1])[1]), max(range(rot[,1])[2], range(mu_i[,1])[2]))
ylims <- c(min(range(rot[,2])[1], range(mu_i[,2])[1]), max(range(rot[,2])[2], range(mu_i[,2])[2] ))
#par(mfrow = c(1, 1))
plot(mu, asp = 1, pch = 21, bg = "darkgreen", main = "Latent mu")
lines(c(mu[,1], mu[1,1]), c(mu[,2], mu[1,2]), col = "forestgreen", lwd = 2)

plot(rot, asp = 1, pch = 21, bg = "darkgreen", main = "X_i", xlim = xlims, ylim = ylims)
lines(c(rot[,1], rot[1,1]), c(rot[,2], rot[1,2]), col = "forestgreen", lwd = 2)

plot(mu_i, asp = 1, pch = 21, bg = "darkred", main = "mu for the i-th unit")
lines(c(mu_i[,1], mu_i[1,1]), c(mu_i[,2], mu_i[1,2]), col = "red", lwd = 2)


plot(X_i, asp = 1, pch = 21, bg = "darkred", main = " i-th unit")
lines(c(X_i[,1], X_i[1,1]), c(X_i[,2], X_i[1,2]), col = "red", lwd = 2)
median(diag(sam$S_mat %*% sam$D_p %*% solve(t(sam$D_p)%*%sam$S_mat %*% sam$D_p) %*% t(sam$D_p) %*% sam$S_mat))
sam$sigma_2/median(diag(sam$S_mat %*% sam$D_p %*% solve(t(sam$D_p)%*%sam$S_mat %*% sam$D_p) %*% t(sam$D_p) %*% sam$S_mat))

k = 18
k <- dim(sam$X)[1] # recuperiamo il numero di landmark
prova <- array(0, dim  = c(100, k, 2))
for (i in 1:100) {
  eta_matrix <- matrix(sam$eta[i, ], nrow = k, ncol = 2, byrow = TRUE)
  mu_i <- sam$X[,,i] - eta_matrix
  
  mu_i <- mu_i / sam$alphas[i]
  
  R_inv <- Rmat(sam$lambda[i])
  mu_i <- mu_i %*% R_inv
  
  # 4. PLOT
  prova[i,,] <- mu_i
  plot(mu_i, asp = 1, pch = 21, bg = "darkred", 
       main = paste("Mu ricostruito per l'unità", i),
       xlim = c(-2, 2), ylim = c(-1.5, 1.5)) 
  lines(c(mu_i[,1], mu_i[1,1]), c(mu_i[,2], mu_i[1,2]), col = "red", lwd = 2)
}
par(mfrow = c(1, 1))
mean_behav <- apply(prova, MARGIN = c(2, 3), FUN = mean)
plot(mean_behav, xlim = c(-1, 1.5), pch = 16, ylim = c(-0.9, 0.9))
#plot()
for (i in 1:100) {
  points(prova[i,,], asp = 1, pch = 16, col = "red")
  
}
points(apply(prova, MARGIN = c(2, 3), FUN = mean), asp = 1, pch = 16,
     xlim = c(-0.5, 0.5), ylim = c(-1, 1))
plot(apply(prova, MARGIN = c(2, 3), FUN = mean))
i = 1
sam$X - sam$mu_i
(X_i )
sum(sam$betas)
sam$betas
length(sam$betas)
R<- matrix(c(cos(sam$lambda[i]), -sin(sam$lambda[i]), sin(sam$lambda[i]), cos(sam$lambda[i])), 
                 byrow = T, nrow = 2, ncol = 2)
sam$alphas[i]^2 *(t(R) %*%sam$Sigma_e %*%R)

data <- read.csv("src/saraghi_final_dataset.csv")
data|>
  filter(species == "D.sargus", age == "Adult") -> Sargus_data

data|>
  filter(species == "D.sargus") -> Sargus_data

data <- read.csv(file = "df_landmarks.csv")
data$k
final_array <- array(NA, dim = c(19, 2, nrow(Sargus_data)))
for (i in 1:nrow(Sargus_data)) {
  row_data <- unlist(Sargus_data[i, 8:45])

  final_array[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
sam <- final_array
data <- read.csv(file = "df_landmarks.csv")
n <- length(unique(data$treeID))
treeid <- unique(data$treeID)
# n <- 40
final_array <- array(NA, dim = c(20, 2,n))
for (i in 1:n) {
  dat <- data[data$treeID == treeid[i], ]
  nn <- nrow(dat)/20
  intermediate_array <- array(NA, dim = c(20, 2,nn))
  for (j in 1:nn) {
    row_data <- as.matrix(dat[(20*(j-1) + 1):(20*j), c("x_bar", "y_bar")])
    intermediate_array[,,j] <- row_data
  }
  
  final_array[,,i] <- apply(intermediate_array[,,], MARGIN = c(1, 2), FUN = mean)
}
plot(final_array[,,1])
sam <- final_array
k <- 19
prova <- array(0, dim  = c(120, k, 2))
for (i in 1:120) {
  eta_matrix <- matrix(init_env$eta[i, ], nrow = k, ncol = 2, byrow = TRUE)
  mu_i <- X[,,i] - eta_matrix
  
  mu_i <- mu_i / init_env$alphas[i]
  
  R_inv <- Rmat(init_env$lambdas[i])
  mu_i <- mu_i %*% R_inv
  
  # 4. PLOT
  prova[i,,] <- mu_i
  plot(mu_i, asp = 1, pch = 21, bg = "darkred", 
       main = paste("Mu ricostruito per l'unità", i),
       xlim = c(-2, 2), ylim = c(-1.5, 1.5)) 
  lines(c(mu_i[,1], mu_i[1,1]), c(mu_i[,2], mu_i[1,2]), col = "red", lwd = 2)
}
par(mfrow = c(1, 1))
mean_behav <- apply(prova, MARGIN = c(2, 3), FUN = mean)
plot(mean_behav, xlim = c(-2, 1.5), pch = 16, ylim = c(-1, 1), asp = 1)
#plot()
for (i in 1:120) {
  points(prova[i,,], asp = 1, pch = 16, col = "red")
  
}
points(apply(prova, MARGIN = c(2, 3), FUN = mean), asp = 1, pch = 16,
       xlim = c(-0.5, 0.5), ylim = c(-1, 1))
plot(apply(prova, MARGIN = c(2, 3), FUN = mean))

load("Sim2.RData")

X_i <- final_array[,,1]
ind <- final_array[,,1]
r <- sqrt(ind[,1]^2 + ind[, 2]^2)
angles <- atan2(ind[,2], ind[,1])
angles
par(mfrow = c(1,1))
plot(angles, r)
points(angles, r, type = "l")



cc <- c(1, 1)
S = matrix(NA, nrow = nrow(X_i), ncol = nrow(X_i))
X_i <-  final_array[,,1]
for (i in 1:nrow(X_i)) {
  for (j in 1:nrow(X_i)) {
    normm <- sum((X_i[i, ] - X_i[j, ])^2)
    S[i, j] <- ifelse(normm  > 0,normm*log(sqrt(normm)) ,0)
    
  }
  
}

plot(S)
##### new ####
k <- nrow(X_i)

# TPS kernel matrix (this part was already correct)
S <- matrix(0, nrow = k, ncol = k)
for (i in 1:k) {
  for (j in 1:k) {
    normm <- sum((X_i[i, ] - X_i[j, ])^2)   # = r^2
    S[i, j] <- ifelse(normm > 0, normm * log(sqrt(normm)), 0)  # r^2 log(r)
  }
}

# Constraint matrix: enforce 1_k' W = 0 and X_i' W = 0
A_constr <- rbind(matrix(1, nrow = 1, ncol = k), t(X_i))   # 3 x k
mat <- t(A_constr)%*%A_constr
eigs <- eigen(mat)
eg_vec <- eigs$vectors[,eigs$values< 1e-10, drop = FALSE] 

matts <- rbind(A_constr, t(eg_vec))
inv <- solve(matts)
inv

C_bar_w <- inv[, (nrow(A_constr) + 1):k]   # k x (k-3), orthonormal basis of ker(A_constr)
C_bar_w <- eg_vec
# Free unconstrained parameter
0.03^2
L <- t(chol(t(C_bar_w)%*% C_bar_w))
W1 <- solve(L, rnorm((k - 3), sd = 0.001))
W2 <- solve(L, rnorm((k - 3), sd = 0.001))
gamma_W <- cbind(W1, W2)

W <- C_bar_w %*% gamma_W   # k x 2, guaranteed to satisfy both constraints
apply(W, MARGIN = 2, FUN = sum)
cc <- c(1, 1)
A  <- matrix(rnorm(4, sd = 1), nrow = 2)
ones <- matrix(1, nrow = k)

Y <- S %*% W + X_i

par(mfrow = c(1, 2))
r <- sqrt(Y[,1]^2 + Y[,2]^2)
angles <- atan2(Y[,2], Y[,1])
ord <- order(angles)
plot(angles[ord], r[ord], type = "b")
plot(Y[ord, ], type = "l")
text(Y[ord, ])
Y_ord <- Y[ord, ]
plot(Y_ord,asp = 1, pch = 21, bg = "darkgreen", main = "Non star-shaped")
lines(c(Y_ord[,1], Y_ord[1,1]), 
      c(Y_ord[,2], Y_ord[1,2]), col = "forestgreen", lwd = 2)
text(Y[ord, ])
X_ord = X_i[ord, ]
plot(X_ord,asp = 1, pch = 21, bg = "darkgreen", main = "Mean star-shaped")
lines(c(X_i[,1], X_i[1,1]), 
      c(X_i[,2], X_i[1,2]), col = "forestgreen", lwd = 2)
text(X_ord)



angles_unwrapped <- angles
d <- diff(angles_unwrapped)
d[d >  pi] <- d[d >  pi] - 2*pi
d[d < -pi] <- d[d < -pi] + 2*pi
angles_unwrapped <- c(angles_unwrapped[1], angles_unwrapped[1] + cumsum(d))

plot(angles_unwrapped, type = "b", xlab = "landmark index (boundary order)", ylab = "unwrapped angle")
is_monotone <- all(diff(angles_unwrapped) > 0) || all(diff(angles_unwrapped) < 0)
is_monotone


###### effect of S ######

# ---- fix: compute ord/r/angles right after Y is built, before any indexing uses them ----
r <- sqrt(Y[,1]^2 + Y[,2]^2)
angles <- atan2(Y[,2], Y[,1])
ord <- order(angles)

# ---- TPS evaluation at arbitrary query points (not just the k landmarks) ----
tps_warp <- function(query, mu_star, W, cc = c(0,0), Aff = diag(2)) {
  # query: m x 2 matrix of points to warp
  # mu_star: k x 2 control points (the star-shaped template landmarks)
  # W: k x 2 non-affine warp coefficients (already constraint-satisfying)
  m <- nrow(query)
  k <- nrow(mu_star)
  S_query <- matrix(0, nrow = m, ncol = k)
  for (a in 1:m) {
    for (b in 1:k) {
      d2 <- sum((query[a, ] - mu_star[b, ])^2)
      S_query[a, b] <- ifelse(d2 > 0, d2 * log(sqrt(d2)), 0)
    }
  }
  S_query %*% W + query
}

# ---- build a regular grid covering the shape's bounding box (with margin) ----
rng_x <- range(X_i[,1]); rng_y <- range(X_i[,2])
pad <- 0.25 * max(diff(rng_x), diff(rng_y))
gx <- seq(rng_x[1] - pad, rng_x[2] + pad, length.out = 25)
gy <- seq(rng_y[1] - pad, rng_y[2] + pad, length.out = 25)
grid_pts <- as.matrix(expand.grid(x = gx, y = gy))

grid_warped <- tps_warp(grid_pts, X_i, W)   # X_i is your mu_star here

# ---- plot: original grid+shape vs warped grid+shape, side by side ----
par(mfrow = c(1, 2))
X_ord <- X_i[ord, ]
plot(grid_pts, pch = ".", col = "grey70", asp = 1, main = "Star Shaped Object",
     xlab = "", ylab = "")
for (xi in gx) lines(rep(xi, length(gy)), gy, col = "grey70")
for (yi in gy) lines(gx, rep(yi, length(gx)), col = "grey70")
points(X_i, pch = 21, bg = "darkgreen")
lines(c(X_i[,1], X_i[1,1]), 
      c(X_i[,2], X_i[1,2]), col = "forestgreen", lwd = 2)
text(X_ord, pos = 2)

#lines(X_i[c(ord, ord[1]), ], col = "forestgreen", lwd = 2)
Y_ord <- Y[ord, ]
plot(grid_warped, pch = ".", col = "grey70", asp = 1, main = "Warped grid of (S %*% W)",
     xlab = "", ylab = "")
grid_warped_mat <- matrix(grid_warped, ncol = 2)
gw_x <- matrix(grid_warped_mat[,1], nrow = length(gx), ncol = length(gy))
gw_y <- matrix(grid_warped_mat[,2], nrow = length(gx), ncol = length(gy))
for (j in 1:length(gy)) lines(gw_x[, j], gw_y[, j], col = "grey70")
for (i in 1:length(gx)) lines(gw_x[i, ], gw_y[i, ], col = "grey70")
points(Y, pch = 21, bg = "darkgreen")
lines(Y[c(ord, ord[1]), ], col = "forestgreen", lwd = 2)
text(Y_ord, pos = 2)



######old#####
# sam <- mat
# max(diag(hyper_env$S_mat %*% hyper_env$D_p %*% Kinv %*% t(hyper_env$D_p) %*% t(hyper_env$S_mat)))
# K <- t(hyper_env$D_p) %*% hyper_env$S_mat %*% hyper_env$D_p
# Kinv <- chol2inv(chol(K))
# w <- 1/diag(Kinv)
# print(range(w))
# print(range(diag(K)))   # confronta con w: se w << diag(K), la diagnosi è questa
# 
# 
# K <- t(hyper_env$D_p) %*% hyper_env$S_mat %*% hyper_env$D_p   # k_free x k_free, bending energy nello spazio di psi
# eig <- eigen(K, symmetric = TRUE)
# ord <- order(eig$values)                   # crescente: autovalori piccoli = più lisci, per primi
# keep <- ord[1:q]                            # le q direzioni più lisce
# D_p_full %*% eig$vectors[, keep, drop = FALSE]   
# 
# B_gamma <- hyper_env$B_sim %*% hyper_env$C_bar   # k x Lgamma
# tangent <- cbind(init_env$mean[,1] * B_gamma, init_env$mean[,2] * B_gamma)  # k x 2Lgamma, colonne = d(mu)/d(gamma_j)
# 
# # proietta le colonne di D_p sullo spazio tangente e guarda quanto "entrano"
# P_tangent <- tangent %*% solve(t(tangent) %*% tangent, t(tangent))  # proiettore su span(tangent)
# overlap <- diag(t(hyper_env$D_p) %*% P_tangent %*% hyper_env$D_p)  # per ogni colonna di D_p, quanta norma cade nello spazio tangente
# print(overlap)  # valori vicini a 1 = quella direzione di psi è quasi completamente "duplicata" da gamma
# 
# 
# 
# 
# 
# check <- eval_log_lik_theta_joint(init_env$thetas, init_env, hyper_env, X)
# cat("hyper$log_lik =", hyper_env$log_lik,
#     " recomputed at current theta =", check$log_lik - check$val_3,
#     " diff =", check$log_lik - check$val_3 - hyper_env$log_lik, "\n")
# 
# check <- eval_log_lik_theta_joint(init_env$thetas, init_env, hyper_env, X)
# 
# cat("mean diff       :", max(abs(check$mean       - init_env$mean)), "\n")
# cat("S_mat diff      :", max(abs(check$S_mat      - hyper_env$S_mat)), "\n")
# cat("C diff          :", max(abs(check$C          - init_env$C)), "\n")
# cat("chol_c diff     :", max(abs(check$chol_c     - init_env$chol_c)), "\n")
# cat("W diff          :", max(abs(check$W          - init_env$W)), "\n")
# cat("mean_i diff (i=1):", max(abs(check$mean_i[,,1] - init_env$mean_i[,,1])), "\n")
# cat("residual diff(i=1):", max(abs(check$residual[,,1] - init_env$residual[,,1])), "\n")
# cat("Q_R used same object? ", identical(init_env$Q_R, init_env$Q_R), "\n")  # sanity
# cat("log_lik diff    :", check$log_lik - check$val_3- hyper_env$log_lik, "\n")
# 
# 
# 
# colSums(init_env$W)
# t(init_env$mean)%*%init_env



load("Torino.RData")
X <- sam$X
# X <- X/100
#X <- sam/100
#X <- sam
X <- sam
X <- sam/100
X <- mat_not_demented
X_centered <- array(NA, dim = dim(X))


for (i in 1:dim(X)[3]) {
  X_centered[,,i] <- X[,,i] - matrix(colMeans(X[,,i]), nrow = dim(X)[1], ncol = 2, byrow = TRUE)
}

par(mfrow = c(1,1))
#?procGPA
gpa <- procGPA(X, scale = TRUE)

mean_shape <- gpa$mshape

theta_gpa <- atan2(mean_shape[,2], mean_shape[,1])
theta_gpa <- ifelse(theta_gpa < 0, theta_gpa + 2*pi, theta_gpa)
orders <- order(theta_gpa)
X <- X[orders, ,]

prova$X
X
# angle of the first landmark
#shift <- theta_gpa[1] - 0.01

# R_shift <- matrix(
#   c(cos(shift), -sin(shift),
#     sin(shift),  cos(shift)),
#   2, 2, byrow = TRUE
# )
# 
# mean_shape <- mean_shape %*% R_shift
gpa <- procGPA(X, scale = TRUE)

mean_shape <- gpa$mshape
plot(mean_shape)
theta_init <- atan2(mean_shape[,2], mean_shape[,1])
theta_init <- ifelse(theta_init < 0, theta_init + 2*pi, theta_init)

# shift <- theta_init[1] - 0.01
# 
# R_shift <- matrix(
#   c(cos(shift), -sin(shift),
#     sin(shift),  cos(shift)),
#   2, 2, byrow = TRUE
# )
# 
# mean_shape <- mean_shape %*% R_shift
# theta_init <- atan2(mean_shape[,2], mean_shape[,1])
# theta_init <- ifelse(theta_init < 0, theta_init + 2*pi, theta_init)
# theta_init

#hyper$n_basis
#ord <- order(theta_init)
#theta_init <- theta_init[ord]
mean_shape_ordered <- mean_shape
mat_dist <- diag(0, nrow = length(theta_init), ncol = length(theta_init)) 
mat_dist <- covariance_mat(mat_dist,theta_init)
b_phi <- 2*max(mat_dist)/3
#b_phi <- pi
a_phi <- min(mat_dist[mat_dist != 0])/3
b_phi <- 2*pi/3
#a_phi <- pi/12
hyper <- hyperparameters(1, 5e-4, 12, 3, nu = 10,
                         psi = diag(0.1, nrow = 2),n = dim(X)[3], a = 0.01, b = 0.01, a_phi = a_phi, b_phi = b_phi, X = X, Sigma_eta =  diag(1000, 2))
# prova <- init_mu_star (X,n_basis = 30, degree = 3,
#                          start   = "circle",
#                          ridge   = 1e-1,
#                          sigma0  = c(0.1, 0.1), phi0 = 0.5,
#                          plot    = TRUE)
# init <- prova$init
# hyper <- prova$hyper
par(mfrow = c(1,1))
hyper$K_gamma2
hyper$tau_acc
hyper$S_mat
hyper$a_sigma

# X_new <- array(NA, dim = dim(X))
# for(i in 1:dim(X)[3]) {
#   X_new[,,i] <- X[orders, , i] # Ordiniamo i landmark per il sarago i
# }

plot(X[,,1])
for (i in 1:18) {
  text(X[i,1,1], X[i, 2, 1], i)
  
}
# 
# plot(X_new[,,1])
# for (i in 1:18) {
#   text(X_new[i,1,1], X_new[i, 2, 1], i)
#   
# }
X_new <- X
#X <- X_new
#theta_init <- sort(theta_init)

r_emp <- sqrt(mean_shape_ordered[,1]^2 + mean_shape_ordered[,2]^2)
log_r_emp <- log(r_emp)
B_init <- Basis_Construction(theta_init,12, 3)

beta_init <- solve(t(B_init) %*% B_init + 1e-1 * diag(ncol(B_init)), t(B_init) %*% log_r_emp)

sum(beta_init)
gamma_init <- solve(
  t(hyper$C_bar) %*% hyper$C_bar
) %*%
  t(hyper$C_bar) %*%
  beta_init

#gamma_init_ridotto <- as.vector(hyper$A_bar %*% beta_init)
beta_init <- as.vector(hyper$C_bar %*% gamma_init)
sum(beta_init)
r_pure <- as.numeric(exp(B_init %*% beta_init))
mu_pure <- cbind(r_pure * cos(theta_init), r_pure * sin(theta_init))
mu_pure_centered <- scale(mu_pure, scale = FALSE)

plot(mu_pure)
alpha_sync  <- numeric(dim(X)[3])
lambda_sync <- numeric(dim(X)[3])
eta_sync    <- matrix(NA, nrow = dim(X)[3], ncol = 2)

for (i in 1:dim(X)[3]) {
  X_i_centered  <- scale(X[,,i], scale = FALSE)
  eta_sync[i, ] <- colMeans(X[,,i])
  
  M <- t(X_i_centered) %*% mu_pure_centered
  svd_decomp <- svd(M)
  
  # 2. Derive the optimal rotation matrix mapping directly from MU -> X_i
  # We use V %*% t(U) instead of U %*% t(V)
  R_i <- svd_decomp$v %*% t(svd_decomp$u)
  
  # 3. Extract the rotation angle from the correct matrix orientation
  lambda_sync[i] <- atan2(R_i[2,1], R_i[1,1])
  
  # 4. Update the scaling factor calculation
  # We project mu into the space of X_i. Since they now align perfectly, 
  # this dot product is guaranteed to be highly positive.
  alpha_sync[i]  <- sum(X_i_centered * (mu_pure_centered %*% R_i)) / sum(mu_pure_centered^2)
}

lambda_sync <- ifelse(lambda_sync < 0, lambda_sync + 2*pi, lambda_sync)
#lambda_sync <- ifelse(lambda_sync < 0, lambda_sync + 2*pi, lambda_sync)

init_residuals <- array(NA, dim = c(dim(X)[1], 2, dim(X)[3]))
for (i in 1:dim(X)[3]) {
  # Costruisci la rotazione iniziale del pesce i
  R_i <- matrix(c(cos(lambda_sync[i]), -sin(lambda_sync[i]),
                  sin(lambda_sync[i]),  cos(lambda_sync[i])), byrow = TRUE, nrow = 2)
  # Configurazione media stimata ruotata, scalata e traslata
  mean_i <- alpha_sync[i] * (mu_pure %*% R_i) + matrix(eta_sync[i,], nrow = dim(X)[1], ncol = 2, byrow = TRUE)
  init_residuals[,,i] <- X[,,i] - mean_i
}

# Ricava la matrice di covarianza 2x2 reale dei residui iniziali
# init_residuals is k_l x 2 x n from your GPA-based initialization
S_hat <- matrix(0, 2, 2)
for (i in 1:dim(X)[3]) {
  S_hat <- S_hat + t(init_residuals[,,i]) %*% init_residuals[,,i]
}
S_hat <- S_hat / (dim(X)[3] * dim(X)[1])   # average per-landmark-per-subject outer product

nu_prior <- 4
psi <- (nu_prior - 2 - 1) * S_hat   # so that E[Sigma_e] = S_hat
#Sigma_init <- diag(0.001, nrow = 2)
#lambda_init <- rep(0, 120)
init <- init_param(c(0.1, 0.1),lambda_sync, theta_init,beta_init,
                   S_hat,
                   eta_sync,alpha_sync, gamma_init, phi = 0.5, n = dim(X)[3])
