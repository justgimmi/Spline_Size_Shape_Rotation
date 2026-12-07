### ---- Import data ----- #### 
require(here)
source(here("src/Packages.R"))
source(here("src/Utils.R"))
source(here("src/RB_MCMC.R"))
data <- read.csv(here("Applicazioni/Pesci/saraghi_final_dataset.csv"))
data|>
  filter(species == "D.sargus") -> Sargus_data
unique(data$species)
final_array <- array(NA, dim = c(19, 2, nrow(Sargus_data)))
for (i in 1:nrow(Sargus_data)) {
  # row_data <- unlist(Sargus_data[i, 8:45])
  row_data <- unlist(Sargus_data[i, 8:45])
  # final_array[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
  final_array[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
sam <- final_array
# save(sam, file = here("Applicazioni/Pesci/Sargus/Fishes.RData"))


#### ---- Plot of one fish to visualize landmarks ----- #####
M    <- final_array[, , 1]
anat <- c(1, 2, 18, 10, 19)

df <- data.frame(x = M[, 1], y = M[, 2], lm = 1:nrow(M),
                 type = factor(ifelse(1:nrow(M) %in% anat, "Anatomical landmark", "Semilandmark"),
                               levels = c("Anatomical landmark", "Semilandmark")))

p <- ggplot(df, aes(x, y)) +
  geom_path(colour = "grey70", linewidth = 0.4) +
  geom_point(aes(colour = type, size = type)) +
  geom_text(aes(label = lm, colour = type), vjust = -1, size = 3.5, show.legend = FALSE) +
  scale_colour_manual(values = c("Anatomical landmark" = "#d95f02", "Semilandmark" = "#1b9e77")) +
  scale_size_manual(values = c("Anatomical landmark" = 3.5, "Semilandmark" = 2.2)) +
  coord_equal(ylim = c(20, 83)) +
  labs(colour = NULL, size = NULL, x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

p
# ggsave(here("Applicazioni/Pesci/landmarks_unit1.png"), p, width = 7, height = 5, dpi = 300)

### ---- Fit the general model for the sargus data  ----- ###### 
prova <- init_mu_star(sam,n_basis = 16, degree = 3, start = "gpa", ridge   = 1e-2, plot = TRUE,
                      Sigma_eta = diag(10, 2)) # we start from the gpa mean
init <- prova$init # define init object 
hyper <- prova$hyper # define hyper object 
X <- prova$X # define X 
# MCMC_fish <- RB_MCMC(total_iter = 10000, burnin = 1000, thinning  = 10, X = X, 
#                        init = init, hyper = hyper) 

load(file = here("Applicazioni/Pesci/Sargus/Fishes_MCMC.RData"))
# output <- MCMC_samp$output
# hypers <- MCMC_samp$hyper
# try(visualize_results(output, hypers, X, "Applicazioni/Pesci/Sargus/Fishes"))
# how about the different sizes of the fishes
identifier <- Sargus_data$age # Adult or Juvenile
output <- MCMC_samp$output
hypers <- MCMC_samp$hyper
alphas_identified <- t(sapply(1:nrow(output$alphas), function(i){
  log(output$alphas[i,]) - mean(log(output$alphas[i,]))}
))
dim(output$alphas)
dim(alphas_identified)
Adult_alphas <- alphas_identified[,identifier == "Adult"]
Juvenile_alphas <- alphas_identified[,identifier != "Adult"]
# If you want to visualize that those chains are identified, you can look up at this 
# show(gg_mcmc_diagnostics(Adult_alphas, param_name = "alphas", real_values = NA, TRUE))
# show(gg_mcmc_diagnostics(Juvenile_alphas, param_name = "alphas", real_values = NA, TRUE))
cols_group <- c(Adult = "#0072B2", Juvenile = "#D55E00")   # colour-blind safe
df_all <- data.frame(
  alpha = c(as.vector(Adult_alphas), as.vector(Juvenile_alphas)),
  group = factor(rep(c("Adult", "Juvenile"),
                     c(length(Adult_alphas), length(Juvenile_alphas))),
                 levels = c("Adult", "Juvenile"))
)
p <- ggplot(df_all, aes(x = alpha, fill = group, colour = group)) +
  geom_density(alpha = 0.25, adjust = 1.2, linewidth = 0.55) +
  scale_colour_manual(values = cols_group, name = NULL) +
  scale_fill_manual(values = cols_group, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = expression(log(alpha[i]) - mean(log(alpha))),
       y = "Posterior density") +
  theme_classic(base_size = 16, base_family = "sans") +
  theme(
    axis.line          = element_blank(),
    axis.text          = element_text(size = 9, colour = "grey20"),
    axis.title         = element_text(size = 12),
    axis.ticks         = element_line(colour = "grey40", linewidth = 0.3),
    axis.ticks.length  = unit(1.5, "pt"),
    panel.border       = element_rect(colour = "grey50", fill = NA, linewidth = 0.3),
    plot.margin        = margin(3, 3, 3, 3),
    legend.position    = "inside",
    legend.position.inside = c(0.97, 0.95),
    legend.justification   = c(1, 1),
    legend.text        = element_text(size = 8),
    legend.key.size    = unit(0.4, "cm"),
    legend.background  = element_blank()
  )

p
###### On the other hand, we would like to reproduce the analysis of those papers ######
# Does morphology predict trophic niche differentiation? Relationship 
# between feeding habits and body shape in four co-occurring juvenile species (Pisces: Perciformes, Sparidae)

# Are developmental shifts the main driver of phenotypic evolution in Diplodus spp. (Perciformes: Sparidae)?
# we will fit the model for all the 4 species in the juvenile regime
rm(list = ls()) # clean all the environment
source(here("src/Utils.R"))
source(here("src/RB_MCMC.R"))
data <- read.csv(here("Applicazioni/Pesci/saraghi_final_dataset.csv"))
unique(data$species)
data|>
  filter(species == "D.sargus" & age == "Juvenile") -> Sargus_data
final_array_sargus <- array(NA, dim = c(19, 2, nrow(Sargus_data)))
for (i in 1:nrow(Sargus_data)) {
  row_data <- unlist(Sargus_data[i, 8:45])
  
  final_array_sargus[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
sam <- final_array_sargus
# save(sam, file = here("Applicazioni/Pesci/Juveniles/Sargus.RData"))

prova <- init_mu_star(sam,n_basis = 16, degree = 3, start = "circle", ridge   = 1e-2, plot = TRUE,
                      Sigma_eta = diag(10, 2)) # we start from the gpa mean
data|>
  filter(species == "D.puntazzo" & age == "Juvenile") -> Puntazzo_data

final_array_puntazzo <- array(NA, dim = c(19, 2, nrow(Puntazzo_data)))
for (i in 1:nrow(Puntazzo_data)) {
  row_data <- unlist(Puntazzo_data[i, 8:45])
  
  final_array_puntazzo[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
sam <- final_array_puntazzo
# save(sam, file = here("Applicazioni/Pesci/Juveniles/Puntazzo.RData"))
prova <- init_mu_star(sam,n_basis = 16, degree = 3, start = "circle", ridge   = 1e-2, plot = TRUE,
                      Sigma_eta = diag(10, 2)) # we start from the gpa mean

data|>
  filter(species == "D.annularis" & age == "Juvenile") -> Annularis_data

final_array_annularis <- array(NA, dim = c(19, 2, nrow(Annularis_data)))
for (i in 1:nrow(Annularis_data)) {
  row_data <- unlist(Annularis_data[i, 8:45])
  
  final_array_annularis[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
sam <- final_array_annularis
# save(sam, file = here("Applicazioni/Pesci/Juveniles/Annularis.RData"))
prova <- init_mu_star(sam,n_basis = 16, degree = 3, start = "circle", ridge   = 1e-2, plot = TRUE,
                      Sigma_eta = diag(10, 2)) # we start from the gpa mean
data|>
  filter(species == "D.vulgaris" & age == "Juvenile") -> Vulgaris_data

final_array_vulfaris <- array(NA, dim = c(19, 2, nrow(Vulgaris_data)))
for (i in 1:nrow(Vulgaris_data)) {
  row_data <- unlist(Vulgaris_data[i, 8:45])
  
  final_array_vulfaris[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
sam <- final_array_vulfaris
# save(sam, file = here("Applicazioni/Pesci/Juveniles/Vulgaris.RData"))
prova <- init_mu_star(sam,n_basis = 16, degree = 3, start = "circle", ridge   = 1e-2, plot = TRUE,
                      Sigma_eta = diag(10, 2)) # we start from the gpa mean



##### I need also the adult to be included ######## 
rm(list = ls()) # clean all the environment
source(here("src/Utils.R"))
source(here("src/RB_MCMC.R"))
data <- read.csv(here("Applicazioni/Pesci/saraghi_final_dataset.csv"))
unique(data$species)
data|>
  filter(species == "D.sargus" & age == "Adult") -> Sargus_data
final_array_sargus <- array(NA, dim = c(19, 2, nrow(Sargus_data)))
for (i in 1:nrow(Sargus_data)) {
  row_data <- unlist(Sargus_data[i, 8:45])
  
  final_array_sargus[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
# sam <- final_array_sargus
# save(sam, file = here("Applicazioni/Pesci/Adults/Adults_Sargus.RData"))

prova <- init_mu_star(sam,n_basis = 16, degree = 3, start = "circle", ridge   = 1e-2, plot = TRUE,
                      Sigma_eta = diag(10, 2)) # we start from the gpa mean
data|>
  filter(species == "D.puntazzo" & age == "Adult") -> Puntazzo_data

final_array_puntazzo <- array(NA, dim = c(19, 2, nrow(Puntazzo_data)))
for (i in 1:nrow(Puntazzo_data)) {
  row_data <- unlist(Puntazzo_data[i, 8:45])
  
  final_array_puntazzo[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
sam <- final_array_puntazzo
# save(sam, file = here("Applicazioni/Pesci/Adults/Adults_Puntazzo.RData"))
prova <- init_mu_star(sam,n_basis = 16, degree = 3, start = "circle", ridge   = 1e-2, plot = TRUE,
                      Sigma_eta = diag(10, 2)) # we start from the gpa mean

data|>
  filter(species == "D.annularis" & age == "Adult") -> Annularis_data

final_array_annularis <- array(NA, dim = c(19, 2, nrow(Annularis_data)))
for (i in 1:nrow(Annularis_data)) {
  row_data <- unlist(Annularis_data[i, 8:45])
  
  final_array_annularis[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
sam <- final_array_annularis
# save(sam, file = here("Applicazioni/Pesci/Adults/Adults_Annularis.RData"))
prova <- init_mu_star(sam,n_basis = 16, degree = 3, start = "circle", ridge   = 1e-2, plot = TRUE,
                      Sigma_eta = diag(10, 2)) # we start from the gpa mean
data|>
  filter(species == "D.vulgaris" & age == "Adult") -> Vulgaris_data

final_array_vulfaris <- array(NA, dim = c(19, 2, nrow(Vulgaris_data)))
for (i in 1:nrow(Vulgaris_data)) {
  row_data <- unlist(Vulgaris_data[i, 8:45])
  
  final_array_vulfaris[,,i] <- matrix(row_data, nrow = 19, ncol = 2, byrow = TRUE)
}
sam <- final_array_vulfaris
# save(sam, file = here("Applicazioni/Pesci/Adults/Adults_Vulgaris.RData"))
prova <- init_mu_star(sam,n_basis = 16, degree = 3, start = "circle", ridge   = 1e-2, plot = TRUE,
                      Sigma_eta = diag(10, 2)) # we start from the gpa mean

### ---- Let's analyze the results among fishes ---- ####
# Juveniles 
load(here("Applicazioni/Pesci/Juveniles/Annularis/Annularis_MCMC.RData"))
MCMC_annularis_juvenile <- MCMC_samp
output <- MCMC_samp$output
hypers <- MCMC_samp$hyper
# try(visualize_results(output, hypers, X, "Applicazioni/Pesci/Juveniles/Annularis/Annularis_Juvenile"))

load(here("Applicazioni/Pesci/Juveniles/Vulgaris/Vulgaris_MCMC.RData"))
MCMC_vulgaris_juvenile <- MCMC_samp
output <- MCMC_samp$output
hypers <- MCMC_samp$hyper
# try(visualize_results(output, hypers, X, "Applicazioni/Pesci/Juveniles/Vulgaris/Vulgaris_Juvenile"))


load(here("Applicazioni/Pesci/Juveniles/Sargus/Sargus_MCMC.RData"))
MCMC_sargus_juvenile <- MCMC_samp
output <- MCMC_samp$output
hypers <- MCMC_samp$hyper
# quantile(MCMC_sargus_juvenile$output$sigma_2_epurated)
# try(visualize_results(output, hypers, X, "Applicazioni/Pesci/Juveniles/Sargus/Sargus_Juvenile"))

load(here("Applicazioni/Pesci/Juveniles/Puntazzo/Puntazzo_MCMC.RData"))
MCMC_puntazzo_juvenile <- MCMC_samp
output <- MCMC_samp$output
hypers <- MCMC_samp$hyper
#try(visualize_results(output, hypers, X, "Applicazioni/Pesci/Juveniles/Puntazzo/Puntazzo_Juvenile"))


load(here("Applicazioni/Pesci/Adults/Puntazzo/Puntazzo_Adults_MCMC.RData"))
MCMC_puntazzo_Adults <- MCMC_samp
output <- MCMC_samp$output
hypers <- MCMC_samp$hyper
# try(visualize_results(output, hypers, X, "Applicazioni/Pesci/Adults/Puntazzo/Puntazzo_Adults"))


load(here("Applicazioni/Pesci/Adults/Sargus/Sargus_Adults_MCMC.RData"))
MCMC_sargus_Adults <- MCMC_samp
output <- MCMC_samp$output
hypers <- MCMC_samp$hyper
quantile(MCMC_sargus_Adults$output$sigma_2_epurated)
# try(visualize_results(output, hypers, X, "Applicazioni/Pesci/Adults/Sargus/Sargus_Adults"))

load(here("Applicazioni/Pesci/Adults/Annularis/Annularis_Adults_MCMC.RData"))
MCMC_Annularis_Adults <- MCMC_samp
output <- MCMC_samp$output
hypers <- MCMC_samp$hyper
# try(visualize_results(output, hypers, X, "Applicazioni/Pesci/Adults/Annularis/Annularis_Adults"))


load(here("Applicazioni/Pesci/Adults/Vulgaris/Vulgaris_Adults_MCMC.RData"))
MCMC_Vulgaris_Adults <- MCMC_samp
output <- MCMC_samp$output
hypers <- MCMC_samp$hyper
# try(visualize_results(output, hypers, X, "Applicazioni/Pesci/Adults/Vulgaris/Vulgaris_Adults"))
# To understand if there are any differences, we should first of all identify the mean w.r.t the same
# pairs of landmarks 


Annularis_adult <- compute_identified_mean(MCMC_Annularis_Adults$output, c(9, 19))
Annularis_juvenile <- compute_identified_mean(MCMC_annularis_juvenile$output, c(9, 19))
Sargus_adult <- compute_identified_mean(MCMC_sargus_Adults$output, c(9, 19))
Sargus_juvenile <- compute_identified_mean(MCMC_sargus_juvenile$output, c(9, 19))
Vulgaris_adult <- compute_identified_mean(MCMC_Vulgaris_Adults$output, c(9, 19))
Vulgaris_juvenile <- compute_identified_mean(MCMC_vulgaris_juvenile$output, c(9, 19))
Puntazzo_adult <- compute_identified_mean(MCMC_puntazzo_Adults$output, c(9, 19))
Puntazzo_juvenile <- compute_identified_mean(MCMC_puntazzo_juvenile$output, c(9, 19))
# save(Annularis_adult, Annularis_juvenile, Sargus_adult, Sargus_juvenile, Vulgaris_adult,
#      Vulgaris_juvenile, Puntazzo_adult, Puntazzo_juvenile, file = here("Applicazioni/Pesci/Mean_Identified.RData"))
load(here("Applicazioni/Pesci/Mean_Identified.RData"))
# Let's compare the mean 

build_df <- function(amp = 1) {
  do.call(rbind, lapply(1:8, function(g) {
    M <- grand + amp * (Mrot[, , g] - grand)
    M <- rbind(M, M[1, ])                                  # close the contour
    data.frame(x = M[, 1], y = M[, 2], lm = c(1:k, 1),
               group   = names(groups)[g],
               species = factor(sp[g],  levels = names(cols)),
               age     = factor(age[g], levels = c("adult", "juvenile")))
  }))
}

groups <- list(Ann_ad = Annularis_adult, Ann_juv = Annularis_juvenile,
               Sar_ad = Sargus_adult,    Sar_juv = Sargus_juvenile,
               Vul_ad = Vulgaris_adult,  Vul_juv = Vulgaris_juvenile,
               Pun_ad = Puntazzo_adult,  Pun_juv = Puntazzo_juvenile)
sp   <- rep(c("Annularis", "Sargus", "Vulgaris", "Puntazzo"), each = 2)
age  <- rep(c("adult", "juvenile"), 4)
cols <- c(Annularis = "#e41a1c", Sargus = "#377eb8", Vulgaris = "#4daf4a", Puntazzo = "#984ea3")
# long data frame of the closed polygons; amp = 1 gives the plain means,
# amp > 1 amplifies the deviation from the grand mean
k <- 19

ci_band <- function(g, level = 0.95) {
  A <- groups[[g]]$mean                                   # k x 2 x S
  M <- apply(A, c(1, 2), mean)
  k <- nrow(M); nxt <- c(2:k, 1); prv <- c(k, 1:(k - 1))
  tg <- M[nxt, ] - M[prv, ]
  nr <- cbind(-tg[, 2], tg[, 1]) / sqrt(rowSums(tg^2))
  d  <- sapply(1:k, function(i)
    (A[i, 1, ] - M[i, 1]) * nr[i, 1] + (A[i, 2, ] - M[i, 2]) * nr[i, 2])
  q  <- apply(d, 2, quantile, probs = c((1 - level) / 2, (1 + level) / 2))
  lo <- M + q[1, ] * nr
  hi <- M + q[2, ] * nr
  # ONE polygon per group: two rings (outer/inner) -> drawn as a hole, no seams
  data.frame(x = c(hi[, 1], lo[, 1]), y = c(hi[, 2], lo[, 2]),
             id = names(groups)[g], sub = rep(1:2, each = k),
             group = names(groups)[g])
}

ci_ellipse <- function(g, level = 0.95, n = 100) {
  A <- groups[[g]]$mean
  M <- apply(A, c(1, 2), mean)
  th <- seq(0, 2 * pi, length.out = n); r <- sqrt(qchisq(level, 2))
  do.call(rbind, lapply(1:nrow(M), function(i) {
    e <- eigen(cov(t(A[i, , ])), symmetric = TRUE)
    P <- t(M[i, ] + r * (e$vectors %*% (sqrt(pmax(e$values, 0)) * rbind(cos(th), sin(th)))))
    data.frame(x = P[, 1], y = P[, 2], id = paste(g, i), sub = 1,
               group = names(groups)[g])
  }))
}

meta <- data.frame(group   = names(groups)[1:8],
                   species = factor(sp[1:8],  levels = names(cols)),
                   age     = factor(age[1:8], levels = c("adult", "juvenile")))

make_ci <- function(type = c("band", "ellipse"), level = 0.95) {
  f  <- if (match.arg(type) == "band") ci_band else ci_ellipse
  ci <- do.call(rbind, lapply(1:8, f, level = level))
  i  <- match(ci$group, meta$group)          # match() keeps row order (merge() doesn't)
  ci$species <- meta$species[i]
  ci$age     <- meta$age[i]
  ci
}

ci_df <- make_ci("band")
df <- do.call(rbind, lapply(1:8, FUN = function(g){
  A <- groups[[g]]$mean
  M <- apply(A, c(1, 2), mean)
  data.frame(x = M[, 1], y = M[, 2], sub = 1,
             group = names(groups)[g])
  
}))
i  <- match(df$group, meta$group)          # match() keeps row order (merge() doesn't)
df$species <- meta$species[i]
df$age     <- meta$age[i]
df

xl <- range(c(df$x, ci_df$x)); yl <- range(c(df$y, ci_df$y))
pad <- 0.02

plot_means <- function(df, ci, title, legend = FALSE) {
  ggplot() +
    geom_polygon(data = ci,
                 aes(x, y, group = id, subgroup = sub, fill = species, colour = species),
                 alpha = 0.25, linewidth = 0.15) +
    geom_path(data = df, aes(x, y, colour = species, group = group),
              linewidth = 0.55, lineend = "round", linejoin = "round") +
    geom_point(data = df, aes(x, y, colour = species), size = 0.6) +
    scale_colour_manual(values = cols, drop = FALSE, name = "Species") +
    scale_fill_manual(values = cols, drop = FALSE, guide = "none") +
    coord_equal(xlim = xl + c(-pad, pad), ylim = yl + c(-pad, pad), expand = FALSE) +
    labs(title = title, x = NULL, y = NULL) +
    theme_void(base_size = 9, base_family = "sans") +
    theme_classic(base_size = 9, base_family = "sans") +
    theme(plot.title      = element_text(face = "bold", size = 10, hjust = 0,
                                         margin = margin(b = 3)),
          axis.line       = element_blank(),
          axis.text       = element_text(size = 7, colour = "grey20"),
          axis.ticks      = element_line(colour = "grey40", linewidth = 0.3),
          axis.ticks.length = unit(1.5, "pt"),
          panel.border    = element_rect(colour = "grey50", fill = NA, linewidth = 0.3),
          plot.margin     = margin(3, 3, 3, 3),
          legend.position = if (legend) "right" else "none",
          legend.title    = element_text(face = "bold", size = 9),
          legend.text     = element_text(size = 8),
          legend.key.size = unit(0.4, "cm"))
}


make_two <- function(df = df, ci = ci_df) {
  p_juv <- plot_means(subset(df, age == "juvenile"), subset(ci, age == "juvenile"),
                      "Juveniles")
  p_ad  <- plot_means(subset(df, age == "adult"), subset(ci, age == "adult"),
                      "Adults", legend = TRUE)
  (p_juv + p_ad) +
    plot_layout(guides = "collect") 
}

p <- make_two(df = df, ci = ci_df)
p
asp     <- diff(yl + c(-pad, pad)) / diff(xl + c(-pad, pad))
w_cm    <- 17
legend  <- 2.5                      # approx. legend width in cm
h_cm    <- 2 * (w_cm - legend) * asp + 1.5   
out <- here("Applicazioni/Pesci")
# ggsave(file.path(out, "means_overlay.png"), p, width = w_cm, height = 7,
#        units = "cm", dpi = 600, bg = "white")

idx_ad <- c(1, 3, 5, 7) # juvenile index
idx_juv <- c(2, 4, 6, 8) # adult index
nd <- min(sapply(groups, function(g) dim(g$mean)[3])) # number of mcmc iterations
Dd <- array(0, c(8, 8, nd))
for (t in 1:nd) for (a in 1:7) for (b in (a + 1):8)
  Dd[a, b, t] <- Dd[b, a, t] <- sin(riemdist(groups[[a]]$mean[, , t], groups[[b]]$mean[, , t])) # compute
# the full Procrustes distance between each pair of means across MCMC_sample
stage  <- sapply(1:4, function(s) Dd[idx_ad[s], idx_juv[s], ]) # here we just consider pairwise couple, namely inside the same species
# stage represents the within mean 
ub     <- function(M) mean(M[upper.tri(M)])
sp_ad  <- apply(Dd[idx_ad,  idx_ad,  , drop = FALSE], 3, ub) # average distance across species within same juvenile stage
sp_juv <- apply(Dd[idx_juv, idx_juv, , drop = FALSE], 3, ub) # average distance across species within same adult stage
ratio  <- rowMeans(stage) / ((sp_ad + sp_juv) / 2)          # stage effect >> species effect
quantile(ratio, c(.025, .5, .975))
# on average the differences within the same species are double the differences across different species
colMeans(stage) # this tell us which fishes have the greater change across stages
colnames(stage) <- c("Annularis", "Sargus", "Vulgaris", "Puntazzo")
rbind(mean = colMeans(stage), apply(stage, 2, quantile, c(.025, .975)))

# which species has the larger change? posterior probability for each pair
pp <- sapply(combn(4, 2, simplify = FALSE), function(p) mean(stage[, p[1]] > stage[, p[2]]))
names(pp) <- combn(colnames(stage), 2, paste, collapse = " > ")
round(pp, 2)

# Same conclusion as their paper --> differences between juveniles of different species are 
# smaller than differences between juveniles and adults of the same species.
apply(stage, MARGIN = 2, FUN = quantile)
quantile(sp_juv)


D2 <- Dd^2
ssT <- sapply(1:nd, function(t) sum(D2[, , t][upper.tri(D2[, , t])]) / 8)
ssW <- sapply(1:nd, function(t) {
  ub2 <- function(idx) sum(D2[idx, idx, t][upper.tri(diag(4))]) / 4
  ub2(idx_ad) + ub2(idx_juv)
})
ssB <- ssT - ssW

R2_stage <- ssB / ssT
BW       <- ssB / ssW
quantile(R2_stage, c(.025, .5, .975))
quantile(BW,       c(.025, .5, .975))
