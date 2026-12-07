###### Source file ###### 
require(here)
source(here("src/Packages.R"))
source(here("src/Utils.R"))
source(here("src/RB_MCMC.R"))
set.seed(250601)
# import data
data <- read.csv(file = "df_landmarks.csv")
n <- length(unique(data$treeID)) # number of unique trees
total_n <- 94820/20

total_leaves <- array(NA, dim = c(20, 2,94820/20 ))
type_of_tree <- numeric(94820/20)
for (i in 1:dim(total_leaves)[3]){
  total_leaves[,,i] <- as.matrix(data[((i - 1)*20 + 1):(i*20), c("x_bar", "y_bar")])
  type_of_tree[i] <- paste(as.vector(data[(i - 1)*20 + 1, c("comb")]), as.vector(data[(i - 1)*20 + 1, c("treatment")]), sep = "-")
}

table(data$treeID)/20 # we have several leaves for each of the trees
sum(table(data$treeID))/20
leaf_df <- data.frame(idx = seq_along(type_of_tree), treeID = type_of_tree)

# define data for the three mixtures
s <- leaf_df
final_array_PmFs <- total_leaves[,,s$idx[s$treeID == "PmFs"]]
final_array_PaFs <- total_leaves[,,s$idx[s$treeID == "PaFs"]]
final_array_FsFs <- total_leaves[,,s$idx[s$treeID == "FsFs"]]

 # save(final_array_PmFs, final_array_PaFs, final_array_FsFs,file = here("Applicazioni/Foglie/Leaves_Complete.RData"))



ids <- sort(unique(s$treeID))                        # 12 combinazioni mixture-treatment

final_arrays <- lapply(setNames(ids, ids), function(id)
  total_leaves[, , s$idx[s$treeID == id], drop = FALSE])   # drop = FALSE: nessun collasso se c'è una sola foglia


sapply(final_arrays, function(a) dim(a)[3])

out_dir <- here("Applicazioni/Foglie/Combination")                # adatta il percorso
fits <- vector("list", length(ids)); names(fits) <- ids

# for (id in ids) {
#   final_array <- total_leaves[, , s$idx[s$treeID == id], drop = FALSE]
#   saveRDS(final_array, file.path(out_dir, paste0("final_array_", id, ".rds")))
# }

# sapply(ids, function(id) dim(readRDS(file.path(data_dir, paste0("final_array_", id, ".rds"))))[3])
# writeLines(ids, here("Applicazioni/Foglie/Combination/ids.txt")) 

#### Results Only for the Mixture #####

compute_identified_mean <- function(output, pair){
  nsamp <- dim(output$lambdas)[1]
  k <- dim(output$theta)[2]
  n <- dim(output$lambdas)[2]
  mean_orig <- array(NA, c(k, 2, nsamp))
  mean_noloc <- array(NA, c(k, 2, nsamp))
  mean_noloc_i <- array(NA, c(k, 2, nsamp))
  mean_norot <- array(NA, c(k, 2, nsamp))
  mean_norot_i <- array(NA, c(k, 2, nsamp))
  mean_nosize <- array(NA, c(k, 2, nsamp))
  mean_nosize_i <- array(NA, c(k, 2, nsamp))
  # warp_mean <- array(NA, c(k, 2, n))
  warping_i <- array(NA, dim = c(k,2,nsamp))
  krot <- pair[2]
  warp_mean <- list()
  for (isamp in 1:nsamp) {
    mean_orig[, , isamp] <- output$mean[isamp, ,] # mean
    S <- S_mat_constructor(mean_orig[, , isamp])
    Wbar <- apply(output$W[[isamp]], c(1, 2), mean)   # media sulle osservazioni
    SWbar <- S %*% Wbar
    mean_orig[, , isamp] <- output$mean[isamp, ,] + SWbar # mean
    # Metto una coordinata a zero (Rimuovo traslazione)
    mean_noloc[, , isamp] <- mean_orig[, , isamp] - matrix(mean_orig[pair[1], , isamp], nrow = k, ncol = 2, byrow = T) 
    
    
    angle <- atan2(mean_noloc[krot, 2, isamp], mean_noloc[krot, 1, isamp])
    mean_norot[, , isamp] <- mean_noloc[, , isamp] %*% Rmat(angle)
    normx <- norm(mean_norot[, , isamp], "F")
    
    mean_nosize[, , isamp] <- mean_norot[, , isamp] / normx
  }
  mean_shape_posterior <- apply(mean_nosize, c(1, 2), mean)
  return(list(mean = mean_nosize))
}

leaves <- list()
load(here("Applicazioni/Foglie/Reduced/Leaves_FsFs_MCMC.RData"))
MCMC_Fs <- MCMC_samp
leaves$Fs <- X

load(here("Applicazioni/Foglie/Reduced/Leaves_Pa_Fs_MCMC.RData"))
MCMC_Pa <- MCMC_samp
leaves$Pa <- X


load(here("Applicazioni/Foglie/Reduced/Leaves_Pm_Fs_MCMC.RData"))
MCMC_Pm <- MCMC_samp
leaves$Pm <- X

Fs_t <- compute_identified_mean(MCMC_Fs$output, c(1, 10))
Pa_t <- compute_identified_mean(MCMC_Pa$output, c(1, 10))
Pm_t <- compute_identified_mean(MCMC_Pm$output, c(2, 11))

groups  <- list(Fs = Fs_t$mean, Pa = Pa_t$mean, Pm = Pm_t$mean)
ref     <- apply(groups$Fs, c(1, 2), mean)
labs_g <- c(Fs = "Fs-Fs", Pa = "Fs-Pa", Pm = "Fs-Pm")        
cols   <- c("Fs-Fs" = "#0072B2", "Fs-Pa" = "#D55E00", "Fs-Pm" = "#009E73")

k <- dim(ref)[1]
means <- do.call(rbind, lapply(names(groups), function(g) {
  M <- apply(groups[[g]], c(1, 2), mean); M <- rbind(M, M[1, ])
  data.frame(x = M[, 1], y = M[, 2], lm = c(1:k, 1), group = unname(labs_g[g]))
}))

draws_df <- do.call(rbind, lapply(names(groups), function(g) {
  n   <- dim(groups[[g]])[3]
  sub <- unique(round(seq(1, n, length.out = min(500, n))))
  do.call(rbind, lapply(1:k, function(l)
    data.frame(x = groups[[g]][l, 1, sub], y = groups[[g]][l, 2, sub],
               lm = l, group = unname(labs_g[g]))))
}))
draws_df$id <- interaction(draws_df$group, draws_df$lm)
rx <- diff(range(means$x)); ry <- diff(range(means$y))

tol <- 1e-10
draws_df$sdx <- ave(draws_df$x, draws_df$id, FUN = sd)
draws_df$sdy <- ave(draws_df$y, draws_df$id, FUN = sd)

ell_df <- subset(draws_df, sdx > tol & sdy > tol)              

anch <- subset(draws_df, sdx > tol & sdy <= tol)               
seg_df <- if (nrow(anch) > 0)
  do.call(rbind, lapply(split(anch, anch$id, drop = TRUE), function(d)
    data.frame(group = d$group[1], lm = d$lm[1], y = mean(d$y),
               xmin = quantile(d$x, 0.025), xmax = quantile(d$x, 0.975)))) else NULL

ci_df <- ell_df |>
  group_by(id, group) |>
  summarise(xmin = quantile(x, 0.025), xmax = quantile(x, 0.975),
            ymin = quantile(y, 0.025), ymax = quantile(y, 0.975),
            .groups = "drop")

p <- ggplot() +
  geom_rect(data = ci_df,
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                fill = group, colour = group),
            alpha = 0.03, linewidth = 0.2) +
  geom_path(data = means, aes(x, y, colour = group), linewidth = 0.5) +
  geom_point(data = means, aes(x, y, colour = group), size = 0.005) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_fill_manual(values = cols, guide = "none") +
  coord_equal() +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

p
ggsave(here("Applicazioni/Foglie/means_overlay.png"), p,
       width = 16, height = 16 * ry / rx + 1.5, units = "cm",
       dpi = 600, bg = "white")


####### Results Treatment + Mixture ###### 
leaves <- list()
MCMC <- list()
load(here("Applicazioni/Foglie/Combination/Leaves_FsFs-Con_complete_MCMC.RData"))
MCMC$MCMC_FsFs_Con <- MCMC_samp
leaves$FsFs_Con <- X

load(here("Applicazioni/Foglie/Combination/Leaves_FsFs-NA_complete_MCMC.RData"))
MCMC$MCMC_FsFs_NA <- MCMC_samp
leaves$FsFs_NA <- X


load(here("Applicazioni/Foglie/Combination/Leaves_FsFs-WR_complete_MCMC.RData"))
MCMC$MCMC_FsFs_WR <- MCMC_samp
leaves$FsFs_WR <- X

load(here("Applicazioni/Foglie/Combination/Leaves_FsFs-WRNA_complete_MCMC.RData"))
MCMC$MCMC_FsFs_WRNA <- MCMC_samp
leaves$FsFs_WRNA <- X


load(here("Applicazioni/Foglie/Combination/Leaves_PaFs-Con_complete_MCMC.RData"))
MCMC$MCMC_PaFs_Con <- MCMC_samp
leaves$PaFs_Con <- X

load(here("Applicazioni/Foglie/Combination/Leaves_PaFs-NA_complete_MCMC.RData"))
MCMC$MCMC_PaFs_NA <- MCMC_samp
leaves$PaFs_NA <- X


load(here("Applicazioni/Foglie/Combination/Leaves_PaFs-WR_complete_MCMC.RData"))
MCMC$MCMC_PaFs_WR <- MCMC_samp
leaves$PaFs_WR <- X

load(here("Applicazioni/Foglie/Combination/Leaves_PaFs-WRNA_complete_MCMC.RData"))
MCMC$MCMC_PaFs_WRNA <- MCMC_samp
leaves$PaFs_WRNA <- X

load(here("Applicazioni/Foglie/Combination/Leaves_PmFs-Con_complete_MCMC.RData"))
MCMC$MCMC_PmFs_Con <- MCMC_samp
leaves$PmFs_Con <- X

load(here("Applicazioni/Foglie/Combination/Leaves_PmFs-NA_complete_MCMC.RData"))
MCMC$MCMC_PmFs_NA <- MCMC_samp
leaves$PmFs_NA <- X


load(here("Applicazioni/Foglie/Combination/Leaves_PmFs-WR_complete_MCMC.RData"))
MCMC$MCMC_PmFs_WR <- MCMC_samp
leaves$PmFs_WR <- X

load(here("Applicazioni/Foglie/Combination/Leaves_PmFs-WRNA_complete_MCMC.RData"))
MCMC$MCMC_PmFs_WRNA <- MCMC_samp
leaves$PmFs_WRNA <- X

dim(MCMC$MCMC_FsFs_Con$output$W[[1]])
for (j in 1:12) {
  ord <- sapply(seq_len(dim(leaves[[j]][,,1])[1]), FUN = function(i){
    which(leaves[[j]][i,1,1] == final_arrays[[j]][,1,1])
  })
  
  MCMC[[j]]$output$mean <- MCMC[[j]]$output$mean[,ord, ]
  for (l in 1:length(MCMC[[j]]$output$W)) {
    MCMC[[j]]$output$W[[l]] <- MCMC[[j]]$output$W[[l]][ord, , ]
    
  }
}
identified_means <- list()
nam <- names(MCMC)
for (j in 1:12) {
  app <- compute_identified_mean(MCMC[[j]]$output, pair = c(1,10))
  identified_means[[nam[j]]] <- app$mean
}



labs_g <- names(leaves)
k <- 20
means <- do.call(rbind, lapply(names(identified_means), function(g) {
  M <- apply(identified_means[[g]], c(1, 2), mean); M <- rbind(M, M[1, ])
  data.frame(x = M[, 1], y = M[, 2], lm = c(1:k, 1), group = g)
}))

probs <- c(0.025, 0.975)   # 95% CI
k     <- dim(identified_means[[1]])[1]

parse_group <- function(df) {
  df$pair <- factor(sub("^MCMC_([A-Za-z]+)_(.*)$", "\\1", df$group),
                    levels = c("FsFs", "PaFs", "PmFs"))
  df$cond <- factor(sub("^MCMC_([A-Za-z]+)_(.*)$", "\\2", df$group),
                    levels = c("Con", "NA", "WR", "WRNA"))
  df
}

summ <- parse_group(do.call(rbind, lapply(names(identified_means), function(g) {
  A <- identified_means[[g]]
  do.call(rbind, lapply(seq_len(k), function(l) {
    qx <- quantile(A[l, 1, ], probs); qy <- quantile(A[l, 2, ], probs)
    data.frame(group = g, lm = l,
               x = mean(A[l, 1, ]), y = mean(A[l, 2, ]),
               xlo = qx[1], xhi = qx[2], ylo = qy[1], yhi = qy[2])
  }))
})))

means <- summ[order(summ$group, summ$lm), ]
means <- do.call(rbind, lapply(split(means, means$group), function(d) rbind(d, d[1, ])))

cols <- c(FsFs = "#0072B2", PaFs = "#D55E00", PmFs = "#009E73")

p_all <- ggplot() +
  geom_path(data = means, aes(x, y, colour = pair, linetype = cond,
                              group = group), linewidth = 0.5) +
  geom_segment(data = summ, aes(x = x, xend = x, y = ylo, yend = yhi,
                                colour = pair, group = group),
               linewidth = 0.3, alpha = 0.6) +
  geom_segment(data = summ, aes(x = xlo, xend = xhi, y = y, yend = y,
                                colour = pair, group = group),
               linewidth = 0.3, alpha = 0.6) +
  geom_point(data = summ, aes(x, y, colour = pair, shape = cond), size = 1.2) +
  scale_colour_manual(values = cols) +
  coord_equal() +
  labs(colour = "Mixture", linetype = "Treatment", shape = "Treatment",
       x = NULL, y = NULL,
       title = "") +
  theme_bw()

print(p_all)
# ggsave("means_ci_all.pdf", p_all, width = 8, height = 8)
rx <- diff(range(means$x)); ry <- diff(range(means$y))
ggsave(here("Applicazioni/Foglie/means_overlay_all.png"), p_all,
       width = 20, height = 16, units = "cm",
       dpi = 600, bg = "white")

## ---- Let's study the effect of the treatments inside the different shapes  ----------------

nd  <- dim(identified_means[[1]])[3]
mix <- list(FsFs = 1:4, PaFs = 5:8, PmFs = 9:12)
trt <- c("Con", "NA", "WR", "WRNA")
ub  <- function(M) mean(M[upper.tri(M)])

Dd <- array(0, c(12, 12, nd))
for (t in 1:nd) for (a in 1:11) for (b in (a + 1):12)
  Dd[a, b, t] <- Dd[b, a, t] <- sin(riemdist(identified_means[[a]][, , t],
                                             identified_means[[b]][, , t]))

# Distance between the 4 treatments, within each mixture (nd x 3)
d_trt <- sapply(mix, function(idx) apply(Dd[idx, idx, , drop = FALSE], 3, ub))

# Reference scale, one per mixture: distance between that mixture and the other two,
# same treatment (Con-Con, NA-NA, WR-WR, WRNA-WRNA), averaged (nd x 3)
d_mix <- sapply(seq_along(mix), function(mi) {
  others <- mix[-mi]
  rowMeans(sapply(1:4, function(s)
    rowMeans(sapply(others, function(o) Dd[mix[[mi]][s], o[s], ]))))
})
colnames(d_mix) <- names(mix)

# < 1: treatment effect smaller than the mixture effect
ratio <- d_trt / d_mix
apply(ratio, 2, quantile, c(.025, .5, .975))
