library(here)
library(ggplot2)
library(dplyr)
source("Hearts_Preprocessing.R")
set.seed(2026)

# ------------------------------------------------------------------
# Setup
# ------------------------------------------------------------------
M_sym  <- mean_shape / centroid.size(mean_shape)   # media usata per i dataset simmetrici
M_asym <- mean_asym  / centroid.size(mean_asym)

base <- "Simulazioni/Hearts"
scenarios <- list(
  list(dir = here(base, "no warp/sym/data"),      file = "no_warp_sym_%02d.RData",      M = M_sym),
  list(dir = here(base, "little warp/sym/data"),  file = "little_warp_sym_%02d.RData",  M = M_sym),
  list(dir = here(base, "more warp/sym/data"),    file = "more_warp_sym_%02d.RData",    M = M_sym),
  list(dir = here(base, "no warp/asym/data"),     file = "no_warp_asym_%02d.RData",     M = M_asym),
  list(dir = here(base, "little warp/asym/data"), file = "little_warp_asym_%02d.RData", M = M_asym),
  list(dir = here(base, "more warp/asym/data"),   file = "more_warp_asym_%02d.RData",   M = M_asym)
)

# un dataset per scenario (indici fissati, da citare nel materiale supplementare)
picked <- c(29, 57, 33, 38, 45, 47)
sams <- lapply(seq_along(scenarios), function(j) {
  e <- new.env()
  load(file.path(scenarios[[j]]$dir, sprintf(scenarios[[j]]$file, picked[j])), envir = e)
  e$sam
})

# riporta ogni individuo nel sistema del template
# ATTENZIONE: adatta i nomi sam$eta, sam$lambda, sam$alphas a quelli veri
align_sam <- function(sam) {
  X <- sam$X; k <- nrow(X[, , 1]); n <- dim(X)[3]
  lapply(seq_len(n), function(i)
    ((X[, , i] - matrix(sam$eta[i, ], k, 2, byrow = TRUE)) %*% t(Rmat(sam$lambda[i]))) /
      sam$alphas[i])
}
aligned <- lapply(sams, align_sam)

# ------------------------------------------------------------------
# Dati per ggplot
# ------------------------------------------------------------------
# riga 1 = simmetrico, riga 2 = asimmetrico
warp_lab  <- c("No warping", "Small warping", "Moderate warping")
shape_lab <- c("Symmetric", "Asymmetric")
meta <- data.frame(j = 1:6,
                   warp  = factor(rep(warp_lab, 2), levels = warp_lab),
                   shape = factor(rep(shape_lab, each = 3), levels = shape_lab))

mk <- function(P, closed = FALSE) {
  if (closed) P <- rbind(P, P[1, ])
  data.frame(x = P[, 1], y = P[, 2], lm = seq_len(nrow(P)))
}

stack_list <- function(lst, closed)
  bind_rows(lapply(seq_along(lst), function(j)
    bind_rows(lapply(seq_along(lst[[j]]), function(i)
      cbind(mk(lst[[j]][[i]], closed), id = i, j = j))))) |>
  left_join(meta, by = "j")

# dati allineati
A_path <- stack_list(aligned, closed = TRUE)
A_pts  <- stack_list(aligned, closed = FALSE)

# dati non allineati (come osservati)
U_path <- bind_rows(lapply(1:6, function(j) {
  X <- sams[[j]]$X
  bind_rows(lapply(seq_len(dim(X)[3]), function(i)
    cbind(mk(X[, , i], TRUE), id = i, j = j)))
})) |> left_join(meta, by = "j")

# media vera
M_path <- bind_rows(lapply(1:6, function(j)
  cbind(mk(scenarios[[j]]$M, TRUE),  j = j))) |> left_join(meta, by = "j")
M_pts  <- bind_rows(lapply(1:6, function(j)
  cbind(mk(scenarios[[j]]$M, FALSE), j = j))) |> left_join(meta, by = "j")

theme_pub <- theme_bw(base_size = 9) +
  theme(panel.grid = element_blank(),
        strip.background = element_blank(),
        strip.text = element_text(size = 9),
        axis.title = element_blank(),
        axis.text = element_text(size = 6),
        axis.ticks.length = unit(1.5, "pt"),
        panel.border = element_rect(colour = "grey60"))

# ------------------------------------------------------------------
# Figura 1: contorni allineati
# ------------------------------------------------------------------
p_curves <- ggplot() +
  geom_path(data = A_path, aes(x, y, group = id),
            colour = "grey35", alpha = 0.3, linewidth = 0.25) +
  geom_path(data = M_path, aes(x, y), colour = "red", linewidth = 0.7) +
  geom_point(data = M_pts, aes(x, y), colour = "red", size = 0.5) +
  facet_grid(shape ~ warp) +
  coord_fixed() + theme_pub

# ------------------------------------------------------------------
# Figura 2: nuvole di landmark allineati
# ------------------------------------------------------------------
p_lm <- ggplot() +
  geom_point(data = A_pts, aes(x, y), colour = "grey40",
             alpha = 0.3, size = 0.25, stroke = 0) +
  geom_path(data = M_path, aes(x, y), colour = "red", linewidth = 0.5) +
  geom_point(data = M_pts, aes(x, y), colour = "red", size = 0.4) +
  geom_text(data = M_pts, aes(x, y, label = lm), colour = "red",
            size = 1.5, vjust = -0.7) +
  facet_grid(shape ~ warp) +
  coord_fixed() + theme_pub

# ------------------------------------------------------------------
# Figura 3: tutte le curve non allineate + media (sistema del template)
# ------------------------------------------------------------------
p_un <- ggplot() +
  geom_path(data = U_path, aes(x, y, group = id),
            colour = "grey35", alpha = 0.3, linewidth = 0.25) +
  facet_grid(shape ~ warp) +
  coord_fixed() + theme_pub

# ------------------------------------------------------------------
# Salvataggio (PDF vettoriale)
# ------------------------------------------------------------------
ggsave("fig_sim_curves.pdf",    p_curves, width = 6.5, height = 4.8, device = cairo_pdf)
ggsave("fig_sim_landmarks.pdf", p_lm,     width = 6.5, height = 4.8, device = cairo_pdf)
ggsave("fig_sim_unaligned.pdf", p_un,     width = 6.5, height = 4.8, device = cairo_pdf)
