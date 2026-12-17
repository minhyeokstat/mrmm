
source("../mrmm/matern.R", chdir = TRUE)
source("../mrmm/evals.R", chdir = TRUE)
source("../mrmm/thin.R", chdir = TRUE)
source("../mrmm/model/gaussian.R", chdir = TRUE)
source("../mrmm/thin_EB.R", chdir = TRUE)

library(sn)
library(caret)
library(kableExtra)
library(ggplot2)
library(patchwork)
library(dplyr)
library(reshape2)
library(RColorBrewer)
library(parallel)
library(MASS)
# library(coda)

RUNS = "Gaussian_galaxy_rate"

# data

data = galaxies/1000
X = (data - mean(data))

# select the thinning radius via empirical Bayes methods

set.seed(1)
eta_kmeans = eta.kmeans(X)$eta

# model

model = Gaussian(dim=1, LOC_MEAN=0, LOC_COV=as.matrix(100),
  COV_DF=6, COV_SCALE=as.matrix(6))

"get_results" = function(kernel, eta, var_eta=0.0, mean_eta=0.2, n_iter=10000, 
                         aug=NULL, seed=NULL) {
  burn_in = n_iter %/% 2
  lag = max((n_iter - burn_in) %/% 500, 1)
  
  # thinning
  thin_p = 1.0
  if (kernel == "probabilistic") {
    thin_p = 0.9
  }
  if (is.null(eta)) {
    cat(sprintf("[Settings] %s, %s (%.3f), p = %.2f", kernel, "NULL", var_eta, thin_p), "\n")
  } else {
    cat(sprintf("[Settings] %s, gamma = %.2f, seed = %.2f", kernel, aug, seed), "\n")
  }
  if (is.null(eta)) {
    thin_shape = mean_eta^2 / var_eta
    thin_scale = var_eta / mean_eta
  } else {
    thin_shape = 5.0
    thin_scale = 2.0
  }
  
  thin = Thin(pdist=pdist, kernel=kernel, thin=eta, prob=thin_p,
              SHAPE=thin_shape, SCALE=thin_scale)
  
  if(!is.null(seed)) set.seed(seed)
  
  if(is.null(aug)) aug = 5
  
  # inference
  time0 = proc.time()
  results = mrmm(X=X, rate=NULL, aug=aug, max_thin=2*area, thin=thin,
                 model=model, n_iter=n_iter, show_pbar=TRUE)
  time_cpu = proc.time() - time0
  
  Gs    = results$G
  Gdiff = results$Gdiff
  
  # save
  wd = file.path(RUNS, kernel, paste0("gamma", aug), paste0("seed", seed))
  
  dir.create(wd, recursive = TRUE, showWarnings = FALSE)
  
  # summary
  ess  = effectiveSize(sapply(Gs, function(G) nrow(G)))
  asjd = mean(unlist(Gdiff))
  info = list(time=unname(time_cpu[1]), ess=ess, asjd=asjd)
  saveRDS(info, file = file.path(wd, "info.rds"))
}


"get_wd" <- function(kernel, eta, var_eta=0.0, suffix = NULL) {
  if (is.null(eta)) {
    eta_str = sprintf("up_var_%.3f", var_eta)
  } else {
    eta_str = sprintf("%.2f", eta)
  }
  
  if (is.null(suffix)) {
    dir_path = file.path(RUNS, kernel, paste0("eta_", eta_str))
  } else {
    dir_path = file.path(RUNS, kernel, suffix, paste0("eta_", eta_str))
  }
  
  return(dir_path)
}


"summarize" <- function(data, metric) {
  do.call(rbind, lapply(gammas, function(gamma) {
    x <- data[data$gamma == gamma, metric]
    data.frame(gamma = gamma, median = median(x), lower = min(x), upper = max(x))
  }))
}


"plot_errorbar_gg" <- function(summary, title, xlab) {
  
  ggplot(summary, aes(x = gamma, y = median)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#1F77B4", alpha = 0.12) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.25, color = "#1F77B4",
      alpha = 0.45, linewidth = 0.45) +
    geom_line(color = "#1F77B4", linewidth = 0.65) +
    geom_point(shape = 22, color = "#1F77B4", fill = "#1F77B4", size = 2.2,
      stroke = 0.4) +
    scale_x_continuous(breaks = c(1, 5, 10, 20)) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
    labs(title = title, x = xlab) +
    theme_classic() +
    theme(
      axis.title.x = element_text(size = 15, colour = "black",
        margin = margin(t = 8)),
      axis.title.y = element_blank(),
      axis.text.x = element_text(size = 15, colour = "black"),
      axis.text.y = element_blank(),
      axis.ticks.x = element_line(colour = "black", linewidth = 0.4),
      axis.ticks.y = element_blank(),
      plot.title = element_text(hjust = 0.5, size = 17),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
      axis.line = element_blank(),
      plot.margin = margin(5, 5, 5, 5, unit = "pt")
    )
}









