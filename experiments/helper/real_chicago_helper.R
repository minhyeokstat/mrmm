
source("../mrmm/matern.R", chdir = TRUE)
source("../mrmm/evals.R", chdir = TRUE)
source("../mrmm/thin.R", chdir = TRUE)
source("../mrmm/model/gaussian.R", chdir = TRUE)
source("../mrmm/thin_EB.R", chdir = TRUE)

library(mvtnorm)
library(sn)
library(caret)
library(knitr)
library(kableExtra)
library(ggplot2)
library(patchwork)
library(dplyr)
library(reshape2)
library(RColorBrewer)
library(sf)

RUNS = "Gaussian_crime"
LIMITS = c(-88.0, -87.5, 41.6, 42.05)
FIG_LIMITS = c(-87.95, -87.52, 41.64, 42.03)

districts = st_read("../data/chicago_police_district.geojson", quiet = TRUE)
chicago_map = st_sf(geometry = st_union(st_transform(districts, 4326)))

# parameters
rate_shape = 2.0; rate_scale = 1.0

# data
DATA = as.matrix(read.csv("../data/Chicago2019homicide.csv", header = FALSE))

set.seed(1)
train_indices = createDataPartition(1:nrow(DATA), p=0.85, list=FALSE)
X  = DATA[train_indices,]; Xt = DATA[-train_indices,]

center = colMeans(X)
scale = min(apply(X, 2, var))
area = min(apply(X, 2, function(x) max(x) - min(x)))

# model

model = Gaussian(dim=2, infer_cov=TRUE, LOC_MEAN=center, 
                 LOC_COV=scale*(2.0)*diag(2), COV_SCALE=scale*diag(2),
                 RATE_SHAPE=rate_shape, RATE_SCALE=rate_scale)

"get_results" = function(kernel, eta, var_eta=0.0, mean_eta=0.2, n_iter=10000, 
                         EB_kde=FALSE, EB_kmeans=FALSE, seed=NULL) {
  burn_in = n_iter %/% 2
  lag = max((n_iter - burn_in) %/% 500, 1)
  
  # thinning
  thin_p = 1.0
  if (kernel == "probabilistic") {
    thin_p = 0.9
  }
  if (is.null(eta) && (!EB_kmeans && !EB_kde)) {
    cat(sprintf("[Settings] %s, %s (%.3f), p = %.2f", kernel, "NULL", var_eta, thin_p), "\n")
  } else if (!EB_kmeans && !EB_kde) {
    cat(sprintf("[Settings] %s, %s (fixed)", kernel, eta), "\n")
  } else {
    cat(sprintf("[Settings] %s, empBayes (fixed)", kernel), "\n")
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
  
  # inference
  time0 = proc.time()
  results = mrmm(X=X, rate=NULL, aug=5.0, max_thin=2*area, thin=thin,
                 model=model, n_iter=n_iter, show_pbar=TRUE)
  time_cpu = proc.time() - time0
  
  Gs    = results$G
  Gts   = results$Gt
  Fts   = results$Ft
  Zs    = results$Z
  rates = results$rate
  parms = results$parm
  etas  = results$thin
  lliks = results$llik
  
  # save
  if (EB_kde) {
    wd = file.path(RUNS, kernel, "eta_EB_kde")
  } else if (EB_kmeans) {
    wd = file.path(RUNS, kernel, "eta_EB_kmeans")
  } else {
    wd = get_wd(kernel=kernel, eta=eta, var_eta=var_eta, 
                suffix=if(n_iter==1000) "_iter1k" else NULL)
  }
  
  dir.create(wd, recursive = TRUE, showWarnings = FALSE)
  
  saveRDS(Gs, file = file.path(wd, "Gs.rds"))
  saveRDS(Gts, file = file.path(wd, "Gts.rds"))
  saveRDS(Fts, file = file.path(wd, "Fts.rds"))
  saveRDS(Zs, file = file.path(wd, "Zs.rds"))
  save(rates, file = file.path(wd, "rates.rdata"))
  if (is.null(eta)) {
    save(etas, file = file.path(wd, "thin.rdata"))
  }
  saveRDS(parms, file = file.path(wd, "parms.rds"))
  saveRDS(lliks, file = file.path(wd, "lliks.rds"))
  
  # summary
  Gs_burned    = Gs[seq(burn_in+1, length(Gs), by=lag)]
  Zs_burned    = Zs[seq(burn_in+1, length(Zs), by=lag)]
  parms_burned = parms[seq(burn_in+1, length(parms), by=lag)]
  
  Zh = partition(Zs_burned)
  save(Zh, file = file.path(wd, "Zh.rdata"))
  cat("\tpartition |Z| =", length(unique(Zh)), "\n")
  
  ess_nclust = effectiveSize(sapply(Gs, function(G) nrow(G)))
  ess_llik = effectiveSize(unlist(lliks))
  lnpTest = lnpX_mean(X=Xt, Gs=Gs_burned, model=model, parms=parms_burned)
  LPML = LPML(X=X, Gs=Gs_burned, model=model, parms=parms_burned)
  info = list(time=unname(time_cpu[1]), ess_nclust=ess_nclust,
              ess_llik=ess_llik, lnpTest=lnpTest, LPML=LPML)
  cat("\t", paste(names(info), round(unlist(info),4), sep = "=", collapse = ", "), "\n")
  saveRDS(info, file = file.path(wd, "info.rds"))
  
  rates_burned = rates[seq(burn_in+1, length(rates), by=lag)]
  cat(sprintf("\tPosterior rate (mean=%.2f, var=%.2f)", mean(unlist(rates_burned)), var(unlist(rates_burned))), "\n")
  
  if (is.null(eta)) {
    etas_burned = etas[seq(burn_in+1, length(etas), by=lag)]
    cat(sprintf("\tPosterior thin (mean=%.2f, var=%.2f)", mean(unlist(etas_burned)), var(unlist(etas_burned))), "\n")
  }
  
  N_Gs = sapply(Gs[(burn_in+1):length(Gs)], function(G) nrow(G))
  N_Zs = sapply(Zs[(burn_in+1):length(Zs)], function(Z) length(unique(Z)))
  cat(sprintf("\t|G| (mean=%.2f, var=%.2f),", mean(N_Gs), var(N_Gs)),
      sprintf("|Z| (mean=%.2f, var=%.2f)", mean(N_Zs), var(N_Zs)), "\n")
  
  post_density = post_density_grid(model=model, Gs=Gs_burned, parms=parms_burned, 
                                   limits=LIMITS, delta=0.005)
  grid = post_density$grid; dens = post_density$dens;
  saveRDS(post_density, file=file.path(wd, "post_density.rds"))
  density <- apply(dens, c(1,2), mean)
  
  plot = plot_post_distr(grid=grid, density=density, X=X, Z=Zh, levels=20)
  print(plot)
  suppressMessages(ggsave(file.path(wd, "post_density.pdf"), plot=plot, device="pdf"))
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


"collect1" <- function(kernel, eta=NULL, var_eta=0.0, EB_kde=FALSE, EB_kmeans=FALSE) {
  wd = if (EB_kde) {
    file.path(RUNS, kernel, "eta_EB_kde")
  } else if (EB_kmeans) {
    file.path(RUNS, kernel, "eta_EB_kmeans")
  } else {
    get_wd(kernel, eta, var_eta, suffix)
  }
  
  Gs = readRDS(file.path(wd, "Gs.rds"))
  info = readRDS(file.path(wd, "info.rds"))
  
  N_Gs = sapply(Gs[(burn_in+1):length(Gs)], function(G) nrow(G))
  V_Gs = (N_Gs - mean(N_Gs))^2
  
  ess_time_nclust = info$ess_nclust/info$time
  ess_iter_nclust = info$ess_nclust/length(Gs)
  
  mcse_mean_nclust = sd(N_Gs)/sqrt(effectiveSize(N_Gs))
  mcse_var_nclust = sd(V_Gs)/sqrt(effectiveSize(V_Gs))
  
  
  summary <- data.frame(
    E_G = sprintf("%.2f (%.3f)", mean(N_Gs), mcse_mean_nclust),
    var_G = sprintf("%.3f (%.3f)", var(N_Gs), mcse_var_nclust),
    ess_time_nclust = ess_time_nclust, ess_iter_nclust = ess_iter_nclust,
    lnpTest = info$lnpTest, LPML = info$LPML)
  
  return(summary)
}


"collect2" <- function(kernel, eta=NULL, var_eta=0.0, EB_kde=FALSE, EB_kmeans=FALSE) {
  wd = if (EB_kde) {
    file.path(RUNS, kernel, "eta_EB_kde")
  } else if (EB_kmeans) {
    file.path(RUNS, kernel, "eta_EB_kmeans")
  } else {
    get_wd(kernel, eta, var_eta, suffix)
  }
  
  Zs = readRDS(file.path(wd, "Zs.rds"))
  load(file.path(wd, "Zh.rdata"))
  info = readRDS(file.path(wd, "info.rds"))
  
  N_Zs_raw = sapply(Zs, function(Z) length(unique(Z)))
  N_Zs = N_Zs_raw[(burn_in+1):length(Zs)]
  V_Zs = (N_Zs - mean(N_Zs))^2
  
  ess_nclust = effectiveSize(N_Zs_raw)
  ess_time_nclust = ess_nclust/info$time
  ess_iter_nclust = ess_nclust/length(Zs)
  
  mcse_mean_nclust = sd(N_Zs)/sqrt(effectiveSize(N_Zs))
  mcse_var_nclust  = sd(V_Zs)/sqrt(effectiveSize(V_Zs))
  
  
  summary <- data.frame(
    E_Z = sprintf("%.2f (%.3f)", mean(N_Zs), mcse_mean_nclust),
    var_Z = sprintf("%.3f (%.3f)", var(N_Zs), mcse_var_nclust),
    ess_time_nclust = ess_time_nclust, ess_iter_nclust = ess_iter_nclust,
    est_Z=length(unique(Zh)))
  
  return(summary)
}


"plot_post_distr" <- function(grid=NULL, density=NULL, X=NULL, Z=NULL,
                              chicago_map=NULL, Xalpha=.5,
                              title=NULL, levels=NULL, title_size=15) {
  
  plot_data <- data.frame(X1=X[,1], X2=X[,2])
  
  if (!is.null(Z)) { plot_data$Z <- as.factor(Z) }
  
  if (!is.null(density)) {
    contour_data <- as.data.frame(cbind(grid, density=as.vector(density)))
  }
  
  plot <- ggplot() +
    geom_sf(data=chicago_map, fill="grey85", color=NA, inherit.aes=FALSE)
  
  if (!is.null(density)) {
    plot <- plot +
      geom_contour(data=contour_data, aes(x=x, y=y, z=density),
        bins=levels, color="#9BB8CC", linewidth=0.55)
  }
  
  if (is.null(Z)) {
    plot <- plot +
      geom_point(data=plot_data, aes(x=X1, y=X2), color="black", alpha=Xalpha, 
                 size=1)
  } else {
    plot <- plot +
      geom_point(data=plot_data, aes(x=X1, y=X2, color=Z, shape=Z),
        alpha=Xalpha, size=1.3) +
      scale_color_manual(values = c(
        "#B8860B", "#1F7F63", "#A94A2A",
        "#63408A", "#96385A", "#556B2F",
        "#386FA4", "#D17A22"
      )) +
      scale_shape_manual(values=seq(length(unique(Z))))
  }
  
  plot <- plot +
    coord_sf(default_crs=sf::st_crs(4326), datum=NA, expand=FALSE) +
    theme_minimal() +
    theme(
      panel.grid=element_blank(),
      panel.border=element_blank(),
      aspect.ratio = 1.2,
      legend.position="none",
      plot.title=element_text(hjust=0.5, size=title_size),
      axis.title=element_blank(),
      axis.text=element_blank(),
      axis.ticks=element_blank()
    ) +
    labs(x=NULL, y=NULL, title=title)
  
  return(plot)
}


"plot_mcmc_diagnostics" <- function(N_G, lliks, max_lag = 20) {
  
  n <- length(N_G)
  acf_N_G <- acf(N_G, plot = FALSE,
                 lag.max = min(max_lag, n - 1))
  
  
  trace_llik <- ggplot(data.frame(iter = seq_len(n), loglik = lliks),
                       aes(x = iter, y = loglik)) +
    geom_line(linewidth = 0.3, color = "#376A98") +
    theme_classic() +
    theme(
      axis.title = element_blank(),
      axis.text = element_text(size = 12)
    ) +
    scale_x_continuous(
      breaks = pretty(c(0, n), n = 4)
    )
  
  
  trace_nclust <- ggplot(data.frame(iter = seq_len(n), C = N_G),
                         aes(x = iter, y = C)) +
    geom_line(linewidth = 0.3, color = "#376A98") +
    theme_classic() +
    theme(
      axis.title = element_blank(),
      axis.text = element_text(size = 12)
    ) +
    scale_x_continuous(
      breaks = pretty(c(0, n), n = 4)
    )
  
  
  acf_nclust <- ggplot(
    data.frame(lag = as.vector(acf_N_G$lag),
               acf = as.vector(acf_N_G$acf)),
    aes(x = lag, y = acf)) +
    geom_segment(
      aes(xend = lag, yend = 0),
      color = "black",
      linewidth = 0.4
    ) +
    geom_point(color = "#1F77B4", size = 1.8) +
    geom_hline(
      yintercept = 0,
      color = "#1F77B4",
      linewidth = 0.4
    ) +
    scale_x_continuous(
      breaks = seq(0, max_lag, by = 5)
    ) +
    theme_classic() +
    theme(
      axis.title = element_blank(),
      axis.text = element_text(size = 12),
      plot.title = element_text(hjust = 0.5, size = 14),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.4
      ),
      axis.line = element_blank()
    )
  
  plot_ass <- trace_llik + trace_nclust + acf_nclust +
    plot_layout(nrow = 1, ncol = 3)
  
  return(plot_ass)
}

