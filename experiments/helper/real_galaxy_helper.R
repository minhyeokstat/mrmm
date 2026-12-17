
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
library(cowplot)
library(magick)
library(MASS)

RUNS = "Gaussian_galaxy"

# data

data = galaxies/1000
X = (data - mean(data))

# model

model = Gaussian(dim=1, LOC_MEAN=0, LOC_COV=as.matrix(100),
  COV_DF=6, COV_SCALE=as.matrix(6))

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
  LPML = LPML(X=X, Gs=Gs_burned, model=model, parms=parms_burned)
  info = list(time=unname(time_cpu[1]), ess_nclust=ess_nclust,
              ess_llik=ess_llik, LPML=LPML)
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
                                   limits=c(mean(X)-3*sd(X),mean(X)+3*sd(X)), delta=0.002)
  saveRDS(post_density, file=file.path(wd, "post_density.rds"))
  grid = post_density$grid
  dens = post_density$dens
  density_mean = apply(dens,1,mean)
  density_ci   = apply(dens,1,quantile,probs=c(0.025,0.975))
  
  plot = plot_post_distr_1D(grid=grid, density_mean=density_mean, density_ci=density_ci, X=X, Z=Zh)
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
  
  Gs    = readRDS(file.path(wd, "Gs.rds"))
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
    LPML = info$LPML)
  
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


"plot_post_distr_1D" <- function(grid = NULL, density_mean = NULL, density_ci = NULL,
    X = NULL, Z = NULL, Xalpha = 0.45, title = NULL, title_size = 11, legend = FALSE,
    ylim = NULL) {
  
  density_data <- data.frame(
    grid = grid,
    density = density_mean,
    lower = density_ci[1, ],
    upper = density_ci[2, ]
  )
  
  set.seed(1)
  
  plot_data <- data.frame(X1 = as.numeric(X), 
         jitter = 0.008 + runif(length(X), 0, 0.004))
  
  if (!is.null(Z)) { plot_data$Z <- factor(Z, levels = unique(Z)) }
  
  colors <- c("#0000FF", "#008000", "#A52A2A", "#FF0000",
    "#800080", "#000000", "#008080", "#FF00FF")
  
  shapes <- c(1, 4, 2, 0, 5, 3, 6, 8)
  
  draw_key_density <- function(data, params, size) {
    
    if (identical(toupper(data$fill[1]), "#1F77B4")) {
      
      grid::rectGrob(x = 0.5, y = 0.5, width = 0.85, height = 0.60,
        gp = grid::gpar(fill = scales::alpha("#1F77B4", 0.30), col = NA))
      
    } else {
      
      grid::grobTree(
        grid::rectGrob(x = 0.5, y = 0.5, width = 0.85, height = 0.60,
          gp = grid::gpar(fill = scales::alpha("#FF7F0E", 0.20), col = NA)),
        grid::segmentsGrob(x0 = 0.075, x1 = 0.925, y0 = 0.5, y1 = 0.5,
          gp = grid::gpar(col = "#FF7F0E", lwd = 2.5))
      )
    }
  }
  
  
  plot <- ggplot() +
    geom_histogram(data = plot_data, aes(x = X1, y = after_stat(density)),
      breaks = seq(min(X), max(X), length.out = 31), fill = "#1F77B4",
      alpha = 0.30, color = NA) +
    geom_ribbon(data = density_data, aes(x = grid, ymin = lower, ymax = upper),
      fill = "#FF7F0E", alpha = 0.20, colour = scales::alpha("#FF7F0E", 0.4),
      linewidth = 0.2) +
    geom_line(data = density_data, aes(x = grid, y = density), color = "#FF7F0E",
      linewidth = 0.60)
  
  
  if (!is.null(Z)) {
    n_clusters <- nlevels(plot_data$Z)
    
    cluster_colors <- rep(colors, length.out = n_clusters)
    cluster_shapes <- rep(shapes, length.out = n_clusters)
    
    names(cluster_colors) <- levels(plot_data$Z)
    names(cluster_shapes) <- levels(plot_data$Z)
    
    plot <- plot +
      geom_point(data = plot_data, aes(x = X1, y = jitter, color = Z, shape = Z),
        alpha = Xalpha, size = 1.8, stroke = 0.65) +
      scale_color_manual(values = cluster_colors, guide = "none") +
      scale_shape_manual(values = cluster_shapes, guide = "none")
  }
  
  if (legend) {
    legend_data <- data.frame(x = rep(mean(range(X)), 2), y = c(0, 0),
      type = factor(c("Empirical", "Estimated"), 
      levels = c("Empirical", "Estimated")))
    
    plot <- plot +
      geom_point(data = legend_data, aes(x = x, y = y, fill = type), shape = 22,
        alpha = 0, size = 0, inherit.aes = FALSE, show.legend = TRUE,
        key_glyph = draw_key_density) +
      scale_fill_manual(name = NULL, breaks = c("Empirical", "Estimated"),
        values = c("Empirical" = "#1F77B4", "Estimated" = "#FF7F0E")
      ) +
      guides(fill = guide_legend(order = 1))
  }
  
  plot <- plot +
    scale_x_continuous(expand = expansion(mult = c(0.01, 0.01))) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = ylim, expand = FALSE) +
    theme_classic(base_size = 10) +
    theme(
      text = element_text(family = "Helvetica"),
      panel.grid = element_blank(),
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.65),
      axis.line = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      axis.title = element_blank(),
      plot.title = element_text(hjust = 0.5, size = title_size, face = "plain",
        margin = margin(b = 4)),
      legend.position = if (legend) "inside" else "none",
      legend.position.inside = c(0.98, 0.98),
      legend.justification = c(1, 1),
      legend.background = element_blank(),
      legend.box.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 10, colour = "black"),
      legend.key.width = grid::unit(18, "pt"),
      legend.key.height = grid::unit(12, "pt"),
      legend.spacing.y = grid::unit(0, "pt"),
      legend.box.spacing = grid::unit(0, "pt"),
      legend.margin = margin(0, 0, 0, 0, unit = "pt"),
      plot.margin = margin(5, 5, 5, 5, unit = "pt")
    ) +
    labs(title = title)
  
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

