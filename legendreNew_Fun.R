# =======
# Evaluating t-Test validity when assumptions aren't satisfied
# using the Neyman Smooth Test (Legendre Polynomials)
# =======

library(tidyr)
library(ggplot2)
library(dplyr)
library(purrr)
library(checkPlotR)
library(ddst)
library(MASS)
library(bbmle)

# ===== Perform Neyman Smoothness Test

# --- Compute Basis Coefficients
legendre.coef <- function(p.vals, which.basis = 1:4) {
  
  theta.mat <- sapply(which.basis, function(j) {
    colMeans(
      ddst:::ddst.base.legendre(p.vals, j),
      na.rm = TRUE
    )
  })
  
  colnames(theta.mat) <- paste0("theta", which.basis)
  theta.mat
}

# --- Compute P-Values Under Null
legendre.pval <- function(n.legendre, theta.mat, ney.p.out){
  
  z.mat <- sqrt(n.legendre) * theta.mat
  
  pval.marginal <- if (ney.p.out == "two") {
    2 * pnorm(-abs(z.mat))
    
  } else {
    pval.two <- 2 * pnorm(-abs(z.mat)) 
    ifelse(theta.mat >= 0, (pval.two / 2), 1 - (pval.two / 2))
  }
  
  statistic.joint <- n.legendre * rowSums(theta.mat^2)
  pval.joint <- pchisq(statistic.joint, df = ncol(theta.mat),lower.tail = FALSE)
  
  p <- cbind(pval.marginal, joint = pval.joint)
  stat <- cbind(z.mat, joint = statistic.joint)
  
  return(list("stat" = stat, "p" = p))
}

# --- Compute Collection of Neyman Statistics (given distribution)
tTest.neyman <- function(
    n.neyman, n.legendre, n.t.list,
    sim.dist = c("norm", "t", "lognorm", "gamma", "beta"),
    dist.args = list(), 
    which.basis = c(1,2,3,4,5,6),
    chunk.neyman = 10, # compute 10 Neyman stats at a time
    t.p.out = c("two", "left"), ney.p.out = c("two", "left")
){
  
  # Select distribution and default parameters
  sim.dist <- match.arg(sim.dist); t.p.out <- match.arg(t.p.out); ney.p.out <- match.arg(ney.p.out)
  
  default.args <- switch(
    sim.dist,
    norm    = list(sd = 1),
    t       = list(df = 3),
    lognorm = list(meanlog = 0, sdlog = 1),
    gamma   = list(shape = 2, rate = 1),
    beta    = list(shape1 = 1, shape2 = 1) 
  )
  
  dist.args <- utils::modifyList(default.args, dist.args)
  
  # Select random generation function
  rfun <- switch(
    sim.dist,
    norm    = rnorm,
    t       = rt,
    lognorm = rlnorm,
    gamma   = rgamma,
    beta    = rbeta
  )
  
  # Determine theoretical population mean
  pop.mean <- switch(
    sim.dist,
    norm    = 0,
    t       = 0,
    lognorm = exp(dist.args$meanlog + dist.args$sdlog^2 / 2),
    gamma   = dist.args$shape / dist.args$rate,
    beta = 0.5 # not actually neeeded
  )
  
  # Check basic requirements
  if (any(n.t.list < 2) || n.legendre < 1 || n.neyman < 1 || chunk.neyman < 2)
    stop("Sample sizes and chunk.neyman must be positive, with n.t >= 2 and chunk.neyman >= 2.")
  
  if (n.neyman %% chunk.neyman == 1)
    stop("`colMeans()` requies multiple dimensions; check division of n.neyman by chunk.neyman ")
  
  if (sim.dist == "t" && dist.args$df <= 1)
    stop("Student-t df must exceed 1 for a finite population mean.")
  
  # Set names in n.t.list for nice map() outputs
  names(n.t.list) <- unique(n.t.list)
  
  neyman <- map(n.t.list, .f = function(n.t){
    
    # Initialize output
    neyman.stat <- matrix(
      NA_real_,
      nrow = n.neyman,
      ncol = length(which.basis) + 1,
      dimnames = list(
        NULL,
        c(paste0("theta", which.basis), "joint")
      )
    )
    neyman.p <- neyman.stat
    
    starts <- seq(1, n.neyman, chunk.neyman)
    for (start in starts){
      
      end <- min(start + chunk.neyman - 1, n.neyman)
      k <- end - start + 1
      tot.pvals <- k * n.legendre
      
      if(sim.dist == "beta"){
        pval.matrix <- matrix(
          do.call(rfun, c(list(n = tot.pvals), dist.args)),
          nrow = n.legendre,
          ncol = k
        )
      }
      else{
        # Generate and center observations
        t.data <- matrix(
          do.call(rfun, c(list(n = n.t * tot.pvals), dist.args)) - pop.mean,
          nrow = n.t,
          ncol = tot.pvals
        )
        
        # Calculate one-sample t-statistics
        xbar <- colMeans(t.data)
        s2 <- (colSums(t.data^2) - n.t * xbar^2) / (n.t - 1)
        test.statistic.temp <- xbar / sqrt(s2 / n.t)
        
        # Calculate left-tailed (or two-tailed) p-values
        pvals <- switch(
          t.p.out,
          two  = 2 * pt(-abs(test.statistic.temp), df = n.t - 1),
          left = pt(test.statistic.temp, df = n.t - 1, lower.tail = TRUE)
        )
        
        pval.matrix <- matrix(
          pvals,
          nrow = n.legendre,
          ncol = k
        )
      }
      
      # Calculate PianoPlot statistics
      theta.mat <- legendre.coef(pval.matrix, which.basis)
      stats.pvals <- legendre.pval(n.legendre, theta.mat, ney.p.out)
      neyman.p[start:end,] <- stats.pvals$p
      neyman.stat[start:end,] <- stats.pvals$stat
    }
    return(list("stat" = neyman.stat, "p" = neyman.p))
  }
  )
  return(neyman)
}

# --- Compute Collection of Neyman Statistics (null distribution)
tTest.neyman.null <- function(
    n.neyman, n.legendre.list,
    which.basis = c(1,2,3,4,5,6),
    chunk.neyman = 10, # compute 10 Neyman stats at a time
    t.p.out = c("two", "left"), ney.p.out = c("two", "left")
){
  
  # Select distribution and default parameters
  t.p.out <- match.arg(t.p.out); ney.p.out <- match.arg(ney.p.out)
  
  
  # Check basic requirements
  if (any(n.legendre.list < 1) ||  n.neyman < 1 || chunk.neyman < 2)
    stop("Sample sizes and chunk.neyman must be positive, with n.t >= 2 and chunk.neyman >= 2.")
  
  if (n.neyman %% chunk.neyman == 1)
    stop("`colMeans()` requies multiple dimensions; check division of n.neyman by chunk.neyman ")
  
  # Set names in n.t.list for nice map() outputs
  names(n.legendre.list) <- unique(n.legendre.list)
  
  neyman <- map(n.legendre.list, .f = function(n.legendre){
    
    # Initialize output
    neyman.stat <- matrix(
      NA_real_,
      nrow = n.neyman,
      ncol = length(which.basis) + 1,
      dimnames = list(
        NULL,
        c(paste0("theta", which.basis), "joint")
      )
    )
    neyman.p <- neyman.stat
    
    starts <- seq(1, n.neyman, chunk.neyman)
    for (start in starts){
      
      end <- min(start + chunk.neyman - 1, n.neyman)
      k <- end - start + 1
      tot.pvals <- k * n.legendre
      
      # Generate uniform observations
      pval.matrix <- matrix(
        do.call(runif, list(n = tot.pvals)),
        nrow = n.legendre,
        ncol = k
      )
      
      # Calculate PianoPlot statistics
      theta.mat <- legendre.coef(pval.matrix, which.basis)
      stats.pvals <- legendre.pval(n.legendre, theta.mat, ney.p.out)
      neyman.p[start:end,] <- stats.pvals$p
      neyman.stat[start:end,] <- stats.pvals$stat
    }
    return(list("stat" = neyman.stat, "p" = neyman.p))
  }
  )
  return(neyman)
}

# ===== Compute Raw P-Values of t-Test 

tTest.pvalRaw <- function(
    n.legendre, n.t.list,
    sim.dist = c("norm", "t", "lognorm", "gamma", "beta"),
    dist.args = list(), t.p.out = c("two", "left")
){
  
  # Select distribution and default parameters
  sim.dist <- match.arg(sim.dist); t.p.out <- match.arg(t.p.out)
  
  default.args <- switch(
    sim.dist,
    norm    = list(sd = 1),
    t       = list(df = 3),
    lognorm = list(meanlog = 0, sdlog = 1),
    gamma   = list(shape = 2, rate = 1),
    beta    = list(shape1 = 1, shape2 = 1) 
  )
  
  dist.args <- utils::modifyList(default.args, dist.args)
  
  # Select random generation function
  rfun <- switch(
    sim.dist,
    norm    = rnorm,
    t       = rt,
    lognorm = rlnorm,
    gamma   = rgamma,
    beta    = rbeta
  )
  
  # Determine theoretical population mean
  pop.mean <- switch(
    sim.dist,
    norm    = 0,
    t       = 0,
    lognorm = exp(dist.args$meanlog + dist.args$sdlog^2 / 2),
    gamma   = dist.args$shape / dist.args$rate,
    beta    = 0.5 # not needed
  )
  
  # Check basic requirements
  if (any(n.t.list < 2) || n.legendre < 1)
    stop("Sample sizes and chunk.neyman must be positive, with n.t >= 2 and chunk.neyman >= 2.")
  
  if (sim.dist == "t" && dist.args$df <= 1)
    stop("Student-t df must exceed 1 for a finite population mean.")
  
  names(n.t.list) <- unique(n.t.list)
  t.data.all <- map(n.t.list, .f = function(n.t){
    
    if(sim.dist == "beta"){
      pvals <- do.call(rfun, c(list(n.legendre), dist.args))
    }
    else{
      t.data <- matrix(
        do.call(rfun, c(list(n = n.t * n.legendre), dist.args)) - pop.mean,
        nrow = n.t,
        ncol = n.legendre
      )
      
      # Calculate one-sample t-statistics
      xbar <- colMeans(t.data)
      s2 <- (colSums(t.data^2) - n.t * xbar^2) / (n.t - 1)
      test.statistic.temp <- xbar / sqrt(s2 / n.t)
      
      # Calculate left-tailed p-values
      pvals <- switch(
        t.p.out,
        two  = 2 * pt(-abs(test.statistic.temp), df = n.t - 1),
        left = pt(test.statistic.temp, df = n.t - 1, lower.tail = TRUE)
      )
    }
    
    return(pvals)
  }
  )
  
  return(t.data.all)
}

# ===== Plot the t-test p-values and the joint neyman p-values

# --- Plot Helper
pianoPlot <- function(x, title) {
  ggplot(data.frame(p = x), aes(x = p)) +
    geom_histogram(
      breaks = seq(0, 1, length.out = 41),
      color = "black",
      fill = "grey"
    ) +
    labs(
      title = title,
      x = "p",
      y = "Frequency"
    ) +
    theme_classic()
}

# --- Construct the Plot
buildDiagnosticPanel <- function(pvalRaw, neyman.obs, neyman.null, neyman.bench,
                                 n.t.list, sim.dist, dist.args, 
                                 which.basis, level = 0.95, quantile = 0.95){ 
  
  n <- length(n.t.list)
  ncp.null <- ncps.tibble(neyman.null, level)
  ncp.bench <- ncps.tibble(neyman.bench, level)
  ncp.obs <- ncps.tibble(neyman.obs, level)
  plots <- list()
  
  for (i in 1:n){
    title <- ifelse(sim.dist == "beta",
                    sprintf("Raw t-test:"), 
                    sprintf("Raw t-test: (n = %s)", n.t.list[i]))
    plots[[i]] <- pianoPlot(pvalRaw[[i]], title)
  }
  for (i in 1:n){
    title <- sprintf("Neyman Smooth Test (b = %s)", toString(which.basis))
    plots[[n+i]] <- pianoPlot(neyman.obs[[i]][["p"]][,"joint"], title)
  }
  for (i in 1:n){
    compareList <- compareChi(length(which.basis), observed = neyman.obs[[i]][["stat"]][,"joint"],
                               n.t = n.t.list[i], n.neyman = 2000, sim.dist)
    plots[[2*n+i]] <- compareList$plot
  }
  for (i in 1:n){
    target.hard <- 0
    target.soft <- median(ncp.bench[[i]]$stat) # or median???
    plots[[3*n+i]] <- rangePlot(ncp.obs[[i]], 
                                  target.hard = target.hard, 
                                  target.soft  = target.soft,
                                  orderFun = volcano)
  }
  
  return(list("plots" = plots, "summary" = compareList$summary))
}

# --- Output the Plot
drawDiagnosticPanel <- function(panel.list, n.t.list, sim.dist, 
                                dist.args, show.slug = TRUE, silent = FALSE){
  
  n <- length(n.t.list)
  nrow <- if(show.slug) 4 else 2
  grobs <- if(show.slug) panel.list$plots else panel.list$plots[1:(2*n)]
  
  titlesMain <- switch(
    sim.dist,
    norm = sprintf("Normal(sd = %s)", dist.args$sd),
    t = sprintf("t(df = %s)", dist.args$df),
    lognorm = sprintf("LogNormal(meanLog = %s, sdLog = %s)", dist.args$meanlog, dist.args$sdlog),
    gamma = sprintf("Gamma(shape = %s, rate = %s)", dist.args$shape, dist.args$rate),
    beta = sprintf("Forcing Beta(shape1 = %s, shape2 = %s)", dist.args$shape1, dist.args$shape2)
  )
  
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(y = 0.47, height = 0.94))
  grid::grid.draw(gridExtra::arrangeGrob(grobs = grobs, nrow = nrow, ncol = n))
  #grid::grid.draw(gridExtra::arrangeGrob(grobs = panel.list$plots, nrow = 4, ncol = n))
  grid::popViewport()
  
  grid::grid.text(
    titlesMain,
    x = 0.5,
    y = 0.97,
    vjust = 0.5,
    gp = grid::gpar(fontsize = 15, fontface = 1)
  )
  
  if(!silent){
    cat("\n\n\\vspace{1cm}\n\n")
    cat(panel.list$summary)
  }
  
}

# ===== Wrapper:

legendre.wrap <- function(
    n.neyman, n.legendre, n.t.list,
    sim.dist = c("norm", "t", "lognorm", "gamma","beta"),
    dist.args = list(), bench.args = list(shape1 = 0.95, shape2 = 1),
    which.basis = 1:4,
    chunk.neyman = 10, # compute 10 Neyman stats at a time
    t.p.out = c("two", "left"), ney.p.out = c("two", "left"),
    level = 0.95, quantile = 0.95,
    show.slug = TRUE, silent = FALSE)
{
  
  # -----
  # Robustness 
  sim.dist <- match.arg(sim.dist); t.p.out <- match.arg(t.p.out); ney.p.out <- match.arg(ney.p.out)
  
  default.args <- switch(
    sim.dist,
    norm    = list(sd = 1),
    t       = list(df = 3),
    lognorm = list(meanlog = 0, sdlog = 1),
    gamma   = list(shape = 2, rate = 1),
    beta    = list(shape1 = 1, shape2 = 1)
  )
  
  dist.args <- utils::modifyList(default.args, dist.args)
  
  if (any(n.t.list < 2) || n.legendre < 1 || n.neyman < 1 || chunk.neyman < 2)
    stop("Sample sizes and chunk.neyman must be positive, with n.t >= 2 and chunk.neyman >= 2.")
  
  if (n.neyman %% chunk.neyman == 1)
    stop("`colMeans()` requies multiple dimensions; check division of n.neyman by chunk.neyman ")
  
  if (sim.dist == "t" && dist.args$df <= 1)
    stop("Student-t df must exceed 1 for a finite population mean.")
  # -----
  
  neyman.null <- tTest.neyman(n.neyman, n.legendre, n.t.list, "norm", 
                                dist.args = list(sd = 1), which.basis, 
                                chunk.neyman, t.p.out, ney.p.out)
  
  neyman.bench <- tTest.neyman(n.neyman, n.legendre, n.t.list, "beta", 
                              dist.args = bench.args, which.basis, 
                              chunk.neyman, t.p.out, ney.p.out)
  
  neyman.obs <- tTest.neyman(n.neyman, n.legendre, n.t.list, sim.dist, 
                               dist.args, which.basis, chunk.neyman, 
                               t.p.out, ney.p.out)
  
  pvalRaw <- tTest.pvalRaw(n.legendre, n.t.list, sim.dist, dist.args, t.p.out) 
  
  panel.list <- buildDiagnosticPanel(pvalRaw, neyman.obs, neyman.null, neyman.bench, n.t.list, sim.dist, dist.args, which.basis, level, quantile)
  drawDiagnosticPanel(panel.list, n.t.list, sim.dist, dist.args, show.slug, silent)
  
  return(list("neyman" = neyman.obs, "panel.list" = panel.list))
}


# ===== Non-Centrality Parameter

chiLimit <- function(stat.dist, df, level = 0.95){
  alpha <- 1-level
  
  uppers <- sapply(stat.dist, function(stat){
    if (pchisq(stat, df, ncp = 0) <= alpha/2) return(0)
    uniroot(
      function(l) pchisq(stat, df, ncp = l) - (alpha/2),
      c(0, stat^2),
      extendInt = "downX"
    )$root
  })
  
  lowers <- sapply(stat.dist, function(stat){
    if (pchisq(stat, df, ncp = 0) <= (1 - alpha/2)) return(0)
    uniroot(
      function(l) pchisq(stat, df, ncp = l) - (1 - alpha/2),
      c(0, stat^2),
      extendInt = "downX"
    )$root
  })
  
  return(tibble("stat" = stat.dist, "lower" = lowers, "upper" = uppers))
}

ncps.tibble <- function(neyman, level = 0.95){
  return(
    map(neyman, .f = function(x){
      stats <- x$stat
      df <- ncol(stats) - 1 # because `joint` included
      stat.dist <- stats[,"joint"]
      chiLimit(stat.dist, df, level)
    }
    )
  )
}

# =====

rangePlot <- function(tf
                        , target.hard
                        , target.soft
                        , orderFun = slug
                        , conf = 0.95
                        , opacity = 0.2
                        , size = 0.1
                        , title = "Range plot"
                        , targNum = 1e3){
  
  thinner <- max(floor(length(tf$stat)/targNum), 1)
  thinned <- tf[seq(thinner, length(tf$stat), thinner),]
  
  return(ggplot(
    orderFun(thinned)
    , aes(x = quantile, y = stat, ymin = lower, ymax = upper)
  )
  + geom_pointrange(
    alpha = opacity, size = size,
    aes(color = case_when(
      lower <= target.hard & upper >= target.hard ~ "grey",
      lower > target.hard & lower <= target.soft &
        upper >= target.soft ~ "light red",
      TRUE ~ "dark red"
    ))
    #aes(color = case_when(
    #  lower > target.hard & lower > target.soft ~ "dark red",
    #  lower > target.hard & upper < target.soft ~ "soft red",
    #  TRUE ~ "grey"
    #))
    # aes(color = case_when(
    #   lower > target.hard ~ "dark red",
    #   lower <= target.hard & upper < target.soft ~ "soft red",
    #   TRUE ~ "grey"
    # ))
  )
  + geom_hline(yintercept = target.hard, color = "blue")
  + geom_hline(yintercept = target.soft, color = "skyblue")
  + geom_vline(
    xintercept = c((1 - conf)/2, 1 - (1 - conf)/2)
    , lty = 2, col = "red"
  )
  + xlab("index")
  + ylab("ncp")
  + ggtitle(title)
  + scale_x_continuous(expand = c(0,0)
                       , breaks = c((1 - conf)/2, 0.25, 0.5, 0.75, 1-(1 - conf)/2)
                       , labels = function(breaks){signif(breaks, 3)})
  + scale_color_manual(values = c(
    "grey" = "grey",
    "light red" = "red",
    "dark red" = "red4"
  ))
  + guides(color = "none")
  + theme_classic()
  )
}


volcano <- function(tf){
  numEst <- nrow(tf)
  return(tf 
         %>% arrange(stat) 
         %>% mutate(quantile = ((1:numEst)-1/2)/numEst))
}

# ===== Compare Observed Neyman Distribution w/ Assumed

null.llk <- function(df, ncp, x) {
  -sum(dchisq(x, df = df, ncp = ncp, log = TRUE))
}

mle.est <- function(dat, df){
  mle2(
    null.llk,
    start = list(ncp = 0),
    fixed = list(df = df),
    data = list(x = dat),
    method = "L-BFGS-B",
    lower = c(ncp = 0),
    trace = FALSE
  )
}

# --- Visualize Density Plot & Compare Moments + Quantiles
compareChi <- function(df, observed, n.t, n.neyman, sim.dist, silent = FALSE){ 
  
  stat.dat <- observed
  ney.mle <- mle.est(stat.dat, df = df)
  ncp.ref <- coef(ney.mle)["ncp"]
  ref.sim <- rchisq(n.neyman, df = df, ncp = ncp.ref)
  
  mean.ref <- df + ncp.ref; mean.obs <- mean(stat.dat)
  var.ref <- 2*(df + 2*ncp.ref); var.obs <- var(stat.dat)
  quant.ref <- quantile(ref.sim, p = c(0.05, 0.95))
  quant.obs <- quantile(stat.dat, p = c(0.05, 0.95))
  
  lower.diff <- quant.ref[["5%"]] - quant.obs[["5%"]]
  upper.diff <- quant.obs[["95%"]] - quant.ref[["95%"]]
  
  plot <-
    ggplot() +
    geom_density(data = as_tibble(stat.dat), aes(x=value, color = "Empirical")) +
    geom_density(data = as_tibble(ref.sim), aes(x=value, colour = "Reference")) +
    labs(x = "Neyman", title = "Empirical vs Reference Distribution",
         color = "Distibution") +
    theme_classic() 
  
  summary <- c(
    if (sim.dist != "beta") sprintf("Sample Size: %d", n.t),
    sprintf("Reference NCP: %.3f  \n", ncp.ref),
    sprintf("Reference Exp: %.3f; Observed Exp: %.3f  \n", mean.ref, mean.obs),
    sprintf("Reference Var: %.3f; Observed Var: %.3f  \n", var.ref, var.obs),
    paste0("Reference Pr%: ", paste(sprintf("%s = %.3f", names(quant.ref), quant.ref), collapse = "; "), "  \n"),
    paste0("Observed Pr%: ", paste(sprintf("%s = %.3f", names(quant.obs), quant.obs), collapse = "; "), "  \n"),
    sprintf("Var(Obs) > Var(Ref): %s; Lower Diff = %.3f; Upper Diff = %.3f  \n", var.obs > var.ref, lower.diff, upper.diff)
  )
  
  return(list("plot" = plot, "q.comp" = c(lower.diff, upper.diff), "summary" = summary))
}

# --- Distribution of NCP MLE
nullSims.ncp <- function(
    reps, n.neyman, n.legendre, n.t.list = 10,
    which.basis = 1:4,
    chunk.neyman = 1000, # compute 10 Neyman stats at a time
    t.p.out = c("two", "left"), ney.p.out = c("two", "left"))
{
  
  mles <- 
    replicate(reps, {
      neyman.null <- tTest.neyman(n.neyman, n.legendre, n.t.list, "beta", 
                                  dist.args = list(shape1 = 1, shape2 = 1), which.basis, 
                                  chunk.neyman, t.p.out, ney.p.out)
      
      stat.dist <- neyman.null[[1]]$stat[,"joint"] # since it maps over n.t.list
      ncp.mle <- coef(mle.est(stat.dist, length(which.basis)))[["ncp"]]
    }
    )
  
  return(mles)
}

# ===== Simulate Neyman statistics for some specific MVN coefficients

varianceNeyman <- function(n.neyman, mu, Sigma, which.basis){
  
  z.mat <- mvrnorm(n.neyman,mu,Sigma) # null: root(n)*theta_k ~ N(0,1)
  statistic.joint <- rowSums(z.mat^2)
  stat <- cbind(z.mat, statistic.joint)
  colnames(stat) <- c(paste0("theta", which.basis),"joint")
  return(stat)
}

varianceNeyman.wrap <- function(n.neyman, mu, Sigma.grid, n.t.list, sim.dist) {
  
  for (i in seq_along(Sigma.grid)) {
    
    Sigma <- Sigma.grid[[i]]
    
    rownames(Sigma) <- paste0("V", 1:4) # assuming 4 basis
    colnames(Sigma) <- paste0("V", 1:4) # assuming 4 basis
    
    cat("\n\n")
    cat(sprintf("## Covariance Configuration %d\n\n", i))
    
    Sigma.df <- as.data.frame(Sigma)
    Sigma.df <- cbind(Variable = rownames(Sigma), Sigma.df)
    
    cat(knitr::kable(
      Sigma.df,
      digits = 3,
      format = "pipe",
      row.names = FALSE
    ), sep = "\n")
    
    cat("\n\n")
    
    vn <- varianceNeyman(n.neyman, mu[[i]], Sigma, 1:4) # assuming 4 basis
    cvn <- compareChi(4, vn[, "joint"], n.t.list[i], n.neyman, sim.dist) # assuming 4 basis
    
    cat(cvn$summary)
    
    cat("\n\n\\vspace{1cm}\n\n")
    print(cvn$plot)
    
    cat("\n\n\\newpage\n\n")
  }
}

# ===== Visualize Legendre Polynomial

basisPlot <- function(legendre.dat, n.t.list, n.legendre, which.basis){
  
  n <- length(n.t.list)
  ncol <- 1
  nrow <- n
  
  oldpar <- par(mfrow = c(nrow, ncol),
                mar = c(5, 5, 5, 5))
  
  on.exit(par(oldpar))
  
  x <- seq(0, 1, 0.01)
  
  for (n.t in n.t.list) {
    
    polys <- map(c(0, which.basis), .f = function(basis) {
      
      p <- ddst:::ddst.polynomial.fun[[basis + 1]]
      y <- sapply(x, p)
      
      if (basis == 0) {
        coef <- 1
      } else {
        coef <- mean(
          unname(legendre.dat$neyman[[as.character(n.t)]]$stat[, basis])
        ) / sqrt(n.legendre)
      }
      
      coef * y
    })
    
    ys <- rowSums(do.call(cbind, polys))
    
    plot(x, ys, type = "l",
         main = paste("n.t =", n.t),
         xlab = "u",
         ylab = "f(u)")
    
    abline(h = 1, lty = 2, col = "red")
  }
}


# =====

#n.neyman <- 2000; n.legendre <- 2000; n.t.list <- c(10,100)
#t <- legendre.wrap(n.neyman, n.legendre, n.t.list, 
#              sim.dist = "t", dist.args = list(df = 2),
#              which.basis = 1:4, chunk.neyman = 1000, 
#              t.p.out = "left", ney.p.out = "left", 
#              level = 0.95, quantile = 0.95, 
#              show.slug = TRUE, silent = TRUE)

#b <- legendre.wrap(n.neyman, n.legendre, n.t.list, 
#                   sim.dist = "beta", dist.args = list(shape1 = 0.95, shape2 = 1),
#                   which.basis = 1:4, chunk.neyman = 1000, 
#                   t.p.out = "left", ney.p.out = "left", 
#                   level = 0.95, quantile = 0.95, 
#                   show.slug = TRUE, silent = TRUE)

#b <- legendre.wrap(n.neyman, n.legendre, n.t.list, 
#                   sim.dist = "beta", dist.args = list(shape1 = 1, shape2 = 1),
#                   which.basis = 1:4, chunk.neyman = 1000, 
#                   t.p.out = "left", ney.p.out = "left", 
#                   level = 0.95, quantile = 0.95, 
#                   show.slug = TRUE, silent = TRUE)
