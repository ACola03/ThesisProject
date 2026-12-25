# ===== SlugPlot Example

rangePlot <- function(tf
                      , target = "sampleMean"
                      , orderFun = slug
                      , conf = 0.95
                      , opacity = 0.2
                      , size = 0.1
                      , title = "Range plot"
                      , targNum = 1e3){
  if(target == "sampleMean"){
    target <- mean(tf$est)
  }
  thinner <- max(floor(length(tf$est)/targNum), 1) # is this reducing the # of CIs plotted
  thinned <- tf[seq(thinner, length(tf$est), thinner),]
  
  return(ggplot(
    orderFun(thinned)
    , aes(x = quantile, y = est, ymin = lower, ymax = upper)
  )
  + geom_pointrange(alpha = opacity, size = size
                    , aes(color = ifelse(lower > target | upper < target
                                         , "red", "grey")))
  + geom_hline(yintercept = target, color = "blue")
  + geom_vline(
    xintercept = c((1 - conf)/2, 1 - (1 - conf)/2)
    , lty = 2, col = "red"
  )
  + xlab("index")
  + ylab("estimate")
  + ggtitle(title)
  + scale_x_continuous(expand = c(0,0)
                       , breaks = c((1 - conf)/2, 0.25, 0.5, 0.75
                                    , conf + (1 - conf)/2)
                       , labels = function(breaks){signif(breaks, 3)})
  + scale_color_manual(values = c("grey" = "grey", "red" = "red"))
  + guides(color = "none")
  + theme_classic()
  )
}

slugExample <- function(reps, n, mu.obs) {
  crit   <- qnorm(0.975)
  margin <- crit / sqrt(n)
  
  # Each column is one sample of size n from N(mu.obs, 1)
  samples <- matrix(rnorm(n * reps, mean = mu.obs, sd = 1), nrow = n, ncol = reps)
  est     <- colMeans(samples)
  
  tibble(
    est     = est,
    lower   = est - margin,
    upper   = est + margin,
  )
}

# ===== Mini Raw P-Value Wrap

pvalRaw.plot <- function(pvalRaw, sim.dist, dist.args){
  
  titlesMain <- switch(
    sim.dist,
    norm = sprintf("t-test raw p-values: Data ~ Normal(sd = %s)", dist.args$sd),
    t = sprintf("t-test raw p-values: Data ~ t(df = %s)", dist.args$df),
    lognorm = sprintf("t-test raw p-values: Data ~ LogNormal(meanLog = %s, sdLog = %s)", dist.args$meanlog, dist.args$sdlog),
    gamma = sprintf("t-test raw p-values: Data ~ Gamma(shape = %s, rate = %s)", dist.args$shape, dist.args$rate),
    beta = sprintf("t-test raw p-values: Data ~ Forcing Beta(shape1 = %s, shape2 = %s)", dist.args$shape1, dist.args$shape2)
  )
  
  do.call(cbind, pvalRaw) %>%
    as_tibble() %>%
    pivot_longer(cols = everything(), 
                 names_to = "n", 
                 values_to = "p") %>%
    arrange(n) %>%
    ggplot() + 
    geom_histogram(aes(x = p), 
                   breaks = seq(0, 1, length.out = 41),
                   color = "black", fill = "grey") +
    facet_wrap(~n) +
    ggtitle(titlesMain) +
    theme_classic()
}

pvalRaw.wrap <- function(
    n.legendre, n.t.list,
    sim.dist = c("norm", "t", "lognorm", "gamma", "beta"),
    dist.args = list(), t.p.out = c("two", "left")){
  
  pvalRaw <- tTest.pvalRaw(n.legendre, n.t.list, 
                           sim.dist, dist.args,
                           t.p.out)
  pvalRaw.plot(pvalRaw, sim.dist, dist.args)
}
  