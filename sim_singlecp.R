# codes for one iteration
source('auxiliary.R')
source('singleCP.R')
library(putils)

args <- commandArgs(trailingOnly = TRUE)
rep_id <- as.integer(args[1])

params_df <- sim.params(n = c(200, 400, 600, 800, 1000),
                        d = c(2, 3, 4), r = 1,
                        theta = c(1, 1.5, 2, 2.5, 3), shuffle = TRUE)
params_df$seed <- with(params_df, n * 1000000 + d * 10000 + r * 100 + rep_id)

for (j in 1:nrow(params_df)){
  bunch(n, d, r, theta, seed) %=% params_df[j, ]
  set.seed(seed)
  bunch(x, y, mu, clusters) %=% gen_data(n, d, sd=1, theta=theta, r)
  true_label <- clusters != 0
  alpha = 0.05
  p1 = 1-pbeta(cos(alpha)^2,1/2,d/2) #P(angle1 <0.05)
  n_smp = ceiling(1/p1)
    
  est = getCP_single(x, y, post_process = TRUE, n_smp = n_smp)
  label = est$label
  loss <- mean(xor(true_label, label))
  loss = min(loss, 1-loss)

  println(show.params(n, d, r, theta, loss))
}
