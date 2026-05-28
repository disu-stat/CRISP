# codes for one iteration
source('auxiliary.R')
source('multiCP.R')
library(putils)

args <- commandArgs(trailingOnly = TRUE)
rep_id <- as.integer(args[1])
params_df <- sim.params(n = c(200, 400, 600, 800, 1000),
                        d=c(2,3,4), r=4,
                         theta=c(1,1.5,2,2.5,3), shuffle=TRUE)
params_df$seed <- with(params_df, n*1000000+d*10000+r*100 + rep_id)

for (j in 1:nrow(params_df)){
  bunch(n, d, r, theta, seed) %=% params_df[j, ]
  set.seed(seed)
  bunch(x, y, mu, clusters) %=% gen_data(n, d, sd=1, theta=theta, r)
  true_label <- clusters != 0
  alpha = 0.05
  p1 = 1-pbeta(cos(alpha)^2,1/2,d/2)
  n_smp = ceiling(1/p1)

  tryCatch({
    est = getCP(x,y, n_smp = n_smp, post_process = TRUE)
  }, error = function(cond) on_error(n=n,d=d,theta=theta,seed=seed,repid=rep_id, errmsg = conditionMessage(cond)))
  
  label = est$label
  loss <- mean(xor(true_label, label))
  loss = min(loss, 1-loss)
  
  no.region <- est$no.region
tryCatch({
      ari <- AdjRandInd(clusters, est$my.clusters)
    }, error = function(cond) on_error(n=n,d=d,theta=theta,seed=seed,repid=rep_id, errmsg = conditionMessage(cond)))
  println(show.params(n, d, r, theta, loss, no.region, ari))
}
