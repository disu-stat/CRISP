#nolint start
#' @description This function peforms the sampling of A and B pairs and computes the CUSUMs and RSS for each pair and counts the number of data points in A and B. It returns a data frame with the sampled A and B parameters, their corresponding CUSUM statistic T, RSS R, and the sizes of A and B.
#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @param n_smp number of normal vectors to draw (default 1000)
#' @param post_process logical, whether to perform post-processing to refine the disc parameters (default TRUE)
#' @export
#' @examples
#' \donttest{
#' data = gen_data(n = 100, d = 3, sd = 1, theta = 1, r = 4)
#' out = get_data_info_concentric(x = data$x, y = data$y, n_smp = 1000, use.rss = TRUE)
#' }
get_data_info_concentric = function(x, y, n_smp = 10^3, use.rss = TRUE){
  n = nrow(x); d = ncol(x); 
  Acol = c(paste0('d',1:d),'A_radius'); Bcol = c(paste0('d',1:d),'radius')
  
  coef1_global <<- suppressWarnings(outer(1:n, 1:n, function(t,m){ifelse(m>t, sqrt(m/t/(m-t)), 0)}))
  coef2_global <<- suppressWarnings(outer(1:n, 1:n, function(t,m){ifelse(m>t, sqrt(t/(m-t)/m), 0)}))
  coef3_global <<- suppressWarnings(outer(1:n, 1:n, function(t,m){ifelse(m>t, 1/(m-t), 0)}))
  coef4_global <<- coef1_global ^ 2
  qchisq_global <<- qchisq(0.95, df=1:n)
  
  B_info = matrix(NA, nrow = 0, ncol = d+6)
  colnames(B_info) <- c(Acol,'radius', 'T','R','sizeA','sizeB')
  for (i in 1:n_smp){
    centre.i <- rnorm(d)
    centre.i <- centre.i / sqrt(sum(centre.i^2))
    out <- get.TR.onedirection(x, y, centre.i, use.rss = use.rss)
    if (!is.null(out)){
      B_info <- rbind(B_info, c(centre.i, out))
    }
  }
  if(nrow(B_info) >0) B_info <- cbind(B_info, id=1:nrow(B_info))
  return(B_info)

}


#' @description This function implements the CRISP method as described in the paper
#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @param n_smp number of normal vectors to draw (default 1000)
#' @param post_process logical, whether to perform post-processing to refine the disc parameters (default TRUE)
#' @param sd.hat logical, whether to use estimated standard deviation for thresholding (default FALSE)
#' @param full.info logical, whether to return full information including initial candidates and post-processed candidates (default FALSE)
#' @param use.rss logical, whether to use RSS for candidate selection (default TRUE)
#' @export
#' @examples
#' \donttest{
#' data = gen_data(n = 100, d = 3, sd = 1, theta = 1, r = 4)
#' out = getCP(x = data$x, y = data$y, n_smp = 1000, post_process = TRUE, sd.hat = FALSE, full.info = FALSE, use.rss = TRUE)
#' }
getCP = function(x, y, n_smp = 10^3, post_process = TRUE, sd.hat = FALSE, full.info = FALSE, use.rss = TRUE){
  n = dim(x)[1];  d=dim(x)[2]
  Acol = c(paste0('d',1:d),'A_radius'); Bcol = c(paste0('d',1:d),'radius')
  B_info = get_data_info_concentric(x,y, n_smp = n_smp, use.rss = use.rss)
  B_info[,'T'] <- setNA(B_info[,'T'], 0)
  if(sd.hat == TRUE){sd = get.mad.from.mst(x, y)}
  lamT <- sqrt(2 * log(n / 2 * n_smp))
  sigT <- B_info[,'T'] > lamT

  #initialization
  change_region <- matrix(0, nrow=0, ncol=ncol(B_info), dimnames = dimnames(B_info))
  change_region.init <- B_info[sigT, , drop=FALSE]
  change_region.init <- change_region.init[order(change_region.init[,'T'], decreasing=TRUE),, drop=FALSE] 
  change_region.removed <- change_region.processed <- change_region.init
  
  ### if there are candidates, post-process & discard overlapping ones
  if(any(sigT)){
      change_region.removed <- remove.overlap(change_region.init, n, x, y, lamT, use.rss)
      change_region.processed <- change_region.removed
      
      if (post_process){
        change_region.processed[,c(Acol,'T','sizeA')] <- get.post.processed(x = x, y = y, disc.info = change_region.removed, n_perb = n_smp)
      }
      
      change_region <- remove.overlap(change_region.processed, n, x, y, lamT)
  }

  no.region = nrow(change_region)
  if (no.region > 0){
    mem = matrix(nrow = n, ncol = no.region)
    for(i in 1:no.region){
      region = change_region[i,paste0('d',1:d)]
      mem[,i]=membership(x,region,change_region[i,'A_radius'])
    }
    
    my.clusters = rowSums(mem%_*_%(1:no.region))
    label <- apply(mem, 1, any) 
    
  } else {
    my.clusters = rep(0,n)
    label=rep(FALSE,n)
    no.region = 0
  }
 
  if(full.info == FALSE)  return(list(change_region=change_region, no.region =no.region, my.clusters = my.clusters, label=label))
  return(list(change_region=change_region, no.region =no.region, my.clusters = my.clusters, label=label, change_init= change_region.init, change_removed = change_region.removed, change_processed = change_region.processed ,B_info=B_info))
}
#nolint end