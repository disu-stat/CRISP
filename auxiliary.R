#nolint start
library(putils)
library(InspectChangepoint)

#' @param x coordinate matrix for observation locations
#' @param v centre of the disc
#' @param r radius of the disc
membership = function(x,v,r){
 ( x%*%v)>=(cos(r)-1e-10)
}

#' @description Generate a dataset with three change regions and iid normal noise for simulation purpose
#' @param n sample size
#' @param d dimension parameter of ambient space
#' @param sd standard deviation of data if known
#' @param theta the change size
#' @param r number of change regions
#' @export
#' @examples
#' \donttest{
#' data = gen_data(n = 100, d = 3, sd = 1, theta = 1, r = 4)
#' }
gen_data = function(n = 100, d = 3, sd = 1, theta = 1, r = 4){
  x0 = matrix(data = rnorm(n*d), ncol = d)
  x = x0/sqrt(rowSums(x0^2))
  mem = matrix(nrow = n, ncol = r)
  
  if(r==4){
    if (d == 2 & r == 4) {
      v1 <- c(1, 0)
      v2 <- c(0, 1)
      v3 <- c(-1, 0)
      v4 <- c(0, -1)
      rad <- 0.3
    }
    if (d == 3 & r == 4) {
      v1 <- c(1, 1, 1)
      v2 <- c(1, -1, -1)
      v3 <- c(-1, 1, -1)
      v4 <- c(-1, -1, 1)
      rad <- 0.6
    }
    if (d == 4 & r == 4) {
      v1 <- c(1, 1, 1, -1)
      v2 <- c(1, -1, -1, -1)
      v3 <- c(-1, 1, -1, -1)
      v4 <- c(-1, -1, 1, -1)
      rad <- 0.7
    }

    vertices <- t(apply(rbind(v1, v2, v3, v4), 1, vector.normalise))
    true_regions <- cbind(vertices, rad)

    for (i in 1:r) {
      region <- vertices[i, ]
      mem[, i] <- membership(x, region, rad)
    }

    clusters = rowSums(mem %_*_% (1:r))
    if (d > 2) {
      mu <- theta * (clusters != 0) * (-1)^clusters
    } else {
      mu <- theta * (clusters != 0)
    }
  }
  
  if(r==1){
    v1 <- rep(1, d); v1 = v1/sqrt(sum(v1^2))
    rad <- acos(3/4)
    mem[, 1] <- membership(x, v1, rad)
    clusters = rowSums(mem %_*_% (1:r))
    mu <- theta * (clusters != 0)
  }

  e = rnorm(n = n, mean = 0, sd = sd)
  y = mu+e
  return(list('x'=x,'y'=y,'mu'=mu,'clusters' = clusters))
}


#' @description Calculate the spherical area of d-dimensional sphere
#' @param d the dimension
sphere.area = function(d){
  2*pi^{d/2}/gamma(d/2)
}

#' @description Calculate residual sum of squares of vector v
#' @param v input vector
RSS <- function(v){
  sum((v - mean(v))^2)
}

#' @description Calculate cusum wrt disc A and B. If B==NULL, it is the non-local cusum
#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @param A inner disc
#' @param B outer disc
#' @param Arad radius of disc A
#' @param Brad radius of disc B
#' @export
#' @examples
#' \donttest{
#' n = 100; d = 3
#' data = gen_data(n = n, d = d, sd = 1, theta = 1, r = 1)
#' discA = c(1,1,1)/sqrt(3); radA = 0.6
#' T = one.T(x = data$x, y = data$y, A = discA, Arad = radA)
#' }
one.T <- function(x, y, A, Arad, B = NULL, Brad = NULL){
  n = length(y)
  memA = membership(x,A,Arad)
  if(is.null(B)){memB = rep(1,n)}else{memB=membership(x,B,Brad)}
  mA = sum(memA); mB = sum(memB)
  if(mA*mB!=0){
    sqrt(mA*(mB-mA)/mB)*abs( sum(y*memA)/mA-sum(y*(1-memA)*memB)/(mB-mA) )
  }else{0}
}

#' @description Calculate cusum wrt one disc A and B
#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @param A inner disc
#' @param B outer disc
#' @param Arad radius of disc A
#' @param Brad radius of disc B
one.RSS <- function(x, y, A, Arad, B = NULL, Brad = NULL){
  n = length(y)
  memA = membership(x,A,Arad)
  if(is.null(B)){memB = rep(1,n)}else{memB=membership(x,B,Brad)}
  mA = sum(memA); mB = sum(memB)
  if(mA*mB!=0){
    RSS(y[as.logical(memA)])+RSS(y[as.logical((1-memA)*memB)])
  }else{0}
}

#' @description Calculate the geodesic given an intercept
#' @param proj the length of the projection between two vectors
to.rad = function(proj){
  acos(pmax(pmin(proj,1),-1))
}

#' @description Calculate the count of data points in the intersection of elements from test regions and reference regions
#' @param x locations of data points
#' @test_regions coordinates and radius of test regions
#' @test_regions coordinates and radius of reference regions
intersection_count = function(x, test_regions, ref_regions=test_regions, get.uniq = FALSE){
  if (!is.matrix(test_regions)) test_regions <- matrix(test_regions, nrow=1)
  if (!is.matrix(ref_regions)) ref_regions <- matrix(ref_regions, nrow=1)
  bunch(m, d1) %=% dim(test_regions)
  bunch(k, d2) %=% dim(ref_regions)
  bunch(n, d) %=% dim(x)
  
  membership_test = matrix(NA, m, n)
  membership_ref = matrix(NA, k, n)
  for (i in 1:m){
    membership_test[i, ] = membership(x, test_regions[i, 1:d], test_regions[i, d+1])
  }
  for (i in 1:k){
    membership_ref[i, ] = membership(x, ref_regions[i, 1:d], ref_regions[i, d+1])
  }
  
  out = membership_test %*% t(membership_ref)
  out_lastcol = rowSums(membership_test) - membership_test%*%apply(membership_ref,2,any)
  out = cbind(out, out_lastcol)
  colnames(out) = c(paste0('ref',1:k),'other')
  
  if(get.uniq == TRUE){
    id = 1:m
    uniq.cover = apply(out[,1:k,drop=FALSE],1,function(v){sum(v==0)==(k-1)})
    id = id[uniq.cover]
    out = out[uniq.cover, , drop=FALSE] 
    
    ref.col = apply(out, 1, function(v) which(v != 0)[1])
    ord = order(ref.col)
    id = id[ord]
    out =  out[ord, ,drop=FALSE]
    out = cbind(out,id)
  }
  return(out)
}

#' @description This function calculates the CUSUM and RSS of concentric disc pairs for a specified centre, and returns the corresponding statistics and sizes of A and B. It is used in the get_data_info_concentric function to compute the candidate discs.
#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @param v candidate direction for the disc centre
#' @param use.rss boolean var indicating whether to test RSS before calculating CUSUM
#' @export
#' @examples
#' \donttest{
#' data = gen_data(n = 100, d = 3, sd = 1, theta = 1, r = 4)
#' out = get.TR.onedirection(x = data$x, y = data$y, v = c(1,1,1)/sqrt(3), use.rss = TRUE)
#' }
get.TR.onedirection <- function(x, y, v, use.rss = TRUE){
  n <- length(y)
  d = dim(x)[2]
  x_proj <- x %*% v
  ord0 <- order(x_proj, decreasing=TRUE)
  ord <- ord0[x_proj[ord0] > 0]
  l <- length(ord)
  if (l <= 2) return(NULL)
  
  x_sorted <- x_proj[ord]
  y_sorted <- y[ord]

  Sy <- cumsum(y_sorted) 
  Ts <- coef1_global[1:l, 1:l] * Sy - coef2_global[1:l, 1:l] %_*_% Sy
  if (d > 2) Ts <- abs(Ts)
  Ts[lower.tri(Ts, diag = TRUE)] <- 0
  
  y_cumsum <- cumsum(y_sorted)
  y2_cumsum <- cumsum(y_sorted^2)
  
  ts  <- row(matrix(0, l, l))     # i
  ms <- col(matrix(0, l, l))
  valid <- ts < ms & ms >= 2
  
  if(use.rss == TRUE){ 
    frac <- 2/3
    ts_left  <- ceiling(ts * frac)
    ts_right <- ms - ceiling((ms - ts) * frac)
    RSS_in <- y2_cumsum[ts_left] - y_cumsum[ts_left]^2 / ts_left
    RSS_out <- y2_cumsum[ms] - y2_cumsum[ts_right] - (y_cumsum[ms] - y_cumsum[ts_right])^2 / (ms - ts_right)
    RSS_in[!valid] <- 0; RSS_out[!valid] <- 0
    
    filter_in <- filter_out <- matrix(FALSE, l, l)
    filter_in[valid] <- RSS_in[valid] <= qchisq_global[pmax(1, ts_left[valid] - 1)]
    filter_out[valid] <- RSS_out[valid] <= qchisq_global[pmax(1, ms[valid] - ts_right[valid] - 1)]
    filter <- filter_in * filter_out
    
    if (sum(filter) == 0) return(NULL)
    Ts_filtered <- Ts * filter
    
  }else{
    Ts_filtered = Ts*valid
  }


  bunch(A_idx, B_idx) %=% which(Ts_filtered == max(Ts_filtered), arr.ind=TRUE)[1,]
  
  Tmax = max(Ts_filtered)
  R=-1
  if(use.rss == TRUE)  R = (RSS_in + RSS_out)[A_idx,B_idx]
  sizeA = A_idx
  sizeB = B_idx
  radA = to.rad(x_sorted[A_idx])
  radB = to.rad(x_sorted[sizeB])
  
  if ((sizeA / sizeB > 2/3) | (radA > 2/3*pi/2)) return(NULL)
  
  out = c(radA = radA, radB = radB, Tmax = Tmax, R = R, 
             sizeA = sizeA, sizeB= sizeB)
  return(out)
}

#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @param A_disc inner disc A
#' @param B_disc outer disc B
compute_contrast <- function(x, y, A_disc, B_disc){
  d <- ncol(x)
  A_centre <- A_disc[1:d]; A_radius <- A_disc[d+1]
  B_centre <- B_disc[1:d]; B_radius <- B_disc[d+1]
  in_A <- membership(x, A_centre, A_radius)
  in_B <- membership(x, B_centre, B_radius)
  in_C <- in_B & (!in_A) # C = B setminus A
  nA <- sum(in_A); nB <- sum(in_B); nC <- sum(in_C)
  if (nA == 0 || nC == 0) return(0)
  return(abs(mean(y[in_A]) - mean(y[in_C])) * sqrt(nA * nC / nB))
}


#' @description This function removes overlapping discs starting from the one which gives the largest cusum value T
#' @param discs a matrix with m rows storing information of m discs.
#' @param n sample size
#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @param lamT the threshold for CUSUM statistic T
#' @param use.rss boolean var indicating whether to test RSS before calculating CUSUM
#' @export
#' @examples
#' \donttest{
#' n = 100; d = 3; n_smp = 1000; use.rss = TRUE; lamT = sqrt(2 * log(n / 2 * n_smp))
#' data = gen_data(n = n, d = d, sd = 1, theta = 1, r = 4)
#' region.init = get_data_info_concentric(x = data$x, y = data$y, n_smp = n_smp, use.rss = use.rss)
#' region.removed = remove.overlap(discs = region.init, n = n, x = data$x, y = data$y, lamT = lamT, use.rss = use.rss)
#' }
remove.overlap = function(discs, n, x, y, lamT, use.rss=TRUE){
  bunch(n, d) %=% dim(x)
  m <- nrow(discs)
  Acol <- c(paste0('d',1:d),'A_radius'); Bcol <- c(paste0('d',1:d),'radius')
  discs <- discs[order(discs[,'T'], decreasing=TRUE), , drop=FALSE]
  omega <- 0.05
  regions_enlarged <- discs[,Acol,drop=FALSE]
  regions_enlarged[, d+1] <- regions_enlarged[, d+1] + omega
  no_inter <- (intersection_count(x, regions_enlarged, regions_enlarged)[,1:m,drop=FALSE])==0
  
  selected_discs <- c()
  selected_x <- rep(FALSE, n)
  possible = rep(TRUE, m)
  
  while (length(selected_discs) < m){
    # idx is the next possible disc to be considered
    idx <- length(selected_discs) + 1
    T_stat <- compute_contrast(x[!selected_x, ], y[!selected_x], discs[idx, Acol], discs[idx, Bcol])
    if (T_stat > lamT){ # include idx if CUSUM is still large
      selected_discs = c(selected_discs, TRUE)
      num_selected = length(selected_discs)
      possible = possible[-1] & apply(no_inter[(1:num_selected)[selected_discs], num_selected:m,drop=FALSE],2,all)[-1]
      selected_x <- selected_x | membership(x, discs[idx, Acol[1:d]], discs[idx, 'A_radius'])
    } else { # do not include idx otherwise
      selected_discs = c(selected_discs, FALSE)
      possible = possible[-1]
    }
    j = find.first(c(possible, TRUE)) - 1
    selected_discs = c(selected_discs, rep(FALSE, j))
    if (j > 0) possible = possible[-(1:j)]
  }
  
  discs_sel <- discs[selected_discs, , drop=FALSE]

  keep <- rep(FALSE, nrow(discs_sel))
  for (i in 1:nrow(discs_sel)){
    selected_x <- rep(FALSE, n)
    for (j in 1:nrow(discs_sel)){
      if (j != i){
        selected_x <- selected_x | membership(x, discs_sel[j, Acol[1:d]], discs_sel[j, 'A_radius'])
      }
    }
    T_stat <- compute_contrast(x[!selected_x, ], y[!selected_x], discs[i, Acol], discs[i, Bcol])
    if (T_stat > lamT) keep[i] <- TRUE
  }
  return(discs[selected_discs, , drop=FALSE])
}


#' @description This function peforms post-processing step for a set of given discs
#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @param disc.info a matrix of m discs. Column names contain A coordinates, A radius, B coordinates, B radius, size A, T
#' @param n_perb number of perturbations
#' @param div the scale of perturbation
#' @export
#' @examples
#' \donttest{
#' n = 100; d = 3; n_smp = 1000; use.rss = TRUE
#' data = gen_data(n = n, d = d, sd = 1, theta = 1, r = 4)
#' region.init = get_data_info_concentric(x = data$x, y = data$y, n_smp = n_smp, use.rss = use.rss)
#' region.post = get.post.processed(x = data$x, y = data$y, disc.info = region.init, n_perb = 1e3)
#' }
get.post.processed = function(x, y, disc.info, n_perb){
  m = dim(disc.info)[1]; d = dim(x)[2]
  for(i in 1:m){
    v = disc.info[i,paste0('d',1:d)]; rad = disc.info[i,'radius'];
    div = (sphere.area(d)/n_perb)^{1/d}
    v.perb = matrix(rnorm(n_perb*d,0,div),nrow = n_perb)%_+_%v; v.perb = t(apply(v.perb,1,vector.normalise))
    
    xinsideB=x%*%v>=cos(rad)
    x.in.B = x[xinsideB,,drop=FALSE];
    y.in.B = y[xinsideB]
    x_proj <- x.in.B %*% t(v.perb)
    ord = apply(x_proj,2,order, decreasing = TRUE)
    ord = matrix(ord, nrow = dim(x_proj)[1])
    x_sorted = x_proj
    y_sorted = x_proj
    for(j in 1:n_perb){
      x.proj.j = x_proj[,j]
      x_sorted[,j] = x.proj.j[ord[,j]]
      y_sorted[,j] = y.in.B[ord[,j]]
    }
    Ts = t(abs(InspectChangepoint::cusum.transform(t(y_sorted))))
    
    Ainside_B <- to.rad(x_sorted) %_+_% to.rad(as.numeric(v.perb %*% v)) <= rad
    Ainside_B <- Ainside_B[-nrow(Ainside_B), ]
    Ts = Ts * Ainside_B
    if(max(Ts)>=disc.info[i,'T']){
      tmp <- which(Ts == max(Ts), arr.ind = TRUE)[1,]
      Tmax <- max(Ts)
      A_idx = tmp[2]
      A.rad <- to.rad(x_sorted[tmp[1],A_idx])
      sizeA <- tmp[1]
      disc.info[i, c(paste0('d',1:d),'A_radius','T','sizeA')] <- c(v.perb[A_idx,],A.rad,Tmax,sizeA)
    }
    
  }
  return(disc.info[,c(paste0('d',1:d),'A_radius','T','sizeA')])
}

#' @description This function peforms post-processing step for one given disc
#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @param disc the disc whose to perturb around
#' @param rad the radius of the disc
#' @param Tmax the CUSUM statistic of the input disc
#' @param n_perb number of perturbations
#' @export
#' @examples
#' \donttest{
#' n = 100; d = 3; n_smp = 1000
#' data = gen_data(n = n, d = d, sd = 1, theta = 1, r = 1)
#' disc = c(1,1,1)/sqrt(3); rad = 0.6
#' Tmax = one.T(x = data$x, y = data$y, A = disc, Arad = rad)
#' out = get.post.processed.one.disc(x = data$x, y = data$y, disc = disc, rad = rad, Tmax = Tmax, n_perb = 1e3)
#' }
get.post.processed.one.disc = function(x, y, disc, rad, Tmax, n_perb = 10^3){
  n = dim(x)[1]; d = dim(x)[2]
  v = disc
  div = 2*(sphere.area(d)/n_perb)^{1/d}
  v.perb = matrix(rnorm(n_perb*d,0,div),nrow = n_perb)%_+_%v; v.perb = t(apply(v.perb,1,vector.normalise))
  v.perb = rbind(v.perb,-v.perb)
  x_proj <- x %*% t(v.perb)
  ord = apply(x_proj,2,order, decreasing = TRUE)
  x_sorted = x_proj
  y_sorted = x_proj
  for(j in 1:n_perb){
    x.proj.j = x_proj[,j]
    x_sorted[,j] = x.proj.j[ord[,j]]
    y_sorted[,j] = y[ord[,j]]
  }
  Ts = abs(InspectChangepoint::cusum.transform(t(y_sorted)))

  if(max(Ts)>Tmax){
    tmp = which(Ts == max(Ts), arr.ind = TRUE)[1,]
    A_idx = tmp[1]
    newA = v.perb[A_idx,]
    A.rad <- to.rad(x_sorted[tmp[2],A_idx])
    newT <- max(Ts)
  }else{
    newA = disc
    A.rad = rad
    newT = Tmax
  }
    
  return(list(newA= newA, newRad = A.rad, newT=newT, v.perb = v.perb))
}


#' @description This function estimates the standard deviation using MAD of data de-meaned by nearest-neighbors from mst
#' @param x coordinate matrix for observation locations
#' @param y vector of observation values
#' @export
#' @examples
#' \donttest{
#' n = 100; d = 3
#' data = gen_data(n = n, d = d, sd = 1, theta = 1, r = 4)
#' mad_est = get.mad.from.mst(x = data$x, y = data$y)
#' }
get.mad.from.mst = function(x,y){ # x in radian
  dist_matrix = to.rad(x%*%t(x))
  
  # Create a weighted, undirected graph
  g <- graph_from_adjacency_matrix(dist_matrix, mode = "undirected", weighted = TRUE, diag = FALSE)
  # Compute Minimum Spanning Tree
  mst <- mst(g, weights = E(g)$weight)
  
  d_max <- mean(E(g)$weight) #unit in radian
  # Initialize vector
  ybars <- rep(0,length(y))
  scales = rep(1,length(y))
  # Loop through each node
  for (i in 1:length(y)) {
    # Get neighbors
    neighs <- neighbors(mst, i)
    if (length(neighs) == 0) {
      next
    }
    # Get edge weights (distances) to those neighbors
    weights <- E(mst)[.from(i)]$weight
    # Neighbor indices and corresponding weights
    neigh_ids <- as.numeric(neighs)
    # Filter neighbors within distance threshold
    valid_neighs <- neigh_ids[weights <= d_max]
    
    if (length(valid_neighs) > 0) {
      ybars[i] <- mean(c(y[i],y[valid_neighs]))
      m = length(valid_neighs) + 1
      scales[i] = sqrt(m/(m-1))
    }
  }
  demeaned = (y-ybars)*scales
  mad(demeaned)
}


#' @description calculate the adjusted Rand index between two clusterings
#' @param x vector of cluster labels for the first clustering
#' @param y vector of cluster labels for the second clustering
AdjRandInd <- function (x, y) 
{
  x <- as.vector(x)
  y <- as.vector(y)
  if (length(x) != length(y)) 
    stop("arguments must be vectors of the same length")
  tab <- table(x, y)
  if (all(dim(tab) == c(1, 1))) 
    return(1)
  a <- sum(choose(tab, 2))
  b <- sum(choose(rowSums(tab), 2)) - a
  c <- sum(choose(colSums(tab), 2)) - a
  d <- choose(sum(tab), 2) - a - b - c
  ARI <- (a - (a + b) * (a + c)/(a + b + c + d))/((a + b + 
                                                     a + c)/2 - (a + b) * (a + c)/(a + b + c + d))
  ARI = round(ARI,digit=3)
  return(ARI)
}


#' @description helper function for simulation monitoring: on error, print the parameters and the error message for debugging
#' @param n sample size
#' @param d dimension parameter of ambient space
#' @param theta the change size
#' @param seed random seed for data generation
#' @param repid the identifier for the current repetition in the simulation
#' @param errmsg the error message from R when an error occurs
on_error <- function(n, d, theta, seed, repid, errmsg) {
  cat("ERROR OCCURRED\n")
  cat("n = ", n, ", d = ", d, ", theta = ", theta, "\n")
  cat("Seed:", seed, "\n")
  cat("RepID:", repid, "\n")
  cat("R error message: ", errmsg, "\n")
  traceback()
}


#' @description cross product of two vectors with d=3
#' @param A the first vector
#' @param B the other vector
cross_product <- function(A, B) {
  # A = (Ax, Ay, Az), B = (Bx, By, Bz)
  x = A[2] * B[3] - A[3] * B[2]
  y = A[3] * B[1] - A[1] * B[3]
  z = A[1] * B[2] - A[2] * B[1]

  return(c(x, y, z))
}

#' @description for visualization purpose, sample points from the boundary given the centre and radius of a disc
#' @param center cartesian coordinates
#' @param radius radian
#' @param n_points number of samples
circle_on_sphere <- function(center, radius, n_points = 100) {
  # Normalize the center (it should already be on the unit sphere)
  center <- center / sqrt(sum(center^2))

  # Orthonormal basis: u and v perpendicular to center
  z <- center
  x_temp <- c(1, 0, 0)
  if (all(abs(z - x_temp) < 1e-6)) {
    x_temp <- c(0, 1, 0)
  } # Avoid colinear

  # Compute perpendicular vectors u and v manually (cross products)
  u <- cross_product(z, x_temp)
  u <- u / sqrt(sum(u^2)) # Normalize u
  v <- cross_product(z, u) # Perpendicular to both z and u
  v <- v / sqrt(sum(v^2)) # Normalize v

  # Generate points along the circle
  angles <- seq(0, 2 * pi, length.out = n_points)
  circle_points <- t(sapply(angles, function(theta) {
    # Parametric equation for circle on sphere
    point <- cos(radius) * z + sin(radius) * (cos(theta) * u + sin(theta) * v)
    point / sqrt(sum(point^2)) # Ensure it's on the unit sphere
  }))

  return(circle_points)
}


#' @description plot the boundary given the centre and radius of a disc, for visualization purpose
#' @param center cartesian coordinates, row-wise
#' @param radius radian
plot_multiple_circles_on_sphere <- function(
  centers,
  radius,
  col = 'blue',
  lty = 1
) {
  if (!is.null(nrow(centers))) {
    # Iterate over each center
    for (i in 1:nrow(centers)) {
      center <- centers[i, ]
      rad = ifelse(length(radius) == 1, radius, radius[i])

      # Generate the circle points based on the center and radius
      circle_pts <- circle_on_sphere(center, rad)

      # Draw the circle boundary (lines)
      lines3d(circle_pts, color = col, lty = lty)
    }
  } else {
    circle_pts <- circle_on_sphere(centers, radius)

    # Draw the circle boundary (lines)
    lines3d(circle_pts, color = col, lty = lty)
  }
}

#nolint end