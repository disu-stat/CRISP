#nolint start
source('auxiliary.R')
getCP_single = function(x, y, post_process = TRUE, n_smp=1e3){
    n = length(y)
    d = dim(x)[2]
    centres <- matrix(rnorm(n_smp * d), n_smp)
    centres <- centres / sqrt(rowSums(centres^2))
    x.proj = centres %*% t(x)
    I = apply(x.proj,1,order,decreasing=TRUE)
    y.align = matrix(y[I], nrow=n)
    T.hat = apply(y.align, 2, function(yrow){abs( (sum(yrow)-cumsum(yrow)[-n])/(n-(1:(n-1))) - cumsum(yrow)[-n]/(1:(n-1)) )*sqrt((1:(n-1))*(n-(1:(n-1)))/n)}) #(n-1)-by-n #equivalent to InspectChangepoint::cusum.transform

    id.col = which.max(T.hat)%/%nrow(T.hat)+ifelse(which.max(T.hat)%%nrow(T.hat)==0,0,1); id.row = which.max(T.hat)%%nrow(T.hat)+ifelse(which.max(T.hat)%%nrow(T.hat)==0,nrow(T.hat),0)
    is.in.region = I[1:id.row,id.col]
    label = numeric(n)
    label[is.in.region]=1
    centre = centres[id.col,]
    radius = to.rad(x.proj[id.col,I[id.row,id.col]])
    Tmax = max(T.hat)
    
    if(post_process == TRUE){
        post = get.post.processed.one.disc(x = x, y = y, disc = centre, rad = radius, Tmax = Tmax, n_perb = 1000)
        centre = post$newA
        radius = post$newRad
        Tmax = post$newT
        label = membership(x, centre, radius)
    }

    return(list(label = label, centre = centre, radius = radius, T = Tmax))
}
#nolint end