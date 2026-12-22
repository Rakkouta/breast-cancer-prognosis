# Full-batch neural Cox model, implemented in R. Two tanh hidden layers.
# Breslow ties; L2 penalty on weights, not biases. No Python or GPU dependency.
net_layout <- function(p,hidden=c(32L,16L)) {
  sizes <- c(p,hidden,1L)
  lapply(seq_len(length(sizes)-1L),function(i) c(sizes[i],sizes[i+1L]))
}
net_unpack <- function(theta,layout) {
  at <- 0L
  lapply(layout,function(d) {
    nw <- prod(d); w <- matrix(theta[at+seq_len(nw)],d[1],d[2]); at <<- at+nw
    # Cox intercept is not identifiable; keep the output bias fixed at zero.
    b <- if(d[2]==1L) 0 else { v <- theta[at+seq_len(d[2])]; at <<- at+d[2]; v }
    list(w=w,b=b)
  })
}
net_pack <- function(layers) unlist(lapply(seq_along(layers),function(i) {
  z <- layers[[i]]; c(as.vector(z$w),if(i<length(layers)) z$b else numeric())
}),use.names=FALSE)
net_forward <- function(x,layers) {
  a <- list(x)
  for(i in seq_along(layers)) {
    z <- sweep(a[[i]] %*% layers[[i]]$w,2,layers[[i]]$b,"+")
    a[[i+1L]] <- if(i==length(layers)) z else tanh(z)
  }
  a
}
# Sort once by decreasing time. For each distinct event time, the risk set
# ends at the last row of its tie block. Use a common shift for stability.
cox_risk_index <- function(time,event) {
  o <- order(time,decreasing=TRUE); t <- time[o]; e <- event[o]
  ends <- c(which(diff(t)!=0),length(t)); block <- rep(seq_along(ends),diff(c(0,ends)))
  d <- tabulate(block[e==1],nbins=length(ends)); list(order=o,ends=ends,block=block,d=d,event=e,time=t)
}
cox_loss_gradient <- function(score,index) {
  z <- score[index$order]; shift <- max(z); ez <- exp(z-shift)
  denom <- cumsum(ez)[index$ends]; d <- index$d; ne <- sum(d)
  if(ne==0) stop("No events")
  loss <- (sum(d*log(denom))-sum(index$event*(z-shift)))/ne
  multiplier <- rev(cumsum(rev(d/denom)))
  gs <- (ez*multiplier[index$block]-index$event)/ne
  g <- numeric(length(z)); g[index$order] <- gs
  list(loss=loss,gradient=g)
}
net_objective <- function(theta,x,layout,index,lambda) {
  layers <- net_unpack(theta,layout); a <- net_forward(x,layers)
  l <- cox_loss_gradient(as.numeric(tail(a,1)[[1]]),index)
  g <- matrix(l$gradient,ncol=1); grads <- layers
  loss <- l$loss
  for(i in rev(seq_along(layers))) {
    w <- layers[[i]]$w
    loss <- loss+lambda*sum(w*w)/2
    grads[[i]] <- list(w=crossprod(a[[i]],g)+lambda*w,b=colSums(g))
    if(i>1L) g <- (g %*% t(w))*(1-a[[i]]^2)
  }
  list(value=loss,gradient=net_pack(grads))
}
fit_deepsurv <- function(train,spec,hidden=c(16L,8L),lambda=.05,maxit=2000L,seed=2026L) {
  check_outcomes(train); stopifnot(length(hidden)==2L,all(hidden>1L))
  prep <- fit_preprocessor(train,spec); x <- as.matrix(apply_preprocessor(train,prep))
  layout <- net_layout(ncol(x),hidden); idx <- cox_risk_index(train$time,train$event)
  set.seed(seed)
  layers <- lapply(layout,function(d) list(w=matrix(rnorm(prod(d),sd=sqrt(2/sum(d))),d[1],d[2]),b=rep(0,d[2])))
  start <- net_pack(layers)
  # Cache objective and gradient: optim often requests both at the same point.
  last_w <- NULL; last_eval <- NULL
  evaluate <- function(w) {
    if (!identical(w,last_w)) {
      last_eval <<- net_objective(w,x,layout,idx,lambda)
      last_w <<- w
    }
    last_eval
  }
  fn <- function(w) evaluate(w)$value
  gr <- function(w) evaluate(w)$gradient
  opt <- optim(start,fn,gr,method="L-BFGS-B",lower=-5,upper=5,
    control=list(maxit=maxit,pgtol=1e-5,factr=1e7))
  if(!is.finite(opt$value) || any(!is.finite(opt$par))) stop("Nonfinite neural Cox fit")
  gradient <- gr(opt$par)
  # Project the gradient onto the feasible box; this measures first-order stationarity.
  pg <- opt$par - pmin(5,pmax(-5,opt$par-gradient))
  if(any(!is.finite(gradient))) stop("Nonfinite neural Cox gradient")
  layers <- net_unpack(opt$par,layout)
  score <- as.numeric(tail(net_forward(x,layers),1)[[1]])
  center <- mean(score); z <- score[idx$order]-center
  # Breslow baseline hazard on development data, matched to centered scores.
  den <- cumsum(exp(z))[idx$ends]; t <- idx$time[idx$ends]; keep <- idx$d>0
  o <- order(t[keep]); bh <- data.frame(time=t[keep][o],hazard=cumsum((idx$d[keep]/den[keep])[o]))
  warnings <- if(opt$convergence!=0L) paste("optim code",opt$convergence,opt$message) else character()
  list(layers=layers,prep=prep,center=center,baseline=bh,max_time=max(train$time),
    warnings=warnings,optimization=list(initial=fn(start),final=opt$value,code=opt$convergence,
      counts=opt$counts,message=opt$message,maxit=maxit,pgtol=1e-5,
      max_abs_gradient=max(abs(gradient)),max_abs_projected_gradient=max(abs(pg)),
      n_at_bound=sum(abs(opt$par)>=5-1e-8)),hidden=hidden,lambda=lambda)
}
predict_deepsurv <- function(model,newdata,horizons) {
  stopifnot(length(horizons)>0,all(is.finite(horizons)),all(horizons>=0),all(horizons<=model$max_time))
  x <- as.matrix(apply_preprocessor(newdata,model$prep))
  score <- as.numeric(tail(net_forward(x,model$layers),1)[[1]])-model$center
  h <- step_at(model$baseline$time,model$baseline$hazard,horizons)
  s <- exp(-outer(exp(score),h)); colnames(s) <- as.character(horizons)
  list(score=score,risk=1-s,survival=s)
}

# Compact optimizer diagnostics for development fits and individual folds.
neural_fit_diagnostics <- function(m,fit) {
  o <- m$optimization
  data.frame(fit=as.character(fit),hidden=paste(m$hidden,collapse=" x "),
    lambda=m$lambda,maxit=o$maxit,code=o$code,message=paste(o$message,collapse=" "),
    initial_loss=o$initial,final_loss=o$final,
    function_evaluations=unname(o$counts[1]),gradient_evaluations=unname(o$counts[2]),
    max_abs_gradient=o$max_abs_gradient,
    max_abs_projected_gradient=o$max_abs_projected_gradient,n_at_bound=o$n_at_bound)
}
