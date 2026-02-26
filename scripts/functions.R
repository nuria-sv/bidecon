
# bidecon -----------------------------------------------------------------
bidecon = function(data, theta, nk = 2, nbin = 25, maxiter = 10,
                   cont_ls = list(cont_pi = list(tol = 1e-5, delta = 1.0e-3),
                                  cont_rho = list(tol = 1e-5, delta = 1.0e-1),
                                  cont_theta = list(tol = 1e-5, delta = 1.0e-3)),
                   lu_bounds = list(lu_mu = c(0, 20), lu_sg = c(0.01, 1.5),
                                    lu_rho = c(0.01, 0.99), lu_pi = c(0.0001, 0.999)),
                   init_pi = c(0.3, 0.05), rho_one = FALSE, univariate = FALSE,
                   ncores = NULL) {
  # misc -----------------------------------------------------------------------
  # packages
  required_packages <- c(
    "ggplot2", "parallel", "pracma", "Rsolnp",
    "MASS", "gridExtra"
  )
  installed <- required_packages %in% rownames(installed.packages())
  if (any(!installed)) {
    install.packages(required_packages[!installed])
  }

  # Load all packages
  lapply(required_packages, library, character.only = TRUE)

  # checks

  if(!is.list(data) | length(data) != 2) {
    stop("data needs to be a list of matrices.")
  }
  data1 <- data[[1]]; data2 <- data[[2]]
  nsam  <- ncol(data1); nft <- nrow(data1)

  if(nrow(theta) != (nk*2 + 2) | ncol(theta) != nft) {
    stop(cat("theta needs to be ", (nk*2 + 1), "rows and ", nft, "columns."))
  }

  if(length(cont_ls) != 3) {
    if(length(cont_ls) == 1) {
      cont_ls = list(cont_pi = cont_ls, cont_rho = cont_ls, cont_theta = cont_ls)
    } else {
      stop("control list must be length 1 or 3.")
    }
  }


  getGridMidPoints = function(y1, y2, nbin = 25) {
    vlength = length(y1)
    ygrid <- function(y,nbin){
      delta <- y/nbin
      st <- delta/2                                                             # step size
      # midpoints
      ysec <- seq(st,y-st,by=delta)
      return(ysec)
    }

    # all midpoints
    mid0 <- sapply(y1,ygrid,nbin=nbin)
    mid1 <- sapply(y2,ygrid,nbin=nbin)

    # return(list(mid0, mid1))                                                  # all midpoints at t=0 and t=1, for i
    mid_ls_tmr <- mid_ls_bkg <- list()
    for(i in 1:vlength){
      mid_12_tmr <- mid_12_bkg <- c()
      for(k in 1:nbin) {
        for(m in 1:nbin){
          mid_12_tmr <- rbind(mid_12_tmr,c(mid0[k,i],mid1[m,i]))
          mid_12_bkg <- rbind(mid_12_bkg,c(mid0[nbin+1-k,i],mid1[nbin+1-m,i]))
        }
      }
      mid_ls_tmr <- c(mid_ls_tmr,list(mid_12_tmr))
      mid_ls_bkg <- c(mid_ls_bkg,list(mid_12_bkg))
    }
    return(list(mid_ls_tmr, mid_ls_bkg))                                        # all midpoints at t=0 and t=1, for all i
  }

  # cluster details
  core_obj <- list("getGridMidPoints", "solnp", "data1", "data2", "nbin", "nft", "nsam", "nk", "cont_ls", "lu_bounds", "init_pi", "rho_one", "univariate")
  ncores <- ifelse(is.null(ncores), detectCores()-1, ncores)
  cl <- makeCluster(ncores)
  clusterExport(cl, core_obj, envir = environment())
  cat("Using ", ncores, " cores \n")

  pi_1_iter   = matrix(NA, nsam, maxiter)
  pi_2_iter   = matrix(NA, nsam, maxiter)
  optrhot_iter = matrix(NA, nft, maxiter)
  optrhol_iter = matrix(NA, nft, maxiter)
  theta_iter  = list()
  iter <- 0

  tryCatch({


    while (iter < maxiter) {
      cat("Iteration: ", iter, ". ", format(Sys.time(), "%a %b %d %X %Y                      \n"))
      # estimate pi1, pi2 given mu, sg, rho --------------------------------------
      getpi <- function(i) {
        sbink2 <- 1 + nbin*(0:(nbin-1))
        # for L1,L2 these bin indices should be mirrored
        sbinL1 <- (nbin^2) + 1 -(1:nbin)
        sbinL2 <- (nbin^2) + 1 - sbink2

        # set values
        Y1 = data1[,i]; Y2 = data2[,i]
        midPoints_ls = getGridMidPoints(Y1, Y2, nbin = nbin)

        eval_log <- list(params = list(), values = c())


        loglikpi2 <- function(params){
          pi_1 = params[1]
          pi_2 = params[2]
          #pi_2 <- 0.5
          evalblnfastj2 <- function(j){
            countp <- 0
            #j<-2;pi_2<-0.05
            muTe <- theta[1,j]; muLe <- theta[2,j];
            sTe  <- theta[3,j]; sLe <- theta[4,j];
            rhoTe = theta[5,j]; rhoLe = theta[6,j]
            sigt <- matrix(c(sTe^2,rhoTe*sTe^2,rhoTe*sTe^2,sTe^2),nrow=2)
            sigl <- matrix(c(sLe^2,rhoLe*sLe^2,rhoLe*sLe^2,sLe^2),nrow=2)
            mut <- c(muTe+log(pi_1),muTe+log(pi_2))
            mul <- c(muLe+log(1-pi_1),muLe+log(1-pi_2))
            mid_12_tmr <- midPoints_ls[[1]][[j]];mid_12_bkg <- midPoints_ls[[2]][[j]]
            log_f2_tmr <- Rfast::dmvnorm(log(mid_12_tmr),mu=mut,sigma=sigt)/(mid_12_tmr[,1]*mid_12_tmr[,2])
            log_f2_bkg <- Rfast::dmvnorm(log(mid_12_bkg),mu=mul,sigma=sigl)/(mid_12_bkg[,1]*mid_12_bkg[,2])
            areaj <- Y1[j]*Y2[j]/(nbin^2)
            log_f2_tmra <- log_f2_tmr*areaj
            log_f2_bkga <- log_f2_bkg*areaj
            midlow <- log(mid_12_tmr)[1,] # mid point (t1,t2)



            # extreme values check for t
            binsr <- c()
            if(midlow[1] > mut[1]) {binsr <- 1:nbin; countp <- countp+1} # if midpoint is above the average in discretised cell, then get cdf fro those extreme cases
            if(midlow[2] > mut[2]) {binsr <- c(binsr,sbink2); countp <- countp+1}
            if(length(binsr)>0){
              plmvt20 <- apply(log(mid_12_tmr)[binsr,],1,mvtnorm::pmvnorm,lower=rep(-Inf,2),mean=mut,sigma=sigt)
              log_f2_tmra[binsr] <- plmvt20 - c(0,plmvt20[-nbin])
            }

            # extreme values check for l
            binsr <- c()
            if(midlow[1] > mul[1]) {binsr <- sbinL1; countp <- countp+1}
            if(midlow[2] > mul[2]) {binsr <- c(binsr,sbinL2); countp <- countp+1}
            if(length(binsr)>0){
              plmvl20 <- apply(log(mid_12_bkg)[binsr,],1,mvtnorm::pmvnorm,lower=rep(-Inf,2),mean=mul,sigma=sigl)
              log_f2_bkga[binsr] <- plmvl20 - c(0,plmvl20[-nbin])
            }

            # j log densities
            return(c(sum(log_f2_tmra*log_f2_bkga),countp))
          }

          liksfast  <- sapply(1:nft,evalblnfastj2)
          loglik    <- sum(log(liksfast[1,] + 1e-10))
          countpall <- sum(liksfast[2,])

          return(-(loglik))
        }

        llikval <- function(params) {
          val <- loglikpi2(params)
          eval_log$params[[length(eval_log$params) + 1]] <<- params
          eval_log$values <<- c(eval_log$values, val)
          return(val)
        }
        constraint <- function(pars) {
          return(pars[2] - pars[1])
        }
        if(iter==0) {init_pi = init_pi } else{
          init_pi = c(fs0[1,i], fs1[1,i])
        }
        sol <- try(solnp(
          pars = init_pi,  # Initial values for pi_1 and pi_2
          fun = function(params) llikval(params),
          ineqfun = constraint, ineqLB = -1, ineqUB = 0,
          LB = rep(lu_bounds$lu_pi[1], 2),
          UB = rep(lu_bounds$lu_pi[2], 2),
          control = list(tol = cont_ls$cont_pi$tol, delta = cont_ls$cont_pi$delta)
        ))
      } # end getpi
      pi_objects = list("theta", "iter")
      clusterExport(cl, pi_objects, envir = environment())
      optpi <- parLapply(cl, 1:nsam, getpi)
      check <- sapply(1:nsam, function(i) (class(optpi[[i]])));
      if(any(check=="try-error")) {
        n_error = which(check == "try-error")
        temp = matrix(NA, nrow = 2, ncol = nsam)
        temp[, -n_error] <- sapply((1:nsam)[-n_error], function(i) optpi[[i]]$pars)
        temp[, n_error] <- 0.2; rm(n_error)
        optpi <- temp; rm(temp)
      } else {
        optpi <- sapply(1:nsam, function(i) optpi[[i]]$pars)

      }
      fs0 = unlist(optpi[1,]); fs0 = rbind(fs0, 1-fs0)
      fs1 = unlist(optpi[2,]); fs1 = rbind(fs1, 1-fs1)

      cat("Iteration: ", iter, ". pi's done. \n", format(Sys.time(), "%a %b %d %X %Y \n"))

      # estimate mu, sg, given pi, rho -------------------------------------------
      getmusg <- function(dat,js=1:nft, mupre_bckg, allefs, ngrid=nbin, optimizer="rsolnp", startmat=NULL, prior=TRUE,
                          priormu = c(1,(1/6)^2),priorprec = c(0.5,1/6), cont=NULL){
        if(is.null(cont)) cont <- list(outer.iter=10)
        nk <- nrow(allefs)
        nsam <- ncol(dat)

        logpenalty <- function(t, j, muprecs, priormu,priorprec){
          mut <- muprecs[t]
          prect <- muprecs[(nk-1)+t]
          lp <- dnorm(mut,priormu[1],sd=sqrt(1/priormu[2]),log=T) +
            dgamma(prect,priorprec[1],rate=priorprec[2],log=T)
          return(lp)
        }

        resj <- function(j){
          # initialization for mus and precs
          param <- c(rep(0, nk-1),rep(1,nk-1))
          datj <- dat[j,]
          mupre_bckgj = mupre_bckg[,j]
          Ydens.loop <- function(i, allefs, muprecs, mupre_bckg){

            muTa <- rbind(muprecs[1:(nk-1)], mupre_bckgj[1]);sdTa <- 1/sqrt(rbind(muprecs[-(1:(nk-1))], mupre_bckgj[2]))
            yi <- as.numeric(datj[i])
            efsi <- allefs[,i]

            whnz <- which(efsi != 0)
            lf <- log(efsi[whnz])
            muT <- muTa[whnz]
            sdT <- sdTa[whnz]
            nknz <- length(whnz)

            step <- yi/ngrid
            a<- rev(c(0,1:ngrid)+0.5)*step

            t<-1
            convt <- plnorm(a,lf[t] + muT[t],sdT[t]) - plnorm(a-step,muT[t]+lf[t],sdT[t]); # discretisation probability of the variable falling in [a - step,a]
            if(nknz >1){
              for(t in 2:nknz){
                #t<-2
                at <- plnorm(a,lf[t] + muT[t],sdT[t]) - plnorm(a-step,muT[t]+lf[t],sdT[t]);
                convo <- conv(convt,at)
                convt <- rev(rev(convo)[1:(ngrid+1)])
              }
            }
            intpgf<-convt[1]/step # y is always in the last bin
            intpgf
            return(max(10^(-100),intpgf))
          }


          loglik.loop <- function(muprecs){
            if(!prior) return(-sum(log(sapply(1:nsam, Ydens.loop, muprecs=muprecs, mupre_bckg=mupre_bckg, allefs=allefs)))) else {
              minusloglik <- -sum(log(sapply(1:nsam, Ydens.loop, muprecs=muprecs, mupre_bckg=mupre_bckg, allefs=allefs)))
              logpenal <- -sum(sapply(1:nk,logpenalty, j=j, muprecs=muprecs, priormu=priormu,priorprec=priorprec))
              return(minusloglik+logpenal)
            }
          }

          if(is.null(startmat)) {initpar <- param} else {if(is.na(startmat[j,1]))
          {initpar <- param} else {initpar <- startmat[j,]}}
          print("Starting values:")
          print(initpar)
          if(optimizer=="rsolnp") optres <- try(solnp(par = initpar, loglik.loop,
                                                      LB = c(rep(lu_bounds$lu_mu[1],nk-1),rep(1/lu_bounds$lu_sg[2],nk-1)), UB=c(rep(lu_bounds$lu_mu[2],nk-1),rep(1/lu_bounds$lu_sg[1],nk-1)),
                                                      control=cont )) else {
                                                        optres <- try(optim(par = initpar, loglik.loop, lower =  c(rep(lu_bounds$lu_mu[1],nk-1),rep(lu_bounds$lu_sg[2],nk-1)),
                                                                            upper=c(rep(lu_bounds$lu_mu[2],nk-1),rep(lu_bounds$lu_sg[1],nk-1)), method = "L-BFGS-B"))
                                                        print(optres$value)
                                                        print(optres$par)
                                                      }
          return(optres)
        } # end function i

        return(parLapply(cl,js,resj))
      } # end getmusg



      mupre_bckg = rbind(theta[2,], 1/theta[4,])
      musg_objects = list("conv", "mupre_bckg", "cont_ls", "theta")
      clusterExport(cl, musg_objects, envir = environment())

      optmusg <- getmusg(dat =data1, js = 1:nft, mupre_bckg = mupre_bckg, allefs = fs0, prior=FALSE, cont = cont_ls[[2]], startmat = t(rbind(theta[1,], theta[3,])))
      theta_t  <- sapply(1:length(optmusg),function(i) optmusg[[i]]$pars)
      cat("Iteration: ", iter, ". mus and sgs done. \n", format(Sys.time(), "%a %b %d %X %Y \n"))


      # estimate rho, given pi, mu, sg -------------------------------------------
      getrho <- function(j) {
        sbink2 <- 1 + nbin*(0:(nbin-1))
        sbinL1 <- (nbin^2) + 1 -(1:nbin)
        sbinL2 <- (nbin^2) + 1 - sbink2

        # set values
        Y1 = data1[j,]; Y2 = data2[j,]
        midPoints_ls = getGridMidPoints(Y1, Y2, nbin = nbin)

        sTe    <- theta[3,j]; sLe <- theta[4,j];
        mu_pi1_tmr  <- theta[1,j] + log(fs0[1,]+1e-10)
        mu_pi2_tmr <- theta[1,j] + log(fs1[1,]+1e-10)
        mu_pi1_bkg  <- theta[2,j] + log(1-fs0[1,]+1e-10)
        mu_pi2_bkg <- theta[2,j] + log(1-fs1[1,]+1e-10)


        loglikrho <- function(rho){
          rhot = rho[1]
          rhol = ifelse(rho_one, rhot, rho[2])

          sg_tmr <- matrix(c(sTe^2,rhot*sTe^2,rhot*sTe^2,sTe^2),nrow=2)
          sg_bkg <- matrix(c(sLe^2,rhol*sLe^2,rhol*sLe^2,sLe^2),nrow=2)

          evalblnfast <- function(i){
            mid_01_tmr <- midPoints_ls[[1]][[i]];mid_01_bkg <- midPoints_ls[[2]][[i]]
            log_f2_tmr <- mvtnorm::dmvnorm(log(mid_01_tmr),mean=c(mu_pi1_tmr[i],mu_pi2_tmr[i]),sigma=sg_tmr,checkSymmetry=FALSE)/(mid_01_tmr[,1]*mid_01_tmr[,2])
            log_f2_bkg <- mvtnorm::dmvnorm(log(mid_01_bkg),mean= c(mu_pi1_bkg[i],mu_pi2_bkg[i]),sigma=sg_bkg,checkSymmetry=FALSE)/(mid_01_bkg[,1]*mid_01_bkg[,2])
            areai <- Y1[i]*Y2[i]/(nbin^2)



            return(sum(log_f2_tmr*log_f2_bkg)*areai)
          }

          liksfast <- sapply(1:nsam,evalblnfast)
          loglik <- sum(log(liksfast +1e-5))
          return(-loglik)
        }

        print("Starting values:")
        print(theta[5,j])
        pars_rho = c(theta[5,j], theta[6,j])
        if(rho_one) pars_rho = theta[5,j]
        sol <- try(solnp(
          pars = pars_rho,  # Initial values for rho
          fun = function(rho) loglikrho(rho),
          LB = lb_rho,
          UB = ub_rho,
          control = list(tol = cont_ls$cont_rho$tol, delta = cont_ls$cont_rho$delta)
        )); print(sol)
      } # end rho
      #
      #
      if(univariate) {
        optrho = matrix(0, 2, nft)
      } else {

        lb_rho   = rep(lu_bounds$lu_rho[1],  2)
        if(rho_one) lb_rho = lu_bounds$lu_rho[1]
        ub_rho   = rep(lu_bounds$lu_rho[2], 2)
        if(rho_one) ub_rho = lu_bounds$lu_rho[2]
        rho_objects = list("fs0", "fs1", "lb_rho", "ub_rho")
        clusterExport(cl, rho_objects, envir = environment())
        optrho <- parLapply(cl, 1:nft, getrho)
        optrho <- sapply(1:nft, function(i) optrho[[i]]$pars)
        # optrho <- theta[5:6,]
      }


      cat("Iteration: ", iter, ". rhos done. \n", format(Sys.time(), "%a %b %d %X %Y \n"))


      if(rho_one) {
        theta[c(1,3,5,6),] <- rbind(theta_t[1,], 1/theta_t[2,], optrho, optrho)
      } else {
        theta[c(1,3,5,6),] <- rbind(theta_t[1,], 1/theta_t[2,], optrho)
      }
      # theta[c(1,3,5,6),] <- rbind(theta[1,], theta[2,], optrho)

      cat("Iteration: ", iter, ". Mean distribution parameters: ", rowMeans(theta[c(1,3,5,6),]), "\n \n")
      iter <- iter + 1

      pi_1_iter[,iter]   <- fs0[1,]
      pi_2_iter[,iter]   <- fs1[1,]
      if(rho_one) {
        optrhot_iter[,iter] <- optrho
      } else {
        optrhot_iter[,iter] <- optrho[1,]
        optrhol_iter[,iter] <- optrho[2,]
      }
      theta_iter[[iter]]  <- theta


    } # end while
  }, interrupt = function(e) {
    message("Execution interrupted at iteration ",iter)
  })

  stopCluster(cl)

  return(list(theta = theta, pi = data.frame(pi_1 = pi_1_iter[, ncol(pi_1_iter)], pi_2 = pi_2_iter[, ncol(pi_2_iter)]), iter_check = list(pi_1_iter, pi_2_iter, theta_iter, optrhot_iter, optrhol_iter)))
} # end bidecon



# core_functions ---------------------------------------------------------------
# sample from densities
sample_from_densities <- function(data, s = 100, dens = NULL) {
  # check
  if(!(class(data) %in% c("matrix", "array"))) {
    data = as.matrix(data)
  }

  # mis
  J       = ncol(data)
  samples = matrix(NA, nrow = s, ncol = J)

  colnames(samples) = colnames(data)

  if(is.null(dens)) {
    for (j in 1:J) {
      dens  = density(data, na.rm = TRUE)

      samples[,j] = sample(dens$x, size = s, replace = TRUE, prob = dens$y)
    }
  } else {
    for (j in 1:J) {
      samples[,j] = sample(dens[[j]]$x, size = s, replace = TRUE, prob = dens$y)
    }
  }

  return(as.matrix(samples, ncol = J))
}

# simulate proportions
genf <- function(ind=1,ntis,alpha=0.5){
  # k<- 19;muTs=muTs;precTs=precTs;ntis=ntissue
  fs <- LaplacesDemon::rdirichlet(1,alpha=rep(alpha,ntis)) #forces some fractions to be rather close to 0
  fs <- sapply(fs,function(x) if(x<=10^(-4)) return(0) else return(x))
  fs <- fs/sum(fs) #normalize to sum to 1
  return(fs)
}
sim_pi <- function(density, N = 100) {
  sample(density$x, size = N, replace = TRUE, prob = density$y)
}



getData = function(mu, sig, rho = NULL, beta = FALSE, a = NULL, b = NULL, eps_log = FALSE) {
  J    = nrow(mu)
  nsam_noise = matrix(rep(0,J*2), ncol = 2)
  if(eps_log) nsam_noise[,2] = runif(J, 0, 1.0)
  data = sapply(1:J,
                function(j) exp(MASS::mvrnorm(1, mu[j,] + nsam_noise[j,], #
                                              Sigma = matrix(c(sig[j,1]^2,
                                                               rho[j]*(sqrt(sig[j,1]^2)*sqrt(sig[j,2]^2)),
                                                               rho[j]*(sqrt(sig[j,1]^2)*sqrt(sig[j,2]^2)),
                                                               sig[j,2]^2),
                                                             ncol = 2)
                )
                )
  )

  if(beta) {
    if(is.null(a)) a = 0.05
    if(is.null(b)) b = 0.2

    data = t(qbeta(t(pnroem(data, 0, sqrt(diag(matrix(c(sig[j,1]^2,
                                                        rho[j]*(sqrt(sig[j,1]^2)*sqrt(sig[j,2]^2)),
                                                        rho[j]*(sqrt(sig[j,1]^2)*sqrt(sig[j,2]^2)),
                                                        sig[j,2]^2),
                                                      ncol = 2)))
    )),
    a, b))
  }

  return(t(data))

}

# get conv. outcome

getConv = function(p_0, p_1 = NULL, mu_t, mu_l, sig_t, sig_l, rho_t = NULL, rho_l = NULL, shift = NULL, mu_e1=0, mu_e2=0, sig_e1=0.2, sig_e2=0.7, rho_e = 0.3, ...) {
  N = length(p_0)
  if(is.null(shift)) shift = matrix(1, nrow = N, ncol = 2)

  # Y_0 = sapply(1:N, function(n) p_0[n]*T_all[n,] + (1-p_0[n])*L_all[n,])
  # Y_1 = sapply((N+1):(nrow(T_all)), function(n) p_1[n]*T_all[n,] + (1-p_1[n])*L_all[n,])

  data_1 = c()
  data_2 = c()

  df_t1 = matrix(NA, N, nrow(mu_t))
  df_l1 = matrix(NA, N, nrow(mu_l))
  df_t2 = matrix(NA, N, nrow(mu_t))
  df_l2 = matrix(NA, N, nrow(mu_l))
  for (i in 1:N) {
    # make shift more organised + tumor vs healthy means
    tumor  = getData(mu_t, sig_t, rho = rho_t, eps_log = FALSE)
    bckg   = getData(mu_l, sig_l, rho = rho_l, eps_log = FALSE)
    noise  = mvtnorm::rmvnorm(nrow(tumor), c(0, 0), matrix(c(sig_e1,
                                                             rho_e*sqrt(sig_e1)*sqrt(sig_e2),
                                                             rho_e*sqrt(sig_e1)*sqrt(sig_e2),
                                                             sig_e2), ncol = 2))

    data_1 = rbind(data_1, exp(log(tumor[,1]*p_0[i] + bckg[,1]*(1-p_0[i])) + noise[,1]))
    data_2 = rbind(data_2, exp(log(tumor[,2]*p_1[i] + bckg[,2]*(1-p_1[i])) + noise[,2]))


    df_t1[i,] = tumor[,1]
    df_l1[i,] = bckg[,1]

    df_t2[i,] = tumor[,2]
    df_l2[i,] = bckg[,2]

  }


  return(list(baseline = data_1, post_surgery = data_2,
              tmr = list(baseline = df_t1, post_surgery = df_t2),
              bckg = list(baseline = df_l1, post_surgery = df_l2)))

}


rmsqe = function(b, b0) {
  return(sqrt(mean((b-b0)^2)))
}
