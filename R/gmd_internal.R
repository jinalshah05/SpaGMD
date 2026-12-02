KPD <- function(K, thres = 1e-9){

  values <- eigen(K)$values
  vectors <- eigen(K)$vectors
  values.new <- values
  values.new[values.new <= thres] <- (values.new[values.new > thres])[sum(values.new>thres)]/2
  K.new <- vectors%*%diag(values.new)%*%t(vectors)
  return( (K.new + t(K.new))/2)

}



#--------------------------------------------
# Part I: GMD function

get_uv = function(X, H, Q, u_0, v_0){

  u = X%*%Q%*%v_0/as.numeric(sqrt(t(v_0)%*%t(Q)%*%t(X)%*%H%*%X%*%Q%*%v_0))
  v = t(X)%*%H%*%u/as.numeric(sqrt(t(u)%*%t(H)%*%X%*%Q%*%t(X)%*%H%*%u))

  return(list(u = u, v = v))

}


GMD = function(X, H, Q, K, scale = F, svd = T){

  n = dim(X)[1]
  p = dim(X)[2]

  if(min(eigen(H)$values) < -1e-5 || min(eigen(Q)$values) < -1e-5){

    stop("H or Q is close to singular")

  }


  H <- KPD(H, thres = 2e-3)
  Q <- KPD(Q, thres = 2e-3)

  # bias-correction
  # eigen.H = eigen(H)
  # values.H = eigen.H$values
  # vectors.H = eigen.H$vectors
  # L.H = vectors.H[,values.H > 0]%*%diag(sqrt(values.H[values.H > 0]))%*%t(vectors.H[, values.H > 0])
  # L.H.inv = vectors.H[,values.H > 0]%*%diag(1/sqrt(values.H[values.H > 0]))%*%t(vectors.H[, values.H > 0])
  sm.H <- chol(H)
  sm.Q <- chol(Q)


  if(scale == TRUE){

    eigen.Q = eigen(Q)
    values.Q = eigen.Q$values[eigen.Q$values > 0]
    vectors.Q = eigen.Q$vectors[, eigen.Q$values > 0]
    #L.Q = vectors.Q%*%diag(sqrt(values.Q))
    #L.Q.inv = diag(1/sqrt(values.Q))%*%t(vectors.Q)

    Q = Q/values.Q[1]
    L.Q = vectors.Q%*%diag(sqrt(values.Q/values.Q[1]))
    L.Q.inv = diag(1/sqrt(values.Q/values.Q[1]))%*%t(vectors.Q)

    #X = t(L.H.inv)%*%scale(t(L.H)%*%X%*%vectors.Q)%*%t(vectors.Q)*sqrt(n/(n-1))
    X = solve(sm.H)%*%scale(sm.H%*%X%*%vectors.Q)%*%t(vectors.Q)*sqrt(n/(n-1))

  }


  if(svd == T){


    #X.svd = svd(t(L.H)%*%X%*%L.Q)
    X.svd = svd(sm.H%*%X%*%t(sm.Q))
    #U = t(L.H.inv)%*%X.svd$u
    U = solve(sm.H)%*%X.svd$u
    #V = t(L.Q.inv)%*%X.svd$v
    V = solve(sm.Q)%*%X.svd$v
    D = X.svd$d


  }


  if(svd == F){

    X_0 = X
    u_0 = c(1, rep(0,n-1))
    v_0 = c(1, rep(0,p-1))

    # output matrix/vec
    U = matrix(0, n, K -1)
    V = matrix(0, p, K - 1)
    D = rep(0,K - 1)


    for(iter in 1:(K - 1)){


      error = 1

      while(error > 1e-3){

        temp.uv = get_uv(X_0, H, Q, u_0, v_0)

        u = temp.uv$u
        v = temp.uv$v

        error = norm(u - u_0, "2") + norm(v - v_0, "2")
        #print(error)

        u_0 = u
        v_0 = v


      }

      U[,iter] = u
      V[,iter] = v
      d = t(u)%*%H%*%X_0%*%Q%*%v
      D[iter] =  d

      X_0 = X_0 - u%*%d%*%t(v)

    }


  }

  return(list(U = U, V = V, D = D, H = H, Q = Q, X = X))

}
