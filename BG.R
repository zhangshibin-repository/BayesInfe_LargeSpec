##################################################################
# The functions for sampling spectral density
##################################################################
rbG.S<-function(lambda,m.v,yn.a,S.c,Delta2.v,Tau2.v,varsigma2.v,alpha,n,p,zeta){
  # ps.yn is a p x (2*m.v+1) matrix
  # S.c Delta2.v and Tau2.v are p x p matrices
weights<-weights.f(m.v,n)
S.p<-S.c
###
for(j in 1:p){
ps.yn<-rbind(yn.a[-j,],yn.a[j,])
##
ps.S<-rbind(S.p[-j,],S.p[j,]); ps.S<-cbind(ps.S[,-j],ps.S[,j])
######
ps.Delta2<-rbind(Delta2.v[-j,],Delta2.v[j,]); ps.Delta2<-cbind(ps.Delta2[,-j],ps.Delta2[,j])
ps.Tau2<-rbind(Tau2.v[-j,],Tau2.v[j,]); ps.Tau2<-cbind(ps.Tau2[,-j],ps.Tau2[,j])
lc.S<-ruv(lambda,m.v,weights,ps.yn,ps.S,ps.Delta2[,p],ps.Tau2[,p],varsigma2.v,alpha,n,p,zeta)
 if(j==1) ranklc<-c(lc.S[p],lc.S[j:(p-1)])
 if(j==p) ranklc<-lc.S
 if((j>1)&(j<p)) ranklc<-c(lc.S[1:(j-1)],lc.S[p],lc.S[j:(p-1)])
  S.p[,j]<-ranklc; S.p[j,]<-Conj(ranklc)
  }
S.p
}
################################################
ruv<-function(lambda,m.v,weights,ps.yn,ps.S,ps.Delta2cp,ps.Tau2cp,varsigma2.v,alpha=1,n,p,zeta){
  # ps.yn is a p x N matrix; ps.Delta2cp is the p-th column of ps.Delta2
  psS.v<-ps.S[-p,-p]; ps.S11.inv<-eig.matrix.inv(psS.v)
  u<-ps.S[-p,p]; v<-as.numeric(Re(ps.S[p,p]-t(Conj(u))%*%ps.S11.inv%*%u))
  ######
  center.v<-center.ind(lambda,n)
  common1<-matrix(numeric((p-1)^2),nr=p-1,nc=p-1); common2<-numeric(p-1); common3<-0
  N<-2*floor(n/2)
  for(l in 1:N){
#    for(l in 1:(2*floor(n/2)-1)){
    if(center.v+l<=N) L<-center.v+l else L<-(center.v+l)%%N
    common1<-common1+ps.yn[-p,L]%*%t(Conj(ps.yn[-p,L]))*weights[l]
    common2<-common2+ps.yn[-p,L]*Conj(ps.yn[p,L])*weights[l]
    common3<-common3+abs(ps.yn[p,L])^2*weights[l]
  }
  ######
  A<-2*pi*ps.S11.inv%*%common1%*%ps.S11.inv/m.v
  E.v<-diag(ps.Delta2cp[-p]^(-1)+ps.Tau2cp[-p]^(-1))/(2*varsigma2.v)
  F.v<-diag(ps.Delta2cp[-p]^(-1)-ps.Tau2cp[-p]^(-1))/(2*varsigma2.v)
  Gam<-A/v+E.v+alpha*ps.S11.inv/2; Gam.inv<-eig.matrix.inv(Gam)
  Sig.inv<-Gam-F.v%*%Conj(Gam.inv)%*%F.v; Sig.u<-eig.matrix.inv(Sig.inv)
  C.u<--Sig.u%*%F.v%*%Conj(Gam.inv)
  ###
  B<-2*pi*ps.S11.inv%*%common2/m.v
  mu.u<-Sig.u%*%(B-F.v%*%Conj(Gam.inv)%*%Conj(B))/v
  ##########
  S.ueim<-rbind(cbind(Re(Sig.u+C.u),Im(-Sig.u+C.u)),cbind(Im(Sig.u+C.u),Re(Sig.u-C.u)))/2
  S.ueim<-(S.ueim+t(S.ueim))/2
  eig <- eigen(S.ueim, symmetric = TRUE)
  tol <- max(1e-8, .Machine$double.eps * max(eig$values) * 2*(p-1))
  if(min(eig$values) < tol){
  eig$values[eig$values < tol] <- tol*1e2
  S.ueim<- eig$vectors %*% diag(eig$values) %*% t(eig$vectors)}
  reim.res<-mvrnorm(1,rep(0,times=2*p-2),S.ueim)
  u.res<-as.complex(mu.u+reim.res[1:(p-1)]+1i*reim.res[p:(2*p-2)])
  ######
  cc<-2*pi*common3/m.v
  psi<-2*(t(Conj(u.res))%*%A%*%u.res+cc-t(Conj(u.res))%*%B-t(Conj(B))%*%u.res)
  psi<-as.numeric(Re(psi))
  if(psi<=1e-4) psi<-1e-4
  if(psi>1e4) psi<-1e4
  v.res<-rgig(1,lambda = 1-n/m.v, chi =psi, psi = alpha) #
  ps.Spp<-v.res+as.numeric(Re(t(Conj(u.res))%*%ps.S11.inv%*%u.res))
  S.nonu<-rbind(cbind(ps.S[-p,-p],u.res),c(Conj(u.res),ps.Spp))
  rev<-range(eigen(S.nonu)$values)
  ######
  n.v<-1
  while((rev[1]<1/zeta)|(rev[2]>zeta)){
  reim.res<-mvrnorm(1,rep(0,times=2*p-2),S.ueim)
  u.res<-as.complex(mu.u+reim.res[1:(p-1)]+1i*reim.res[p:(2*p-2)]) 
    ######
    psi<-2*(t(Conj(u.res))%*%A%*%u.res+cc-t(Conj(u.res))%*%B-t(Conj(B))%*%u.res)
    psi<-as.numeric(Re(psi))
    if(psi<=1e-4) psi<-1e-4
    if(psi>1e4) psi<-1e4
    v.res<-rgig(1,lambda = 1-n/m.v, chi =psi, psi = alpha)  #
    ps.Spp<-v.res+as.numeric(Re(t(Conj(u.res))%*%ps.S11.inv%*%u.res))
    S.nonu<-rbind(cbind(ps.S[-p,-p],u.res),c(Conj(u.res),ps.Spp))
    rev<-range(eigen(S.nonu)$values)
    n.v<-n.v+1
    if(n.v>50) break
  }
  ######
  c(u.res,ps.Spp)
}
#################################################
adap_matrix_inv <- function(H) {
  n <- nrow(H)
  # 转换为实矩阵
  if(is.complex(H)) {   # 检查是否为复数矩阵
    H_real <- rbind(cbind(Re(H), -Im(H)), cbind(Im(H), Re(H)))
    # 实矩阵 Cholesky
    H_real <- (H_real + t(H_real)) / 2
    chol_result <- tryCatch({
      R.real<-chol(H_real)
      inv_real <- chol2inv(R.real)
      # 转换回复数
     inv_real[1:n, 1:n]+1i * inv_real[(n+1):(2*n), 1:n]
    }, error = function(e) {NULL})
    # 求逆
    if(!is.null(chol_result)){
      return(chol_result)
    }
    else{return(eig.matrix.inv(H))}
  }
  chol_result <- tryCatch({  # 实矩阵的处理
    R <- chol(H)
    chol2inv(R)
  }, error = function(e) NULL)
  if(!is.null(chol_result)) {
    return(chol_result)
  }else{return(eig.matrix.inv(H))}
}
######
eig.matrix.inv <- function(H,tol=NULL) {
  # 获取矩阵维度
  n <- nrow(H)  # 添加这一行！
  # 确保 Hermitian
  if(is.complex(H)) {   # 检查是否为复数矩阵
    H <- (H + Conj(t(H))) / 2
  # 特征值分解
    eig <- eigen(H)
    # 自动设置阈值
if(is.null(tol)) {
  tol <- max(1e-8, .Machine$double.eps * max(eig$values) * n)
 }
 eig$values[eig$values < tol] <- tol*1e2
return(eig$vectors %*% diag(1/eig$values) %*% Conj(t(eig$vectors)))
}
  H <- (H + t(H)) / 2
  # 特征值分解
  eig <- eigen(H)
  if(is.null(tol)) {
    tol <- max(1e-8, .Machine$double.eps * max(eig$values) * n)
  }
  eig$values[eig$values < tol] <- tol*1e2
  return(eig$vectors %*% diag(1/eig$values) %*% t(eig$vectors))
}
