
#The following function computes the CMDPDEs of component means, variances and 
#pairwise correlations using appropriate parallelization: 

RNDPD2_Est<-function(X,n,d,alpha,epsilon)
{

  muhat=matrix(0,d,1)
  Sigmahat=matrix(0,d,1)
  rhohat=matrix(1,d,d)
  nMatDim=d
  vFlatMatElem<-rhohat[upper.tri(rhohat, diag = TRUE)]
  nL=length(vFlatMatElem)
  
  findSingleMatElement <- function(pnElementIdx, pvFlatVec){  
    vDiagIdx <- cumsum(1:d)
    if (any(vDiagIdx == pnElementIdx)) {
      nDiagIdx <- which(vDiagIdx == pnElementIdx)
      lResultList <- list(nRowIndex=nDiagIdx, nColIndex=nDiagIdx, nCoefficient = pvFlatVec[pnElementIdx])
    } else {
      nElementRow <- which(vDiagIdx > pnElementIdx)[1]
      nElementCol <- pnElementIdx - vDiagIdx[nElementRow-1]
      lResultList <- list(nRowIndex=nElementRow, nColIndex=nElementCol, nCoefficient = pvFlatVec[pnElementIdx])
    }
    return(lResultList)
  }
  
  lCompTestResults <- lapply(1:nL, findSingleMatElement, vFlatMatElem)
  nRowIndex <- NULL
  nColIndex <- NULL
  for (lCurResult in lCompTestResults){
    ### # collect items
    if (is.null(nRowIndex)){
      nRowIndex <- lCurResult$nRowIndex
      nColIndex <- lCurResult$nColIndex
    } else {
      nRowIndex <- c(nRowIndex, lCurResult$nRowIndex)
      nColIndex <- c(nColIndex, lCurResult$nColIndex)
    }
  }
  dfResults <- data.frame(nRowIndex, nColIndex)
  dfResults <- data.frame((1:nrow(dfResults)),dfResults)
  dfResults0 <- dfResults[-cumsum(1:d),]
  nL0=nrow(dfResults0)

  COR<-function(Xi,Xj,mui,muj,si,sj,ro)
  {
    sum=0
    S=matrix(c(si,ro*sqrt(si*sj),ro*sqrt(si*sj),sj),nrow=2)
    for(k in 1:n)
    {
      sum=sum+(dmvnorm(c(Xi[k],Xj[k]),c(mui,muj),S)^alpha)
    }
    term1=sum/(n*alpha)
    term2=((1-(ro^2))^(-alpha/2))/(((2*pi)^alpha)*((1+alpha)^2)*((si*sj)^(alpha/2)))
    COR=term1-term2
    COR
  }
  

  library("doParallel")
  nprocs=detectCores()-2
  cl=makeCluster(nprocs)
  registerDoParallel(cl)
  est<-matrix(0,d,2); 
  est<-foreach(j=1:d,.combine=rbind,.packages = c("MASS")) %dopar% {
    source("total.R");
    muh=DPD_Est(as.matrix(X[,j]),n,1,alpha,epsilon)[1]
    Sigmah=DPD_Est(as.matrix(X[,j]),n,1,alpha,epsilon)[2]
    est[j,]=c(muh,Sigmah)
  }

  muhat=est[,1]
  Sigmahat=est[,2]
  
  
  corhat<-matrix(1,nL0,1); 
  corhat<-foreach(w=1:nL0,.combine=rbind,.packages = c("MASS","mvtnorm")) %dopar% {
      I=dfResults0[w,2]
      J=dfResults0[w,3]
      corra<-function(ro)
      {
      corr=COR(X[,I],X[,J],muhat[I], muhat[J],Sigmahat[I],Sigmahat[J],ro)
      -corr
      }
      # vector=seq(-1,1,by=0.2)
      # Vector=c()
      # for(l in 1:length(vector)){Vector[l]=corr(vector[l])}
      # rohat_one=vector[sort.list(Vector)[length(vector)]]
      rohat_one=0.1
      rohat=optim(rohat_one,corra,method="Brent",lower=-1,upper=1)
      corhat[w]<-rohat$par
  }
  rhohat<-data.frame(dfResults0[,c(2,3)],corhat)

stopCluster(cl)
estimate<-list(muhat,Sigmahat,rhohat)
names(estimate)<-c("mu","sigma","rho")
estimate
}


....................

#The following function provides the CMDPDEs of the mean vector and the covariance
#matrix using the component mean, variance and correlation estimates obtained
#from the aforesaid R function:

Output<-function(X,n,d,alpha,epsilon)
{
R=RNDPD2_Est(X,n,d,alpha,epsilon)
RRR=as.matrix(R$rho)
U=dim(RRR)[1]
sigmahat=matrix(0,d,d)
for(i in 1:d)
{
sigmahat[i,i]=R$sigma[i]
}
for(u in 1:U)
{
sigmahat[RRR[u,1],RRR[u,2]]=RRR[u,3]*sqrt(R$sigma[RRR[u,1]]*R$sigma[RRR[u,2]])
sigmahat[RRR[u,2],RRR[u,1]]=sigmahat[RRR[u,1],RRR[u,2]]
}
EEE<-list(R$mu,sigmahat)
names(EEE)<-c("m","S")
EEE
}


#Illustrative Example:

#Generation of the dataset

n=100   #sample size
d=3     #data dimesnion
beta=0.05   #DPD Tuning Parameter alpha
epsilon=0.00001   # Margin of error, set as stopping criterion of the algorithm
X=mvrnorm(n,rep(0,times=d),diag(d))   # a random sample (size n=100, dimesnion d=3)
                                      # from the 3-dimensional standard normal distribution.

#Applying the 'Output' function on the aforesaid generated dataset:

out<-Output(X,n,d,beta,epsilon) 

out$m    #Mean vector estimate
   result.1    result.2    result.3 
0.011471627 0.009056750 0.004616739 

out$S    #Covariance matrix estimate
            [,1]       [,2]        [,3]
[1,]  0.93522783 0.04480980 -0.06195292
[2,]  0.04480980 0.99199594  0.06288097
[3,] -0.06195292 0.06288097  0.98583971



