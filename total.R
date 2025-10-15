library(MASS)
library(mvtnorm)
library(robustbase)
distance<-function(x,y)
{
  z=x-y
  d=sqrt(sum(z^2))
  d
}
Distance<-function(x,y)
{
  z=x-y
  D=max(abs(z))
  D
}
DPD_Est<-function(X,n,d,alpha,epsilon)
{
  Mustart=matrix(0,d,1)
  for(i in 1:d)
  {
    Mustart[i]=median(X[,i])
  }
  Sigmastart=matrix(0,d,d)
  for(i in 1:d)
  {
    for(j in 1:d)
    {
      if(i==j)
      {
        Sigmastart[i,j]=(1.4826*median(abs(X[,i]-median(X[,i]))))^2
      }
      else
      {
        Sigmastart[i,j]=(1.4826^2)*median((X[,i]-median(X[,i]))*(X[,j]-median(X[,j])))
      }
    }
  }
  Muhat=Mustart
  Sigmahat=Sigmastart
  Sigmahatnew=matrix(0,d,d)
  iteration=0
  repeat
  {
    W=c()
    for(i in 1:n)
    {
      W[i]=exp(-(alpha/2)*t(X[i,]-Muhat)%*%ginv(Sigmahat)%*%(X[i,]-Muhat))
    }
    w=sum(W)
    sum=rep(0,times=d)
    for(i in 1:n)
    {
      sum=sum+(W[i]*X[i,])
    }
    Muhatnew_0=sum/w
    Muhatnew=matrix(0,d,1)
    for(i in 1:d)
    {
      Muhatnew[i]=Muhatnew_0[i]
    }
    
    
    c=n*alpha/((alpha+1)^((d+2)/2))
    sum=matrix(0,d,d)
    for(i in 1:n)
    {
      S=(X[i,]-Muhat)%*%t(X[i,]-Muhat)
      sum=sum+(S*W[i])
    }
    Sigmahatnew=sum/(w-c)
    
    error1=distance(Muhat,Muhatnew)
    error2=distance(Sigmahat,Sigmahatnew)
    Muhat=Muhatnew
    Sigmahat=Sigmahatnew
    iteration=iteration+1
    if(error1<epsilon && error2<epsilon)
    {
      break
    }
  }
  DPD_Est=cbind(Muhat,Sigmahat)
  DPD_Est
}


DPD_Est_list<-function(X,n,d,alpha,epsilon)
{
  Mustart=matrix(0,d,1)
  for(i in 1:d)
  {
    Mustart[i]=median(X[,i])
  }
  Sigmastart=matrix(0,d,d)
  for(i in 1:d)
  {
    for(j in 1:d)
    {
      if(i==j)
      {
        Sigmastart[i,j]=(1.4826*median(abs(X[,i]-median(X[,i]))))^2
      }
      else
      {
        Sigmastart[i,j]=(1.4826^2)*median((X[,i]-median(X[,i]))*(X[,j]-median(X[,j])))
      }
    }
  }
  Muhat=Mustart
  Sigmahat=Sigmastart
  Sigmahatnew=matrix(0,d,d)
  iteration=0
  repeat
  {
    W=c()
    for(i in 1:n)
    {
      W[i]=exp(-(alpha/2)*t(X[i,]-Muhat)%*%ginv(Sigmahat)%*%(X[i,]-Muhat))
    }
    w=sum(W)
    sum=rep(0,times=d)
    for(i in 1:n)
    {
      sum=sum+(W[i]*X[i,])
    }
    Muhatnew_0=sum/w
    Muhatnew=matrix(0,d,1)
    for(i in 1:d)
    {
      Muhatnew[i]=Muhatnew_0[i]
    }
    
    
    c=n*alpha/((alpha+1)^((d+2)/2))
    sum=matrix(0,d,d)
    for(i in 1:n)
    {
      S=(X[i,]-Muhat)%*%t(X[i,]-Muhat)
      sum=sum+(S*W[i])
    }
    Sigmahatnew=sum/(w-c)
    
    error1=distance(Muhat,Muhatnew)
    error2=distance(Sigmahat,Sigmahatnew)
    Muhat=Muhatnew
    Sigmahat=Sigmahatnew
    iteration=iteration+1
    if(error1<epsilon && error2<epsilon)
    {
      break
    }
  }
  estimate<-list(Muhat,Sigmahat)
  names(estimate)<-c("Mu","Sigma")
  estimate
}

