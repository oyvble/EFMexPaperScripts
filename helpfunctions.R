#Function generate a simplex in a grid
genSimplex = function(K,gridW=0.05,alpha=1) {
  gridMx = seq(gridW,1-gridW,gridW)
  if(length(alpha)==1) alpha = rep(alpha,K)
  map = function(x) gridMx[which.min( abs(x- gridMx))]
  #curve(dbeta(x,alpha[1],sum(alpha[-1])))
  xvec = map(rbeta(1,alpha[1],sum(alpha[-1])))
  if(K>2) {
    for(j in 2:(K-1)) {
      phij = rbeta(1,alpha[j],sum(alpha[(j+1):K]))
      xj = map( (1-sum(xvec))*phij )
      xvec = c(xvec,xj)
    }
  }
  xvec = c(xvec, round(1-sum(xvec),2))
  if(xvec[K] < gridW) { #need to reduce largest if last=0
    xvec[K] = gridW #set this as lowest
    reduceIdx = which.max(xvec)[1]
    xvec[reduceIdx] = xvec[reduceIdx] - gridW
  }
  #reorder = sample(1:K,K,replace=FALSE)
  return(xvec)
}
#genSimplex = function(K) { x = rgamma(K,1,1); return(x/sum(x)); }

getMxMat = function(NOC,Nsim) {
  MxMat = c(rep(1/NOC,NOC)) #first is always equal
  for(sim in 2:Nsim) { 
    set.seed(sim)
    mx = genSimplex(NOC)
    #genDataset(NOC,popFreq,mu,sig,FALSE,AT,refData2,mx=mx, nrep=1,stutt=xi,beta=beta,kit=kit)
    MxMat = rbind(MxMat,mx)#gd$theta$mx)
  }  
  return(MxMat)  
}
#rowSums(MxMat)

#ref1 = refData[[1]] 
#ref2 = refData[[2]] 
getIBS = function(ref1,ref2,normalize=FALSE,withFreq=FALSE) {
  locs = intersect(names(ref1),names(ref2))
  val = 0
  for(loc in locs) {
    avList = list(ref1[[loc]],ref2[[loc]])
    ishom1 = avList[[1]][1]==avList[[1]][2] #change order if first is homozygouz
    if(ishom1) avList[1:2] = avList[2:1] #swap order
    val1 = as.numeric(avList[[1]][1]%in%avList[[2]]) 
    val2 = as.numeric(avList[[1]][2]%in%avList[[2]]) 
    
    if(withFreq) {
      freq = popFreq[[loc]] #obtain frequency
      if(val1>0) val1 = -log(freq[avList[[1]][1]]) #insert value
      if(val2>0) val2 = -log(freq[avList[[1]][2]]) #insert value
    }
    val = val + val1 + val2
  }
  if(normalize) val = val/(2*length(locs))
  return(as.numeric(val))
}

getMM = function(sample,ref,normalize=FALSE,withFreq=FALSE) {
  locs = intersect(names(sample),names(ref))
  val = 0
  for(loc in locs) {
    for(j in 1:2) {
      isIncl = ref[[loc]][j]%in%sample[[loc]]$adata
      val = val + as.numeric(!isIncl) #add mismatch if not included
    }
  }
  return(val)
}

#Caclulate ibs distance between the references
dist_ibs = function(refData,withFreq=FALSE) {
  nrefs = length(refData)
  distmat = NULL
  for(r1 in 1:(nrefs-1)) {
    newrow = rep(NA,nrefs-1)
    for(r2 in (r1+1):nrefs) {
      newrow[r2-1] = getIBS(refData[[r1]],refData[[r2]],withFreq=withFreq)
    }
    distmat = rbind(distmat,newrow)
  }
  colnames(distmat) = names(refData)[-1]
  rownames(distmat) = names(refData)[-nrefs]
  return(distmat)
}

dist_MM = function(sample,refData) sapply(refData,function(x) getMM(sample,x))

#dist_MM(gd$samples[[1]],refData)
  