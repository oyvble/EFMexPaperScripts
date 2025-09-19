#This script generates data and calculated results for simulation Experiment 3 (Experiment 2 in paper)


#IN THIS EXAMPLE WE GENERATE FAMILY TREES:
#rm(list=ls())
path = "C:\\Users\\oyvbl\\Dropbox\\Forensic\\MixtureProj\\Exhaustive\\Paper"
setwd(paste0(path,"\\Experiment3"))
source(paste0(path,"\\helpfunctions.R"))
library(euroformix)
library(pedsuite)
library(EFMex) #inlcudes helpfunction
#sessionInfo()

verbose = TRUE
NsimPed = 500
Nsim = 200

#settings:
kit="Fusion 6C"
freqFile = paste0(path,"\\",kit,"_Norway.csv") #The allele frequency file
popFreq = freqImport(freqFile)[[1]]

AT=100
NOC = 4 #number of contributors in total
fst0 = 0
pC0 = 0.05
lam0=0.01
mu <- 8000 #amount of DNA (Exp)
sig <- 0.2 # Variation (Exp)
MxMat = getMxMat(NOC,Nsim) #obtain mixture proportions
rownames(MxMat) = NULL

#CONSTRUCTION OF PEDEGREE AND GENOTPYES
mySeed = 1234
ped = readPed("pedegree.ped")
#plot(ped)
pedDatList = ped |> profileSim(N = NsimPed, markers = popFreq, seed = mySeed)
famNames = ped$ID #get names

#Create list of constructed truth:
constructList = list(
  c(1:2,7:8)  #2 children (siblings) and the grandparents
)

constrIdx=1
construct = constructList[[constrIdx]]
#resfile = paste0("resultList_Exp3_",constrIdx) #file output for results
#resList = readRDS(paste0(resfile,".RDS"))
resList = list()
  print(paste0("Construction #",constrIdx))  
  #  resList = list() #store results here
  simstart = length(resList) + 1
  
  for(sim in simstart:Nsim) { #construct a 
#   sim=1
    pedDat = pedDatList[sim]
    print(paste0("Simulation=",sim))
    mxUse = MxMat[sim,]
    # Structure reference-profiles:
    famGenos = getGenotypes(pedDat)   # obtain genos
    famDataList = NULL #make reference list of all  
    for(i in seq_along(famNames)) {
      famDataList[[famNames[i]]] = strsplit(famGenos[i,],"/")
    }
    famDataUse = famDataList[construct] #indicate which to use
    
    locs = names(popFreq)
    refData2 = list()
    for(loc in locs) refData2[[loc]] = lapply(famDataUse,function(x) x[[loc]])
    
    #Generate mixture based on trio:
    set.seed(sim)
    gd <- genDataset(NOC,popFreq,mu,sig,FALSE,AT,refData2,mx=mxUse, nrep=1,stutt=0,beta=1,kit=kit)
# plotEPG2(gd$samples,refData2,kit=kit)
    #plotEPG2(gd$samples,gd$refData,kit=kit)
    
    #Calculate using Exhaustive method
    calcWrapper = function(refDataUse, condRefs=NULL) {
     EFMex::calculateExhaustive(gd$samples, refDataUse, popFreq,NOC=NOC, kit= kit,  condRefNames = condRefs, #data settings
           modelSetting = list(AT=AT,fst=fst0, pC=pC0, lambda=lam0), #model settings
           modelConfig = list(degrade=FALSE, stutterBW=FALSE,stutterFW=FALSE,priorBWS = NULL,priorFWS = NULL), #model config
           optimConfig = list(seed=NULL,nDone=3, steptol=1e-4, minF=NULL, normalize=TRUE,adjQbp=FALSE),
           storeModelFit=FALSE, verbose = verbose,LRthresh = 1)
    }
    
    #Calculate using all references:
    calcWithAll =  calcWrapper(famDataList, NULL)
    calcWithAll$mx = mxUse
    calcWithAll$gd = gd
    calcWithAll$truecontrIdx = setNames(construct,famNames[construct])
    calcWithAll$MM = dist_MM(gd$samples[[1]],famDataList) #obtain number of missmatches
    calcWithAll$IBS = dist_ibs(famDataList)
    resList[[sim]] = calcWithAll #insert
    saveRDS(resList,paste0(resfile,".RDS"))
  } #end for each simulation
  #object.size(calcWithAll)/1e6
#} #end for each construction
