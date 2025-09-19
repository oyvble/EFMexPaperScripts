#This script generates data and calculated results for simulation Experiments 0-3
#Experimentnr 0: Additional experiment (Supplementary)
#Experimentnr 1: Corresponds to experiment 1a in paper
#Experimentnr 2: Corresponds to experiment 1b (not in paper)
#Experimentnr 3: Corresponds to experiment 2 in paper


#In addition it provides results for the "Extra simulation experiment" (Exp0)
#rm(list=ls())
#path = "C:\\Users\\oyvbl\\Dropbox\\Forensic\\MixtureProj\\Exhaustive\\Paper"
source(paste0(path,"\\helpfunctions.R"))
library(euroformix) #>=4.1.0 required
library(pedsuite) #using forrel
library(EFMex) #>=0.8.1 required
#sessionInfo()
 
experimentNRs = 0:2 #experiment numbers (experiment 0=extra, 1=1a and 2=2b)

#settings:
verbose = TRUE
Nsim = 200
NsimPed1 = 100 #first run
NsimPed2 = 1000 #second run
kit="Fusion 6C"
freqFile = paste0(path,"\\",kit,"_Norway.csv") #The allele frequency file
popFreq = freqImport(freqFile)[[1]]
locs = names(popFreq)
#CONSTRUCTION OF PEDEGREE AND GENOTPYES
mySeed = 1234
nchilds = 3         # number of children

# Create ped and simulate profiles
famNames = c("Father","Mother",paste0("Child",seq_len(nchilds)))
ped = nuclearPed(nchilds)
ped$ID = famNames
pedDatList1 = ped |> profileSim(N = NsimPed1, markers = popFreq, seed = mySeed,ids=famNames)
pedDatList2 = ped |> profileSim(N = NsimPed2, markers = popFreq, seed = mySeed,ids=famNames)
#NOTE: The reason for this two batches of simulated individuals is to get 100% reproducibility
#In pracitce I first run 100 experiments. But after I was finished I wanted to run 100 more experiments (see NsimPed1 vs NsimPed2)

#Evidence settings
AT=100
fst0 = 0
pC0 = 0.05 #dropin prob
lam0=0.01 #hyperparam lambda (dropin PH)
mu <- 8000 #amount of DNA (Exp)
sig <- 0.2 # Variation (Exp)

NOC = 3 #number of contributors in total (Default)
for(expnr in experimentNRs) { #traverse experiment numbers
  if(expnr==2) NOC = 4 #increase for experiment 2 ("1b" in paper)
  
  MxMat = getMxMat(NOC,Nsim) #obtain mixture proportions
  rownames(MxMat) = NULL
  #DIST = dist(MxMat)
  #plot(hclust(DIST))
  
  #Create list of constructed truth:
  if(expnr==0) { #in case of "extra experiment"
    constructList = list(
      c(1), #1 parent
      c(3) #1 child
    )
  }
  if(expnr==1) { #in case of experiment "1a"
    constructList = list(
      c(3:5), #3 children
      c(1,3:4), #1 parent + 2 children
      c(3:4), #2 children + 1 unrelated unknown
      c(1:2,3), #2 parents + 1 child
      c(1,3), #1 parent + 1 child + 1 unrelated unknown
      c(1,2) #2 parents + 2 unrelated unknowns
    )
  }  
  if(expnr==2) { #in case of experiment "1b"
    constructList = list(
      c(3:5), #3 children + 1 unrelated unknown
      c(1,3:4), #1 parent + 2 children + 1 unrelated unknown
      c(3:4), #2 children + 2 unrelated unknown
      c(1:2,3), #2 parents + 1 child + 1 unrelated unknown
      c(1,3), #1 parent + 1 child + 2 unrelated unknown
      c(1,2), #2 parents + 2 unrelated unknowns
      c(1,3:5),  #1 parent + 3 child
      c(1:2,3:4) #2 parents + 2 children
    )
  }
  #traverse each contsructed scenario:
  for(constrIdx in 1:length(constructList)) { #for each constructed truth
    #  constrIdx=6
    print(paste0("Construction #",constrIdx))  
    construct = constructList[[constrIdx]]
    resfile = paste0("resultList_Exp",expnr,"_",constrIdx) #file output for results
    resList = list() #readRDS(paste0(resfile,".RDS")) #used to continue discontinued simulations
    
    simstart = length(resList) + 1
    for(sim in simstart:Nsim) { #construct a 
      #   sim=1
      pedDat = pedDatList2[sim]
      if(sim<=100) pedDat = pedDatList1[sim]
      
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
    } #end for each simulation
    #object.size(calcWithAll)/1e6
    saveRDS(resList,paste0(resfile,".RDS"))
  } #end for each construction
  
  
}

