#install.packages("tidyr")
#rm(list=ls())
library(tidyr)
setwd(paste0("C:\\Users\\oyvbl\\Dropbox\\Forensic\\MixtureProj\\Exhaustive\\Paper\\"))
experimentnrs = 0:2

getLRstat = function(mat,liks,removeConv=TRUE) {
  refs = colnames(mat)
  LRconv = (liks[rowSums(mat)==1] - liks[1])/log(10)
  names(LRconv) = refs
  LRstat = NULL
  for(ref in refs) {
    #            ref=refs[1]
    H1 = mat[,ref]>0
    H2 = !H1
    LRconv = (liks[H1][1] - liks[1])/log(10)
    LRex = EFMex:::getjointLR(liks[H1],liks[H2])
    LRglr = EFMex:::getGLR(liks[H1],liks[H2])
    LRstat = rbind(LRstat,c(LRconv,LRex,LRglr))
  }
  rownames(LRstat) = refs
  colnames(LRstat) = c("Conventional","Exhaustive","GLR")
  if(removeConv) LRstat = LRstat[,-1,drop=FALSE]
  return(LRstat)
}

#Setup:
YaxisRange = c(-30,40) #range of Y-axis (default)
stat = "EX" #c("EX","GLR") #exhaustive or GLR method
height=4;width=3; #plot settings

#experiment = paste0("Experiment",experimentnr)
for(experimentnr in 1) {
#  experimentnr=1
  resFiles = list.files(pattern=paste0("resultList_Exp",experimentnr))
  scenarios = seq_along(resFiles) #obtain the scenarios
 
  #obtain which to merge
  mergePOIs = list()
  if(experimentnr==0) {
    mergePOIs[[1]] = list(c(3:5)) #merge children
    mergePOIs[[2]] = list(c(1:2),c(4,5)) #merge parents Father/Mother and the two last children
  }
  if(experimentnr==1) {
    mergePOIs[[1]] = list(c(1:2),c(3:5)) #merge Father/Mother and the children
    mergePOIs[[2]] = list(c(3:4)) #merge the 2 first children
    mergePOIs[[3]] = list(c(1:2),c(3:4)) #merge Father/Mother and the 2 first children
    mergePOIs[[4]] = list(c(1:2),c(4:5)) #merge Father/Mother and the 2 last children
    mergePOIs[[5]] = list(c(4:5)) #merge the 2 last children
    mergePOIs[[6]] = list(c(1:2),c(3:5)) #merge the parents and the children
  }
  if(experimentnr==2) {
    mergePOIs[[1]] = list(c(1:2),c(3:5)) #merge Father/Mother and the children
    mergePOIs[[2]] = list(c(3:4)) #merge the 2 first children
    mergePOIs[[3]] = list(c(1:2),c(3:4)) #merge Father/Mother and the 2 first children
    mergePOIs[[4]] = list(c(1:2),c(4:5)) #merge Father/Mother and the 2 last children
    mergePOIs[[5]] = list(c(4:5)) #merge the 2 last children
    mergePOIs[[6]] = list(c(1:2),c(3:5)) #merge the parents and the children
    mergePOIs[[7]] = list(c(3:5)) #merge the children
    mergePOIs[[8]] = list(c(1:2),c(3:4)) #merge Father/Mother and the 2 first children
  }
  if(experimentnr==3) {
    mergePOIs[[1]] = list(c(1:2),c(7:8)) #merging GPs Ps and the children C1 and C2
  }
  
  for(scenario in scenarios) {
#    scenario=2
    #scenario=5
    print(scenario)
    resFile = resFiles[scenario]
    resList = readRDS(resFile)
    resList = resList[1:min(200,length(resList))]
    
    #Analyse for scenario (for each reference:
    refNames = names(resList[[1]]$MM)
    
    #obtain which references to merge result on POI:
    refNamesNew = c("A parent","Child 1 or 2")
    if(scenario%in%c(1,6,7)) refNamesNew[2] = "Child 1, 2 or 3"
    if(scenario%in%c(4,5) || (experimentnr==0 && scenario==2)) refNamesNew[2] = "Child 2 or 3"
    mergeNames = setNames(c(rep(refNamesNew[1],2),rep(refNamesNew[2],3)),refNames)
    mergePOI = mergePOIs[[scenario]]
    refNamesMerge = mergeNames[unlist(mergePOI)]
    
    #consstruct combination lists of all names
    all_combinations <- lapply(1:length(refNames), function(k) combn(refNames, k, simplify = FALSE))
    permutatedNameList <- unlist(all_combinations, recursive = FALSE)
  
    
    df_scenario = NULL #create full table
    for(iter in seq_along(resList)) {
      #  iter = 1
      print(iter)

      #Traverse each to obtain
      CALCS = resList[[iter]]$hypCalcs
      LRtable = resList[[iter]]$LRtable
      HYPS = CALCS[,colnames(CALCS)%in%refNames,drop=FALSE]
      LIKVALS = CALCS[,length(refNames)+1]
      #      length(permutatedNameList)
      
      LRcalcs = NULL
      for(permiter in seq_along(permutatedNameList)) {
  #        permiter = 29
        typed = permutatedNameList[[permiter]]
        typed2 = paste0(typed,collapse="/")
        nottyped = setdiff(refNames,typed)
        HYPSuse = HYPS
        LIKuse = LIKVALS    
        if(length(nottyped)>0) {
          subMat = HYPSuse[,nottyped,drop=FALSE]
          removeRows = rowSums(subMat)>0
          HYPSuse = HYPSuse[!removeRows,typed,drop=FALSE]  
          LIKuse = LIKuse[!removeRows]  
        }
        LRcalc = getLRstat(mat=HYPSuse,liks=LIKuse)
        
        #Get updated name of POI
        POI <- POIupdated <- rownames(LRcalc)
        update = POI%in%names(refNamesMerge)
        POIupdated[update] = refNamesMerge[POI[update]]
  
        #Update Typed names
        typedUpdated = typed2
        typedUpdated = gsub("Father/Mother","Parents",typedUpdated)
        if(refNamesNew[1]%in%POIupdated) {
          typedUpdated = gsub("Father","1 parent",typedUpdated)
          typedUpdated = gsub("Mother","1 parent",typedUpdated)
        }
        if(refNamesNew[2]%in%POIupdated) {
          kids = names(refNamesMerge)[refNamesMerge==refNamesNew[2]]
          #get number of possible combination of kids
          kids_combinations <- lapply(1:length(kids), function(k) combn(kids, k, simplify = FALSE))
          permutatedKids <- unlist(kids_combinations, recursive = FALSE)
          permutatedKidsNum = sapply(permutatedKids,length)
          permutatedKidsName = rep("1 Sib",length(permutatedKidsNum))
          moreKids = permutatedKidsNum>1
          permutatedKidsName[moreKids] = paste0(permutatedKidsNum[moreKids]," Sibs")
          names(permutatedKids) = permutatedKidsName
          for(permind in rev(seq_along(permutatedKids))) {
            #          permind=7
            kidPattern = paste0(permutatedKids[[permind]],collapse="/")
            inputName = names(permutatedKids)[permind]
            typedUpdated = gsub(kidPattern,inputName,typedUpdated)
          }
        }
        
        isWholeFamily = grepl("Father/Mother/Child1/Child2/Child3",typed2)
        typedUpdated[isWholeFamily] = "Whole family"
        typedUpdated = gsub("3 Sibs","All children",typedUpdated)
        typedUpdated = gsub("2 Sibs/Child3","All children",typedUpdated)
        typedUpdated = gsub("Child1/2 Sibs","All children",typedUpdated)
        
        LRstatuse = LRcalc[,1] #exhaustive by default
        if(stat=="GLR") LRstatuse = LRcalc[,2] #use GLR
        newrows = data.frame(POI=POI,POIupdated=POIupdated,LR=LRstatuse,Typed=typed2,TypedUpdated=typedUpdated)
        rownames(newrows) = NULL
        LRcalcs = rbind(LRcalcs,newrows)
      } #end for each permutations
      df_scenario = rbind(df_scenario, cbind(Sample=iter,LRcalcs) )
    } #enf for each sample
    df = df_scenario
    
    unique(df$TypedUpdated )
    
    #Sort POIs:
    POIsummary <- aggregate(LR ~ POIupdated, data = df, FUN = median)
    ord = order(POIsummary[,2],decreasing = TRUE)
    POIs = POIsummary[ord,1] #get ordered POIs
   # POIs[6:7] = POIs[7:6]
    df$POIupdated = factor(df$POIupdated,levels=POIs)
    nPOIs = length(POIs)
    
    library(ggplot2)
    library(patchwork) #install.packages("patchwork")
    gglist = list()
    for(p in 1:nPOIs) {
  #  p=1
      POI=POIs[p]
      df_POI = df[df$POIupdated==POI,]
      
      #Remove some levels:
      toremove = grepl("1 Sib/Child3",df_POI$TypedUpdated)
      df_POI = df_POI[!toremove,,drop=FALSE]
      
      
      #SORT LEVELS
      Typedsummary <- aggregate(LR ~ TypedUpdated, data = df_POI, FUN = median)
      ord = order(Typedsummary[,2],decreasing = TRUE)
      Typeds = Typedsummary[ord,1] #get ordered POIs
      df_POI$TypedUpdated = factor(df_POI$TypedUpdated,levels=Typeds)
      
      face.typed.labels = setNames(rep("plain",length(Typeds)),Typeds)
      #face.typed.labels[typed.true] = "bold" #true contributors
      #face.typed.labels[POIlevel] = "italic" #POI is italic
      
      p = ggplot(df_POI, aes(x = TypedUpdated, y = LR)) + geom_boxplot(position = position_dodge(width = 0.75)) + # Adjust the dodge width to bring boxplots closer
        geom_hline(yintercept = 0,linetype = 2,linewidth = 0.5) + 
        labs(subtitle = paste0("POI=",POI),x = "",y = "") +
        scale_y_continuous(limits = YaxisRange, breaks = seq(-100, 100, by = 10), minor_breaks = seq(-100, 100, by = 5) ) +
        theme(panel.grid.major.y = element_line(color = "grey", size = 0.5), panel.grid.minor.y = element_line(color = "lightgrey", size = 0.25),
              legend.position = "none",axis.text.x = element_text(angle = 45, hjust = 1), plot.margin = margin(5.5, 5.5, 1.5, 5.5, "pt"))
      
      gglist[[POI]] = p 
    }
    
    maxCol = 3
    nrow = ceiling(nPOIs/maxCol) #1 row if nPOIs=1,2,3. 2 rows if nPOIs=4.
    ncol = floor(nPOIs/nrow) 
    combined_plot <- wrap_plots(gglist, nrow = nrow, ncol = ncol,axis_titles="collect")
    #    print(combined_plot)
    
    dir.create("Results")
    outfile = paste0("Results/PAPER_BARPLOT_Exp",experimentnr,"_",scenario)
    ggsave(paste0(outfile,".svg"), combined_plot, width = width*ncol, height = height*nrow)
  } #end for each scenario
}