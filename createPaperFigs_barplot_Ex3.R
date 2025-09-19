#install.packages("tidyr")
#rm(list=ls())
library(tidyr)
setwd(paste0("C:\\Users\\oyvbl\\Dropbox\\Forensic\\MixtureProj\\Exhaustive\\Paper\\"))
dir.create("Results")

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

#experiment = paste0("Experiment",experimentnr)
#for(experimentnr in experimentnrs) {
  experimentnr=3
  resFiles = list.files(pattern=paste0("resultList_Exp",experimentnr))
  scenarios = seq_along(resFiles) #obtain the scenarios

  mergePOIs = list()
  mergePOIs[[1]] = list(c(1:2),c(7:8)) #merging GPs Ps and the children C1 and C2
  
    scenario =  1
    print(scenario)
    resFile = resFiles[scenario]
    resList = readRDS(resFile)
    resList = resList[1:min(200,length(resList))]
    #Analyse for scenario (for each reference:
    refNames = names(resList[[1]]$MM)
    
    mergePOI = mergePOIs[[scenario]]
    #consstruct combination lists of all names
    all_combinations <- lapply(1:length(refNames), function(k) combn(refNames, k, simplify = FALSE))
    permutatedNameList <- unlist(all_combinations, recursive = FALSE)
    
    #Must make manual decision of Typed: Restriction
    #Grandparents? (exclude situations with only one)
    #Parents of children? (exlude situations with only one parent)
    #family 2? (exlude situations with fewer members)
    #Children of family 1?
    permutatedNameListUpdated = list()
    for(iter in seq_along(permutatedNameList)) {
      #        iter = 1
      names = permutatedNameList[[iter]]
      if(length(names)>1) {
        #Skip if only one Typed
        #if(length(names)==1) next         
        
        #Check that both grandparents are there:
        nGPs = sum(grepl("-G",names))
        if(nGPs==1) next
        
        #Check if both parents are there:  Fam 1 and Fam 2
        par1 = c("3-","5-") #fam 1
        nPsF1 = sum(par1%in%names)
        if(nPsF1==1) next
        
        par2 = c("4-","6-","10-") #fam 2 (+child)
        nPsF2 = sum(par2%in%names)
        if(nPsF2%in%c(1,2)) next
        
        #Check if all three children of Fam1 are there        
        childFam1 = c("7-", "8-","9-")
        nCsF1 = sum(childFam1%in%names)
        if(nCsF1%in%c(1,2)) next
      }
      #allow any combination of childs fam1
      permutatedNameListUpdated[[length(permutatedNameListUpdated)+1]] = names
    }
    permutatedNameList = permutatedNameListUpdated
    
    
    refIdx = setNames(seq_along(refNames),refNames)
    trueContr = resList[[1]]$truecontrIdx
    trueContrNames = names(trueContr)
    trueContrNamesTxt = paste0(trueContrNames,collapse="/")
    nonContr = refIdx[-trueContr] #obtain non-contributors
    
    df_scenario = NULL #create full table
    for(iter in seq_along(resList)) {
    #  iter = 2
      print(iter)
      
      #Traverse each to obtain
      CALCS = resList[[iter]]$hypCalcs
      HYPS = CALCS[,colnames(CALCS)%in%refNames,drop=FALSE]
      LIKVALS = CALCS[,length(refNames)+1]
      #      length(permutatedNameList)
    
      LRcalcs = NULL
      for(permiter in seq_along(permutatedNameList)) {
        #        permiter = 1
        typed = permutatedNameList[[permiter]]
        nottyped = setdiff(refNames,typed)
        HYPSuse = HYPS
        LIKuse = LIKVALS    
        if(length(nottyped)>0) {
          subMat = HYPSuse[,nottyped,drop=FALSE]
          removeRows = rowSums(subMat)>0
          HYPSuse = HYPSuse[!removeRows,typed,drop=FALSE]  
          LIKuse = LIKuse[!removeRows]  
        }
        
        #        mat=HYPSuse;liks=LIKuse
        LRcalc = getLRstat(mat=HYPSuse,liks=LIKuse)
        typed2 = paste0(typed,collapse="/")
        nottyped2 = paste0(nottyped,collapse="/")
        POI=rownames(LRcalc) #obtain POIs

        LRstatuse = LRcalc[,1] #exhaustive by default
        if(stat=="GLR") LRstatuse = LRcalc[,2] #use GLR
        newrows = data.frame(POI=rownames(LRcalc),LR=LRstatuse,Typed=typed2,NotTyped=nottyped2)
        rownames(newrows) = NULL
        LRcalcs = rbind(LRcalcs,newrows)
      } #end for each permutations
      df_scenario = rbind(df_scenario, cbind(Sample=iter,LRcalcs) )
    } #enf for each sample
    df = df_scenario
    
    #creating trend-plot directly:
    typedNamesList = list()
    typedNamesList[["Grands"]] = refNames[c(1,2)]
    typedNamesList[["Fam2"]] = refNames[c(4,6,10)]
    typedNamesList[["Fam1"]] = refNames[c(3,5,7:9)]
    typedNamesList[["Parents(Fam1)"]] = refNames[c(3,5)]
   # typedNamesList[["Parents(Fam2)"]] = refNames[c(4,6)]
    typedNamesList[["Children(Fam1)"]] = refNames[c(7:9)]
    #typedNamesList[["Child 1,2(Fam1)"]] = refNames[c(7:8)]
    typedNamesListNames = names(typedNamesList)
    refNamesNew
    
    #Obtain POI names
    refNamesNew = c(rep("A grandparent",2),"Mother 1","Mother 2","Father 1","Father 2", rep("Child 1 or 2",2),"Child 3","Child 4")
    names(refNamesNew) = refNames

    #Update POI info
    df$POI = refNamesNew[df$POI]

    #Prepare Typed info: Merge information
    typedCopy <- typed <- unique(df$Typed) #Obtain Typed
    typedList = strsplit(typed,"/")
    
    #Obtain new names of the typed
    for(i in seq_along(typedList)) {
      # i=1
      typedNew = typedList[[i]] #obtain
      for(j in seq_along(typedNamesList)) {
#   j = 1
        typedNames = typedNamesList[[j]]
        if( all(typedNames %in% typedNew)) {
          typedNew = c(typedNamesListNames[j],typedNew[!typedNew%in%typedNames])
        }
      }

      typed[i] = paste0(typedNew,collapse="/") #insert new name
    }
    
    typed[typed=="Fam1/Fam2/Grands"] = "Whole pedigree"
    ind = typed%in%names(refNamesNew)
    typed[ind] = refNamesNew[typed[ind]]
    
    #Update df with new typed
    typedUpdatedName = setNames(typed,typedCopy)
    notexcluded = !grepl("-",typed)
    typedKeep = typedUpdatedName[notexcluded] #typed variants to keep
    df$Typed = typedUpdatedName[df$Typed]
    df = df[df$Typed%in%typedKeep,]
    unique(df$Typed)


    #Sort POIs:
    POIsummary <- aggregate(LR ~ POI, data = df, FUN = median)
    ord = order(POIsummary[,2],decreasing = TRUE)
    POIs = POIsummary[ord,1] #get ordered POIs
    POIs[6:7] = POIs[7:6]
    df$POI = factor(df$POI,levels=POIs)
    
    library(ggplot2)
    library(patchwork) #install.packages("patchwork")
    gglist = list()
    for(p in seq_along(POIs)) {
      POI=POIs[p]
      df_POI = df[df$POI==POI,]
      
      #SORT LEVELS
      Typedsummary <- aggregate(LR ~ Typed, data = df_POI, FUN = median)
      ord = order(Typedsummary[,2],decreasing = TRUE)
      Typeds = Typedsummary[ord,1] #get ordered POIs
      df_POI$Typed = factor(df_POI$Typed,levels=Typeds)
      
      face.typed.labels = setNames(rep("plain",length(Typeds)),Typeds)
      #face.typed.labels[typed.true] = "bold" #true contributors
      #face.typed.labels[POIlevel] = "italic" #POI is italic
      
      p = ggplot(df_POI, aes(x = Typed, y = LR)) + geom_boxplot(position = position_dodge(width = 0.75)) + # Adjust the dodge width to bring boxplots closer
        geom_hline(yintercept = 0,linetype = 2,linewidth = 0.5) + 
        labs(subtitle = paste0("POI=",POI),x = "",y = "") +
        scale_y_continuous(limits = YaxisRange, breaks = seq(-100, 100, by = 10), minor_breaks = seq(-100, 100, by = 5) ) +
        theme(panel.grid.major.y = element_line(color = "grey", size = 0.5), panel.grid.minor.y = element_line(color = "lightgrey", size = 0.25),
              legend.position = "none",axis.text.x = element_text(angle = 45, hjust = 1), plot.margin = margin(2.5, 10, 1.5, 10, "pt"))
      
      gglist[[POI]] = p 
    }
    
    height=4;width=4; #plot settings
    ncol=2#4
    nrow=4#2
    combined_plot <- wrap_plots(gglist, ncol = ncol,nrow = nrow,axis_titles="collect")
#    print(combined_plot)
    
    outfile = paste0("Results/PAPER_BARPLOT_Exp",experimentnr)
    ggsave(paste0(outfile,".svg"), combined_plot, width = width*ncol, height = height*nrow)
    
    