#install.packages("tidyr")
#rm(list=ls())
library(tidyr)
setwd(paste0("C:\\Users\\oyvbl\\Dropbox\\Forensic\\MixtureProj\\Exhaustive\\Paper\\"))
experimentnrs = 0:3
dir.create("Results")

for(experimentnr in experimentnrs) {
#experimentnr = 1
  experiment = paste0("Experiment",experimentnr)
  resFiles = list.files(pattern=paste0("resultList_Exp",experimentnr))
  scenarios = seq_along(resFiles) #obtain the scenarios
  outfile = paste0("Results/PAPER_CompareEXandGLR_Exp",experimentnr)
  
  #obtain which to merge
  mergePOIs = list()
  if(experimentnr==0) {
    #[1]  c(1), #1st parent
    #[2]  c(3) #1st child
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
  
  #      stat=stats[1];scenario=scenarios[1];

  
  gglist = list()
  for(scenario in scenarios) {
  #  scenario =  1
      print(scenario)
      resFile = resFiles[scenario]
      resList = readRDS(resFile)
      
      resList = resList[1:min(200,length(resList))]
      #Analyse for scenario (for each reference:
      refNames = names(resList[[1]]$MM)
      
      #obtain which references to merge result on:
      if(experimentnr<3) {
        refNamesNew = c("A parent","Child 1 or 2")
        if(scenario%in%c(1,6,7)) refNamesNew[2] = "Child 1, 2 or 3"
        if(scenario%in%c(4,5) || (experimentnr==0 && scenario==2)) refNamesNew[2] = "Child 2 or 3"
        mergeNames = setNames(c(rep(refNamesNew[1],2),rep(refNamesNew[2],3)),refNames)
      } else {
        refNamesNew = c(rep("A grandparent",2),"Mother 1","Mother 2","Father 1","Father 2", rep("Child 1 or 2",2),"Child 3","Child 4")
        mergeNames = setNames(refNamesNew, refNames)
      }
      mergePOI = mergePOIs[[scenario]]
      refNamesMerge = mergeNames[unlist(mergePOI)]
      
      #Obtain true contributors for scenarios:
      #Note that the scenarios are in different order than in the paper
      if(scenario==1) trueContr = "D) Child 1, 2 and 3"
      if(scenario==2) trueContr = "B) Father, Child 1 and 2"
      if(scenario==3) trueContr = "E) Child 1 and 2"
      if(scenario==4) trueContr = "F) Father, Mother and Child 1"
      if(scenario==5) trueContr = "A) Father and Child 1"
      if(scenario==6) trueContr = "C) Father and Mother"
      if(scenario==7) trueContr = "H) Father, Child 1, 2 and 3"
      if(scenario==8) trueContr = "G) Father, Mother, Child 1 and 2"
      if(experimentnr==0)  {
        if(scenario==1) trueContr = "A) Father"
        if(scenario==2) trueContr = "B) Child 1"
      }
      if(experimentnr==3)   {
        if(scenario==1) trueContr = "Grandparents, Child 1 and Child 2"
      }    
      title = paste0("",trueContr)
      
      #OBTAIN LR RESULTS PER POI
      nIter = length(resList)
      df_scenario = NULL #create full table
      for(iter in 1:nIter) {
  # iter = 1
        #Traverse each to obtain
        LRtab = resList[[iter]]$LRtable
        POI <- POIupdated <- rownames(LRtab)
        update = POI%in%names(refNamesMerge)
        POIupdated[update] = refNamesMerge[POI[update]]
        if(experimentnr==3) POIupdated = refNamesNew #update directly
        
                #LRcalc1 = data.frame(POI,POIupdated,Method="Conventional",LR=LRtab[,1])
        LRcalcs = data.frame(POI,POIupdated,LRex=LRtab[,2],LRglr=LRtab[,3])
        rownames(LRcalcs) = NULL
        df_scenario = rbind(df_scenario, cbind(Sample=iter,LRcalcs) )
      } #enf for each sample
  
      #df_scenario_method = df_scenario[df_scenario$Method=="Exhaustive",]
      POIsummary <- aggregate(LRex ~ POIupdated, data = df_scenario, FUN = median)
      ord = order(POIsummary[,2],decreasing = TRUE)
      POIs = POIsummary[ord,1] #get ordered POIs
      df_scenario$POIupdated = factor(df_scenario$POIupdated,levels=POIs)
      
      #COMPARISON:
      library(ggplot2)
  
      LRdiffRange = range(df_scenario$LRex - df_scenario$LRglr)
      p = ggplot(df_scenario, aes(x = POIupdated, y = LRglr - LRex)) +
        geom_boxplot(position = position_dodge(width = 0.75)) + # Adjust the dodge width to bring boxplots closer
        geom_hline(yintercept = 0,linetype = 2,linewidth = 0.5) +    #geom_jitter(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.75), alpha = 0.1,size=0.5) +
        labs(subtitle = title,x = "POI",y = "log10 LR(Generalized) - log10 LR(Exhaustive)") +
        scale_y_continuous(limits = LRdiffRange) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  #    print(p)  
      
      gglist[[scenario]] = p
  } #end for each scenario  
  
  library(patchwork)
  ncol = 3
  if(experimentnr==0) ncol=2
  if(experimentnr==3) ncol=1
  nPlots = length(gglist)
  nrow = ceiling(nPlots/ncol)
  combined_plot <- wrap_plots(gglist, ncol = ncol,nrow=nrow,axis_titles="collect")# + plot_annotation(title ="")
  
  gglist2 = gglist
  height0=2;width0=3 #dimension for one plot
  if(experimentnr==1) gglist2 = gglist[c(5,6,3,2,1,4)] #change order
  if(experimentnr==2) gglist2 = gglist[c(5,6,3,2,1,4,8,7)] #change order
  if(experimentnr==3) {
    width0=6;height0=4
  }
    
  combined_plot <- wrap_plots(gglist2, ncol = ncol,nrow=nrow,axis_titles="collect")# + plot_annotation(title ="")
  ggsave(paste0(outfile,".svg"), combined_plot,height=nrow*height0,width=ncol*width0)
} #end for each scenario
