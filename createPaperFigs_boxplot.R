#THIS SCRIPT PRODUCES BOXPLOTS COMPARING CONVENTIONAL AND EXHAUSTIVE LR
#Experimentnr 0: Additional experiment (Supplementary)
#Experimentnr 1: Corresponds to experiment 1a in paper
#Experimentnr 2: Corresponds to experiment 1b (not in paper)
#Experimentnr 3: Corresponds to experiment 2 in paper

#install.packages("tidyr")
#rm(list=ls())
library(tidyr)
library(ggplot2)
library(cowplot)
#install.packages("svglite")
setwd(paste0("C:\\Users\\oyvbl\\Dropbox\\Forensic\\MixtureProj\\Exhaustive\\Paper\\"))
experimentnrs = 0:3
dir.create("Results")
#Setup:
YaxisRange = c(-30,40) #range of Y-axis (default)
stat = "EX" #c("EX","GLR") #exhaustive or GLR method
height=4;width=3; #plot settings

#experiment = paste0("Experiment",experimentnr)
for(experimentnr in experimentnrs) {
#  experimentnr=3
  resFiles = list.files(pattern=paste0("resultList_Exp",experimentnr))
  scenarios = seq_along(resFiles) #obtain the scenarios
  outfile = paste0("Results/PAPER_BOXPLOT_Exp",experimentnr)
  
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
  
  
  ggList = list() #store separate ggplots in list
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
    if(scenario==1) trueContr = "Child 1, 2 and 3"
    if(scenario==2) trueContr = "Father, Child 1 and 2"
    if(scenario==3) trueContr = "Child 1 and 2"
    if(scenario==4) trueContr = "Father, Mother and Child 1"
    if(scenario==5) trueContr = "Father and Child 1"
    if(scenario==6) trueContr = "Father and Mother"
    if(scenario==7) trueContr = "Father, Child 1, 2 and 3"
    if(scenario==8) trueContr = "Father, Mother, Child 1 and 2"
    if(experimentnr==0)  {
      if(scenario==1) trueContr = "Father"
      if(scenario==2) trueContr = "Child 1"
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

      if(stat=="EX") {
        LRcalc = LRtab[,c(1,2)] #use EX
      } else {
        LRcalc = LRtab[,c(1,3)] #use GLR
      } 
      POI <- POIupdated <- rownames(LRcalc)
      update = POI%in%names(refNamesMerge)
      POIupdated[update] = refNamesMerge[POI[update]]
      if(experimentnr==3) POIupdated = refNamesNew #update directly

      LRcalc1 = data.frame(POI,POIupdated,Method="Conventional",LR=LRcalc[,1])
      LRcalc2 = data.frame(POI,POIupdated,Method="Exhaustive",LR=LRcalc[,2])
      LRcalcs = rbind(LRcalc1,LRcalc2)
      rownames(LRcalcs) = NULL
      df_scenario = rbind(df_scenario, cbind(Sample=iter,LRcalcs) )
    } #enf for each sample
    
    #Rearraning the order of POI depending on the size of the conventional LR:
    #df_scenario_method = df_scenario[df_scenario$Method=="Exhaustive",]
    df_scenario_method = df_scenario[df_scenario$Method=="Conventional",]
    POIsummary <- aggregate(LR ~ POIupdated, data = df_scenario_method, FUN = median)
    ord = order(POIsummary[,2],decreasing = TRUE)
    POIs = POIsummary[ord,1] #get ordered POIs
    df_scenario$POIupdated = factor(df_scenario$POIupdated,levels=POIs)
    

    YaxisRange[2] = max(YaxisRange[2],max(df_scenario$LR))
    p = ggplot(df_scenario, aes(x = POIupdated, y = LR, fill = Method)) +
      geom_boxplot(position = position_dodge(width = 0.75)) + # Adjust the dodge width to bring boxplots closer
      geom_hline(yintercept = 0,linetype = 2,linewidth = 0.5) +    #geom_jitter(position = position_jitterdodge(jitter.width = 0.25, dodge.width = 0.75), alpha = 0.1,size=0.5) +
      labs(subtitle = title,x = "",y = "log10 LR") +
      scale_y_continuous(limits = YaxisRange, breaks = seq(-100, 100, by = 10), minor_breaks = seq(-100, 100, by = 5) ) +
      theme(panel.grid.major.y = element_line(color = "grey", size = 0.5), panel.grid.minor.y = element_line(color = "lightgrey", size = 0.25),
            legend.position = "none",axis.text.x = element_text(angle = 45, hjust = 1), plot.margin = margin(5.5, 5.5, 1.5, 5.5, "pt"))
    
    ggList[[scenario]] = p #store object
  } #end for each scenario  

 # library(patchwork) #install.packages("patchwork")
  add_square_labels <- function(plot, labels, ncol, size=14) {
    n <- length(labels)
    nrow <- ceiling(n / ncol)
    positions <- expand.grid(row = seq(nrow, 1),col = seq_len(ncol))[1:n, ]     # Calculate positions
    g <- ggdraw(plot)     # Create the drawing canvas
    for (i in seq_len(n)) {
      x <- (positions$col[i] - 1) / ncol + 0.02
      y <- (positions$row[i]) / nrow - 0.02
      g <- g + draw_grob(       # Draw rectangle
          rectGrob(x, y,width = unit(0.04, "npc"),height = unit(0.04, "npc"), 
                 gp = gpar(fill = NA, col = "black", lwd = 1)))
      g <- g + draw_label(labels[i], x, y,hjust = 0.5, vjust = 0.5, fontface = "bold",size = size)       # Draw label
    }
    return(g)
  }
  
  if(experimentnr==0) {
    ggListUpdated = ggList[c(1,2)] #re-order to same as in paper
    grid <- plot_grid(plotlist = ggListUpdated, ncol = 2)
    final_plot <- add_square_labels(grid, LETTERS[1:2], ncol = 2) #adding labels
    ggsave(paste0(outfile,".svg"), final_plot, width = width*2, height = height)
  }  
  if(experimentnr%in%c(1,2)) {
    ggListUpdated = ggList[c(5,6,3,2,1,4)] #re-order to same as in paper
    grid <- plot_grid(plotlist = ggListUpdated, ncol = 3)
    final_plot <- add_square_labels(grid, LETTERS[1:6], ncol = 3) #adding labels
    ggsave(paste0(outfile,".svg"), final_plot, width = width*3, height = height*2)
  }
  if(experimentnr==2) {
    ggListUpdated = ggList[c(8,7)] #re-order to same as in paper
    grid <- plot_grid(plotlist = ggListUpdated, ncol = 2)
    final_plot <- add_square_labels(grid, LETTERS[7:8], ncol = 2) #adding labels
    ggsave(paste0(outfile,"more.svg"), final_plot, width = width*2, height = height)
  }
  if(experimentnr==3) {
    ggsave(paste0(outfile,".svg"), ggList[[1]], width = 6, height = 4)
  }
 }

