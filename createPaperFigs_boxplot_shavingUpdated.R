#THIS SCRIPT PRODUCES BOXPLOTS COMPARING CONVENTIONAL, EXHAUSTIVE and SHaving Method 
#Experimentnr 1: Corresponds to experiment 1 in paper
#Experimentnr 3: Corresponds to experiment 2 in paper


#install.packages("tidyr")
#rm(list=ls())
library(tidyr)
library(ggplot2)
library(cowplot)
#install.packages("svglite")
setwd(paste0("C:\\Users\\oyvbl\\Dropbox\\Forensic\\MixtureProj\\Exhaustive\\Paper\\"))
experimentnrs = c(1,3)

#Setup:
stat = "EX" #c("EX","GLR") #exhaustive or GLR method
dir.create("Results")

#experiment = paste0("Experiment",experimentnr)
df_tableList = list()#used to get results for statistic testing
for(experimentnr in experimentnrs) {
  #  experimentnr=3
  resFiles = list.files(pattern=paste0("resultList_Exp",experimentnr))
  scenarios = seq_along(resFiles) #obtain the scenarios
    
  #obtain which to merge
  mergePOIs = list()
  if(experimentnr==1) {
    mergePOIs[[1]] = list(c(1:2),c(3:5)) #merge Father/Mother and the children
    mergePOIs[[2]] = list(c(3:4)) #merge the 2 first children
    mergePOIs[[3]] = list(c(1:2),c(3:4)) #merge Father/Mother and the 2 first children
    mergePOIs[[4]] = list(c(1:2),c(4:5)) #merge Father/Mother and the 2 last children
    mergePOIs[[5]] = list(c(4:5)) #merge the 2 last children
    mergePOIs[[6]] = list(c(1:2),c(3:5)) #merge the parents and the children
  }
  if(experimentnr==3) {
    mergePOIs[[1]] = list(c(1:2),c(7:8)) #merging GPs Ps and the children C1 and C2
  }
  
  #mat=HYPS;liks=LIKVALS
  getLRstat = function(mat,liks) {
    refs = colnames(mat)
    LRstat = NULL
    for(ref in refs) {
  #            ref=refs[1]
      H1 = mat[,ref]>0
      H2 = !H1
      LRex = EFMex:::getjointLR(liks[H1],liks[H2])
      LRglr = EFMex:::getGLR(liks[H1],liks[H2])
      LRstat = rbind(LRstat,c(LRex,LRglr))
    }
    rownames(LRstat) = refs
    colnames(LRstat) = c("Exhaustive","GLR")
    return(LRstat)
  }

  ggList = list()
  for(scenario in scenarios) {
#  scenario =  1
    print(paste0("Scenario=",scenario))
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

      #OBTAINING THE SHAVED OFF CALCULATIONS:
      refInds = seq_along(refNames)
      CALCS = resList[[iter]]$hypCalcs
      HYPS = CALCS[,refInds,drop=FALSE]
      LIKVALS = CALCS[,length(refNames)+1]
      
      posLRind = which(LRcalc2$LR>0) #use only those with LR>1
      negLRind = setdiff(refInds,posLRind)
      rmHypInds = rep(FALSE,length(LIKVALS))
      if(length(negLRind)>0) rmHypInds = rowSums(CALCS[,negLRind,drop=FALSE]>0)>0 #need to remove rows where any of the exlcuded are considered

      #MAKE SUBSET:
      HYPS = CALCS[!rmHypInds,posLRind,drop=FALSE] #update
      LIKVALS = LIKVALS[!rmHypInds] #update
      
      calcs3 = getLRstat(HYPS,LIKVALS)
      if(stat=="EX") {
        calc3 = calcs3[,1] #use EX
      } else {
        calc3 = calcs3[,2] #use GLR
      } 
      LRcalc3 = data.frame(POI=POI[posLRind],POIupdated=POIupdated[posLRind],Method="Shaving",LR=calc3)
      
      LRcalcs = rbind(LRcalc1,LRcalc2,LRcalc3)
      rownames(LRcalcs) = NULL
      df_scenario = rbind(df_scenario, cbind(Sample=iter,LRcalcs) )
    } #enf for each sample
    df_scenario$Method = factor(df_scenario$Method,level=c("Conventional","Exhaustive","Shaving"))
    
    #Print number of non-contributors obtaining LR>1
    df_scenarioShaving = df_scenario[df_scenario$Method=="Shaving",]
    agg = aggregate(df_scenarioShaving$LR, by=list(df_scenarioShaving$POIupdated),function(x) c(round(range(x),1),length(x)))
    agg = as.data.frame(as.matrix(agg))
    colnames(agg) = c("POI","Min","Max","N")
    #write.table(agg,paste0("LRsummaryRange_Exp",experimentnr,"_",scenario,".csv"),row.names = F,quote=F,sep=";")

    POIuse = agg$POI[as.numeric(agg$N)>20]
    df_scenario = df_scenario[df_scenario$POIupdated%in%POIuse,] #update only include TRUE CONTRS
  
    #df_scenario_method = df_scenario[df_scenario$Method=="Shaving",]
    df_scenario_method = df_scenario[df_scenario$Method=="Exhaustive",]
    #df_scenario_method = df_scenario[df_scenario$Method=="Conventional",]
    POIsummary <- aggregate(LR ~ POIupdated, data = df_scenario_method, FUN = median)
    ord = order(POIsummary[,2],decreasing = TRUE)
    POIs = POIsummary[ord,1] #get ordered POIs
    df_scenario$POIupdated = factor(df_scenario$POIupdated,levels=POIs)

    df_tableList[[title]] = df_scenario #insert
  }
}
subtitles = c(paste0("1-",LETTERS[1:6]),2)

if(scenario==1) trueContr = "Child 1, 2 and 3"
if(scenario==2) trueContr = "Father, Child 1 and 2"
if(scenario==3) trueContr = "Child 1 and 2"
if(scenario==4) trueContr = "Father, Mother and Child 1"
if(scenario==5) trueContr = "Father and Child 1"
if(scenario==6) trueContr = "Father and Mother"


orderUse = c(5,2,6,1,3,4,7) #ordered

#CREATE STATISTICAL TEST Between exhaustive and shaving
#library(DescTools)
library(coin)
testTab = NULL
for(gg in seq_along(orderUse)) {
# gg = 1 
  g = orderUse[gg]
  contr = names(df_tableList[g])
  if(g==7) contr = "Grands and children"
  title =  paste0("",contr)
  df_scenario = df_tableList[[g]]
  POIs = levels(df_scenario$POIupdated)
  for(poi in POIs) {
#    poi=POIs[1]
    df_scenarioPOI = df_scenario[df_scenario$POIupdated==poi,]
    methods = c("Exhaustive","Shaving")
    df_scenarioPOImethod = df_scenarioPOI[df_scenarioPOI$Method%in%methods,]
    LRex = df_scenarioPOImethod$LR[df_scenarioPOImethod$Method==methods[1]]
    LRsh = df_scenarioPOImethod$LR[df_scenarioPOImethod$Method==methods[2]]
    test = wilcox.test(LRex,LRsh)
    #test = median_test(df_scenarioPOImethod$LR~df_scenarioPOImethod$Method,)
    #pval = signif(pvalue(test),29
    pval = signif(test$p.value,2)
    row = data.frame(Scenario=subtitles[gg],POI=poi,Pval=pval)
    testTab = rbind(testTab,row)
  }
}
testTab = cbind(testTab,isSignif= testTab$Pval< (0.05/nrow(testTab)))
testTabSignif=testTab[testTab$isSignif,]
write.table(testTabSignif,"Results/TestDiff_ExhaustiveVSshaving.csv",row.names=F,quote=F,sep=";")


# library(patchwork) #install.packages("patchwork")
add_square_labels <- function(plot, labels, ncol, size=14) {
  library(grid)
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

#MAKE PLOTS
library(scales)
cols2levels <- hue_pal()(2)
cols3levels <- hue_pal()(3)
my_colors = c(cols2levels,cols3levels[2]) #cols to use

YaxisRange = c(-1,40) #range of Y-axis (default)
#orderUse = c(5,6,3,2,1,4,7) #ordered
orderUse = c(5,6,3,7,2,1,4) #ordered

ggList = list()
for(g in orderUse) {
#g = 5  
   contr = names(df_tableList[g])
   if(g==7) contr = "Grands and children"
   title =  paste0("",contr)
   df_scenario = df_tableList[[g]]
   YaxisRange[2] = max(YaxisRange[2],max(df_scenario$LR))
    p = ggplot(df_scenario, aes(x = POIupdated, y = LR, fill = Method)) + geom_boxplot(position = position_dodge(width = 0.75)) +
      scale_fill_manual(values = my_colors) + geom_hline(yintercept = 0,linetype = 2,linewidth = 0.5) + labs(subtitle = title,x = "",y = "log10 LR") +
      scale_y_continuous(limits = YaxisRange, breaks = seq(-100, 100, by = 10), minor_breaks = seq(-100, 100, by = 5) ) +
      theme(panel.grid.major.y = element_line(color = "grey", size = 0.5), panel.grid.minor.y = element_line(color = "lightgrey", size = 0.25),
            legend.position = "none",axis.text.x = element_text(angle = 45, hjust = 1), plot.margin = margin(5.5, 5.5, 1.5, 5.5, "pt"))
    
    ggList[[length(ggList)+1]] = p #store object
}

p_legend = ggplot(df_scenario, aes(x = POIupdated, y = LR, fill = Method)) + geom_boxplot(position = position_dodge(width = 0.75)) +
  scale_fill_manual(values = my_colors) + geom_hline(yintercept = 0,linetype = 2,linewidth = 0.5) + labs(subtitle = title,x = "",y = "log10 LR") +
  scale_y_continuous(limits = YaxisRange, breaks = seq(-100, 100, by = 10), minor_breaks = seq(-100, 100, by = 5) ) +
  theme(panel.grid.major.y = element_line(color = "grey", size = 0.5), panel.grid.minor.y = element_line(color = "lightgrey", size = 0.25),
        legend.position = "right",axis.text.x = element_text(angle = 45, hjust = 1), plot.margin = margin(5.5, 5.5, 1.5, 5.5, "pt"))
legend_only <- get_legend(p_legend)
legend_only_shifted <- ggdraw() + draw_grob(legend_only, x = 0, y = 0.2, width = 1, height = 1)  # y > 0 moves it up

ncols=4
nrows=2
height=3;width=2; #plot settings
subtitles = c(paste0("1-",LETTERS[1:6]),2)
ggListUpdated = ggList#[1:6]
ggListUpdated[[length(ggListUpdated)+1]] = legend_only_shifted

grid <- plot_grid(plotlist = ggListUpdated, ncol = ncols)
final_plot <- add_square_labels(grid, subtitles, ncol = ncols) #adding labels

ggsave("Results/PAPER_BOXPLOT_SHAVING.svg", final_plot, width = width*ncols, height = height*nrows)
