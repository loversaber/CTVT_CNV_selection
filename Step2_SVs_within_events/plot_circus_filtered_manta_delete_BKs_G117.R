library(readxl)
library(stringr)
library(GenomicRanges)
library(circlize)
library(data.table)

############All 369
setwd("~/Documents/work2022/work05/work_0718_read_depth/Groups117_manta_filtered_deleted_SVs/")
nrow<-15
ncol<-8
width<-ncol*6
height<-nrow*6
pdf("All_117groups_Circos.pdf",width = width, height=height)
par(mfrow=c(nrow,ncol))
plot_groupX2<-function(SVs_group_file){
  chromosome.ranges0<-fread("../Groups300/dog_chr_length.txt")
  
  chromosome.ranges <- matrix(0, ncol = 2, nrow = 39)
  chromosome.ranges[,1] <- 1
  chromosome.ranges[,2] <- chromosome.ranges0$LENGTH
  rownames(chromosome.ranges) <- chromosome.ranges0$CHROM
  chromosome.ranges.GR <- GRanges(seqnames = rownames(chromosome.ranges), 
                                  ranges = IRanges(start = as.numeric(chromosome.ranges[,1]),
                                                   end = as.numeric(chromosome.ranges[,2])))
  ## plot DFT1 circos
  circos.par("track.height" = 0.5, cell.padding = c(0, 0, 0, 0), start.degree = 90, gap.degree = 2,
             track.margin = c(0.06,0.06))
  circos.initialize(factors = rownames(chromosome.ranges), 
                    xlim = chromosome.ranges)
  
  ## add outer ring
  circos.trackPlotRegion(ylim = c(-120, 150), 
                         panel.fun = function(x, y) {get.cell.meta.data("xlim")}, 
                         track.height = 0.3, bg.col = 'grey80', bg.border = NA,
                         track.index = 1, bg.lwd = 1)
  
  ## add circos labels
  for (i in 1:length(rownames(chromosome.ranges))){
    circos.axis(h = 'top', sector.index = rownames(chromosome.ranges)[i], 
                major.at = chromosome.ranges[i,2]/2,
                labels = rownames(chromosome.ranges)[i],
                direction = "outside", labels.cex = 0.7,
                major.tick = F,
                major.tick.length = 0.15,
                lwd = 2,
                labels.niceFacing = F)
  }
  
  ## add Y-axes
  for(i in c(1)){
    
    circos.yaxis(side = "left",
                 at = c(-100,0,100),
                 labels = c(-100,0,100),
                 tick = T,
                 sector.index = i,
                 labels.cex = 0.6,
                 labels.niceFacing = TRUE,
                 lwd = 1,
                 col = 'black',
                 labels.col = 'black')
    
  }
  
  ## add ancestral total copy-number lines (horizontal)
  DFT1.CNVs.ancestral.total<-fread("Events_SVs_IDs_v1.csv")
  
  
  for (i in 1:nrow(DFT1.CNVs.ancestral.total)){
    circos.trackLines(factors = rep(DFT1.CNVs.ancestral.total$CHROM[i],2),
                      x = c(DFT1.CNVs.ancestral.total$START[i],DFT1.CNVs.ancestral.total$END[i]),
                      y = c(DFT1.CNVs.ancestral.total$GAIN[i],-DFT1.CNVs.ancestral.total$LOSS[i]),
                      col = c('blue','red'), lwd = 0.7, type = 'l')
  }
  
  # for (i in 1:nrow(DFT1.CNVs.ancestral.total)){
  #   circos.trackLines(factors = rep(DFT1.CNVs.ancestral.total$CHROM[i],2),
  #                     x = c(DFT1.CNVs.ancestral.total$START[i],DFT1.CNVs.ancestral.total$END[i]),
  #                     y = c(-DFT1.CNVs.ancestral.total$LOSS[i],-DFT1.CNVs.ancestral.total$LOSS[i]),
  #                     col = 'blue', lwd = 0.7, type = 'l')
  # }
  
  #cornflower
  
  ## add SVs
  DFT1.SVs.ancestral.plot<-fread(SVs_group_file)
  
  circos.genomicLink(region1 = DFT1.SVs.ancestral.plot[,c(1,2,3)],
                     region2 = DFT1.SVs.ancestral.plot[,c(4,5,6)],
                     col = "cornflowerblue", lwd = 0.5,
                     rou = 0.6)
  
  
  groupX<-strsplit(SVs_group_file,split="_")[[1]][1]
  title(groupX)
  circos.clear()
}

for(i in 1:117){
  print(i)
  fil1<-paste("Group",i,sep="")
  fil2<-paste(fil1,"_SVs_v1.csv",sep="")
  print(fil2)
  plot_groupX2(fil2)
}

dev.off()
rm(list=ls())
