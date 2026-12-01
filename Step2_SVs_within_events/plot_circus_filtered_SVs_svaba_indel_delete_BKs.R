library(readxl)
library(stringr)
library(GenomicRanges)
library(circlize)
library(data.table)

## set input path(s)
setwd("~/Documents/work2022/work05/work_0718_read_depth/")


# DFT1 ancestral events - circos plot #
#######################################

## import structural variant table
DFT1.SVs <- as.matrix(read_xlsx('Table-S5.xlsx', sheet = 2))
colnames(DFT1.SVs) <- as.character(DFT1.SVs[2,])
DFT1.SVs <- DFT1.SVs[-c(1:2),]

## import copy-number variants
DFT1.CNVs <- as.matrix(read_xlsx('Table-S6.xlsx', sheet = 2))
colnames(DFT1.CNVs) <- as.character(DFT1.CNVs[2,])
DFT1.CNVs <- DFT1.CNVs[-c(1:2),]

## subset ancestral events
DFT1.SVs.ancestral <- DFT1.SVs
DFT1.SVs.ancestral.MSG <- DFT1.SVs.ancestral[grep('/', DFT1.SVs.ancestral[,'377T1']),]
DFT1.SVs.ancestral.MSG <- DFT1.SVs.ancestral.MSG[which(apply(DFT1.SVs.ancestral.MSG[,41:105], 1, function(x){out <- as.numeric(str_split_fixed(x, '/', 2)[,1]); all(out >= 1)}) == T),]
DFT1.SVs.ancestral.SvABA <- DFT1.SVs.ancestral[-grep('/', DFT1.SVs.ancestral[,'377T1']),]
DFT1.SVs.ancestral.SvABA <- DFT1.SVs.ancestral.SvABA[which(apply(DFT1.SVs.ancestral.SvABA[,41:105], 1, function(x){out <- as.numeric(x); all(out >= 3)}) == T),]
DFT1.SVs.ancestral <- rbind(DFT1.SVs.ancestral.MSG, DFT1.SVs.ancestral.SvABA)
DFT1.SVs.ancestral <- DFT1.SVs.ancestral[order(as.character(DFT1.SVs.ancestral[,"CHROM1"]), as.numeric(DFT1.SVs.ancestral[,"ORIGINAL POS1"])),]

DFT1.CNVs.ancestral <- DFT1.CNVs[which(DFT1.CNVs[,'N'] == '78'),]

## reconstruct total copy-number states of MRCAs
chromosome.ranges <- matrix(0, ncol = 2, nrow = 7)
chromosome.ranges[,1] <- 1
chromosome.ranges[,2] <- c(716413629, 662751787, 611347268, 464895054, 288121652, 254895979, 83081154)
rownames(chromosome.ranges) <- c("1", "2", "3", "4", "5", "6", "X")
chromosome.ranges.GR <- GRanges(seqnames = rownames(chromosome.ranges), 
                                ranges = IRanges(start = as.numeric(chromosome.ranges[,1]),
                                                 end = as.numeric(chromosome.ranges[,2])))
DFT1.CNVs.ancestral.total <- cbind(DFT1.CNVs.ancestral[,1:12], 'MRCA' = rep(NA, nrow(DFT1.CNVs.ancestral)))
DFT1.CNVs.ancestral.total.GR <- GRanges(seqnames = as.character(DFT1.CNVs.ancestral.total[,"CHROM"]),
                                        ranges = IRanges(start = as.numeric(DFT1.CNVs.ancestral.total[,"START"]), 
                                                         end = as.numeric(DFT1.CNVs.ancestral.total[,"END"])))
DFT1.CNVs.ancestral.total.disjoin.GR <- disjoin(sort(c(chromosome.ranges.GR,DFT1.CNVs.ancestral.total.GR)))
elementMetadata(DFT1.CNVs.ancestral.total.disjoin.GR)['MRCA'] <- 2
OL <- as.matrix(findOverlaps(DFT1.CNVs.ancestral.total.GR, DFT1.CNVs.ancestral.total.disjoin.GR))
for(j in 1:nrow(OL)){
  
  tmp.event <- as.character(DFT1.CNVs.ancestral.total[as.numeric(OL[j,1]),'EVENT TYPE'])
  
  if(tmp.event == 'GAIN'){
    
    elementMetadata(DFT1.CNVs.ancestral.total.disjoin.GR)[as.numeric(OL[j,2]),'MRCA'] <- elementMetadata(DFT1.CNVs.ancestral.total.disjoin.GR)[as.numeric(OL[j,2]),'MRCA'] + 1
    
  }else if(tmp.event == 'LOSS'){
    
    elementMetadata(DFT1.CNVs.ancestral.total.disjoin.GR)[as.numeric(OL[j,2]),'MRCA'] <- elementMetadata(DFT1.CNVs.ancestral.total.disjoin.GR)[as.numeric(OL[j,2]),'MRCA'] - 1
    
  }
  
}
DFT1.CNVs.ancestral.total <- as.data.frame(DFT1.CNVs.ancestral.total.disjoin.GR)
DFT1.CNVs.ancestral.total <- DFT1.CNVs.ancestral.total[,-5]
colnames(DFT1.CNVs.ancestral.total)[1:4] <- c('CHROM', 'START', 'END', 'WIDTH')

## plot DFT1 circos


pdf('plot_circos_G1.pdf',width = 6, height=6)
chromosome.ranges0<-fread("dog_chr_length.txt")
# pp<-chromosome.ranges$CHROM
# chromosome.ranges$CHROM<-NULL
# chromosome.ranges[,"Start"] <- 1
# chromosome.ranges<-chromosome.ranges[,.(Start,LENGTH)]
# rownames(chromosome.ranges)<-pp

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
DFT1.CNVs.ancestral.total<-fread("Events_SVs_IDs.csv")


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
DFT1.SVs.ancestral.plot<-fread("group1_SVs.csv")

# DFT1.SVs.ancestral.plot <- as.data.frame(DFT1.SVs.ancestral[,c(4,5,18,19)])
# DFT1.SVs.ancestral.plot[,2] <- as.numeric(as.character(DFT1.SVs.ancestral.plot[,2]))
# DFT1.SVs.ancestral.plot[,4] <- as.numeric(as.character(DFT1.SVs.ancestral.plot[,4]))
circos.genomicLink(region1 = DFT1.SVs.ancestral.plot[,c(1,2,3)],
                   region2 = DFT1.SVs.ancestral.plot[,c(4,5,6)],
                   col = "cornflowerblue", lwd = 0.5,
                   rou = 0.6)

dev.off()

#############
pdf('plot_circos_G2.pdf',width = 6, height=6)
chromosome.ranges0<-fread("dog_chr_length.txt")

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
DFT1.CNVs.ancestral.total<-fread("Events_SVs_IDs.csv")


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
DFT1.SVs.ancestral.plot<-fread("group2_SVs.csv")

circos.genomicLink(region1 = DFT1.SVs.ancestral.plot[,c(1,2,3)],
                   region2 = DFT1.SVs.ancestral.plot[,c(4,5,6)],
                   col = "cornflowerblue", lwd = 0.5,
                   rou = 0.6)

dev.off()

#######

#par(mfrow = c(2, 1), mar = c(2,3,1,2), oma = c(0,0,2,0))
plot_groupX<-function(opt_pdf,SVs_group_file){
  pdf(opt_pdf,width = 6, height=6)
  chromosome.ranges0<-fread("dog_chr_length.txt")
  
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
  DFT1.CNVs.ancestral.total<-fread("Events_SVs_IDs.csv")
  
  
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
  
  dev.off()
  circos.clear()
  groupX<-strsplit(SVs_group_file,split="_")[[1]][1]
  title(groupX)
}

plot_groupX('plot_circos_G3.pdf',"group3_SVs.csv")
plot_groupX('plot_circos_G4.pdf',"group4_SVs.csv")
plot_groupX('plot_circos_G5.pdf',"group5_SVs.csv")



####Plot in same pdf
pdf("All_5groups_Circos.pdf",width = 12, height=18)
par(mfrow=c(3,2))

plot_groupX1<-function(SVs_group_file){
chromosome.ranges0<-fread("dog_chr_length.txt")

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
DFT1.CNVs.ancestral.total<-fread("Events_SVs_IDs.csv")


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

plot_groupX1("group1_SVs.csv")
plot_groupX1("group2_SVs.csv")
plot_groupX1("group3_SVs.csv")
plot_groupX1("group4_SVs.csv")
plot_groupX1("group5_SVs.csv")

dev.off()

############All 105
setwd("~/Documents/work2022/work05/work_0718_read_depth/Groups105_svaba_indel_delete_BKs/")
nrow<-14
ncol<-8
width<-ncol*6
height<-nrow*6
pdf("All_105groups_Circos.pdf",width = width, height=height)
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
  DFT1.CNVs.ancestral.total<-fread("Events_SVs_IDs_v1.1.csv")
  
  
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

for(i in 1:105){
  print(i)
  fil1<-paste("Group",i,sep="")
  fil2<-paste(fil1,"_SVs_v1.csv",sep="")
  print(fil2)
  plot_groupX2(fil2)
}

dev.off()
