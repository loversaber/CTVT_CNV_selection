library(data.table)
library(ape)
library(phangorn)

setwd("/Users/ql4/Documents/work2022/work05/work_0913_CN_estimation/SVs_7800kb_8500kb/")
df_rectangle<-fread("../segments_positions.xls")

###get sample in tree order
tree <- read.tree("/Users/ql4/Documents/work2022/work05/work_0526_CTVT_CNV/ctvt_c2t_cpg.fa.treefile")
tree <- midpoint(tree, "REF")
tree <- drop.tip(tree, "REF")
tree <- ladderize(tree)
plot(tree)
is_tip <- tree$edge[,2] <= length(tree$tip.label)
ordered_tips<-tree$edge[is_tip,2]
tree_order_labels<-rev(tree$tip.label[ordered_tips])

df_data<-fread("All_chr13_7800000_8500000_CN.csv")
#the ST and ED of CNs just 2500bp away from the st and ed of the gene
n<-colnames(df_data)[6:50]
#df_data[,(n):=lapply(.SD, function(col) pmax(0,pmin(30,col))),.SDcols=n]

setDT(df_data)
st<-7800000
ed<-8500000
st_gene<-8048205
ed_gene<-8311618

df_VAF<-fread("/Users/ql4/Documents/work2022/work05/work_0818_Amplicon/SVs_50kb/chrom13_corrected_vafs.tsv.gz")
df_vaf<-df_VAF[type!="FILTERFAIL" & excluded_variant!=TRUE]
df_vaf_indel<-df_vaf[is_indel==TRUE]
df_vaf_snp<-df_vaf[is_indel==FALSE]

df_vaf_germline<-df_vaf[type=="SNP"]#germline
df_vaf_somatic<-df_vaf[type=="MUTATION"]#somatic mutation

plot_segment_new1<-function(df_data,st,ed){
  seg_lwd<-0.5
  alphaX<-0.3
  st_str<-as.character(st)
  ed_str<-as.character(ed)

  for (sample_i0 in tree_order_labels){
    options(scipen=999)
    samplei_sv<-paste(sample_i0,"chr13_SVs.csv",sep="_")
    print(samplei_sv)
    df_sv<-fread(samplei_sv)
    host_name0<-paste(sample_i0,"H",sep="_")
    xmin<-df_data[START>=st-500000 & END<=ed+500000,min(START)]
    xmax<-df_data[START>=st-500000 & END<=ed+500000,max(END)]
    df_vaf_germline<-df_vaf_germline[POS>=xmin & POS<=xmax]
    df_vaf_germline[POS>=st-500000 & POS<=ed+500000,plot(POS, get(sample_i0),pch=".",col=ifelse(is_indel==TRUE,"red","blue"),ylim=c(0,1),xaxt="s",xlim=c(xmin,xmax),main=sample_i0,ylab="Germline")]
    df_data[, abline(v = min(START), col = "skyblue",lwd=0.1), by = dataset_segment_id]
    rect(st_gene, -15, ed_gene, 100,
         col = rgb(180/255,180/255,180/255,alphaX), border = NA, lwd = 1)#rgb(0.95,0.95,0.95,alpha=0.8)
    df_vaf_somatic<-df_vaf_somatic[POS>=xmin & POS<=xmax]
    df_vaf_somatic[POS>=st-500000 & POS<=ed+500000,plot(POS, get(sample_i0),pch=".",col=ifelse(is_indel==TRUE,"red","blue"),ylim=c(0,1),xaxt="s",xlim=c(xmin,xmax),ylab="Somatic")]
    
    df_data[, abline(v = min(START), col = "skyblue",lwd=0.1), by = dataset_segment_id]
    ###sample_i used in df_cnv;host_name used in df_merge;but merged name with .y used in df_merge data
    rect(st_gene, -15, ed_gene, 100,col = rgb(180/255,180/255,180/255,alphaX), border = NA, lwd = 1)#rgb(0.95,0.95,0.95,alpha=0.8)
    
    if (host_name0 %in% colnames(df_data)){
      tumor_name0<-paste(sample_i0,"T",sep="_")
      ymax<-max(df_data[,get(tumor_name0)])
      ymax<-ceiling(ymax/5)*5
      df_data[START>=st-500000 & END<=ed+500000, plot(START, get(tumor_name0), pch = ".", col = ifelse(excluded_from_segmentation==FALSE,"red","grey"),xlim=c(xmin,xmax),ylim = c(-5, ymax),xlab="",ylab="Tumor CN",xaxt="s")]
    }else{
      tumor_name0<-sample_i0
      ymax<-max(df_data[,get(tumor_name0)])
      ymax<-ceiling(ymax/5)*5
      df_data[START>=st-500000 & END<=ed+500000, plot(START, get(tumor_name0), pch = ".", col = ifelse(excluded_from_segmentation==FALSE,"red","grey"),xlim=c(xmin,xmax), ylim = c(-5, 	ymax),xlab="",ylab="Tumor CN",xaxt="s")]
    }
    df_data[, segments(x0=min(START), y0=round(median(get(tumor_name0))), x1 = max(END), col = ifelse(excluded_from_segmentation==FALSE,"blue","grey"), lwd = seg_lwd), by = list(new_id,excluded_from_segmentation)]
    #df_data[, abline(v = min(START), col = "skyblue"), by = dataset_segment_id]
    #df_data[, .(start = min(START), end = max(END)), by = new_id][, text((start+end)/2, 9, new_id, cex = .5)]
    df_sv[,abline(v=min(START),col="green",lwd=0.1),by=SV_ID]
    #abline(v=c(st_gene,ed_gene),col="red",lwd=0.5)
    
    #rect(st_gene, -15, ed_gene, 100,col = rgb(180/255,180/255,180/255,alphaX), border = NA, lwd = 1)#rgb(0.95,0.95,0.95,alpha=0.8)
    if ( sample_i0== "1532T"){
      df_rectangle[,rect(ED,-15,ST,100,col=c(rgb(200/255,200/255,200/255,alpha=0.4),rgb(140/255,140/255,140/255,alpha=0.5)),border = "NA")]
      
    }
    if (sample_i0=="556T" ){
      abline(v=c(8442942,8439963,8425375,8137004,8120634),col="black",lwd=0.5)
      df_core_sv<-as.data.table(fread("../SVs_CN_Change_plot.xls"))
      ylims <- c(6.5, 9.5)
      lwds <- 0.5
      transp <- 0.6
      
      ### local unique SVs
      fit.func <- function(x){
        y <- fit$coefficients[3]*x^2+c(fit$coefficients[2]*x)+fit$coefficients[1]
        return(y)
      }
      for (i in 1:nrow(df_core_sv)){
        
        ## arcs
        bp <- df_core_sv[i,]
        #bp <- bp[grep('ORIGINAL', colnames(DFT1.SVs.384T1.unique.local))]
        bp.x <- c(as.numeric(bp$BK11),c(as.numeric(bp$BK11)+as.numeric(bp$BK21))/2,as.numeric(bp$BK21))
        bp.y <- c(9, 9.5, 9)
        fit <- glm(bp.y ~ poly(bp.x, 2, raw = T))
        x.fit.out <- seq(f = bp$BK11, t = bp$BK21, length.out = 5000)
        y.fit.out <- fit.func(x.fit.out)
        lines(x = x.fit.out,
              y = y.fit.out,
              col = 'cornflowerblue', 
              pch = 16, 
              lwd = lwds)
        
        ## borders
        lines(x = rep(bp$BK11,2), y = c(6.5,9), col = 'cornflowerblue', lwd = lwds)
        lines(x = rep(bp$BK21,2), y = c(6.5,9), col = 'cornflowerblue', lwd = lwds)
      }
    }
    #df_sv[,.(start = min(START), end = max(END)),by=SV_ID][,text((start+end)/2,9,SV_ID,cex=.2)]
    df_exon<-fread("/Users/ql4/Documents/work2022/work05/work_0818_Amplicon/SVs_50kb/ANGPT1_Exons2.csv")
    df_exon[,text((start+end)/2,-5,rank,cex=.8)]
    #plot(8048205, 10,xlim=c(8048000,8312000),ylim=c(-1,10))
    y11<--1.5
    y12<--4.5
    ymid<-(y11+y12)/2
    for (i in 1:nrow(df_exon)){
      #print(i)
      polygon(x=as.numeric(df_exon[i,.(start,start,end,end)]),
              y=c(y12,y11,y11,y12),
              col='blue',border='blue')
      ## intron zick-zack
      if(i != nrow(df_exon)){
        
        tmp.intron.middle <- mean(c(as.numeric(df_exon[i,end]),
                                    as.numeric(df_exon[c(i+1),start])))
        
        lines(x = c(as.numeric(df_exon[i,end]),
                    tmp.intron.middle),
              y = c(ymid, y12),
              col = 'black')
        
        lines(x = c(tmp.intron.middle, as.numeric(df_exon[c(i+1),start])),
              y = c(y12, ymid),
              col = 'black') }}
    ###plot host
    # Sort out the y-axis
    y_axis_major_ticks <- seq(from=0, to=ymax, by = 5)
    y_axis_minor_ticks <- seq(from=0, to=ymax, by = 1)
    axis(2, at = y_axis_major_ticks, labels = NA, las = 2)
    axis(2, at = y_axis_minor_ticks, labels = NA, tck=-0.01)
    
    if (host_name0 %in% colnames(df_data)){
      ymax<-max(df_data[,get(host_name0)])
      ymax<-ceiling(ymax/5)*5
      df_data[START>=st-500000 & END<=ed+500000, plot(START, get(host_name0), pch = ".", col = ifelse(excluded_from_segmentation==FALSE,"red","grey"), ylim = c(0, 	ymax),xlim=c(xmin,xmax),xlab="",ylab="Host CN")]
      df_data[, segments(x0=min(START), y0=round(median(get(host_name0))), x1 = max(END), col = ifelse(excluded_from_segmentation==FALSE,"blue","grey"), lwd = seg_lwd), by = list(new_id,excluded_from_segmentation)]
      df_data[, abline(v = min(START), col = "skyblue",lwd=0.1), by = dataset_segment_id]
      df_data[, .(start = min(START), end = max(END)), by = new_id][, text((start+end)/2, 5, new_id, cex = .5)]
      rect(st_gene, -15, ed_gene, 100,
           col = rgb(180/255,180/255,180/255,alphaX), border = NA, lwd = 1)#rgb(0.95,0.95,0.95,alpha=0.8)
      # Sort out the y-axis
      y_axis_major_ticks <- seq(from=0, to=ymax, by = 5)
      y_axis_minor_ticks <- seq(from=0, to=ymax, by = 1)
      axis(2, at = y_axis_major_ticks, labels = NA, las = 2)
      axis(2, at = y_axis_minor_ticks, labels = NA, tck=-0.01)
    }else{
      plot(x=10,y=10,pch=".",col="white",xaxt="n",yaxt="n",axes=FALSE)
      text(x=10,y=10,"No Host")
    }
    #, by = dataset_segment_id
  }
}

pdf("All_chr13_ANGPT1_50kb_VAF_larger_Rect_Seg.pdf",width=15,height=8)
par(mfrow = c(4, 1), mar = c(2,4,1,2), oma = c(0,0,2,0))
plot_segment_new1(df_data,st,ed)

dev.off()

rm(list = ls())
