import pandas as pd
import os
from sys import argv

def get_sample_SVs(tumor_sample,chri,st,ed):#get sample SVs
    print(f"#run:{tumor_sample} {chr_range}")
    df_1532T_SVs=pd.read_csv(f"{bedpe_dir}/{tumor_sample}.bedpe",sep="\t",header=0,dtype={"#CHROM_A":str,"CHROM_B":str}).rename(columns={"#CHROM_A":"CHROM_A"})
    print(tumor_sample)
    df3=df_1532T_SVs[df_1532T_SVs["CHROM_A"]==chri]
    df31=df3[(df3["START_A"]>=st)&(df3['END_A']<=ed)][["CHROM_A","START_A","END_A","CHROM_B","START_B","END_B"]].rename(columns={"CHROM_A":"CHROM","START_A":"START","END_A":"END","CHROM_B":"CHROM_2","START_B":"START_2","END_B":"END_2"})
    df4=df_1532T_SVs[df_1532T_SVs["CHROM_B"]==chri]
    df41=df4[(df4["START_B"]>=st)&(df4["END_B"]<=ed)][["CHROM_B","START_B","END_B","CHROM_A","START_A","END_A"]].rename(columns={"CHROM_B":"CHROM","START_B":"START","END_B":"END","CHROM_A":"CHROM_2","START_A":"START_2","END_A":"END_2"})
    dfs=pd.concat([df31,df41])
    dfs=dfs.sort_values("START").drop_duplicates().reset_index(drop=True)
    dfs["SV_ID"]=dfs.index+1
    print(len(dfs))
    #df_tmp=dfs[dfs["CHROM_2"]==chr2]
    #print(df_tmp)
    #df_tmp.to_csv("df_tmp_v2.csv",sep=",",header=True,index=False)
    dfs.to_csv(f"{tumor_sample}_chr{chri}_{st}_{ed}_targeted_SVs.csv",sep=",",header=True,index=False)


if __name__=="__main__":
    bedpe_dir="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/manta_results"
    chr_range=argv[1]#13:47108504-47190029
    chr_range1=chr_range.split(":")
    chri=chr_range1[0]
    st=int(chr_range1[1].split("-")[0])
    ed=int(chr_range1[1].split("-")[1])
    tumor_sample=argv[2]#1532T
    #chr2=argv[3]
    get_sample_SVs(tumor_sample,chri,st,ed)
