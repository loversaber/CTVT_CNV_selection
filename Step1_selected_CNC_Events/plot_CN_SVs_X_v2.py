import pandas as pd
import os
from sys import argv

def get_sample_SVs(tumor_sample,chri,st,ed):#get sample SVs
    df_1532T_SVs=pd.read_csv(f"{bedpe_dir}/{tumor_sample}.bedpe",sep="\t",header=0,dtype={"#CHROM_A":str,"CHROM_B":str}).rename(columns={"#CHROM_A":"CHROM_A"})
    print(tumor_sample)
    df3=df_1532T_SVs[df_1532T_SVs["CHROM_A"]==chri]
    df31=df3[(df3["START_A"]>=st)&(df3['END_A']<=ed)][["CHROM_A","START_A","END_A","CHROM_B","START_B","END_B"]].rename(columns={"CHROM_A":"CHROM","START_A":"START","END_A":"END","CHROM_B":"CHROM2","START_B":"START2","END_B":"END2"})
    df4=df_1532T_SVs[df_1532T_SVs["CHROM_B"]==chri]
    df41=df4[(df4["START_B"]>=st)&(df4["END_B"]<=ed)][["CHROM_B","START_B","END_B","CHROM_A","START_A","END_A"]].rename(columns={"CHROM_B":"CHROM","START_B":"START","END_B":"END","CHROM_A":"CHROM2","START_A":"START2","END_A":"END2"})
    dfs=pd.concat([df31,df41])
    dfs=dfs.sort_values("START").drop_duplicates().reset_index(drop=True)
    dfs["SV_ID"]=dfs.index+1
    print(len(dfs))
    dfs.to_csv(f"{tumor_sample}_chr{chri}_SVs.csv",sep=",",header=True,index=False)
    

if __name__=="__main__":
    bedpe_dir="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/manta_results"
    bedpe_files=[i for i in os.listdir(bedpe_dir) if i.endswith(".bedpe")]
    samples_list=[i.split(".")[0] for i in bedpe_files]
    print(f"{len(samples_list)} samples")

    '''
    #Angpt1
    chri='13'
    ST=8048205
    ED=8311618
    #
    #TNFAIP8
    chri='11'
    ST=8660557 
    ED=8684374
    #
    #RGS13
    chri='38'
    ST=6291182
    ED=6315198
    #
    #FGFR1
    chri='16'
    ST=27031588
    ED=27078261
    #
    #CTNND2
    chri='34'
    ST=2521724
    ED=3437292
    #
    #TKTL1
    chri='X'
    ST=122007282
    ED=122034255
    #
    #LIF
    chri='26'
    ST=23403364
    ED=23406851
    '''
    #
    chri=str(argv[1])
    ST=int(argv[2])
    ED=int(argv[3])
    '''
    #CD47
    chri='33'
    ST=13319266	
    ED=13363580
    '''
    st=ST-50000
    ed=ED+50000#2500
    for n,tumor_sample in enumerate(samples_list):
        print(f"sample {n}:")
        get_sample_SVs(tumor_sample,chri,st,ed)

    df_CN0=pd.read_csv("/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/All_CN_plot_matrix.csv",sep=",",header=0,dtype={"CHROM":str})
    df_CN_plot=df_CN0[(df_CN0["CHROM"]==chri)&(df_CN0["START"]>=st)&(df_CN0["END"]<=ed)]
    df_CN_plot.to_csv(f"All_chr{chri}_{ST}_{ED}_CN.csv",sep=",",header=True,index=False)
