import pandas as pd
import os

def get_sample_SVs(tumor_sample,GroupN,chri,st,ed):#get sample SVs
    df_1532T_SVs=pd.read_csv(f"{bedpe_dir}/{tumor_sample}.bedpe",sep="\t",header=0,dtype={"#CHROM_A":str,"CHROM_B":str}).rename(columns={"#CHROM_A":"CHROM_A"})
    print(tumor_sample)
    df3=df_1532T_SVs[df_1532T_SVs["CHROM_A"]==chri]
    df31=df3[(df3["START_A"]>=st)&(df3['END_A']<=ed)][["CHROM_A","START_A","END_A"]].rename(columns={"CHROM_A":"CHROM","START_A":"START","END_A":"END"})
    df4=df_1532T_SVs[df_1532T_SVs["CHROM_B"]==chri]
    df41=df4[(df4["START_B"]>=st)&(df4["END_B"]<=ed)][["CHROM_B","START_B","END_B"]].rename(columns={"CHROM_B":"CHROM","START_B":"START","END_B":"END"})
    dfs=pd.concat([df31,df41])
    dfs=dfs.sort_values("START").drop_duplicates().reset_index(drop=True)
    dfs["SV_ID"]=dfs.index+1
    dfs.to_csv(f"{tumor_sample}_{GroupN}_{chri}_SVs.csv",sep=",",header=True,index=False)
    
def get_ChrN(chri,check_groupN_file):#chri should be str
    #check the event in chr18 the location
    df_chri=df_events[df_events["CHROM"]==chri]
    max_gain=df_chri["GAIN"].max()
    max_loss=df_chri["LOSS"].max()
    df1=df_chri[df_chri["GAIN"]==max_gain]
    df2=df_chri[df_chri["LOSS"]==max_loss]
    print("#Max Gain and Loss:")
    print(df1[["CHROM","dataset_segment_id","START","END"]])
    print(df2[["CHROM","dataset_segment_id","START","END"]])
    #get SV chr18 region in Group file 
    GroupN=check_groupN_file.split("_")[0]
    df_groupN=pd.read_csv(Group389_dir+"/"+check_groupN_file,sep=",",header=0,dtype={"CHROM_A":str,"CHROM_B":str})
    df_group2_chr21_SVs=df_groupN.copy()
    df1=df_group2_chr21_SVs[(df_group2_chr21_SVs["CHROM_A"]==chri)&(df_group2_chr21_SVs["CHROM_B"]!=chri)]
    st1=df1["START_A"].min()
    ed1=df1["END_A"].max()
    df2=df_group2_chr21_SVs[(df_group2_chr21_SVs["CHROM_A"]!=chri)&(df_group2_chr21_SVs["CHROM_B"]==chri)]
    st2=df2["START_B"].min()
    ed2=df2["END_B"].max()
    df11=df1[["CHROM_A","START_A","END_A"]].rename(columns={"CHROM_A":"CHROM","START_A":"START","END_A":"END"})
    df22=df2[["CHROM_B","START_B","END_B"]].rename(columns={"CHROM_B":"CHROM","START_B":"START","END_B":"END"})
    df_group2_all_chr21_SVs=pd.concat([df11,df22])
    df_group2_all_chr21_SVs=df_group2_all_chr21_SVs.sort_values("START").drop_duplicates().reset_index(drop=True)
    df_group2_all_chr21_SVs["SV_ID"]=df_group2_all_chr21_SVs.index+1
    df_group2_all_chr21_SVs.to_csv(f"{GroupN}_{chri}_SVs.csv",sep=",",header=True,index=False)
    if st1<st2:
        st=st1
    else:
        st=st2
    if ed1>ed2:
        ed=ed1
    else:
        ed=ed2
    print(f'start:{st} end:{ed}')
    st=st-500000
    ed=ed+500000
    print(f'start:{st} end:{ed}')
    #Matrix for plot CN for all 45 samples
    df_CN_plot=df_CN0[(df_CN0["CHROM"]==chri)&(df_CN0["START"]>=st)&(df_CN0["END"]<=ed)]
    df_CN_plot.to_csv(f"All_{GroupN}_{chri}_CN.csv",sep=",",header=True,index=False)
    for n,tumor_sample in enumerate(samples_list):
        print(f"sample {n}:")
        get_sample_SVs(tumor_sample,GroupN,chri,st,ed)
    

if __name__=="__main__":
    df_events=pd.read_csv("../adjacent_test_nsamples.csv",sep=",",header=0,dtype={"CHROM":str})
    df_events=df_events.copy()
    df_events[["n1","n2"]]=df_events["test"].str.split("|",expand=True)
    df_events=df_events[~(df_events["n1"]!="0")]
    df_events["START_A"]=df_events["START"]-2500
    df_events["END_A"]=df_events["START"]+2500
    df_events["START_B"]=df_events["END"]-2500
    df_events["END_B"]=df_events["END"]+2500

    Group389_dir="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/manta_results/Groups300"
    Groups_SVs=[i for i in os.listdir(Group389_dir) if i.endswith("_SVs.csv")]

    bedpe_dir="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/manta_results"
    bedpe_files=[i for i in os.listdir(bedpe_dir) if i.endswith(".bedpe")]
    samples_list=[i.split(".")[0] for i in bedpe_files]
    print(f"{len(samples_list)} samples")

    df_CN0=pd.read_csv("/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/All_CN_plot_matrix.csv",sep=",",header=0,dtype={"CHROM":str})
    '''
    chri="18"
    check_groupN_file='Group15_SVs.csv'
    get_ChrN(chri,check_groupN_file)

    chri="24"
    check_groupN_file='Group144_SVs.csv'
    get_ChrN(chri,check_groupN_file)
    '''
    chri="5"
    check_groupN_file='Group118_SVs.csv'
    get_ChrN(chri,check_groupN_file)
