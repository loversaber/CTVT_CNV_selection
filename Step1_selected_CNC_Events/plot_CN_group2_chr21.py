import pandas as pd

def search_region():
    df1=df_group2_chr21_SVs[df_group2_chr21_SVs["CHROM_A"]==21]
    st1=df1["START_A"].min()
    ed1=df1["END_A"].max()
    df2=df_group2_chr21_SVs[df_group2_chr21_SVs["CHROM_B"]==21]
    st2=df2["START_B"].min()
    ed2=df2["END_B"].max()
    df11=df1[["CHROM_A","START_A","END_A"]].rename(columns={"CHROM_A":"CHROM","START_A":"START","END_A":"END"})
    df22=df2[["CHROM_B","START_B","END_B"]].rename(columns={"CHROM_B":"CHROM","START_B":"START","END_B":"END"})
    df_group2_all_chr21_SVs=pd.concat([df11,df22])
    df_group2_all_chr21_SVs=df_group2_all_chr21_SVs.sort_values("START").drop_duplicates().reset_index(drop=True)
    df_group2_all_chr21_SVs["SV_ID"]=df_group2_all_chr21_SVs.index+1
    df_group2_all_chr21_SVs.to_csv("Group2_chr21_SVs.csv",sep=",",header=True,index=False)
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
    df3=df_1532T_SVs[df_1532T_SVs["CHROM_A"]=="21"]
    df31=df3[(df3["START_A"]>=st)&(df3['END_A']<=ed)][["CHROM_A","START_A","END_A"]].rename(columns={"CHROM_A":"CHROM","START_A":"START","END_A":"END"})
    df4=df_1532T_SVs[df_1532T_SVs["CHROM_B"]=="21"]
    df41=df4[(df4["START_B"]>=st)&(df4["END_B"]<=ed)][["CHROM_B","START_B","END_B"]].rename(columns={"CHROM_B":"CHROM","START_B":"START","END_B":"END"})
    dfs=pd.concat([df31,df41])
    dfs=dfs.sort_values("START").drop_duplicates().reset_index(drop=True)
    dfs["SV_ID"]=dfs.index+1
    dfs.to_csv("1532T_Group2_SVs.csv",sep=",",header=True,index=False)#only in 1532T
    
    cols=list(df_CN.columns)[:5]
    df_CN_plot=df_CN[(df_CN["START"]>=st)&(df_CN["END"]<=ed)][cols+["1532T_T","1532T_H",'new_id']]
    df_CN_plot.to_csv("1532T_Group2_CN.csv",sep=",",header=True,index=False)

if __name__=="__main__":
    df_group2_chr21_SVs=pd.read_csv("~/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/manta_results/Groups300/Group2_SVs.csv",sep=",",header=0)
    df_1532T_SVs=pd.read_csv("/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/manta_results/1532T.bedpe",sep="\t",header=0,dtype={"#CHROM_A":str,"CHROM_B":str}).rename(columns={"#CHROM_A":"CHROM_A"})

    df_CN0=pd.read_csv("/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/All_CN_plot_matrix.csv",sep=",",header=0,dtype={"CHROM":str})
    df_CN=df_CN0[df_CN0["CHROM"]=="21"]
    search_region()
