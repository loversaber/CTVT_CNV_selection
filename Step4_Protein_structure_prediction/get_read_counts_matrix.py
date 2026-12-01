import os
import pandas as pd
from functools import reduce

def pro_featureCounts_result(FC_fil,new_name):
    df=pd.read_csv(FC_fil,skiprows=1,header=0,sep="\t")
    bam_file_name=df.columns[-1]
    #new_name=bam_file_name.split("/")[-1].split(".dupmarked.bam")[0]
    df=df.rename(columns={bam_file_name:new_name})
    return df


def run_featureCounts(bam_file,name):
    FC_file=f"{name}_FC.txt"
    cmd=f"featureCounts -F SAF -T 6 -a regions_saf2.csv -o {FC_file} {bam_file}"
    os.system(cmd)
    df=pro_featureCounts_result(FC_file,name)
    return df


if __name__=="__main__":
    bam_files_dir="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/annotate_genes/rnaseq_bams/"
    bam_files=[i for i in os.listdir(bam_files_dir) if i.endswith(".bam")]
    print(bam_files)
    l_dfs=[]
    for i in bam_files:
        name=i.split(".dupmarked.bam")[0]
        bam_fil=f"{bam_files_dir}{i}"
        df_i=run_featureCounts(bam_fil,name)
        l_dfs.append(df_i)
    cols=list(df_i.columns[:-1])
    dfs=reduce(lambda left,right:pd.merge(left,right,on=cols),l_dfs)
    dfs.to_csv("RNA_regions_read_counts.csv",sep=",",index=False,header=True)



