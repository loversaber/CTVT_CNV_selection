#usage#
#(base) ql4@farm5-head2:~/lustre_ql4/work/ctvt_mito/cnv_plot/new_data$ python3 get_copy_number_plot_T_H_matrix.py chr35_host_cn.csv chr35_cns_raw.csv chr35

import pandas as pd
from sys import argv

def merge_dfs():
    df=pd.merge(df_tumor,df_host,on=["CHROM","START","END"],suffixes=("_T","_H"))
    df=df.copy()
    df["new_id"]=""
    df["mark"]=df["dataset_segment_id"].astype(str)+"_"+df["excluded_from_segmentation"].astype(str)
    c=df["mark"]
    df_index_position=c.loc[c.shift(-1)!=c].to_frame()
    mark_counts=df_index_position["mark"].value_counts()
    mark_counts_2=mark_counts[mark_counts>=2].to_frame().reset_index()
    mark_counts_2["dataset_segment_id"]=mark_counts_2["index"].str.split("_",expand=True)[0].astype(int)
    modified_segs=mark_counts_2["dataset_segment_id"].to_list()
    aa=df_index_position["mark"].str.split("_",expand=True)
    df_index_position["dataset_segment_id"]=aa[0].astype(int)
    df_index_position=df_index_position.reset_index()
    for index,row in mark_counts_2.iterrows():
        mark=row["index"]#95_False
        segment=mark.split("_")
    st=0
    for index,row in df.iterrows():
        seg_id=row["dataset_segment_id"]
        if seg_id not in modified_segs:
            last_index=df_index_position[df_index_position["dataset_segment_id"]==seg_id]["index"].values[-1]
            df.loc[st:last_index,"new_id"]=seg_id
            st=last_index+1
        else:
            df_tmp=df_index_position[df_index_position["dataset_segment_id"]==seg_id]
            n=1
            for index,row in df_tmp.iterrows():
                last_index=row["index"]
                df.loc[st:last_index,"new_id"]=str(seg_id)+"."+str(n)
                n+=1
                st=last_index+1
    df.drop("mark",axis=1,inplace=True)
    df.to_csv(argv[3]+"_CN_plot_matrix.csv",sep=",",index=False,header=True)





if __name__=="__main__":
    df_host=pd.read_csv(argv[1],sep=",",header=0)
    df_tumor=pd.read_csv(argv[2],sep=",",header=0)
    merge_dfs()
