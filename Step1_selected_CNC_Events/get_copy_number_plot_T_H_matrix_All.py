#usage#
#(base) ql4@farm5-head2:~/lustre_ql4/work/ctvt_mito/cnv_plot/new_data$ python3 get_copy_number_plot_T_H_matrix.py chr35_host_cn.csv chr35_cns_raw.csv chr35

import pandas as pd
from sys import argv

def merge_dfs():
    df=pd.merge(df_tumor,df_host,on=["CHROM","START","END"],suffixes=("_T","_H"))
    df=df.copy()
    df["new_id"]=""
    df["mark"]=df["CHROM"]+"_"+df["dataset_segment_id"].astype(str)+"_"+df["excluded_from_segmentation"].astype(str)
    df["dataset_segment_id_syb"]=df["CHROM"]+"_"+df["dataset_segment_id"].astype(str)
    c=df["mark"]
    df_index_position=c.loc[c.shift(-1)!=c].to_frame()#find the index of the end of new mark; count the same seg with T F T
    mark_counts=df_index_position["mark"].value_counts()
    mark_counts_2=mark_counts[mark_counts>=2].to_frame().reset_index()
    index_list=mark_counts_2["index"].str.split("_",expand=True)
    mark_counts_2["dataset_segment_id"]=mark_counts_2["index"].str.split("_",expand=True)[1].astype(int)
    mark_counts_2["dataset_segment_id_syb"]=index_list[0]+"_"+index_list[1]

    modified_segs=mark_counts_2["dataset_segment_id_syb"].to_list()#mark is count#27_3
    aa=df_index_position["mark"].str.split("_",expand=True)
    df_index_position["dataset_segment_id_syb"]=aa[0]+"_"+aa[1]
    df_index_position=df_index_position.reset_index()
    for index,row in mark_counts_2.iterrows():
        mark=row["index"]#27_3_False
        segment=mark.split("_")
    st=0
    df=df.copy()
    for index,row in df_index_position.iterrows():
        seg_id=row["dataset_segment_id_syb"]#1_1
        if seg_id not in modified_segs:
            last_index=df_index_position[df_index_position["dataset_segment_id_syb"]==seg_id]["index"].values[-1]
            df.loc[st:last_index,"new_id"]=seg_id.split("_")[1]
            st=last_index+1
        else:
            df_tmp=df_index_position[df_index_position["dataset_segment_id_syb"]==seg_id]
            n=1
            for index,row in df_tmp.iterrows():
                last_index=row["index"]
                df.loc[st:last_index,"new_id"]=seg_id.split("_")[1]+"."+str(n)
                n+=1
                st=last_index+1
    df.drop(["mark","dataset_segment_id_syb"],axis=1,inplace=True)
    df.to_csv("All_CN_plot_matrix.csv",sep=",",index=False,header=True)



if __name__=="__main__":
    df_host=pd.read_csv("copynumber_hostcn_2022-07-05.csv",sep=",",header=0,dtype={"CHROM":str})
    #df_tumor=pd.read_csv(argv[2],sep=",",header=0)
    df_tumor=pd.read_csv("copynumber_rawdata_2022-07-01.csv.gz",header=0,sep=",",dtype={"CHROM":str})
    merge_dfs()
