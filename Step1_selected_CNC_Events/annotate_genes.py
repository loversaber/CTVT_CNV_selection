import pandas as pd
import gffpandas.gffpandas as gffpd
from sys import argv
import os

def get_gff3(df_rank25):
    annotation = gffpd.read_gff3(gff3_file)
    filtered_df = annotation.filter_feature_of_type(['gene'])
    df_gene=filtered_df.attributes_to_columns()
    df_gene=df_gene.copy()
    df_gene["seq_id"]=df_gene["seq_id"].astype(str)
    df_gene=df_gene[df_gene["seq_id"].isin(chrom_list)]
    df_gene["Name"]=df_gene["Name"].fillna(df_gene["gene_id"])
    def pro_row(row,df_gene):
        chrom=row["CHROM"]
        st=row["START"]
        ed=row["END"]
        df_gene_i=df_gene[df_gene["seq_id"]==chrom]
        df_gene_need=df_gene_i[~((df_gene_i["start"]>ed)|(df_gene_i["end"]<st))]
        df_gene_need1=df_gene_need[(df_gene_need["start"]>=st)&(df_gene_need["end"]<=ed)]
        df_gene_need2=df_gene_need[~((df_gene_need["start"]>=st)&(df_gene_need["end"]<=ed))]
        genes1=",".join(df_gene_need1["Name"].to_list())
        genes2=",".join(df_gene_need2["Name"].to_list())
        if genes1=="":
            print("No inside genes:",chrom,st,ed)
        if genes2=="":
            print("No adjacent genes:",chrom,st,ed)
        return genes1,genes2
    df_rank25=df_rank25.copy()
    df_rank25["genes1"],df_rank25["genes2"]=zip(*df_rank25.apply(lambda row:pro_row(row,df_gene),axis=1))
    return df_rank25


if __name__=="__main__":
    df_events=pd.read_csv("/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/adjacent_test_nsamples.csv",sep=",",header=0,dtype={"CHROM":str})
    df_events=df_events.copy()
    df_events[["n1","n2"]]=df_events["test"].str.split("|",expand=True)
    df_events=df_events[~(df_events["n1"]!="0")]
    print("#nEvents:",len(df_events))
    cat=list(map(str,list(range(1,35))+list(range(36,39))))+['X']
    df_events["CHROM"]=pd.Categorical(df_events["CHROM"],categories=cat)
    df_events=df_events.sort_values(["CHROM","dataset_segment_id"])
    chrom_list=df_events["CHROM"].to_list()

    gff3_file="Canis_lupus_familiaris.CanFam3.1.104.chr.gff3"
    df_rank25_new=get_gff3(df_events)

    df_rank25_new.to_csv("Events.genes.csv",sep=",",header=True,index=False)

