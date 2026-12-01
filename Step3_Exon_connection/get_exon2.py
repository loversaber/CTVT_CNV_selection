import pandas as pd
import gffpandas.gffpandas as gffpd
from sys import argv
import os

def get_gff3():
    annotation = gffpd.read_gff3(gff3_file)

    filtered_df = annotation.filter_feature_of_type(['gene'])
    df_gene=filtered_df.attributes_to_columns()
    df_gene=df_gene[df_gene["Name"]==gene]
    gene_id=df_gene["ID"].values[0]
    df_transcript_id=annotation.filter_feature_of_type(['mRNA']).attributes_to_columns()
    df_transcript_id=df_transcript_id[df_transcript_id["Parent"]==gene_id]
    print(df_transcript_id)
    trans_Name=f'{gene}-{Number}'
    transcript_id=df_transcript_id[df_transcript_id["Name"]==trans_Name]["ID"].values[0]
    print(transcript_id)

    df_gene["seq_id"]=df_gene["seq_id"].astype(str)
    df_gene["Name"]=df_gene["Name"].fillna(df_gene["gene_id"])

    df_exon=annotation.filter_feature_of_type(['exon']).attributes_to_columns()
    df_exon=df_exon.copy()
    print(f'{gene_id}\n{transcript_id}')
    df_exon=df_exon[df_exon["Parent"]==transcript_id]#"transcript:ENSCAFT00000082588"]
    return df_exon

def get_SAF(df_exon):
    df_saf=df_exon[["exon_id","seq_id","start","end","strand"]].rename(columns={"exon_id":"GeneID","seq_id":"Chr","start":"Start","end":"End","strand":"Strand"})
    return df_saf

if __name__=="__main__":
    gene=argv[1]
    Number=argv[2]
    gff3_file="Canis_lupus_familiaris.CanFam3.1.104.chr.gff3"
    df_exon=get_gff3()

    df_exon.to_csv(f"{gene}_Exons2.csv",sep=",",header=True,index=False)
    df_saf=get_SAF(df_exon)
    df_saf.to_csv(f"{gene}_Exons2_saf.csv",sep="\t",header=True,index=False)

