import pandas as pd
import locale
import re 

locale.setlocale(locale.LC_ALL, 'en_US.UTF-8')

def get_exon_phase(fil):
    df_angpt1_trans=pd.read_csv(fil,sep=",",header=0)
    df_angpt1_exon=df_angpt1_trans[(df_angpt1_trans["No."]!=" ")&(df_angpt1_trans["No."]==df_angpt1_trans["No."])]
    df_tmp=df_angpt1_exon.copy()#iloc[:,:7]
    df_tmp=df_tmp.copy()
    df_tmp["Start"]=df_tmp["Start"].map(locale.atoi)
    df_tmp["End"]=df_tmp["End"].map(locale.atoi)
    df_tmp["Sequence"]=df_tmp["Sequence"].apply(lambda x:re.split(r"\s+",x)[-2])
    df_tmp["Length"]=df_tmp["Length"].astype(int)
    df_tmp["Len"]=df_tmp["Sequence"].map(len)
    name=fil.split(".csv")[0]
    df_tmp.to_csv(f"{name}_phase.txt",sep=",",index=False,header=True)
    return df_tmp


df1=get_exon_phase("angpt1_202.csv")
df2=get_exon_phase("kit_201.csv")
