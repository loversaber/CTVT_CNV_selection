import pandas as pd

df=pd.read_csv("rnaseq_genotypes_global.csv.gz",header=0,sep=",",dtype={"Chrom":str})
df_kit=df[df["Symbol"]=="KIT"]
print(df_kit["Specificity"].value_counts())
df_kit.to_csv("KIT_SNPs.csv",sep=",",header=True,index=False)

st=47108504
ed=47190029
df1=df[(df["Chrom"]=='13')&(df["Position"]>=st)&(df["Position"]<=ed)]
df1=df1.sort_values("Position")
l_exon=[]
df_exon=pd.read_csv("KIT_Exons2.csv",sep=",",header=0)

for index,row in df1.iterrows():
    pos=row["Position"]
    q=df_exon[(df_exon["start"]<=pos)&(df_exon["end"]>=pos)]
    if q.empty:
        exon="Null"
    else:
        exon=q["rank"].values[0]
    l_exon.append(exon)
df1["In_exon"]=l_exon
df1.to_csv("KIT_SNPs2.csv",sep=",",header=True,index=False)
