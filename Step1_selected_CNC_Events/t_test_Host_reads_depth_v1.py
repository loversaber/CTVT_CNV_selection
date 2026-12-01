import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

def get_sample_pvalue(sample_i,df_host_RD_in,df_host_RD_out):
    s,p=ttest_ind(df_host_RD_in[sample_i],df_host_RD_out[sample_i],equal_var=False)
    return p

def cal_pvalue_of_X(df_focused_X):
    l_sybs2=[]
    df_focused_X_pvalues=df_focused_X.copy()
    df_focused_X_pvalues.loc[:,females]=0
    for index,row in df_focused_X.iterrows():
        df_pvalues=pd.DataFrame(columns=["sample","pvalue"])
        chrom=row["CHROM"]
        seg=row["dataset_segment_id"]
        print(f"Seg:{seg}")
        st=row["START"]
        ed=row["END"]
        df_host_RD_in=df_reads_depth[(df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>=st)&(df_reads_depth["END"]<=ed)]
        df_host_RD_out=df_reads_depth[~((df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>=st)&(df_reads_depth["END"]<=ed))]
        for sample_F in females:
            print(sample_F)
            p_F=get_sample_pvalue(sample_F,df_host_RD_in,df_host_RD_out)
            #df_focused_X_pvalues.loc[index,sample_F]=p_F
            df_pvalues.loc[len(df_pvalues)]=pd.Series([sample_F,p_F],index=df_pvalues.columns)
        df_pvalues["adj_pvl"]=multipletests(df_pvalues["pvalue"],method="fdr_bh")[1]
        df_pvalues["pval2"]=df_pvalues["adj_pvl"].astype(str)+"|"+df_pvalues["pvalue"].astype(str)
        for sample_i in females:
            df_focused_X_pvalues.loc[(df_focused_X_pvalues["CHROM"]==chrom)&(df_focused_X_pvalues["dataset_segment_id"]==seg),sample_i]=df_pvalues.loc[df_pvalues["sample"]==sample_i,"pval2"].values[0]
        n_significance=len(df_pvalues[df_pvalues["adj_pvl"]<=0.1])
        n2=len(df_pvalues)-n_significance
        syb=f"{n_significance}|{n2}"
        l_sybs2.append(syb)
    df_focused_X=df_focused_X.copy()
    df_focused_X["t_test"]=l_sybs2
    return df_focused_X,df_focused_X_pvalues

def cal_pvalue_of_noX(df_focused_noX):
    l_sybs=[]
    df_focused_noX_pvalues=df_focused_noX.copy()
    df_focused_noX_pvalues.loc[:,hosts]=0
    for index,row in df_focused_noX.iterrows():
        df_pvalues=pd.DataFrame(columns=["sample","pvalue"])
        chrom=row["CHROM"]
        seg=row["dataset_segment_id"]
        st=row["START"]
        ed=row["END"]
        df_host_RD_in=df_reads_depth[(df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>=st)&(df_reads_depth["END"]<=ed)]
        df_host_RD_out=df_reads_depth[~((df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>=st)&(df_reads_depth["END"]<=ed))]
        df_host_RD_out_noX=df_host_RD_out[df_host_RD_out["CHROM"]!="X"]
        for sample_M in males:
            p_M=get_sample_pvalue(sample_M,df_host_RD_in,df_host_RD_out_noX)
            df_pvalues.loc[len(df_pvalues)]=pd.Series([sample_M,p_M],index=df_pvalues.columns)
            #df_focused_noX_pvalues.loc[index,sample_M]=p_M
        for sample_F in females:
            p_F=get_sample_pvalue(sample_F,df_host_RD_in,df_host_RD_out)
            df_pvalues.loc[len(df_pvalues)]=pd.Series([sample_F,p_F],index=df_pvalues.columns)
            #df_focused_noX_pvalues.loc[index,sample_F]=p_F
        df_pvalues["adj_pvl"]=multipletests(df_pvalues["pvalue"],method="fdr_bh")[1]
        df_pvalues["pval2"]=df_pvalues["adj_pvl"].astype(str)+"|"+df_pvalues["pvalue"].astype(str)
        for sample_i in hosts:
            df_focused_noX_pvalues.loc[(df_focused_noX_pvalues["CHROM"]==chrom)&(df_focused_noX_pvalues["dataset_segment_id"]==seg),sample_i]=df_pvalues.loc[df_pvalues["sample"]==sample_i,"pval2"].values[0]
        n_significance=len(df_pvalues[df_pvalues["adj_pvl"]<=0.1])
        n2=len(df_pvalues)-n_significance
        syb=f"{n_significance}|{n2}"
        l_sybs.append(syb)
    df_focused_noX=df_focused_noX.copy()
    df_focused_noX["t_test"]=l_sybs
    return df_focused_noX,df_focused_noX_pvalues


if __name__=="__main__":
    df_all_Gain_Loss=pd.read_csv("All_Gain_Loss_counts.csv",sep=",",header=0)
    df_focused=df_all_Gain_Loss[(df_all_Gain_Loss["GAIN"]>=5)|(df_all_Gain_Loss["LOSS"]>=5)]
    df_focused_noX=df_focused[df_focused["CHROM"]!="X"]
    df_focused_X=df_focused[df_focused["CHROM"]=="X"]
    df_reads_depth=pd.read_csv("readcounts.csv.gz",dtype={"CHROM":str})

    df_sex=pd.read_csv("host_sex.txt",sep="\t",header=0)
    df_sex=df_sex.copy()
    df_sex=df_sex[df_sex["host"]==df_sex["host"]]
    df_sex=df_sex[["host","hostSex"]].drop_duplicates().reset_index(drop=True)
    df_sex_male=df_sex[df_sex["hostSex"]=="M"]
    df_sex_female=df_sex[df_sex["hostSex"]=="F"]

    #check host in df_reads_depth.columns
    hosts=df_sex["host"].to_list()
    males=df_sex_male["host"].to_list()#13
    females=df_sex_female["host"].to_list()#28
    print("nHost:",len(df_sex))
    df_reads_depth_columns=list(df_reads_depth.columns)
    kk=[i for i in hosts if i not in df_reads_depth_columns]
    print("nHost not in df_read_depth:",len(kk))
    df_ttest_syb_X,df_ttest_pvalues_X=cal_pvalue_of_X(df_focused_X)
    df_ttest_syb_noX,df_ttest_pvalues_noX=cal_pvalue_of_noX(df_focused_noX)
    df_sybs=pd.concat([df_ttest_syb_noX,df_ttest_syb_X])
    df_sybs.to_csv("ttest_nsamples3.csv",sep=",",header=True,index=False)
    df_ttest_pvalues_noX.to_csv("noX_pvalues3.csv",sep=",",header=True,index=False)
    df_ttest_pvalues_X.to_csv("X_pvalues3.csv",sep=",",header=True,index=False)
