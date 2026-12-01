import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

def get_sample_pvalue(sample_i,df_host_RD_in,df_host_RD_out):
    s,p=ttest_ind(df_host_RD_in[sample_i],df_host_RD_out[sample_i],equal_var=False)
    median1=df_host_RD_in[sample_i].median()
    median2=df_host_RD_out[sample_i].median()
    divided_result=median1/median2
    if divided_result>1.5 or divided_result<0.5:
        syb=1#"signif"
    else:
        syb=0#"insignif"
    mark_i=f'{syb}|{median1:.4f}|{median2:.4f}'
    return syb,mark_i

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
        print(f"{chrom}\t{seg}")
        df_host_RD_in=df_reads_depth[(df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>=st)&(df_reads_depth["END"]<=ed)]
        length_i=(ed-st)/2
        left_st=st-length_i
        right_ed=ed+length_i
        df_adjacent_left=df_reads_depth[(df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>=left_st)&(df_reads_depth["END"]<st)]
        df_adjacent_right=df_reads_depth[~((df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>ed)&(df_reads_depth["END"]<=right_ed))]
        df_host_RD_out=pd.concat([df_adjacent_left,df_adjacent_right])
        l_signif=[]
        for sample_F in females:
            print(sample_F)
            syb,mark_i=get_sample_pvalue(sample_F,df_host_RD_in,df_host_RD_out)
            df_focused_X_pvalues.loc[(df_focused_X_pvalues["CHROM"]==chrom)&(df_focused_X_pvalues["dataset_segment_id"]==seg),sample_F]=mark_i
            if syb==1:
                l_signif.append(sample_F)
        n_significance=len(l_signif)
        n2=len(females)-n_significance
        syb=f"{n_significance}|{n2}"
        l_sybs2.append(syb)
    df_focused_X=df_focused_X.copy()
    df_focused_X["test"]=l_sybs2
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
        print(f"{chrom}\t{seg}")
        df_host_RD_in=df_reads_depth[(df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>=st)&(df_reads_depth["END"]<=ed)]
        length_i=(ed-st)/2
        left_st=st-length_i
        right_ed=ed+length_i
        df_adjacent_left=df_reads_depth[(df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>=left_st)&(df_reads_depth["END"]<st)]
        df_adjacent_right=df_reads_depth[(df_reads_depth["CHROM"]==chrom)&(df_reads_depth["START"]>ed)&(df_reads_depth["END"]<=right_ed)]
        df_host_RD_out=pd.concat([df_adjacent_left,df_adjacent_right])
        l_signif2=[]
        for sample_i in hosts:
            syb,mark_i=get_sample_pvalue(sample_i,df_host_RD_in,df_host_RD_out)
            df_focused_noX_pvalues.loc[(df_focused_noX_pvalues["CHROM"]==chrom)&(df_focused_noX_pvalues["dataset_segment_id"]==seg),sample_i]=mark_i
            if syb==1:
                l_signif2.append(sample_i)
        n_significance=len(l_signif2)
        n2=len(hosts)-n_significance
        syb=f"{n_significance}|{n2}"
        l_sybs.append(syb)
    df_focused_noX=df_focused_noX.copy()
    df_focused_noX["test"]=l_sybs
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
    c=df_sybs["test"].str.split("|",expand=True)
    df_sybs["Signif"]=c[0].astype(int)
    df_sybs["Insignif"]=c[1].astype(int)
    df_sybs.to_csv("adjacent_test_nsamples.csv",sep=",",header=True,index=False)
    df_ttest_pvalues_noX.to_csv("noX_mark.csv",sep=",",header=True,index=False)
    df_ttest_pvalues_X.to_csv("X_mark.csv",sep=",",header=True,index=False)
