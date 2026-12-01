import pandas as pd

def overlaps(st1,ed1,st2,ed2):
    l_starts=[st1,st2]
    l_ends=[ed1,ed2]
    return(max(l_starts)<min(l_ends))

def compare_p():
    cols=list(df_manta.columns)
    chrs=df_events["CHROM"].unique()
    l_df=[]
    for chr_i in chrs:
        print(f'#CHROM:{chr_i}')
        df_chri_events=df_events[df_events["CHROM"]==chr_i]
        df_chri_brk_A=df_manta[(df_manta["CHROM_A"]==chr_i)&(df_manta["CHROM_B"]!=chr_i)]
        df_chri_brk_B=df_manta[(df_manta["CHROM_A"]!=chr_i)&(df_manta["CHROM_B"]==chr_i)]
        df_chri_brk_AB=df_manta[(df_manta["CHROM_A"]==chr_i)&(df_manta["CHROM_B"]==chr_i)]
        l_SVs_IDs=[]
        for index,row in df_chri_events.iterrows():
            ST_A=row["START_A"]
            ED_A=row["END_A"]
            ST_B=row["START_B"]
            ED_B=row["END_B"]
            df_chri_brk_A_tmp=df_chri_brk_A.copy()
            if not df_chri_brk_A_tmp.empty:
                df_chri_brk_A_tmp["A_overlap"]=df_chri_brk_A_tmp.apply(lambda row:overlaps(ST_A,ED_A,row["START_A"],row["END_A"]),axis=1)
                df1=df_chri_brk_A_tmp[df_chri_brk_A_tmp["A_overlap"]==True][cols]
                df_chri_brk_A_tmp["B_overlap"]=df_chri_brk_A_tmp.apply(lambda row:overlaps(ST_B,ED_B,row["START_A"],row["END_A"]),axis=1)
                df2=df_chri_brk_A_tmp[df_chri_brk_A_tmp["B_overlap"]==True][cols]
            df_chri_brk_B_tmp=df_chri_brk_B.copy()
            if not df_chri_brk_B_tmp.empty:
                df_chri_brk_B_tmp["A_overlap"]=df_chri_brk_B_tmp.apply(lambda row:overlaps(ST_A,ED_A,row["START_B"],row["END_B"]),axis=1)
                df3=df_chri_brk_B_tmp[df_chri_brk_B_tmp["A_overlap"]==True][cols]
                df_chri_brk_B_tmp["B_overlap"]=df_chri_brk_B_tmp.apply(lambda row:overlaps(ST_B,ED_B,row["START_B"],row["END_B"]),axis=1)
                df4=df_chri_brk_B_tmp[df_chri_brk_B_tmp["B_overlap"]==True][cols]
            df_chri_brk_AB_tmp=df_chri_brk_AB.copy()
            if not df_chri_brk_AB_tmp.empty:
                df_chri_brk_AB_tmp["A_overlap_A"]=df_chri_brk_AB_tmp.apply(lambda row:overlaps(ST_A,ED_A,row["START_A"],row["END_A"]),axis=1)
                df5=df_chri_brk_AB_tmp[df_chri_brk_AB_tmp["A_overlap_A"]==True][cols]
                df_chri_brk_AB_tmp["A_overlap_B"]=df_chri_brk_AB_tmp.apply(lambda row:overlaps(ST_B,ED_B,row["START_A"],row["END_A"]),axis=1)
                df6=df_chri_brk_AB_tmp[df_chri_brk_AB_tmp["A_overlap_B"]==True][cols]
                df_chri_brk_AB_tmp["B_overlap_A"]=df_chri_brk_AB_tmp.apply(lambda row:overlaps(ST_A,ED_A,row["START_B"],row["END_B"]),axis=1)
                df7=df_chri_brk_AB_tmp[df_chri_brk_AB_tmp["B_overlap_A"]==True][cols]
                df_chri_brk_AB_tmp["B_overlap_B"]=df_chri_brk_AB_tmp.apply(lambda row:overlaps(ST_B,ED_B,row["START_B"],row["END_B"]),axis=1)
                df8=df_chri_brk_AB_tmp[df_chri_brk_AB_tmp["B_overlap_B"]==True][cols]
            dfs=pd.concat([df1,df2,df3,df4,df5,df6,df7,df8])
            SVs_Ids=dfs["SV_ID"].to_list()
            l_SVs_IDs.append(SVs_Ids)
        df_chri_events=df_chri_events.copy()
        df_chri_events["SVs_IDs"]=l_SVs_IDs
        l_df.append(df_chri_events)
    dfs=pd.concat(l_df)
    dfs.to_csv("Events_SVs_IDs.csv",sep=",",header=True,index=False)

def get_svaba_filtered_SVs():
    df_bedpe1=pd.read_csv("svaba_sv.bedpe",sep="\t",header=0,dtype={"#CHROM_A":str,"CHROM_B":str})
    df_bedpe1=df_bedpe1[['#CHROM_A', 'START_A', 'END_A', 'CHROM_B', 'START_B', 'END_B']].rename(columns={'#CHROM_A':"CHROM_A"}).drop_duplicates().reset_index(drop=True)
    df_bedpe2=pd.read_csv("svaba_germline_sv.bedpe",sep="\t",header=0,dtype={"#CHROM_A":str,"CHROM_B":str})
    df_bedpe2=df_bedpe2[['#CHROM_A', 'START_A', 'END_A', 'CHROM_B', 'START_B', 'END_B']].rename(columns={'#CHROM_A':"CHROM_A"}).drop_duplicates().reset_index(drop=True)
    df_bedpe3=pd.read_csv("svaba_germline_indel.bedpe",sep="\t",header=0,dtype={"#CHROM_A":str,"CHROM_B":str})
    df_bedpe3=df_bedpe3[['#CHROM_A', 'START_A', 'END_A', 'CHROM_B', 'START_B', 'END_B']].rename(columns={'#CHROM_A':"CHROM_A"}).drop_duplicates().reset_index(drop=True)
    df_bedpe4=pd.read_csv("svaba_somatic_indel.bedpe",sep="\t",header=0,dtype={"#CHROM_A":str,"CHROM_B":str})
    df_bedpe4=df_bedpe4[['#CHROM_A', 'START_A', 'END_A', 'CHROM_B', 'START_B', 'END_B']].rename(columns={'#CHROM_A':"CHROM_A"}).drop_duplicates().reset_index(drop=True)
    df_bedpe=pd.concat([df_bedpe1,df_bedpe2,df_bedpe3,df_bedpe4]).sort_values(["CHROM_A","START_A","END_A","CHROM_B",'START_B','END_B']).reset_index(drop=True)
    dfs=df_bedpe.copy()
    dfs["SV_ID"]=dfs.index+1
    dfs.to_csv("All_SVs_coordinates_filtered.csv",sep=",",header=True,index=False)
    return dfs

if __name__=="__main__":
    df_events=pd.read_csv("../adjacent_test_nsamples.csv",sep=",",header=0)
    df_events=df_events.copy()
    df_events[["n1","n2"]]=df_events["test"].str.split("|",expand=True)
    df_events=df_events[~(df_events["n1"]!="0")]
    df_events["START_A"]=df_events["START"]-2500
    df_events["END_A"]=df_events["START"]+2500
    df_events["START_B"]=df_events["END"]-2500
    df_events["END_B"]=df_events["END"]+2500

    df_manta=get_svaba_filtered_SVs()#pd.read_csv("All_SVs_coordinates.csv",sep=",",header=0)
    compare_p()

