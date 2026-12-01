import pandas as pd
import os

def overlaps(st1,ed1,st2,ed2):
    l_starts=[st1,st2]
    l_ends=[ed1,ed2]
    return(max(l_starts)<min(l_ends))

def search_chri_groupN(chri,st0,ed0):
    df_chri=df_events[df_events["CHROM"]==chri]
    max_gain=df_chri["GAIN"].max()
    max_loss=df_chri["LOSS"].max()
    df1=df_chri[df_chri["GAIN"]==max_gain]
    df2=df_chri[df_chri["LOSS"]==max_loss]
    print("#Max Gain and Loss:")
    print(df1[["CHROM","dataset_segment_id","START","END","GAIN"]])
    print(df2[["CHROM","dataset_segment_id","START","END","LOSS"]])
    
    for groupi in Groups_SVs:
        df_groupN=pd.read_csv(Group389_dir+"/"+groupi,sep=",",header=0,dtype={"CHROM_A":str,"CHROM_B":str})
        df_group2_chr21_SVs=df_groupN.copy()
        df1=df_group2_chr21_SVs[(df_group2_chr21_SVs["CHROM_A"]==chri)&(df_group2_chr21_SVs["CHROM_B"]!=chri)]
        if not df1.empty:
            st1=df1["START_A"].min()
            ed1=df1["END_A"].max()
        else:
            st1=-1
            ed1=-1

        df2=df_group2_chr21_SVs[(df_group2_chr21_SVs["CHROM_A"]!=chri)&(df_group2_chr21_SVs["CHROM_B"]==chri)]
        if not df2.empty:
            st2=df2["START_B"].min()
            ed2=df2["END_B"].max()
        else:
            st2=-1
            ed2=-1

        if st1!=-1 and st2!=-1:

            if st1<st2:
                st=st1
            else:
                st=st2
            if ed1>ed2:
                ed=ed1
            else:
                ed=ed2
            print(f"#{groupi}: {st} {ed}")
            check_overlap=overlaps(st0,ed0,st,ed)
            if check_overlap==True:
                print("Match!!",groupi)
                if groupi=='Group15_SVs.csv':
                    grp=groupi.split("_")[0]
                    df_groupN_transposon=df_groupN[df_groupN["CHROM_A"]!=df_groupN["CHROM_B"]]
                    print(df_groupN_transposon)
                    df1=df_groupN_transposon[df_groupN_transposon["CHROM_A"]=="18"]
                    #df1=df1.rename(columns={""CHROM_A   START_A     END_A CHROM_B   START_B     END_B})#[["CHROM_A","START_A","END_A"]]
                    df2=df_groupN_transposon[df_groupN_transposon["CHROM_B"]=="18"]
                    df1=df1.sort_values(["CHROM_B","START_A","START_B"])
                    df1.to_csv("group15_chrA_18.xls",sep="\t",header=True,index=False)
                    df1.to_csv("group15_chrA_18.xls",sep="\t",header=True,index=False)
                    df2=df2.sort_values(["CHROM_A","START_B","START_A"])
                    df2.to_csv("group15_chrB_18.xls",sep="\t",header=True,index=False)
                    df2.to_csv("{}_chrB_{}.xls",sep="\t",header=True,index=False)




if __name__=="__main__":
    df_events=pd.read_csv("../adjacent_test_nsamples.csv",sep=",",header=0,dtype={"CHROM":str})
    df_events=df_events.copy()
    df_events[["n1","n2"]]=df_events["test"].str.split("|",expand=True)
    df_events=df_events[~(df_events["n1"]!="0")]

    Group389_dir="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/manta_results/Groups300"
    Groups_SVs=[i for i in os.listdir(Group389_dir) if i.endswith("_SVs.csv")]

    '''
    #search_chri_groupN("24",3912001,3961000)#3912001 ?? 3961000
    ##Group144_SVs.csv: 3377790 3963211
    search_chri_groupN("5",10316001,10414000)
    '''
    search_chri_groupN("18",15340000,15430000)
