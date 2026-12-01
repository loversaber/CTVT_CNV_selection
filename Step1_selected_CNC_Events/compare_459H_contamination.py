import pandas as pd
from sys import argv
import os


def pro_CN0():
    tmp_file=open(chri_CNs,"w")
    with open(CN_file,"r") as f:
        for line in f:
            if line.startswith("CHROM"):
                line_list=line.rstrip().split(",")
                t_index=line_list.index("459T_T")
                h_index=line_list.index("459T_H")
                cols=line_list[:5]+["459T_T","459T_H"]
                tmp_file.write(",".join(cols)+"\n")
            else:
                line_list=line.rstrip().split(",")
                if line_list[0]==chri:#"13":
                    T_CN=line_list[t_index]
                    H_CN=line_list[h_index]
                    lines=line_list[:5]+[T_CN,H_CN]
                    tmp_file.write(",".join(lines)+"\n")
    tmp_file.close()
    df_tmp=pd.read_csv(chri_CNs,sep=",",header=0)
    return df_tmp

def pro_df_tmp(df_tmp):
    df1=df_tmp[df_tmp["459T_T"]>=30]
    print(df1)
    df1.to_csv(f"high30_{chri}.csv",sep=",",header=True,index=False)


if __name__=="__main__":
    chri=str(argv[1])
    CN_file="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/All_CN_plot_matrix.csv"
    chri_CNs=f"tmp_CN_{chri}.csv"
    if os.path.exists(chri_CNs):
        print(f"#{chri_CNs} exists!")
        df_tmp=pd.read_csv(chri_CNs,sep=",",header=0)
    else:
        print(f"#{chri_CNs} not exist!")
        df_tmp=pro_CN0()
    pro_df_tmp(df_tmp)
