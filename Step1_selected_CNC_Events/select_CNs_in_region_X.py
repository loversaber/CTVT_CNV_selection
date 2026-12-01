#for extracting the data in a genomic region
import pandas as pd
import os
from sys import argv

if __name__=="__main__":

    '''
    #Angpt1
    chri='13'
    ST=8048205
    ED=8311618
    '''
    #
    chri=str(argv[1])
    ST=int(argv[2])
    ED=int(argv[3])
    st=ST-50000
    ed=ED+50000#2500

    df_CN0=pd.read_csv("/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/All_CN_plot_matrix.csv",sep=",",header=0,dtype={"CHROM":str})
    df_CN_plot=df_CN0[(df_CN0["CHROM"]==chri)&(df_CN0["START"]>=st)&(df_CN0["END"]<=ed)]
    df_CN_plot.to_csv(f"All_chr{chri}_{ST}_{ED}_CN.csv",sep=",",header=True,index=False)
