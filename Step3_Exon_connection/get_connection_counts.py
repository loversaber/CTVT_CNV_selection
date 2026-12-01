import pandas as pd
from sys import argv


def generate_blast(fil):
    df=pd.read_csv(fil,sep=",",header=0)
    print(df["splited_status"].value_counts())
    df_tmp=df[df["splited_status"]=="Something else!"]
    print(len(df_tmp))
    for index,row in df_tmp.iterrows():
        name=row["name"]
        rest_seq=row["rest_seq"]
        opt_file_handle.write(f">{name}\n{rest_seq}\n")

if __name__=="__main__":
    opt_file="blast.fa"
    opt_file_handle=open(opt_file,"w")

    fil1=argv[1]#"end1.splited.csv"
    fil2=argv[2]#"end2.splited.csv"
    print("#END1:")
    generate_blast(fil1)
    print("#END2:")
    generate_blast(fil2)

    opt_file_handle.close()

