import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from sys import argv

def merge_end1_end2_ids():
    df_end1=pd.read_csv(end1_file,sep="\t",header=None,names=["name","sequence","start_index","rest_seq","nlen","strand"])
    df_end2=pd.read_csv(end2_file,sep="\t",header=None,names=["name","sequence","start_index","rest_seq","nlen","strand"])
    name1_list=df_end1["name"].str.split("/",expand=True)[0].to_list()
    name2_list=df_end2["name"].str.split("/",expand=True)[0].to_list()
    names_list=name1_list+name2_list
    return names_list,name1_list,name2_list

def get_reads(fq,optfile_name):
    df=pd.DataFrame(columns=["name","sequence"])
    optfile=open(optfile_name,"w")
    l_name=[]
    l_seq=[]
    with open(fq,"r") as fq_handle:
        for title,seq,qual in FastqGeneralIterator(fq_handle):
            name=title.split("/")[0]
            if name in names_list:
                l_name.append(name)
                l_seq.append(seq)
                optfile.write(f'>{title}\n{seq}\n')
    optfile.close()
    df["name"]=l_name
    df["sequence"]=l_seq
    return df

def get_paired_end_reads(fq1,fq2):
    df1=get_reads(fq1,opt_prefix+".match.fq1")
    df2=get_reads(fq2,opt_prefix+".match.fq2")
    dfs=pd.merge(df1,df2,suffixes=("_1","_2"),on="name")
    l_paired_read_st=[]
    for index,row in dfs.iterrows():
        if row["name"] in name1_list:
            mate_read=Seq(row["sequence_2"]).reverse_complement()
            paired_read_st=chr13.find(mate_read)
        elif row["name"] in name2_list:
            paired_read_st=chr13.find(row["sequence_1"])
        print(f"#paired_read_st:{paired_read_st}")
        l_paired_read_st.append(paired_read_st)
    dfs["paired_start"]=l_paired_read_st
    dfs.to_csv("ANGPT_paired_read.csv",sep=",",header=True,index=False)
    return dfs

def get_chr13():#exon4's end 20bp
    ref_file="/nfs/users/nfs_q/ql4/lustre_ql4/data/reference_sequences/CanFam3.1/Canis_familiaris.CanFam3.1.70.dna.toplevel.fa"
    ref_file_handle=open(ref_file,"r")
    ref_fa=SimpleFastaParser(ref_file_handle)
    for title,seq in ref_fa:
        title0=title.split(" ")[0]#2 dna:chromosome chromosome:CanFam3.1:2:1:85426708:1 REF
        if title0=="13":
            print(title)
            chr13=seq
            break
    return chr13

if __name__=="__main__":
    chr13=Seq(get_chr13())
    end1_file=argv[1]
    end2_file=argv[2]
    names_list,name1_list,name2_list=merge_end1_end2_ids()
    opt_prefix=end1_file.split(".end1.txt")[0]
    fq1_file=opt_prefix+".end1.fq"
    fq2_file=opt_prefix+".end2.fq"
    get_paired_end_reads(fq1_file,fq2_file)
