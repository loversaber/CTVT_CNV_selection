import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqIO.FastaIO import SimpleFastaParser
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from sys import argv

def merge_end1_end2_ids():
    #df_end1=pd.read_csv(end1_file,sep="\t",header=None,names=["name","sequence","start_index","rest_seq","nlen","strand"])
    df_end1=pd.read_csv(end1_file,sep=",",header=0)
    df_end2=pd.read_csv(end2_file,sep=",",header=0)
    #df_end2=pd.read_csv(end2_file,sep="\t",header=None,names=["name","sequence","start_index","rest_seq","nlen","strand"])
    name1_list=df_end1["name"].str.split("/",expand=True)[0].to_list()
    name1_list1=df_end1["name"].to_list()
    name2_list=df_end2["name"].str.split("/",expand=True)[0].to_list()
    name2_list1=df_end2["name"].to_list()
    names_list=name1_list+name2_list
    df_mark1=df_end1.copy()
    df_mark1["mate_read"]=""
    df_mark1["mate_start"]=""
    df_mark1["mate_exon"]=""
    df_mark2=df_end2.copy()
    df_mark2["mate_read"]=""
    df_mark2["mate_start"]=""
    df_mark2["mate_exon"]=""
    return names_list,name1_list1,name2_list1,df_mark1,df_mark2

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

def get_reads0(faX_file):
    df=pd.DataFrame(columns=["name","sequence"])
    l_name=[]
    l_seq=[]
    for seq in SeqIO.parse(faX_file,format="fasta"):
        name=seq.id.split("/")[0]
        l_name.append(name)
        l_seq.append(seq.seq)
    df["name"]=l_name
    df["sequence"]=l_seq
    return df

def in_range_exon(st):
    df_tmp=df_exon[(df_exon["start"]<=st)&(df_exon["end"]>=st)]
    if not df_tmp.empty:
        exon=df_exon[(df_exon["start"]<=st)&(df_exon["end"]>=st)]["nid"].values[0]
    else:
        exon="Null"
    return exon

def get_paired_end_reads(fq1_file,fq2_file):
    df1=get_reads(fq1_file,opt_prefix+".match.fq1")
    df2=get_reads(fq2_file,opt_prefix+".match.fq2")
    #df1=get_reads0(opt_prefix+".match.fq1")
    #df2=get_reads0(opt_prefix+".match.fq2")
    dfs=pd.merge(df1,df2,suffixes=("_1","_2"),on="name")
    l_paired_read_st=[]
    l_split_exon=[]
    l1_mate_exon=[]
    l2_mate_exon=[]
    for index,row in dfs.iterrows():
        name1_q=row["name"]+"/1"
        name2_q=row["name"]+"/2"
        if name1_q in name1_list:
            hit_strand="+"####mate_read turned out to be human read order ---->
            mate_read=Seq(row["sequence_2"]).reverse_complement()
            paired_read_st=chr13.find(mate_read)
        elif name2_q in name2_list:
            hit_strand="-"
            mate_read=row["sequence_1"]
            paired_read_st=chr13.find(mate_read)
        l_paired_read_st.append(paired_read_st)
        if paired_read_st!=-1:
            exon=in_range_exon(paired_read_st)
        else:
            exon="Null"
        if hit_strand=="+":
            df_mark1.loc[df_mark1["name"]==name1_q,"mate_read"]=str(mate_read)
            df_mark1.loc[df_mark1["name"]==name1_q,"mate_start"]=paired_read_st
            df_mark1.loc[df_mark1["name"]==name1_q,"mate_exon"]=exon
        else:
            df_mark2.loc[df_mark2["name"]==name2_q,"mate_read"]=str(mate_read)
            df_mark2.loc[df_mark2["name"]==name2_q,"mate_start"]=paired_read_st
            df_mark2.loc[df_mark2["name"]==name2_q,"mate_exon"]=exon
        print(f"#paired_read_st_exon:{paired_read_st}\t{exon}")
        l_split_exon.append(exon)
    df_mark1.to_csv(file1_opt,sep=",",header=True,index=False)
    df_mark2.to_csv(file2_opt,sep=",",header=True,index=False)
    dfs["paired_start"]=l_paired_read_st
    dfs["paired_exon"]=l_split_exon
    dfs.to_csv("ANGPT_paired_read.csv",sep=",",header=True,index=False)
    return dfs

def get_20bp_exon(row):#different from the end or the st of intron
    st=row["start"]-1
    exon_20bp=chr13[st:st+20]
    return exon_20bp

def get_other_exons_end():
    df_exon=pd.read_csv("/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/annotate_genes/sample_1532T/ANGPT1_Exons.csv",sep=",",header=0)
    df_exon["nid"]=df_exon.index[::-1]+1
    df_exon["exon_end20bp"]=df_exon.apply(lambda r:get_20bp_exon(r),axis=1)
    df_exon.to_csv("ANGPT1_exon_read.txt",sep="\t",header=True)
    return df_exon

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
    df_exon=get_other_exons_end()
    end1_file=argv[1]
    end2_file=argv[2]
    names_list,name1_list,name2_list,df_mark1,df_mark2=merge_end1_end2_ids()
    opt_prefix="1532Ta-Dog"#end1_file.split(".end1.txt")[0]

    file1_opt=opt_prefix+".splited1.csv"
    file2_opt=opt_prefix+".splited2.csv"
    fq_dir="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/annotate_genes/sample_1532T/"
    fq1_file=fq_dir+opt_prefix+".end1.fq"
    fq2_file=fq_dir+opt_prefix+".end2.fq"
    get_paired_end_reads(fq1_file,fq2_file)
