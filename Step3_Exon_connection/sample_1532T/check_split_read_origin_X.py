import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from sys import argv

def get_motif_seq(motif_end):#exon4's end 20bp
    ref_file="/nfs/users/nfs_q/ql4/lustre_ql4/data/reference_sequences/CanFam3.1/Canis_familiaris.CanFam3.1.70.dna.toplevel.fa"
    ref_fa=SeqIO.parse(ref_file,"fasta")
    for seq in ref_fa:
        if seq.id=="13":
            chr13=seq.seq
            break
    motif=chr13[motif_end-20:motif_end]
    print(f"#len motif:",len(motif))
    reversed_complement_motif=motif.reverse_complement()
    return chr13,motif,reversed_complement_motif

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

def pro_fq_result():
    #df=pd.read_csv(fq_result,sep="\t",header=None,names=["name","sequence","start_index","rest_seq","nlen","strand"])
    df=pd.read_csv(fq_result,sep="\t",header=0)
    #print(df[["name","nlen"]])
    print("Nall:",len(df))
    df=df[df["nlen"]>=20]
    print("N(len of rest read>=20):",len(df))
    df_exon=get_other_exons_end()
    l_exon_syb=[]
    for index,row in df.iterrows():
        seq=row["rest_seq"]
        s=seq[:20]
        print(len(s),s)
        if s!=exon4_out20bp:
            df_exon_match=df_exon[df_exon["exon_end20bp"]==s]
            if not df_exon_match.empty:
                match_exon=df_exon_match["nid"].values[0]
                syb=match_exon
            else:
                syb="Something else!"
        else:
            syb="Unspliced"
        print(syb)
        l_exon_syb.append(syb)
    df["splited_status"]=l_exon_syb
    print(df["splited_status"].value_counts())
    df.to_csv(f"{opt_prefix}.splited.csv",sep=",",header=True,index=False)


if __name__=="__main__":
    fq_result=argv[1]
    opt_prefix=fq_result.split("/")[-1].split(".txt")[0]
    motif_end=int(argv[2])#8141689
    chr13,motif,reversed_complement_motif=get_motif_seq(motif_end)#the end of the exon
    exon4_40bp=chr13[motif_end-20:motif_end+20]
    exon4_out20bp=chr13[motif_end:motif_end+20]
    pro_fq_result()
