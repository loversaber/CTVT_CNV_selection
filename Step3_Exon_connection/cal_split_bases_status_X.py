#####unfinished

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from sys import argv
import pandas as pd
import os


def get_motif_seq():
    chr13_fa_file="chr13.fa"
    chr13_handle=open(chr13_fa_file,"w")
    ref_file="/nfs/users/nfs_q/ql4/lustre_ql4/data/reference_sequences/CanFam3.1/Canis_familiaris.CanFam3.1.70.dna.toplevel.fa"
    ref_fa=SeqIO.parse(ref_file,"fasta")
    for seq in ref_fa:
        if seq.id=="13":
            chr13_handle.write(">13\n")
            chr13_seq=seq.seq
            chr13_handle.write(str(chr13_seq)+"\n")
            chr13_handle.close()
            break
    return chr13_seq

def get_20bp_exon(row):#different from the end or the st of intron
    exon_1=row["end"]
    exon_20bp1=chr13[exon_1-20:exon_1]
    ee_rc=exon_20bp1.reverse_complement()
    exon_2=row["start"]-1
    exon_20bp2=chr13[exon_2:exon_2+20]
    es_rc=exon_20bp2.reverse_complement()
    return exon_20bp2,es_rc,exon_20bp1,ee_rc

def get_other_exons_end(fil,opt):
    df_exon=pd.read_csv(fil,sep=",",header=0)
    df_exon["nid"]=df_exon["rank"]#df_exon.index[::-1]+1
    df_exon["exon_start20bp"],df_exon["exon_start20bp_RC"],df_exon["exon_end20bp"],df_exon["exon_end20bp_RC"]=zip(*df_exon.apply(lambda r:get_20bp_exon(r),axis=1))
    df_exon.to_csv(opt,sep="\t",header=True,index=False)
    return df_exon

def check_rest_bases(s,df_exon,gene,strand1):
    if s!=intron20bases:
        if gene=="ANGPT1":
            if strand1=="-":
                if loc2=="start":#start in df_exon to check other exons
                    df_exon_match=df_exon[(df_exon["exon_start20bp"]==s)|(df_exon["exon_start20bp_RC"]==s)]
                else:
                    df_exon_match=df_exon[(df_exon["exon_end20bp"]==s)|(df_exon["exon_end20bp_RC"]==s)]
            else:
                if loc2=="end":#check kit exon1 in angpt1 exon5 exon6
                    df_exon_match=df_exon[(df_exon["exon_end20bp"]==s)|(df_exon["exon_end20bp_RC"]==s)]
                    print(df_exon_match)
        else:#for kit exon2 start
            df_exon_match=df_exon[(df_exon["exon_start20bp"]==s)|(df_exon["exon_start20bp_RC"]==s)]
        if not df_exon_match.empty:
            match_exon=df_exon_match["nid"].values[0]
            syb=f"{gene}_{match_exon}"
        else:
            syb="Something else!"
    else:
        syb="Unspliced"
    return syb


def check_split_bases(filex,opt_file):
    opt_handle=open(opt_file,"w")
    opt_handle.write("name\tstrand\tsplited_status\tmate_read\n")
    df=pd.read_csv(filex,sep=",",header=0)
    for index,row in df.iterrows():
        name=row["name"]
        strand=row["strand"]
        mate_read=row["mate_read"]
        res=row["rest_seq"]
        if loc2=="start":
            if strand0=="-":
                res20bp=res[:20]
            else:
                res20bp=res[-20:]
        else:
            if strand0=="-":
                res20bp=res[-20:]
            else:
                res20bp=res[:20]

        if gene=="KIT":# for kit exon1
            syb1=check_rest_bases(res20bp,df_exon_angpt1,"ANGPT1","+")
            if syb1== "Something else!" or syb1== "Unspliced":
                syb1=check_rest_bases(res20bp,df_exon_kit,"KIT","+")
            else:
                syb1=syb1
        else:
            syb1=check_rest_bases(res20bp,df_exon_angpt1,"ANGPT1","-")
        if syb1=="Something else!":
            opt_sth.write(f">{name}\n")
            opt_sth.write(f"{res}\n")

        opt_handle.write(f"{name}\t{strand}\t{syb1}\t{mate_read}\n")
    opt_handle.close()
    df_opt=pd.read_csv(opt_file,sep="\t",header=0)
    print(f"#{opt_file}:")
    print(df_opt["splited_status"].value_counts())
    return df_opt


def get_intron_20bp(gene_site):#ANGPT1:4:start
    gene_list=gene_site.split(":")
    gene=gene_list[0]
    exonID=int(gene_list[1])
    loc2=gene_list[2]
    if gene=="ANGPT1":
        df_exon=df_exon_angpt1.copy()
        strand="-"
    else:
        df_exon=df_exon_kit.copy()
        strand="+"
    df_tmp=df_exon[df_exon["rank"]==exonID]
    if strand=="-":
        if loc2=="start":
            site=df_tmp["end"].values[0]
            intron20bp=chr13[site:site+20]
        else:
            site=df_tmp["start"].values[0]
            intron20bp=chr13[site-21:site-1]
    if strand=="+":
        if loc2=="start":
            site=df_tmp["start"].values[0]
            intron20bp=chr13[site-21:site-1]
        else:
            site=df_tmp["end"].values[0]
            intron20bp=chr13[site:site+20]
    return intron20bp



    

if __name__=="__main__":
    '''
    fil_dir="~/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/annotate_genes/sample_556T/kit_exon1/"
    file1=f"{fil_dir}end1.splited.csv"
    file2=f"{fil_dir}end2.splited.csv"
    '''
    file1=argv[1]
    file2=argv[2]
    chr13_fa="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/annotate_genes/sample_1532T/angpt1_exon4/chr13.fa"
    if os.path.exists(chr13_fa):
        chr13_record=SeqIO.read(chr13_fa,"fasta")
        chr13=chr13_record.seq
        print(f"#len chr13:{len(chr13)}")
    else:
        chr13=get_motif_seq()
    angpt1_exon="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/annotate_genes/ANGPT1_Exons2.csv"
    kit_exon="/nfs/users/nfs_q/ql4/lustre_ql4/work/ctvt_mito/cnv_plot/new_data/annotate_genes/KIT_Exons2.csv"
    df_exon_angpt1=get_other_exons_end(angpt1_exon,"angpt1_exon.txt")
    df_exon_kit=get_other_exons_end(kit_exon,"kit_exon.txt")

    gene_site=argv[3]#ANGPT1:4:start
    gene_list=gene_site.split(":")
    gene=gene_list[0]
    exonID=int(gene_list[1])
    loc2=gene_list[2]
    #intron20bases="GTGGGCCCCCGGGTCGCGCC"
    
    intron20bases=get_intron_20bp(gene_site)
    print(f"#intron 20bp:\n{intron20bases}")
    opt_sth=open("blast2.fa","w")
    if gene=="ANGPT1":
        strand0="-"
    else:
        strand0="+"
    df_opt1=check_split_bases(file1,"end1_check.txt")
    df_opt2=check_split_bases(file2,"end2_check.txt")
    df_opt12s=pd.concat([df_opt1,df_opt2])
    print("ALL:")
    print(df_opt12s["splited_status"].value_counts())
    opt_sth.close()
    cmd_blastn="blastn -query blast2.fa -db ~/lustre_ql4/data/reference_sequences/CanFam3.1/CanFam31_blast -outfmt 6 -out blast2_something_else_result"
    os.system(cmd_blastn)


