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

def get_other_exons_end():
    df_exon=pd.read_csv("ANGPT1_Exons.csv",sep=",",header=0)
    df_exon["nid"]=df_exon.index[::-1]+1
    return df_exon

def pro_fastq():
    opt_file_name=fastq_file.split(".fq")[0]+".txt"
    opt_file=open(opt_file_name,"w")
    #opt_file=open("t.txt","w")
    nlen=len(motif)
    for read in SeqIO.parse(fastq_file,"fastq"):
    #for read in SeqIO.parse("tt.fq","fastq"):
        read_name=read.id
        if motif in read.seq:
            st=read.seq.find(motif)
            rest_of_read=read.seq[st+nlen:]
            len_rest=len(rest_of_read)
            print(f"{read_name}\t+")
            opt_file.write(f"{read_name}\t{read.seq}\t{st}\t{rest_of_read}\t{len_rest}\t+\n")
        rc_read=read.seq.reverse_complement()
        if reversed_complement_motif in read.seq:#rc_motif in read.seq not the rc_read
            st=read.seq.find(reversed_complement_motif)
            '''
            #only select 20bp
            if st-nlen<0:
                p=0
            else:
                p=st-nlen
            rest_of_read=read.seq[p:st]
            '''
            rest_of_read=read.seq[:st]#select all rest
            len_rest=len(rest_of_read)
            rc_rest_of_read=rest_of_read.reverse_complement()#rc it and can matchwith forward read
            print(f"{read_name}\t-")
            opt_file.write(f"{read_name}\t{read.seq}\t{st}\t{rc_rest_of_read}\t{len_rest}\t-\n")
    opt_file.close()

if __name__=="__main__":
    exon_end=int(argv[1])
    fastq_file=argv[2]
    chr13,motif,reversed_complement_motif=get_motif_seq(exon_end)#the end of the exon
    print(f"#motif:{motif}\n#rc_motif:{reversed_complement_motif}")
    pro_fastq()
