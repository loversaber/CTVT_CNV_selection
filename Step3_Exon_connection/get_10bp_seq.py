#import pybam
from sys import argv
import pysam
from Bio import SeqIO
import gzip
from scipy.spatial.distance import hamming

def get_10bp_end_and_continous_10bp_exon(chri):
    #with gzip.open("","rt") as ref_handle:
    ref_file="/nfs/users/nfs_q/ql4/lustre_ql4/data/reference_sequences/CanFam3.1/Canis_familiaris.CanFam3.1.70.dna.toplevel.fa"
    for seq in SeqIO.parse(ref_file,"fasta"):
        print(seq.id)
        if seq.id=="13":
            chr13_seq=seq.seq
            break
    return chr13_seq

def check_last_query(last_query_seq):
    len_last_query=len(last_query_seq)
    if len_last_query<10:
        if last_query_seq==start_10bp[0:len_last_query]:
            syb="End of read"
        elif last_query_seq==end_10bp2[0:len_last_query]:
            syb="Unspliced"
        else:
            syb="Something else"
    else:
        if last_query_seq[0:10]==end_10bp2[0:10]:#match itself
            syb="Unspliced"
        elif last_query_seq[0:10]==start_10bp[0:10]:#match exon3
            syb="Correct splicing"
        else:
            syb="Something else"
    return syb

def get_exon_10bp(ed):#next exon's end 10 bp
    #exon_end=chr13_seq[ed-10:ed]
    exon_end=chr13_seq[ed-1:ed-1+10]
    print(exon_end)

if __name__=="__main__":
    chr13_seq=get_10bp_end_and_continous_10bp_exon(13)#8124464,8141460)
    exon_big2_end=int(argv[1])
    get_exon_10bp(exon_big2_end)#
