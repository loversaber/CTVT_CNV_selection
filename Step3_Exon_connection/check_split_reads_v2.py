#import pybam
from sys import argv
import pysam
from Bio import SeqIO
import gzip
from scipy.spatial.distance import hamming

def get_10bp_end_and_continous_10bp_exon(chri,ed,st1):
    #with gzip.open("","rt") as ref_handle:
    ref_file="/nfs/users/nfs_q/ql4/lustre_ql4/data/reference_sequences/CanFam3.1/Canis_familiaris.CanFam3.1.70.dna.toplevel.fa"
    for seq in SeqIO.parse(ref_file,"fasta"):
        print(seq.id)
        if seq.id=="13":
            print(seq.id)
            end_10bp1=seq.seq[ed-10:ed]
            end_10bp2=seq.seq[ed:ed+10]
            print("exon_X2_end",end_10bp1)
            print("exon_X2_out",end_10bp2)
            print("exon_X2_end_out",seq.seq[ed-10:ed+10])
            start_10bp1=seq.seq[st1-1:st1-1+10]
            print("exon_X1_start",start_10bp1)
            splice20bp=end_10bp1+start_10bp1
            print(splice20bp)
            chr13_seq=seq.seq
            break
    return str(end_10bp1),str(end_10bp2),str(start_10bp1),str(splice20bp),chr13_seq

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

def pro_read(read):
    #query_seq=read.query_alignment_sequence
    query_seq=str(read.query_sequence)
    cigar_string=read.cigarstring
    cigar_tuples=read.cigartuples
    aligned_position_pairs=read.get_aligned_pairs()#first query pos; second ref pos 0 base
    #print(cigar_string)
    if "N" in cigar_string:
        for n,i in enumerate(cigar_tuples):
        #cigar_dict
            j=cigar_tuples[n]
            if n+1<len(cigar_tuples):
                if j[0]==0 and cigar_tuples[n+1][0]==3:#skipped ref in this alignment
                    if i[1]>=10:
                        query_end10=query_seq[j[1]-10:j[1]]
                        len_q=10
                    else:
                        query_end10=query_seq[:j[1]]
                        len_q=len(query_end10)
                    hamming_distance=hamming(list(end_10bp1[-len_q:]),list(query_end10))*len_q
                    '''
                    print("query_end10",query_end10)
                    print("compare ref",end_10bp1[-len_q:])
                    print(hamming_distance)
                    '''
                    if hamming_distance<=1:
                        st_index=query_seq.index(query_end10)+10
                        '''
                        print(st_index)
                        print("query_seq",query_seq)
                        print(query_seq[st_index:])
                        '''
                        query_last_seq=query_seq[st_index:]
                        #print("query_last_seq,",query_last_seq)
                        syb=check_last_query(query_last_seq)
                        #print(syb)
                        break
                    else:
                        syb=check_last_query(query_seq[j[1]:])
                        syb=syb+"_2"
                        break
                else:
                    syb="Null"
            else:
                syb="Null"
    else:
        syb="Null"
    return syb


def pro_bam(bam_file):
    sam_file=pysam.AlignmentFile(bam_file,"rb")
    #for alignment in pybam.read(bam_file):
        #print(alignment.sam_seq)
    for read in sam_file.fetch():
        query_name=read.query_name
        syb0=pro_read(read)
        query_seq=str(read.query_sequence)
        if end_10bp1 in query_seq:
            start_i=query_seq.index(end_10bp1)#find the exon4's end10 bp
            last_query_seq=query_seq[start_i+10:]#get the rest seq (forward)
            syb=check_last_query(last_query_seq)
        else:
            #go to find the best match segment
            d_start_index={}
            for i in range(len(query_seq)):
                if len(query_seq[i:])>=10:
                    query_seq_10bp=query_seq[i:i+10]
                else:
                    query_seq_10bp=query_seq[i:]
                len_compare=len(query_seq_10bp)#only first len_compare bp
                hamming_distance=hamming(list(end_10bp1[:len_compare]),list(query_seq_10bp))*len_compare
                if hamming_distance<=1:
                    #print(query_seq_10bp)
                    last_query_seq=query_seq[i+10:]
                    syb=check_last_query(last_query_seq)
                    d_start_index[query_seq_10bp]=syb
                else:
                    syb="NULL"
            if len(d_start_index)!=0:
                longest_key=max(len(i) for i in d_start_index)
                syb=[d_start_index[i] for i in d_start_index if len(i)==longest_key]


        print(query_name,query_seq,read.cigarstring,syb,syb0)

def get_exon_10bp(ed):#next exon's end 10 bp
    #exon_end=chr13_seq[ed-10:ed]
    exon_end=chr13_seq[ed-1:ed-1+10]
    print(exon_end)

if __name__=="__main__":
    cigar_types=["match","ins","del","ref_skip","soft_clip","hard_clip","pad","equal","diff","back"]
    cigar_dict=dict(zip(list(range(10)),cigar_types))
    bam_file=argv[1]
    exon_big_st=int(argv[2])#minus direction  <---0
    exon_small_ed=int(argv[3])#  0<---
    end_10bp1,end_10bp2,start_10bp,splice20bp,chr13_seq=get_10bp_end_and_continous_10bp_exon(13,exon_big_st,exon_small_ed)#8124464,8141460)
    pro_bam(bam_file)
    #exon_big2_end=argv[4]
    #get_exon_10bp(8116379)#
    #get_exon_10bp()
