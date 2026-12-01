import pandas as pd
from sys import argv
import pysam
from functools import reduce

def cal_RPKM():
    df_exon=pd.read_csv(exon_reads_counts,sep="\t",skiprows=1,header=0)
    print(df_exon)
    c=reduce(lambda x, y: x + y, [ int(l.rstrip('\n').split('\t')[2]) for l in pysam.idxstats(bam_file) ])
    print(c)


if __nam__=="__main__":
    exon_reads_counts=argv[1]
    bam_file=argv[2]

