import re
from sys import argv

def pro_indel_vcf():
    with open(argv[1],"r") as f, open(argv[2],"w") as f1:
        f1.write(f'#CHROM_A\tSTART_A\tEND_A\tCHROM_B\tSTART_B\tEND_B\tMUT\n')
        for line in f:
            if not line.startswith("#"):
                line_list=line.split("\t")
                info=line_list[7]
                info_list=info.split(";")
                d_info={i.split("=")[0]:i.split("=")[1] for i in info_list}
                chr1=chr2=line_list[0]
                b1=line_list[1]
                s1=int(b1)-1
                e1=b1
                ref_seq=line_list[3]
                alt_seq=line_list[4]
                len_ref=len(ref_seq)
                len_alt=len(alt_seq)
                if len_ref>len_alt:
                    muttype="del"
                    b2=int(b1)+int(d_info["SPAN"])
                    s2=b2-1
                    e2=b2
                else:
                    muttype="ins"
                    s2=s1
                    e2=e1
                f1.write(f"{chr1}\t{s1}\t{e1}\t{chr2}\t{s2}\t{e2}\t{muttype}\n")

if __name__=="__main__":
    pro_indel_vcf()
