from sys import argv
import re
from glob import glob
import os
import pandas as pd

class SNPdata:
    def __init__(self,sample_name,data_format,data):
        self.sample_name=sample_name
        data=data.split(":")
        self.data_names=data_format.split(":")
        self.data=dict(zip(self.data_names,data))

    def get_names(self):
        return self.data_names

    def get(self,id_):#id in format 
        return self.data.get(id_)

    def print_data(self):
        for name in self.data_names:
            info=self.get(name)
            print(f"{name}={info}")

class VCF:
    def __init__(self,vcf_filename):
        self.file_handle=open(vcf_filename)
        self.header=[]
        for line in self.file_handle:
            if line.statswith("##"):
                self.header.append(line)
            else:
                break
        self.header="".join(self.header)
        self.column_names=line.rstrip().split('\t')
        self.column_names[0]=self.column_names[0].strip('#')

    def print_header(self):
        print(self.header)

    def print_column_names(self):
        print(self.column_names)

    def process_line(self):
        line=self.file_handle.readline()
        fields=line.rstrip().split('\t')
        data_info=fields[7]
        data_format=fields[8]
        sample_names=self.column_names[9:]

        counts=Counter()
        for sample_name,data in zip(sample_names,fields[9:]):
            snp_data=SNPdata(sample_name, data_format, data)

def pro_SV(sv_type,data_dict):
    pos=data_dict["POS"]
    if sv_type=="DEL" or sv_type=="DUP" or sv_type=="INS":
        breakend2=re.search(r'(?<=END=)[0-9]+',line_info)
    elif sv_type=="BND":
        col_bnd=data_dict["ALT"]


def pro_vcf(vcf_file):
    SV_all_types=set()
    with open(vcf_file) as f:
        for line in f:
            if line.startswith("##"):
                print("#Header Line")
            elif line.startswith("#CHROM"):
                print("#Column Line")
                line_list=line.rstrip().split('\t')
                line_list[0]=line_list[0].strip("#")
            else:
                data_list=line.rstrip().split('\t')
                data_dict=dict(zip(line_list,data_list))
                #Check SV type
                line_id=data_dict["ID"]
                sv_type=line_id.split(":")[0].split("Manta")[1]
                SV_all_types.add(sv_type)
                line_info=data_dict["INFO"]
                sv_type_in_info=re.search(r'(?<=SVTYPE=)[A-Z]+',line_info)
                if sv_type_in_info is None:
                    print(data_dict["CHROM"],data_dict["POS"],sv_type)
                else:
                    sv_type_in_info=sv_type_in_info.group(0)
                    if sv_type!=sv_type_in_info:
                        print(sv_type,sv_type_in_info)
                ##handle 4 SV types
                pos=data_dict["POS"]

    print(SV_all_types)

def pro_vcf_i(vcf_file):
    #python2.7 vcf2Bedpe.py -i tumorSV.vcf -o tumorSV.bedpe
    print(f"#Pro file:{vcf_file}")
    vcf_name=vcf_file.split(".")[0]
    vcf_bedpe=f"{vcf_name}.bedpe"
    cmd= f'python2.7 vcf2Bedpe.py -i {vcf_file} -o {vcf_bedpe}'
    os.system(cmd)
    df_bedpe=pd.read_csv(vcf_bedpe,sep="\t",header=0,dtype={"#CHROM_A":str})
    df_bedpe=df_bedpe[['#CHROM_A', 'START_A', 'END_A', 'CHROM_B', 'START_B', 'END_B']].rename(columns={'#CHROM_A':"CHROM_A"})
    return df_bedpe

def get_all_SVs():
    all_vcf_files=glob("*.vcf")
    lfs=[]
    for i in all_vcf_files:
        if i!="tumorSV.vcf":
            df_bedpe_i=pro_vcf_i(i)
            lfs.append(df_bedpe_i)
    dfs=pd.concat(lfs).drop_duplicates().reset_index(drop=True)
    dfs["SV_ID"]=dfs.index+1
    dfs.to_csv("All_SVs_coordinates.csv",sep=",",header=True,index=False)

if __name__=="__main__":
    all_vcf_files=glob("*.vcf")
    get_all_SVs()
