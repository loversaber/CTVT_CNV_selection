import pandas as pd
from functools import reduce
from itertools import product
from Bio.Seq import Seq

def listit(t):
    return list(map(listit, t)) if isinstance(t, (list, tuple)) else t

def convert(data):
    result=[]
    for i in data:
        if isinstance(i,tuple):
            result.extend(convert(i))
        else:
            result.append(i)
    result_str="".join(result)
    return result_str

def get_456789_seq(dfs):
    kit_exon1_seq=dfs.iloc[0,-2][28:]#first 28 bps is not in #last 1bp more
    dfs_tmp=dfs.iloc[1:]
    seqs1=dfs_tmp["Sequence"].str.cat(sep="")
    #seqs1=seqs[1:]#start phase is 2 #not correct(should use original seq start phase is 2 for E4)
    n456789=len(seqs1)
    proteins=Seq(seqs1).translate(to_stop=True)
    print("#E4-9:",len(seqs1),len(proteins))
    return seqs1,proteins,kit_exon1_seq,n456789

def get_translated_seq_Sx(exons_string,kit_exon1_seq,dfs):
    exons=list(exons_string)
    Seq1=kit_exon1_seq
    print("#Run single exons string:")
    exon_First="KIT E1"
    END_Phase=1
    mark="1"*(len(Seq1)//3)
    n_rest=1
    for exon in exons:
        exon=int(exon)
        row=dfs[dfs["No."]==exon]
        exon=row['No.'].values[0]
        st_phase=int(row["Start Phase"].values[0])
        if exon!=9:
            ed_phase=int(row["End Phase"].values[0])
        else:
            ed_phase=-1
        seq=row["Sequence"].values[0]
        n_seq=len(seq)
        nlen=n_seq+n_rest
        n_3=nlen//3
        n_rest=nlen%3
        mark=mark+f"{exon}"*n_3
        if st_phase==END_Phase:
            print(f"#{exon_First} E{exon} In {END_Phase} {st_phase} {n_seq} {nlen}")
        else:
            print(f"#{exon_First} E{exon} Out {END_Phase} {st_phase} {n_seq} {nlen}")#out of frame
        Seq1=Seq1+seq
        END_Phase=ed_phase
        exon_First=f"E{exon}"
    Protein=Seq(Seq1).translate()
    return Seq1,Protein,mark

def get_translated_seq(exons_string,kit_exon1_seq,seqs1,n4_9,dfs):
    exons=list(exons_string)
    Seq1=kit_exon1_seq#end phase is 1
    exon_First="KIT E1"
    END_Phase=1
    mark="1"*(len(Seq1)//3)
    n_rest=1
    for exon in exons:
        exon=int(exon)
        row=dfs[dfs["No."]==exon]
        exon=row['No.'].values[0]
        st_phase=int(row["Start Phase"].values[0])
        ed_phase=int(row["End Phase"].values[0])
        seq=row["Sequence"].values[0]
        n_seq=len(seq)
        nlen=n_seq+n_rest
        n_3=nlen//3
        n_rest=nlen%3
        mark=mark+f"{exon}"*n_3
        #if n_rest!=0:
            #mark+="$"
        if st_phase==END_Phase:
            print(f"#{exon_First} E{exon} In {END_Phase} {st_phase} {n_seq} {nlen}")
        else:
            print(f"#{exon_First} E{exon} Out {END_Phase} {st_phase} {n_seq} {nlen}")#out of frame
        Seq1=Seq1+seq
        END_Phase=ed_phase
        exon_First=f"E{exon}"
    start_phase=2
    nlen=n4_9+n_rest
    n_3=nlen//3
    mark=mark+"9"*n_3
    n_rest=nlen%3
    #if n_rest!=0:
        #mark+="$"
    if END_Phase==2:
        print(f"#{exons_string} E4-9 In {n4_9} {nlen}")
    else:
        print(f"#{exons_string} E4-9 Out {n4_9} {nlen}")
    Seq1=Seq1+seqs1
    Protein=Seq(Seq1).translate()
    return Seq1,Protein,mark

def pro_exons_connection():#unused
    df=pd.read_csv("exons_connection.csv",header=0,sep="\t")
    first_exons=df[(df["gene"]=="KIT")&(df["gene2"]=="gene2")]
    combs_list=[["5656","656"],["4","74"],["6","56"],["6","56"]]#st:1; ed:456789
    all_combs=list(reduce(product,combs_list))
    all_combs_list=list(map(convert,all_combs))
    return all_combs_list

def get_angpt1_protein(df_angpt1):
    protein_seq=Seq(df_angpt1.iloc[:,-2].str.cat(sep="")[16:]).translate()
    mark=""
    END_Phase=0
    n_rest=0
    seqs=""
    for index,row in df_angpt1.iterrows():
        exon= row["No."]
        n_seq=row["Length"]
        st_phase=row["Start Phase"]
        ed_phase=row["End Phase"]
        exon_seq=row["Sequence"]
        seqs+=exon_seq
        if exon==1:
            n_seq=n_seq-16
        nlen=n_seq+n_rest
        n_3=nlen//3
        n_rest=nlen%3
        mark=mark+f"{exon}"*n_3
        END_Phase=ed_phase
    protein=protein_seq
    n10=len(protein)//10
    nRest=len(protein)%10
    ranki="0123456789"
    rank=""
    rank2=""
    for i in range(n10):
        q=i%10
        ranki1=str(q)+"123456789"
        ranki2=str(q)+"||||5||||"
        rank+=ranki1
        rank2+=ranki2
    pp=(q+1)%10
    ranki1=str(pp)+"123456789"
    rank+=ranki1[:nRest]
    rank2+=(str(pp)+"||||5||||")[:nRest]
    ap=open("angpt1_protein.fa","w")
    ap.write(">angpt1_protein\n")
    ap.write(f"{protein}\n")
    ap.write(f"{mark}\n")
    ap.write(f"{rank}\n")
    ap.write(f"{rank2}\n")
    ap.close()

def get_exon_and_main():
    opt_protein=open("protein_sequences.fasta","w")
    df_angpt1=pd.read_csv("angpt1_202_phase.txt",sep=",",header=0)
    get_angpt1_protein(df_angpt1)
    df_kit=pd.read_csv("kit_201_phase.txt",sep=",",header=0)
    dfs=pd.concat([df_kit.iloc[:1],df_angpt1.iloc[3:]]).reset_index(drop=True)
    seqs4_9,proteins,kit_exon1_seq,n456789=get_456789_seq(dfs)
    combs_list=[["5656","656"],["4","74"],["6","56"],["6","56"]]#st:1; ed:456789
    all_combs=list(reduce(product,combs_list))
    all_combs_list=list(map(convert,all_combs))
    for exons_string in all_combs_list:
        opt_protein.write(f">exons1_{exons_string}_456789\n")
        Seq1,Protein,mark=get_translated_seq(exons_string,kit_exon1_seq,seqs4_9,n456789,dfs)
        opt_protein.write(f"{Protein}\n")
        opt_protein.write(f"{mark}\n")
    ####1_5674567456567_456789

    test_exons_string_list=["5674567456567","567456745667","5666666","5645667","5646667","567456456","567456445","566745656745645645674567","5667456674564567","56674566745656","56674566745667"]
    for exons_string in test_exons_string_list:
        Seq1,Protein,mark=get_translated_seq(exons_string,kit_exon1_seq,seqs4_9,n456789,dfs)
        pro_exons_stringX(exons_string,Protein,mark,opt_protein)
    #s1="567"+"4567"*11+"45"+"6"*22+"789"#no exon1 in the beginning# original one might be wrong
    #s1="567"+"4567"*2+"45"+"6"*2+"789"
    #s1="566745667456666789"#haven't run yet
    s1="5667456789"
    s1_seq,protein_s1,mark_s1=get_translated_seq_Sx(s1,kit_exon1_seq,dfs)
    opt_protein.write(f">In_frame1\n")
    opt_protein.write(f"{protein_s1}\n")
    opt_protein.write(f"{mark_s1}\n")

    opt_protein.close()
    return dfs

def pro_exons_stringX(exons_string,Protein,mark,opt_protein):
    opt_protein.write(f">exons1_{exons_string}_456789\n")
    opt_protein.write(f"{Protein}\n")
    opt_protein.write(f"{mark}\n")

if __name__=="__main__":
    get_exon_and_main()
