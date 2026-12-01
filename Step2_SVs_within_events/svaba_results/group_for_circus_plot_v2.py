import pandas as pd
import ast
import itertools
import copy

lista = [["a","b"],["c","d"],["a", "e"],["f","d"],["x","y"]] #[["a","b"],["e","d1"],["a", "e"],["a","d"],["d","y"]]

def grouped_list(lista):
    aa = []
    bbc = copy.deepcopy(lista)
    flag = False
    for a, b in itertools.combinations(lista,2):
        bb = a+b
        if len(set(bb)) < len(bb):
            flag = True
            cc = list(set(bb))
            cc.sort()
            if cc not in aa: 
                aa.append(cc)
            if a in lista:   
                lista.remove(a) 
            if b in lista:   
                lista.remove(b)
    if lista:        
        aa = aa + lista
    if not flag:     
        return bbc
    else:            
        return grouped_list(aa)

import networkx
from networkx.algorithms.components.connected import connected_components
from copy import deepcopy
def jochen(l):
  l = deepcopy(l)
  def to_graph(l):
      G = networkx.Graph()
      for part in l:
          # each sublist is a bunch of nodes
          G.add_nodes_from(part)
          # it also imlies a number of edges:
          G.add_edges_from(to_edges(part))
      return G
  def to_edges(l):
      it = iter(l)
      last = next(it)
      for current in it:
          yield last, current
          last = current
  G = to_graph(l)
  return list(connected_components(G))

def howard(l):
  out = []
  while len(l)>0:
      first, *rest = l
      first = set(first)
      lf = -1
      while len(first)>lf:
          lf = len(first)
          rest2 = []
          for r in rest:
              if len(first.intersection(set(r)))>0:
                  first |= set(r)
              else:
                  rest2.append(r)
          rest = rest2
      out.append(first)
      l = rest
  return out

def group_connected_SVs(l):
    out=[]
    while len(l)>0:
        first,*rest=l
        first=set(first)
        lf=-1
        while len(first)>lf:
            lf=len(first)
            print("len first:",lf)
            rest2=[]
            for r in rest:
                if len(first.intersection(set(r)))>0:
                    first|=set(r)
                else:
                    rest2.append(r)
            rest=rest2
        out.append(first)
        l=rest
    return out



def pro_p():
    l=howard(all_SVs_lists1)
    l1=[sorted(list(i)) for i in l if len(i)>0]
    df=pd.DataFrame(columns=["SVs_IDs_list"])
    df["SVs_IDs_list"]=l1
    df["len"]=df["SVs_IDs_list"].map(len)
    df=df.sort_values("len")
    df=df[["len","SVs_IDs_list"]]
    #df.to_csv("SVs_Group_IDs_v1.csv",sep=",",header=True,index=False)
    #df_group=pd.read_csv("SVs_Group_IDs.csv",sep=",",header=0)
    #df_group["SVs_IDs_list"]=df_group["SVs_IDs_list"].map(literal_eval)
    df=df.sort_values("len",ascending=False).reset_index(drop=True)
    df.to_csv("SVs_Group_IDs_v1.1.csv",sep=",",header=True,index=True)
    df_group=df.copy()
    for index,row in df_group.iterrows():
        print("Index and len:",index,row["len"])
        group_SVs_list=row["SVs_IDs_list"]
        df_group_SVs=df_all_SVs[df_all_SVs["SV_ID"].isin(group_SVs_list)]
        df_group_SVs.to_csv(f"Group{index+1}_SVs_v1.csv",sep=",",header=True,index=False)

def remove_only_one_BK(all_SVs_lists):
    l_ID_BKs=[j for i in all_SVs_lists for j in i]
    new_all_SVs_lists=[]
    for l1 in all_SVs_lists:
        new_l1=[]
        for i1 in l1:
            sv_id_list=i1.split("_")
            SV_ID=sv_id_list[0]
            SV_type=sv_id_list[1]
            if SV_type=="L":
                mate=SV_ID+"_R"
            else:
                mate=SV_ID+"_L"
            sv_bk1=SV_ID+"_L"
            sv_bk2=SV_ID+"_R"
            if (sv_bk1 in l_ID_BKs) and (sv_bk2 in l_ID_BKs) and (mate not in l1):###remove _L _R appear in same event; remove only 1 bk
                new_l1.append(int(SV_ID))#i1 might be used for recording the R L of BK
            else:
                print(f"SV {SV_ID} don't have two BKs")
        if len(new_l1)>0:
            new_l1.sort()
            new_all_SVs_lists.append(new_l1)
    return new_all_SVs_lists


if __name__=="__main__":
    df=pd.read_csv("Events_SVs_IDs_v1.1.csv",sep=",",header=0)
    df["SVs_IDs2"]=df["SVs_IDs"].map(ast.literal_eval)
    all_SVs_lists=df["SVs_IDs2"].to_list()
    all_SVs_lists1=remove_only_one_BK(all_SVs_lists)
    df_all_SVs=pd.read_csv("All_SVs_coordinates_filtered.csv",sep=",",header=0,dtype={"CHROM_A":str,"CHROM_B":str})
    pro_p()
