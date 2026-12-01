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

def to_csv_groupX(df,rank,df_all_SVs):
    max_group=df.iloc[-rank]["SVs_IDs_list"]
    df_group_SVs=df_all_SVs[df_all_SVs["SV_ID"].isin(max_group)]
    df_group_SVs.to_csv(f"group{rank}_SVs.csv",sep=",",header=True,index=False)

def to_csv_groupX2(df,rank,df_all_SVs):
    max_group=df.iloc[-rank]["SVs_IDs_list"]
    df_group_SVs=df_all_SVs[df_all_SVs["SV_ID"].isin(max_group)]
    df_group_SVs.to_csv(f"group{rank}_SVs.csv",sep=",",header=True,index=False)

def pro_p():
    l=howard(all_SVs_lists)
    l1=[list(i) for i in l if len(i)>0]
    df=pd.DataFrame(columns=["SVs_IDs_list"])
    df["SVs_IDs_list"]=l1
    df["len"]=df["SVs_IDs_list"].map(len)
    df=df.sort_values("len")
    df.to_csv("SVs_Group_IDs.csv",sep=",",header=True,index=False)
    #df_group=pd.read_csv("SVs_Group_IDs.csv",sep=",",header=0)
    #df_group["SVs_IDs_list"]=df_group["SVs_IDs_list"].map(literal_eval)
    '''
    max_group=df.iloc[-1]["SVs_IDs_list"]
    df_group_SVs=df_all_SVs[df_all_SVs["SV_ID"].isin(max_group)]
    df_group_SVs.to_csv("group1_SVs.csv",sep=",",header=True,index=False)
    to_csv_groupX(df,2,df_all_SVs)
    to_csv_groupX(df,3,df_all_SVs)
    to_csv_groupX(df,4,df_all_SVs)
    to_csv_groupX(df,5,df_all_SVs)
    '''
    df=df.sort_values("len",ascending=False).reset_index(drop=True)
    df_group=df.copy()
    for index,row in df_group.iterrows():
        print("Index and len:",index,row["len"])
        group_SVs_list=row["SVs_IDs_list"]
        df_group_SVs=df_all_SVs[df_all_SVs["SV_ID"].isin(group_SVs_list)]
        df_group_SVs.to_csv(f"Group{index+1}_SVs.csv",sep=",",header=True,index=False)


if __name__=="__main__":
    df=pd.read_csv("Events_SVs_IDs.csv",sep=",",header=0,dtype={"CHROM":str})
    df["SVs_IDs2"]=df["SVs_IDs"].map(ast.literal_eval)
    all_SVs_lists=df["SVs_IDs2"].to_list()
    df_all_SVs=pd.read_csv("All_SVs_coordinates_filtered.csv",sep=",",header=0,dtype={"CHROM_A":str,"CHROM_B":str})
    pro_p()
