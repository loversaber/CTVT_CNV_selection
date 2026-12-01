import pandas as pd
from ast import literal_eval

df=pd.read_csv("SVs_Group_IDs.csv",sep=",",header=0)
df["SVs_IDs_list"]=df["SVs_IDs_list"].map(literal_eval)
max_group=df.iloc[-1]["SVs_IDs_list"]

