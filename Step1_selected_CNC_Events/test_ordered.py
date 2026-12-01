import pandas as pd

ll=['401T', '1382_399T', '982T', '1322_399T', '809T', '1381T', '1380T', '24T', '1532T', '2T', '1208T', '560T', '464T', '349T2', '645T', '459T', '550T', '1281T', '556T', '559T', '1315T', '1247T', '2070T1', '1940T1', '423T', '1210T', '666T', '468T', '609T', '608T', '131T', '126T', '79Ta', '773T1', '439T', '410T', '365T', '355T', '627T1', '683T', '652T', '855T', '851T', '341Ta', '335Ta']

df=pd.read_csv("noX_mark.csv",sep=",",header=0)
df_H_T=pd.read_csv("samples_H_T.csv",sep=",",header=0)
l_ordered=[i for i in df_H_T["H"].to_list() if i==i]

new_columns=list(df.columns)[:6]+l_ordered

df1=df[new_columns]
df1.to_csv("noX_mark_ordered.csv",sep=",",header=True,index=False)
