"""Descriptive installation comparison at every whole-mm endpoint in common support."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
def summary(d,out):
    groups=list(d.sort_values('c1_mm').groupby(['specimen','force_lbf','side']))
    low=max(v.c1_mm.min() for _,v in groups);high=min(v.c1_mm.max() for _,v in groups)
    whole=np.arange(np.ceil(low),np.floor(high)+1)
    assert list(whole)==[2,3]
    rows=[]
    for key,v in groups:
        n=np.interp([whole[0],whole.mean(),whole[-1]],v.c1_mm,v.cycles)
        rows.append((*key,n[1]-n[0],n[2]-n[1],n[2]-n[0],(n[2]-n[1])/(n[1]-n[0])))
    side=pd.DataFrame(rows,columns=['specimen','force_lbf','side','first_half_cycles','second_half_cycles','cycles_per_mm','second_to_first'])
    joint=side.groupby(['specimen','force_lbf'],as_index=False)[['first_half_cycles','second_half_cycles','cycles_per_mm','second_to_first']].mean()
    joint.to_csv(out/'common_window.csv',index=False)
    print('shared support',low,high);print(joint.to_string(index=False));print(joint.groupby('force_lbf').mean(numeric_only=True))
if __name__=='__main__':
    root=Path(__file__).resolve().parent;p=argparse.ArgumentParser();p.add_argument('--input',type=Path,default=root/'observations.csv');p.add_argument('--out',type=Path,default=root/'results');args=p.parse_args()
    summary(pd.read_csv(args.input),args.out)

