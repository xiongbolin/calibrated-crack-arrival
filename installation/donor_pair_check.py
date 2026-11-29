"""Check opposite-force transfer without pooling the three pair forecasts before scoring."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from replay import forecast
def evaluate(data,results):
    fits=pd.read_csv(results/'installation_fits.csv')
    rows=[]
    for (spec,force,side),v in data.sort_values('cycles').groupby(['specimen','force_lbf','side']):
        n=v.cycles.to_numpy();a=v.c1_mm.to_numpy()
        fit=fits[(fits.held==spec)&(fits.side==side)]
        for row in fit[fit.method.isin(['same_force','other_force'])].itertuples():
            pred,c=forecast(a[:3],n[:3],row.p,a[3:])
            assert abs(c/row.C-1)<1e-9
            err=100*np.mean(np.abs(pred/(n[3:]-n[2])-1))
            rows.append(dict(specimen=spec,force_lbf=force,side=side,method=row.method,donor_pair=row.donors,error_pct=err))
    pairs=pd.DataFrame(rows).groupby(['specimen','force_lbf','method','donor_pair'],as_index=False).error_pct.mean()
    s=pairs.groupby(['specimen','force_lbf','method']).error_pct.mean().unstack()
    s['matched_minus_opposite_pp']=s.same_force-s.other_force
    pairs.to_csv(results/'single_pair_scores.csv',index=False);s.to_csv(results/'single_pair_sensitivity.csv')
    print(s.round(3));print(s.mean().round(5));print('same-better',int((s.matched_minus_opposite_pp<0).sum()))
if __name__=='__main__':
    root=Path(__file__).resolve().parent;ap=argparse.ArgumentParser();ap.add_argument('--input',type=Path,default=root/'observations.csv');ap.add_argument('--results',type=Path,default=root/'results');arg=ap.parse_args()
    evaluate(pd.read_csv(arg.input),arg.results)

