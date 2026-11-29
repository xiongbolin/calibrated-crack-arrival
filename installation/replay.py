"""Whole-specimen, two-force transfer with a separate scale for each target side."""
from pathlib import Path
from itertools import combinations
import argparse,json
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
BASE=Path(__file__).resolve().parent

def resistance(x,y,p):
    """Dimensionless power shape integrated over the crack coordinate in mm."""
    t=1-p
    ratio=np.log(y/x)
    if abs(t)<1e-8: return ratio*(1+t*(np.log(x)+.5*ratio))
    return x**t*np.expm1(t*ratio)/t

def train(records):
    sides=[(v.c1_mm.to_numpy(),np.diff(v.cycles.to_numpy())) for _,v in records.groupby(["specimen","side"])]
    assert len(sides)==4
    def objective(p):
        losses=[]
        for a,dn in sides:
            v=np.log(resistance(a[:-1],a[1:],p)/dn)
            losses.append(np.mean((v-v.mean())**2))
        return np.mean(losses)
    fit=minimize_scalar(objective,method="bounded",bounds=(-2.,3.),options={"xatol":1e-10})
    assert fit.success
    return float(fit.x)

def forecast(a,n,p,stations):
    dn=np.diff(n);i=resistance(a[:-1],a[1:],p)
    c=np.dot(dn,i)/np.dot(dn,dn)
    assert c>0
    return resistance(a[-1],stations,p)/c,c

def run(frame,out):
    frame=frame.sort_values(["specimen","side","cycles"])
    ids=frame[['specimen','force_lbf']].drop_duplicates()
    records=[];fits=[];maxerr=0.;scaleerr=0.
    for held,force in ids.itertuples(index=False):
        peers=ids[ids.specimen!=held]
        matched=list(combinations(peers[peers.force_lbf==force].specimen,2))
        swapped=list(combinations(peers[peers.force_lbf!=force].specimen,2))
        assert len(matched)==1 and len(swapped)==3
        models={"same_force":[],"other_force":[],"constant":[((),0.)],"fixed_power":[((),1.5)]}
        for family,groups in [("same_force",matched),("other_force",swapped)]:
            for group in groups:
                assert held not in group
                models[family].append((group,train(frame[frame.specimen.isin(group)])))
        for side,v in frame[frame.specimen==held].groupby('side'):
            a=v.c1_mm.to_numpy();n=v.cycles.to_numpy();truth=n[3:]-n[2]
            for family,batch in models.items():
                pred=[]
                for group,p in batch:
                    durations,c=forecast(a[:3],n[:3],p,a[3:]);pred.append(durations)
                    fits.append(dict(held=held,side=side,method=family,donors='|'.join(group),p=p,C=c))
                    qdur=quad(lambda x:x**(-p),a[2],a[-1],epsabs=1e-12)[0]/c
                    maxerr=max(maxerr,abs(qdur/durations[-1]-1))
                    isum=resistance(a[:2],a[1:3],p)/7
                    dn=np.diff(n[:3]);c7=np.dot(dn,isum)/np.dot(dn,dn)
                    check=resistance(a[2],a[3:],p)/(7*c7)
                    scaleerr=max(scaleerr,np.max(np.abs(check/durations-1)))
                predicted=np.mean(pred,axis=0)
                for j,(nn,yp,yo) in enumerate(zip(n[3:],predicted,truth)):
                    records.append(dict(specimen=held,force_lbf=force,side=side,method=family,step=j+1,last=j==len(truth)-1,
                                        station_mm=a[3+j],N_target=int(nn),true_remaining=float(yo),pred_remaining=float(yp),
                                        ape=100*abs(yp/yo-1),signed_pct=100*(yp/yo-1)))
    d=pd.DataFrame(records); assert maxerr<1e-10 and scaleerr<1e-11
    unit=['specimen','force_lbf','method']
    sides=d.groupby(unit+['side'],as_index=False).ape.mean()
    g=sides.groupby(unit,as_index=False).ape.mean()
    for key,idsel in [('first_ape',d.step==1),('terminal_ape',d['last'])]:
        t=d[idsel].groupby(unit).ape.mean().rename(key);g=g.join(t,on=unit)
    cols=['ape','first_ape','terminal_ape']
    z=g.groupby(['force_lbf','method'],as_index=False)[cols].mean()
    for name,df in [('installation_fits',pd.DataFrame(fits)),('inspection_predictions',d),('specimen_scores',g),('force_summary',z)]:
        df.to_csv(out/(name+'.csv'),index=False,float_format='%.12g')
    expected={}
    for (spec,method),v in d.groupby(['specimen','method']):
        raw=np.mean([np.mean(100*np.abs(k.pred_remaining.to_numpy()/k.true_remaining.to_numpy()-1)) for _,k in v.groupby('side')]);expected[(spec,method)]=raw
    check=max(abs(r.ape-expected[(r.specimen,r.method)]) for r in g.itertuples())
    piv=g.pivot(index=['specimen','force_lbf'],columns='method',values='ape')
    result=dict(specimens=len(ids),sides=len(sides)//4,observations=len(frame),future_stations=len(d)//4,
                max_quadrature_relative_error=maxerr,max_uniform_scale_relative_change=scaleerr,max_independent_score_gap=check,
                same_force_beats_other=int((piv.same_force<piv.other_force).sum()),global_mean=g.groupby('method').ape.mean().to_dict())
    assert check<1e-10
    (out/'verification.json').write_text(json.dumps(result,indent=2),'utf8')
    return z,piv,result
if __name__=="__main__":
    ap=argparse.ArgumentParser();ap.add_argument("--input",type=Path,default=BASE/'observations.csv');ap.add_argument("--out",type=Path,default=BASE/'results')
    args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    for obj in run(pd.read_csv(args.input),args.out):print(obj)

