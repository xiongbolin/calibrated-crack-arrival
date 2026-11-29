"""Finite resistance, continuous candidate enclosure and counterexample checks."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from arrival import LogRate, PowerClock, choose_arrival_clock

def excursion(clocks):
    low=np.minimum(clocks[0],clocks[2])
    high=np.maximum(clocks[0],clocks[2])
    return float(max(0,np.max(low-clocks[1]),np.max(clocks[1]-high)))

def critical_bracket(models,start,stop):
    """Max excess outside the endpoint envelope, allowing the endpoints to exchange order."""
    knots=np.unique(np.concatenate(([start,stop],*[m.x[(m.x>start)&(m.x<stop)] for m in models])))
    # Match the rate model's end-segment extrapolation if the inferred start
    # falls outside the first pair of stored knots.
    def log_values(m):
        j=np.clip(np.searchsorted(m.x,knots,side='right')-1,0,len(m.slope)-1)
        return m.logv[j]+m.slope[j]*(knots-m.x[j])
    lograte=np.array([log_values(m) for m in models])
    special=[knots]
    for j,k in combinations(range(3),2):
        diff=lograte[j]-lograte[k]
        cross=np.flatnonzero(diff[:-1]*diff[1:]<0)
        stationary=knots[cross]+np.diff(knots)[cross]*diff[cross]/(diff[cross]-diff[cross+1])
        special.append(stationary)
        if (j,k)==(0,2):
            partition=np.unique(np.concatenate([knots,stationary]))
            separation=models[0](partition)-models[2](partition)
            for n in np.flatnonzero(separation[:-1]*separation[1:]<0):
                root=brentq(lambda x:float(models[0](x)-models[2](x)),partition[n],partition[n+1],xtol=1e-14)
                special.append([root])
    crit=np.unique(np.concatenate(special))
    values=np.array([m(crit) for m in models])
    return excursion(values),len(crit)

def station_scores(endpoints,reference):
    low=endpoints.min(axis=0);high=endpoints.max(axis=0)
    # This tolerance only absorbs floating-point evaluation at equality.
    eps=128*np.finfo(float).eps*np.maximum(1,np.maximum(abs(reference),np.maximum(abs(low),abs(high))))
    inside=(reference>=low-eps)&(reference<=high+eps)
    return len(inside),int(inside.sum()),bool(inside.all())

def control_test():
    b=np.log(2.)
    plus=np.expm1(b)/b-1.
    minus=1.+np.expm1(-b)/b
    a=.2001;end=.2099
    pivot=a+(end-a)*minus/(plus+minus)
    knots=np.array([0,a,(a+pivot)/2,pivot,(pivot+end)/2,end,1])
    baseline=LogRate([0,1],[0,0],0)
    bump=LogRate(knots,[0,0,-b,0,b,0,0],0)
    # The upper endpoint of the causal interval may be identical to its lower one.
    models=[baseline,bump,baseline]
    x=np.linspace(0,1,101);e,_=critical_bracket(models,0,1)
    coarse=excursion(np.array([m(x) for m in models]))
    dense_x=np.linspace(a,end,10001)
    dense=excursion(np.array([m(dense_x) for m in models]))
    assert coarse<1e-13 and e>1e-4 and abs(e-dense)<1e-8
    # The two endpoint clocks cross inside a log-rate segment. Using the endpoints
    # themselves as the third curve must give zero excursion on the whole interval.
    other=LogRate([0,.3,1],[.5,-.5,-.5],0)
    for inner in (other,baseline):
        e0,_=critical_bracket([baseline,inner,other],0,1)
        assert e0<1e-12
    profiles=np.array([[0.,1.,4.,6.],[0.,2.,5.,12.],[0.,3.,4.,7.]])
    choice,radius,rule=choose_arrival_clock(profiles)
    midpoint=(profiles[0]+profiles[2])/2
    cost=float(abs(profiles-midpoint).mean(axis=1).max())
    assert rule=='three_clock_centre' and abs(radius-1)<1e-12 and abs(cost-1.625)<1e-12
    return {'grid_excursion':coarse,'continuous_excursion':e,'dense_crosscheck':dense,
            'crossing_control_rule':rule,'crossing_control_radius':radius,'endpoint_midpoint_radius':cost}

def verify_resistance_ratio(matrix):
    """Independent quadrature of the finite ratio for the recorded prefix durations."""
    from scipy.integrate import quad
    table=pd.read_csv(matrix)
    a=table.crack_mm.to_numpy();worst=0.;tested=0;min_separation=np.inf
    for pref in ([9,11,13],[9,13,17]):
        cuts=np.searchsorted(a,pref);p=np.array(pref,dtype=float)
        # Evaluate the resistance average independently of integral_power().
        rprefix={m:np.array([quad(lambda x:x**(-m/2),l,h)[0] for l,h in zip(p[:-1],p[1:])]) for m in (3.,3.25,3.5,3.75,4.)}
        future=a[a>p[-1]]
        resistance={m:np.array([quad(lambda x:x**(-m/2),p[-1],h)[0] for h in future]) for m in rprefix}
        for col in table.columns[1:]:
            cycles=table[col].to_numpy()[cuts];dt=np.diff(cycles)
            base=PowerClock(p,cycles,3.)(future)
            previous=base
            for m in (3.25,3.5,3.75,4.):
                computed=PowerClock(p,cycles,m)(future)
                ratio=(resistance[m]/resistance[3.])*(dt@rprefix[3.])/(dt@rprefix[m])
                worst=max(worst,float(np.max(abs(computed/base-ratio))))
                min_separation=min(min_separation,float(np.min(previous-computed)))
                previous=computed;tested+=len(future)
    assert worst<2e-12 and min_separation>0
    return dict(stations_and_exponent_pairs=tested,max_absolute_ratio_difference=worst,
                smallest_ordered_separation_cycles=min_separation)
