"""Forecast operations. Inputs are frozen rates or prefix calibrations. No target outcomes."""
import numpy as np

class LogRate:
    """Integral of 1/v when log v is linearly interpolated over crack length."""
    def __init__(self, x, logv, start):
        self.x = np.asarray(x, float)
        self.logv = np.asarray(logv, float)
        self.slope = np.diff(self.logv) / np.diff(self.x)
        self.integral = np.r_[0., np.cumsum(self._segment(np.arange(len(self.slope)), np.diff(self.x)))]
        self.origin = self._absolute(np.asarray(start))
    def _segment(self, idx, length):
        z = -self.slope[idx] * length
        ratio = np.divide(np.expm1(z), z, out=np.ones_like(z,dtype=float), where=np.abs(z)>1e-14)
        return length*np.exp(-self.logv[idx])*ratio
    def _absolute(self, a):
        idx=np.clip(np.searchsorted(self.x, a, side='right')-1, 0, len(self.slope)-1)
        return self.integral[idx]+self._segment(idx, a-self.x[idx])
    def __call__(self, a):
        return self._absolute(np.asarray(a))-self.origin

def integral_power(a,m):
    p=1-m/2
    a=np.asarray(a,dtype=float)
    return np.log(a) if abs(p)<1e-12 else np.power(a,p)/p

class PowerClock:
    def __init__(self,prefix_length,prefix_cycles,m):
        f=integral_power(prefix_length,m)
        dt=np.diff(prefix_cycles)
        self.c=float(np.dot(np.diff(f),dt) / np.dot(dt,dt))
        if self.c<=0:raise ValueError('A positive prefix rate is required')
        self.m=m
        self.origin=f[-1]
    def __call__(self, a):
        return (integral_power(a,self.m)-self.origin)/self.c

def centre_parameters(clocks):
    """Exact Chebyshev centre of three profiles under a mean L1 metric."""
    if clocks.ndim!=2 or len(clocks)!=3 or not np.isfinite(clocks).all():
        raise ValueError('Three finite clocks on a common grid are required')
    median=np.median(clocks,axis=0)
    b=np.mean(np.abs(clocks-median),axis=1)
    order=np.argsort(-b,kind='stable')
    longest,second=order[:2]
    weight=0. if b[longest]==0. else (b[longest]-b[second])/(2*b[longest])
    radius=(b[longest]+b[second])/2
    return int(longest),float(weight),float(radius)

def combine(clocks,branch,weight):
    med=np.median(clocks,axis=0)
    return {'centre':med+weight*(clocks[branch]-med), 'mean_clock':clocks.mean(axis=0),
            'median_clock':med,'end_midpoint':(clocks[0]+clocks[2])/2}

def choose_arrival_clock(curves):
    """Issue one common-grid forecast using candidate curves only.

    Rows 0 and 2 are the designated endpoint updates. The return value contains
    the chosen clock, its actual worst distance on this grid and the rule used.
    """
    curves=np.asarray(curves,dtype=float)
    if curves.ndim!=2 or curves.shape[0]!=3 or curves.shape[1]<2 or not np.isfinite(curves).all():
        raise ValueError('Three finite time curves with at least two shared lengths are required')
    if np.any(np.diff(curves,axis=1)<0):
        raise ValueError('Elapsed arrival time must be nondecreasing')
    low=np.minimum(curves[0],curves[2])
    high=np.maximum(curves[0],curves[2])
    if np.all((low<=curves[1])&(curves[1]<=high)):
        chosen=(curves[0]+curves[2])/2
        rule='endpoint_midpoint'
    else:
        branch,weight,_=centre_parameters(curves)
        median=np.median(curves,axis=0)
        chosen=median+weight*(curves[branch]-median)
        rule='three_clock_centre'
    radius=float(np.mean(abs(curves-chosen),axis=1).max())
    return chosen,radius,rule

def freeze_clock(models,start,end):
    grid=np.linspace(start,end,101)
    curves=np.array([model(grid) for model in models])
    if not (end>start and (np.diff(curves,axis=1)>0).all()):raise ValueError('Non-increasing design clock')
    i,w,r=centre_parameters(curves)
    radius=lambda clock:np.max(np.mean(np.abs(curves-clock),axis=1))
    choices=combine(curves,i,w)
    err=abs(radius(choices['centre'])-r)
    if err>2e-11*max(r,1):raise AssertionError('radius identity')
    return i,w,{k:float(radius(v)) for k,v in choices.items()}

