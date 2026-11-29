"""Recalculate the published curve-ordering and accuracy comparisons from author-derived tables."""
from pathlib import Path
from hashlib import sha256
import argparse,json,numpy as np,pandas as pd
from scipy.integrate import quad
from arrival import centre_parameters,combine
from finite_test import critical_bracket, control_test, verify_resistance_ratio

def audit(root,measured_input=None):
    for line in (root/"SHA256SUMS.txt").read_text().splitlines():
        expected,name=line.split("  ",1)
        assert sha256((root/name).read_bytes()).hexdigest()==expected,name
    d=pd.read_csv(root/"data/enclosure.csv")
    fe=d[~d.view.str.startswith("V")]
    assert len(fe)==12000 and fe.candidate_bracket.all()
    result={}
    for view,grp in d.loc[~d.late].groupby("view"):
        rate=(grp.reference_inside/grp.scored_stations).mean()*100
        n=int((grp.reference_inside==grp.scored_stations).sum())
        result[view]=[len(grp),round(rate,2),n]
    assert result==dict(closure128=[2700,52.24,963],domain128=[2700,64.23,944],radial_common=[2700,28.66,319],radial_fine=[2700,46.13,949],V13=[48,61.89,0],V17=[48,82.28,3])
    g=pd.read_csv(root/"data/update_contrasts.csv").query("scope=='main'")
    rr=[100*(1-g[k+"_half_blend_mm"].mean()/g[k+"_response_only_mm"].mean()) for k in ("common","fine")]
    shares=[100*g[x].mean()/g.reversal_mm.mean() for x in ("contrast_start_share_mm","contrast_C_share_mm")]
    assert np.allclose(rr,[-17.80,52.02],atol=.006) and np.allclose(shares,[68.13,31.87],atol=.006)
    perf=pd.read_csv(root/"data/holdout_errors.csv").groupby(["stage","method"]).remaining_pct.mean().unstack()
    assert np.allclose(perf.relative_median,[8.93,7.28],atol=.005) and np.allclose(perf.physics_residual_GP,[8.91,7.31],atol=.005)
    nasa=pd.read_csv(root/"data/joint_observer_scores.csv")
    assert (nasa.query("interface=='original'").inferred_increment_mm<0).all()
    assert np.isclose(nasa.query("interface=='segmented' and case=='T7'").future_MAE_mm.iloc[0],1.88,atol=.01)
    assert nasa.query("interface=='segmented' and case=='T8'").future_MAE_mm.isna().all()
    m=pd.read_csv(root/"data/crossing_control.csv")[["response_only","half_blend","full_joint"]].to_numpy().T
    i,w,rad=centre_parameters(m); res=combine(m,i,w)
    residual=[np.mean(np.abs(m-res[key]),axis=1).max() for key in ("end_midpoint","centre")]
    assert np.allclose(residual,[1.625,1.0])
    # Exact finite ratio with general positive, nonhomogeneous growth shapes, unequal prefix durations.
    q1=lambda x:1.2+0.3*x*x
    q2=lambda x:q1(x)*np.exp(.16*x+.03*x*x)
    times=np.array([2.1,4.5]);ends=(.12,.31,.76)
    I=lambda q,a,b:quad(lambda x:1/q(x),a,b)[0]
    prefix=lambda q:times@np.array([I(q,a,b) for a,b in zip(ends[:-1],ends[1:])])
    coeff=lambda q:prefix(q)/(times@times)
    err=0.
    for a in np.linspace(.8,2.25,45):
        lhs=(I(q2,ends[-1],a)/coeff(q2))/(I(q1,ends[-1],a)/coeff(q1))
        meanr=quad(lambda x:(q1(x)/q2(x))/q1(x),ends[-1],a)[0]/I(q1,ends[-1],a)
        rhs=meanr*prefix(q1)/prefix(q2)
        err=max(err,abs(lhs-rhs));assert lhs<1.
    assert err<1e-12
    checks=control_test()
    report=dict(enclosure=result,fine_radial_effect_pct=rr,start_and_coefficient_shares_pct=shares,crossing_radii=residual,non_power_law_error=err,interval_controls=checks)
    if measured_input:report["measured_equation_3"]=verify_resistance_ratio(measured_input)
    return report
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--virkler",type=Path,help="Working matrix reconstructed by restore_virkler.py")
    print(json.dumps(audit(Path(__file__).resolve().parent,p.parse_args().virkler),indent=2))

