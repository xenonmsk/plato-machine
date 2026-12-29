"""Sensitivity to event time, with and without the regularized clock."""
from pathlib import Path
import json
import numpy as np
from regularized import flights, seeds


def finite_difference(candidate):
    # A nonsymmetric input avoids any constrained symmetric speed override.
    d=json.loads(candidate.read_bytes())
    seed=seeds._Seed(np.array([-1.,1.,d['seed']['vx'],d['seed']['vy']]),
        float(d['energy']),d['seed']['T']/4,1,True)
    X=np.array(d['arcs'])[:,:4]
    q,l,z=flights(seed,X,'sample')
    j,leg=np.unravel_index(np.argmin(q[:,:,21]),q.shape[:2])
    x=X[j:j+1,:]
    q,l,z=flights(seed,x,'full')
    q2,l2,z2=flights(seed,x,'full',threshold=.04,factor=.7)
    def variation(g,h):return float(np.max(abs(g-h)/np.maximum(1.,abs(g))))
    G=np.concatenate([q[0,:,4:20].reshape(2,4,4),z[0,:,None,9:13]],axis=1)
    G2=np.concatenate([q2[0,:,4:20].reshape(2,4,4),z2[0,:,None,9:13]],axis=1)
    dG=variation(G,G2)
    dq=variation(q[0,:,[0,1,2,3,20]],q2[0,:,[0,1,2,3,20]])
    if not dG<1e-10 or not dq<1e-12 or not np.array_equal(l,l2):
        raise ValueError('step-size and chart change')
    def fd(h):
        V=np.vstack([np.eye(4),-np.eye(4)])
        y,_,_=flights(seed,x+V*h,'sample',threshold=.08)
        cols=y[:,:,[0,1,2,3,20]]
        return np.moveaxis((cols[:4]-cols[4:])/(2*h),0,-1)
    h=2.**-24
    rich=(4*fd(h/2)-fd(h))/3
    drift=variation(G,rich)
    dclock=variation(G[:,4,:],rich[:,4,:])
    omitted=variation(G[:,4,:],z[0,:,16:20])
    if not (drift<1e-5 and dclock<1e-5 and omitted>1e-3):raise ValueError((drift,dclock,omitted))
    return dict(candidate=d['id'],node=int(j),leg=int(leg),min_r=float(q[0,leg,21]),
        full_event_gradient=G[leg,4,:].tolist(),without_lc_clock=z[0,leg,16:20].tolist(),
        finite_difference=rich[leg,4,:].tolist(),scaled_gap=drift,clock_scaled_gap=dclock,
        negative_control_gap=omitted,changed_chart_derivative_gap=dG,changed_chart_state_gap=dq)

if __name__ == "__main__":
    for path in sorted((Path(__file__).resolve().parents[1]/"records").glob("*.jsonl")):
        print(json.dumps(finite_difference(path),sort_keys=True),flush=True)
