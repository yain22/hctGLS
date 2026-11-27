from pathlib import Path
import csv
import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial.hermite import hermgauss

import sys
out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("results")
out.mkdir(parents=True, exist_ok=True)
x, wx=leggauss(160); wx=wx/2
e, we=hermgauss(100); e=e*np.sqrt(2); we=we/np.sqrt(np.pi)
X,E=np.meshgrid(x,e,indexing='ij')
W=wx[:,None]*we[None,:]
logistic=lambda v:1/(1+np.exp(-v))
rows=[]
for case in ['S0_covariates','S1_external_selection','S2_projection','S3_trial_selection','S4_shared_selection']:
    a=2 if case=='S2_projection' else 0
    Y=1+1.5*X+a*(X*X-1/3)+E
    pr=.4+.2*X
    pe=.4-.2*X
    if case=='S1_external_selection': pe=logistic(-.3-.8*X+E)
    if case=='S2_projection': pr=.1+.8*X*X
    if case=='S3_trial_selection': pr=logistic(-.3+.4*X+.8*E)
    if case=='S4_shared_selection':
        pr=(.4+.2*X)*logistic(E); pe=(.4-.2*X)*logistic(E)
    wr=W*pr; wr=wr/wr.sum()
    wext=W*pe; wext=wext/wext.sum()
    for degree in ([1,2] if case=='S2_projection' else [1]):
        z=np.stack([np.ones_like(X),X]+([X*X] if degree==2 else []),axis=-1)
        def coeff(w):
            q=np.einsum('ij,ijk,ijl->kl',w,z,z)
            s=np.einsum('ij,ijk,ij->k',w,z,Y)
            return np.linalg.solve(q,s)
        gu=coeff(W); ge=coeff(wext)
        zt=np.einsum('ij,ijk->k',wr,z)
        mu0=(wr*Y).sum()
        rows.append(dict(scenario=case,degree=degree,mu0=mu0,trial_mean_x=zt[1],trial_mean_x2=(wr*X*X).sum(),trial_selection_rate=(W*pr).sum(),external_selection_rate=(W*pe).sum(),external_raw_mean=(wext*Y).sum(),eta_weighted=zt@gu,delta_weighted=zt@gu-mu0,eta_unweighted=zt@ge,delta_unweighted=zt@ge-mu0,gamma_u=';'.join(map(str,gu)),gamma_raw=';'.join(map(str,ge))))
with (out/'population_truth.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
for r in rows:
    print(r['scenario'],r['degree'],'mu0',round(r['mu0'],7),'delta weighted',round(r['delta_weighted'],7),'delta raw',round(r['delta_unweighted'],7))
assert max(abs(r['delta_weighted']) for r in rows)<.5
assert abs(rows[0]['mu0']-1.25)<1e-10
assert abs(rows[2]['delta_weighted']+.3878787878787879)<1e-10
