"""Compute guarded Gaussian critical values for the five adaptive rules.

Run python/calibration.py [results directory] [workers] after run_simulation.R.
Critical values use known-covariance calibration and fitted scales in the simulation.
"""
from pathlib import Path
import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.special import ndtr, log_ndtr, logsumexp
from scipy.optimize import minimize_scalar, brentq
from scipy.interpolate import PchipInterpolator
from numpy.polynomial.legendre import leggauss

DT = .01
ORDER = 16
ALPHA = .05
NUMERICAL_PROBABILITY_MARGIN = 2e-6
NUMERICAL_CRITICAL_MARGIN = 2e-5


def eb_cutoff(t):
    if t <= 1:
        return np.inf
    def negative_log_density(logc):
        c = np.exp(logc)
        return -(logc-np.log(2)+c*c/2 + logsumexp(
            [-c*t+log_ndtr(t-c), c*t+log_ndtr(-t-c)]))
    # Only c<t changes the fitted point. The boundary c=infinity also gives psi=t.
    result = minimize_scalar(negative_log_density, bounds=(-14,np.log(max(5,2*t))),
                             method='bounded', options={'xatol':1e-12})
    finite = -result.fun
    boundary = -.5*t*t-.5*np.log(2*np.pi)
    return float(np.exp(result.x)) if finite > boundary else np.inf


def build_eb_table(folder, maximum):
    threshold = brentq(lambda t: eb_cutoff(t)-t,1.4,1.5,xtol=1e-12)
    tail = np.linspace(threshold,maximum,int(np.ceil((maximum-threshold)/.002))+1)
    # Interpolate only the smooth tail. Across the central-to-tail kink PCHIP
    # would force a zero derivative and distort the first tail interval.
    x = tail
    y = np.concatenate(([threshold],np.array([min(t,eb_cutoff(t)) for t in tail[1:]])))
    np.savez(folder/'eb_psi_table.npz',x=x,y=y,threshold=threshold)
    curve = PchipInterpolator(x,y)
    check = np.concatenate((np.linspace(threshold,maximum,401),
                            threshold+np.array([1e-6,1e-5,1e-4,.001])))
    exact = np.array([min(t,eb_cutoff(t)) for t in check])
    error = float(np.max(np.abs(curve(check)-exact)))
    assert error < 2e-6, error
    return {'eb_threshold':threshold,'eb_interpolation_max_checked_error':error}


def rule_parameters(method, folder):
    if method=='design_L1_1345': return 1.345,None
    if method=='design_L1_196': return 1.96,None
    if method=='design_REML': return 1.,None
    if method=='design_REML_95': return 1.959963984540054,None
    if method=='design_L1_EB':
        d=np.load(folder/'eb_psi_table.npz')
        return float(d['threshold']),PchipInterpolator(d['x'],d['y'])
    raise ValueError(method)


def eta_values(u, method, cutoff, eb):
    if method.startswith('design_L1_') and method!='design_L1_EB':
        return u-np.clip(u,-cutoff,cutoff)
    if method in ['design_REML','design_REML_95']:
        psi=np.array(u,copy=True)
        outside=np.abs(u)>cutoff
        psi[outside]=1/u[outside]
        return u-psi
    eta=np.zeros_like(u)
    outside=np.abs(u)>cutoff
    eta[outside]=u[outside]-np.sign(u[outside])*eb(np.abs(u[outside]))
    return eta


def quadrature(method, bound, folder, order=ORDER):
    cutoff,eb=rule_parameters(method,folder)
    limit=bound+10.
    # Split every two units and at each rule's central threshold. This handles
    # the thresholded REML jump without integrating across it.
    breaks=np.concatenate((np.linspace(-limit,-cutoff,int(np.ceil((limit-cutoff)/2))+1),
                           np.linspace(cutoff,limit,int(np.ceil((limit-cutoff)/2))+1)))
    base,weights=leggauss(order)
    nodes=[];qweights=[]
    for a,b in zip(breaks[:-1],breaks[1:]):
        if a==-cutoff and b==cutoff: continue
        nodes.extend((a+b)/2+(b-a)/2*base)
        qweights.extend((b-a)/2*weights)
    u=np.array(nodes);w=np.array(qweights)
    return cutoff,u,w,eta_values(u,method,cutoff,eb)


def coverage_factory(method,r,bound,folder,t,order=ORDER):
    cutoff,u,w,eta=quadrature(method,bound,folder,order)
    t=np.atleast_1d(t)
    central=ndtr(cutoff-t)-ndtr(-cutoff-t)
    masses=np.exp(-.5*(u[None,:]-t[:,None])**2)/np.sqrt(2*np.pi)*w
    shift=r*(t[:,None]-eta[None,:])
    def probability(c):
        c=np.broadcast_to(np.asarray(c),t.shape)
        middle=(ndtr(c-r*t)-ndtr(-c-r*t))*central
        tails=np.sum(masses*(ndtr(c[:,None]-shift)-ndtr(-c[:,None]-shift)),axis=1)
        return middle+tails
    return probability


def calibrate_row(task):
    for order in (ORDER, 2*ORDER, 4*ORDER, 8*ORDER):
        rows = calibrate_at_order(task, order)
        if all(row['refined_coverage_at_grid_critical'] >= row['coverage_target'] - 1e-6
               for row in rows):
            return rows
    method, ratio, bounds, _ = task
    raise ArithmeticError(f'Quadrature did not verify {method}, ratio={ratio}, bounds={bounds}.')


def calibrate_at_order(task, order):
    method,r,bounds,folder_string=task
    folder=Path(folder_string)
    maximum=max(bounds)
    t=np.arange(int(round(maximum/DT))+1)*DT
    probability=coverage_factory(method,r,maximum,folder,t,order)
    # A nearest t-grid point is at distance <=h. Moving the normal T law by h
    # changes any event probability by at most TV=2Phi(h/2)-1. Enlarging the
    # critical value by r*h also covers the deterministic r*t displacement.
    # This guard applies even to the discontinuous thresholded REML rule.
    h=DT/2
    tv=2*ndtr(h/2)-1
    target=1-ALPHA+tv+NUMERICAL_PROBABILITY_MARGIN
    low=np.zeros_like(t)
    high=np.full_like(t,3+r*(maximum+5))
    assert np.all(probability(high)>target)
    for _ in range(30):
        mid=(low+high)/2
        enough=probability(mid)>=target
        high=np.where(enough,mid,high)
        low=np.where(enough,low,mid)
    result=[]
    for bound in sorted(bounds):
        n=int(round(bound/DT))+1
        worst=int(np.argmax(high[:n]))
        grid_value=float(high[worst])
        value=grid_value+r*h+NUMERICAL_CRITICAL_MARGIN+2e-6*r
        # Independent doubled-order check at the least favorable grid point.
        refined=coverage_factory(method,r,maximum,folder,np.array([t[worst]]),2*order)
        achieved=float(refined(grid_value)[0])
        result.append(dict(method=method,critical_r_upper=r,critical_b_upper=bound,
                           critical_value=value,grid_critical=grid_value,
                           worst_grid_t=float(t[worst]),coverage_target=target,
                           refined_coverage_at_grid_critical=achieved,
                           t_grid_step=DT,t_grid_tv_guard=float(tv),
                           deterministic_critical_guard=r*h,
                           quadrature_order=order))
    return result


def main():
    label=sys.argv[1] if len(sys.argv)>1 else 'results'
    workers=int(sys.argv[2]) if len(sys.argv)>2 else 4
    folder=Path(label).resolve()
    bins=list(csv.DictReader((folder/'critical_bins.csv').open()))
    grouped={}
    for row in bins:
        key=(row['method'],round(float(row['critical_r_upper']),10))
        grouped.setdefault(key,set()).add(float(row['critical_b_upper']))
    maximum=max(float(row['critical_b_upper']) for row in bins)
    started=time.time()
    diagnostics=build_eb_table(folder,maximum+10.01)
    tasks=[(method,r,sorted(bounds),str(folder)) for (method,r),bounds in sorted(grouped.items())]
    rows=[]
    with ProcessPoolExecutor(max_workers=workers) as executor:
        for i,result in enumerate(executor.map(calibrate_row,tasks),1):
            rows.extend(result)
            if i%20==0: print(f'Calibrated {i}/{len(tasks)} rule/ratio groups',flush=True)
    with (folder/'critical_values.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    diagnostics.update(dict(groups=len(tasks),bins=len(rows),elapsed_seconds=time.time()-started,
                            t_step=DT,grid_guard='normal total variation plus deterministic shift',
                            covariance='treated as known in calibration; estimated in simulation'))
    (folder/'calibration_metadata.json').write_text(json.dumps(diagnostics,indent=2))
    print(json.dumps(diagnostics),flush=True)


if __name__=='__main__': main()
