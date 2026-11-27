"""Compare group-mean variance divisors on the 20,000 original Gaussian datasets."""
import csv
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path
import sys

import numpy as np
from scipy.special import ndtr, ndtri

HERE = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("results/gaussian")
HERE.mkdir(parents=True, exist_ok=True)
from calibration import calibrate_row

N = (25, 25, 50)
REPS = 20000
B = .5
SD = .5
Z = ndtri(.975)
METHODS = ("Trial only", "Full GLS", "Fixed-$B$ GLS", "Thresholded REML")


def geometry(v):
    vt, vc, ve = v
    s = np.sqrt(vc + ve)
    w = vc / (vc + ve)
    sigma = np.sqrt(vt + vc * ve / (vc + ve))
    return s, w, sigma, w*s/sigma


def bin_keys(v):
    s, _, _, r = geometry(v)
    return np.column_stack((np.ceil(r/.025), np.ceil((B/s)/.25))).astype(int)


def folded_critical(u):
    lo = np.zeros_like(u)
    hi = u + 9
    for _ in range(40):
        mid = (lo+hi)/2
        above = ndtr(mid-u)-ndtr(-mid-u) >= .95
        lo, hi = np.where(above, lo, mid), np.where(above, mid, hi)
    return hi


def covers(means, v, critical, gap):
    vt, vc, ve = v
    s, w, sigma, _ = geometry(v)
    d = means[2]+gap-means[1]
    trial = means[0]-means[1]
    t = d/s
    psi = t.copy()
    tail = np.abs(t)>Z
    psi[tail] = 1/t[tail]
    a = vc/(vc+ve+B**2)
    se = np.sqrt(vt+(1-a)**2*vc+a*a*ve)
    estimates = (trial, trial-w*d, trial-a*d, trial-w*s*psi)
    halfwidths = (Z*np.sqrt(vt+vc), Z*sigma, se*folded_critical(B*a/se), sigma*critical)
    return np.stack([np.abs(x)<=h for x,h in zip(estimates, halfwidths)]).astype(float)


def mcse(x):
    return x.std(ddof=1)/np.sqrt(x.size)


def percent(x, signed=False):
    count = Decimal(int(2*x.sum()))
    value = (100*count/Decimal(2*x.size)).quantize(Decimal(".01"), rounding=ROUND_HALF_UP)
    return format(value, "+.2f" if signed else ".2f")


def main():
    with (HERE/"covariance_stress.csv").open(newline="") as stream:
        reference = {(x["setting"],x["sign"],x["method"]):x for x in csv.DictReader(stream)}
    rng = np.random.default_rng(20261126)
    means, original, unbiased = [], [], []
    for n in N:
        y = rng.normal(scale=SD, size=(REPS,n))
        means.append(y.mean(axis=1))
        original.append(y.var(axis=1,ddof=0)/n)
        unbiased.append(y.var(axis=1,ddof=1)/n)
    known = SD**2/np.array(N)
    vs = (known,original,unbiased)
    keys = [bin_keys(v) for v in vs]
    bins = np.unique(np.vstack(keys),axis=0)
    tasks = [("design_REML_95",i*.025,bins[bins[:,0]==i,1]*.25,".") for i in np.unique(bins[:,0])]
    with ProcessPoolExecutor(max_workers=4) as pool:
        calibrated = list(pool.map(calibrate_row,tasks))
    lookup = {(round(x["critical_r_upper"]/.025),round(x["critical_b_upper"]/.25)):x["critical_value"]
              for rr in calibrated for x in rr}
    critical = [np.array([lookup[tuple(key)] for key in k]) for k in keys]
    results, tab = [], []
    for setting in ("Interior","Boundary"):
        gap = float(reference[setting,"sign average",METHODS[0]]["absolute_gap"])
        flags = np.array([[covers(means,v,c,sign*gap) for v,c in zip(vs,critical)] for sign in (-1,1)])
        for j,method in enumerate(METHODS):
            for label,data in (("negative",flags[0]),("positive",flags[1]),("sign average",flags.mean(axis=0))):
                k,o,u = data[:,j,:]
                x = reference[setting,label,method]
                pair = u-o
                oracle_diff = u-k
                for name, actual in (("coverage_oracle",k.mean()),("coverage_feasible",o.mean()),
                                     ("paired_difference",(o-k).mean()),("paired_mcse",mcse(o-k))):
                    if abs(float(x[name])-actual)>1e-14:
                        raise ValueError("Original paired experiment did not reproduce.")
                results.append(dict(setting=setting,sign=label,method=method,replications=REPS,absolute_gap=gap,
                      coverage_known=k.mean(),coverage_ss_n2=o.mean(),coverage_unbiased=u.mean(),
                      mcse_known=mcse(k),mcse_ss_n2=mcse(o),mcse_unbiased=mcse(u),
                      unbiased_minus_ss_n2=pair.mean(),mcse_unbiased_minus_ss_n2=mcse(pair),
                      unbiased_minus_known=oracle_diff.mean(),mcse_unbiased_minus_known=mcse(oracle_diff)))
                if label == "sign average":
                    fields=[f"{gap:.5f}".rstrip("0") if j==0 else "",method,
                        percent(k),percent(o),percent(u),
                        f"{percent(pair, True)} ({100*mcse(pair):.2f})",
                        f"{percent(oracle_diff, True)} ({100*mcse(oracle_diff):.2f})"]
                    tab.append(" & ".join(fields)+r"\\")
    with (HERE/"covariance_unbiased.csv").open("w",encoding="utf-8",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    table = [r"\begin{tabular}{@{}llrrrrr@{}}\toprule",
             r" & & & \multicolumn{2}{c}{Estimated} & \multicolumn{2}{c}{Corrected minus}\\",
             r"\cmidrule(lr){4-5}\cmidrule(l){6-7}",
             r"Gap & Interval & Known & Original & Corrected & Original (SE) & Known (SE)\\\midrule",
             *tab[:4],r"\midrule",*tab[4:],r"\bottomrule\end{tabular}"]
    (HERE/"covariance_unbiased_table.tex").write_text("\n".join(table)+"\n",encoding="utf-8")
    print("\n".join(tab))


if __name__=="__main__":
    main()
