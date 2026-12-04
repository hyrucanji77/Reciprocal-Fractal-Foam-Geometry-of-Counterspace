"""High-precision cross-check for response blocks below an unstructured error scale.

All modal integrals and complete window subsolves are obtained at 90 decimal
digits from primitive temporal face and spatial Fourier stencils. The norm
of each block is computed by double SVD after scaling by its maximum absolute
entry. No whole interval dense inverse is formed.
"""
import csv
import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import svdvals


HERE = Path(__file__).resolve().parent


def mode_block(nx, N, m, a, D, early, late):
    angle = 2 * mp.pi * m / nx
    sine, c = mp.sin(angle), mp.cos(angle)
    neighbor_mean = (1+2*c)/3
    Co, Fo = a*nx/N, D*nx**2/N
    adv = 1 - mp.exp(-mp.j*angle)
    center = Co*adv + Fo*16*mp.sin(angle/2)**2/3
    spatial_gradient = mp.j*Co*adv*sine/2 - Fo*sine**2/3
    weights = [mp.mpf(1)/N]*(N+1)
    weights[0] /= 2
    weights[-1] /= 2
    A = [{} for _ in range(N+1)]
    def add(n,k,value):
        A[n][k] = A[n].get(k,0)+value
    for n in range(N):
        face = ({0:mp.mpf('0.5'),1:neighbor_mean/2} if n==0
                else {n:1,n-1:-neighbor_mean/4,n+1:neighbor_mean/4})
        for k,val in face.items():
            add(n,k,val)
            add(n+1,k,-val)
    add(N,N,1)
    for n in range(N+1):
        neighbors = range(max(0,n-1),min(N,n+1)+1)
        add(n,n,weights[n]*N*center)
        for k in neighbors:
            add(n,k,weights[n]*N*spatial_gradient/len(neighbors))
    # Banded Gaussian elimination with an explicitly checked nonzero pivot.
    # All right-hand sides are unit vectors for the future-window mass coordinates.
    B = [[mp.mpf(0) for k in late] for n in range(N+1)]
    for i,k in enumerate(late):
        B[k][i] = mp.sqrt(weights[k])
    for n in range(N+1):
        pivot = A[n][n]
        if not abs(pivot)>mp.mpf('1e-60'):
            raise ArithmeticError(f"unusable high-precision pivot at {n}")
        for j in range(n+1,min(n+3,N+1)):
            factor = A[j].pop(n,0)/pivot
            if factor:
                for k,v in A[n].items():
                    if k>n: add(j,k,-factor*v)
                B[j] = [x-factor*y for x,y in zip(B[j],B[n])]
    for n in range(N,-1,-1):
        for k,v in A[n].items():
            if k>n: B[n] = [x-v*y for x,y in zip(B[n],B[k])]
        B[n] = [v/A[n][n] for v in B[n]]
    block = [[mp.sqrt(weights[n])*x for x in B[n]] for n in early]
    scale = max(abs(x) for row in block for x in row)
    if not scale: return 0.
    unit = np.array([[complex(x/scale) for x in row] for row in block])
    return float(scale)*svdvals(unit)[0]


def run():
    cfg=json.loads((HERE/"fv_response_config.json").read_text())
    source = HERE/"data"/"response_operator.csv"
    with source.open() as f:
        raw=list(csv.DictReader(f))
    results=[]
    with mp.workdps(90):
        a,D=(mp.mpf(str(cfg[k])) for k in ("speed","diffusivity"))
        for row in raw:
            target=float(row["whole_block_norm"])
            if row["scheme"]!="upwind" or target>float(row["absolute_response_roundoff_scale"]):
                continue
            nx,N = int(row["nx"]),int(row["N"])
            # Exact face coordinates in rational time.
            lo,hi = (mp.mpf(str(x)) for x in cfg["window_edges"])
            early=[n for n in range(N+1) if min(1,mp.mpf(2*n+1)/(2*N))<=lo]
            late=[n for n in range(N+1) if max(0,mp.mpf(2*n-1)/(2*N))>=hi]
            values=[mode_block(nx,N,m,a,D,early,late) for m in range(nx//2+1)]
            high=max(values)
            results.append({"nx":nx,"N":N,"solve_decimal_digits":90,
                            "dominant_fourier_index":int(np.argmax(values)),
                            "complete_block_norm":high,
                            "double_result":target,"relative_difference":abs(target-high)/high})
    with (HERE/"data"/"response_precision.csv").open("w",newline="") as out:
        fields=["nx","N","solve_decimal_digits","dominant_fourier_index",
                "complete_block_norm","double_result","relative_difference"]
        w=csv.DictWriter(out,fieldnames=fields);w.writeheader();w.writerows(results)
    if any(r["relative_difference"]>1e-10 for r in results):
        raise RuntimeError("Double and high precision checks disagree.")
    print("Targeted high-precision complete blocks:",len(results))


if __name__=="__main__":
    run()
