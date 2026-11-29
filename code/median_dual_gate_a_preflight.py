#!/usr/bin/env python3
"""Gate-A verification for 4-D median-dual edge geometry.

Constructs a simplicial 4-ball as the cone from the origin to the 16 tetrahedral
facets of the four-dimensional cross-polytope.  It evaluates:
  * direct median-dual nodal hypervolumes,
  * edge-associated directed-hyperarea vectors with the published boundary correction,
  * the edge hypervolume identity,
  * antisymmetry, and
  * nodal closure using n_B/4 versus the obsolete n_B/5 update.

The test is repeated on the regular mesh and a fixed nonsingular affine distortion.
This is a numerical-geometry verification, not a physical TCGS test.
"""
from __future__ import annotations

import csv
import hashlib
import json
from itertools import product
from pathlib import Path
from typing import Iterable

import numpy as np

HERE = Path(__file__).resolve().parents[1]


def cross_polytope_ball(transform: np.ndarray | None = None) -> tuple[np.ndarray, list[tuple[int,...]], list[tuple[int,...]]]:
    """Return vertices, oriented-unchecked pentatopes, and boundary tetrahedra."""
    pts = [np.zeros(4)]
    lookup: dict[tuple[int,int], int] = {}
    for axis in range(4):
        for sign in (+1, -1):
            v = np.zeros(4); v[axis] = sign
            lookup[(axis, sign)] = len(pts)
            pts.append(v)
    points = np.asarray(pts, dtype=float)
    boundary: list[tuple[int,...]] = []
    cells: list[tuple[int,...]] = []
    for signs in product((+1,-1), repeat=4):
        facet = tuple(lookup[(axis, signs[axis])] for axis in range(4))
        boundary.append(facet)
        cells.append((0,) + facet)
    if transform is not None:
        points = points @ np.asarray(transform, dtype=float).T
    return points, cells, boundary


def simplex_volume(points: np.ndarray, cell: Iterable[int]) -> float:
    ids = list(cell)
    base = points[ids[0]]
    mat = np.stack([points[i]-base for i in ids[1:]], axis=1)
    return abs(float(np.linalg.det(mat))) / 24.0


def face_normal(points: np.ndarray, face: Iterable[int], reference: np.ndarray, *, toward_reference: bool) -> np.ndarray:
    """Normal of a tetrahedral 3-face in R4, magnitude equal to its 3-volume.

    If toward_reference is True, orient toward reference; otherwise orient away from it.
    """
    ids = list(face)
    q0 = points[ids[0]]
    rows = np.stack([points[i]-q0 for i in ids[1:]], axis=0)  # 3x4
    gram = rows @ rows.T
    volume3 = np.sqrt(max(float(np.linalg.det(gram)), 0.0)) / 6.0
    _, _, vh = np.linalg.svd(rows, full_matrices=True)
    unit = vh[-1]
    unit /= np.linalg.norm(unit)
    dot = float((reference-q0) @ unit)
    if toward_reference:
        if dot < 0: unit = -unit
    else:
        if dot > 0: unit = -unit
    return volume3 * unit


def opposite_face_normal(points: np.ndarray, cell: tuple[int,...], j: int) -> np.ndarray:
    face = tuple(v for v in cell if v != j)
    # Orient from j toward the opposite face.
    return face_normal(points, face, points[j], toward_reference=False)


def boundary_outward_normal(points: np.ndarray, face: tuple[int,...], interior_point: np.ndarray) -> np.ndarray:
    # Outward means away from an interior point.
    return face_normal(points, face, interior_point, toward_reference=False)


def edges_of(simplex: Iterable[int]):
    ids=sorted(simplex)
    for a in range(len(ids)):
        for b in range(a+1,len(ids)):
            yield ids[a],ids[b]


def run_mesh(name: str, points: np.ndarray, cells: list[tuple[int,...]], boundary: list[tuple[int,...]]) -> tuple[dict, list[dict]]:
    npts=len(points)
    cell_volumes=np.array([simplex_volume(points,c) for c in cells])
    domain_volume=float(cell_volumes.sum())
    V_direct=np.zeros(npts)
    for c,v in zip(cells,cell_volumes):
        for j in c: V_direct[j]+=v/5.0

    edge_to_cells: dict[tuple[int,int], list[tuple[int,...]]] = {}
    for c in cells:
        for e in edges_of(c): edge_to_cells.setdefault(e,[]).append(c)
    edge_to_boundary: dict[tuple[int,int], list[tuple[int,...]]] = {}
    for b in boundary:
        for e in edges_of(b): edge_to_boundary.setdefault(e,[]).append(b)

    interior = points[0]
    bnorm={b:boundary_outward_normal(points,b,interior) for b in boundary}
    nedge: dict[tuple[int,int], np.ndarray] = {}
    nedge_reverse: dict[tuple[int,int], np.ndarray] = {}
    for e, incells in edge_to_cells.items():
        j,k=e
        n_jk=np.zeros(4)
        n_kj=np.zeros(4)
        for c in incells:
            # Compute both ordered directions independently from the opposite-face formula.
            n_jk += opposite_face_normal(points,c,j)/10.0
            n_kj += opposite_face_normal(points,c,k)/10.0
        for b in edge_to_boundary.get(e,[]):
            # The published outward boundary correction belongs to each ordered formula.
            n_jk += bnorm[b]/20.0
            n_kj += bnorm[b]/20.0
        nedge[e]=n_jk
        nedge_reverse[e]=n_kj

    # Edge hypervolume reconstruction, using each ordered direction independently.
    V_edge=np.zeros(npts)
    orientation_dots=[]
    for (j,k),n in nedge.items():
        nrev=nedge_reverse[(j,k)]
        ejk=points[k]-points[j]
        orientation_dots.extend([float(ejk@n),float((-ejk)@nrev)])
        V_edge[j]+=float(ejk@n)/8.0
        V_edge[k]+=float((-ejk)@nrev)/8.0

    # Nodal closure with the published n_B/4 and obsolete n_B/5.
    a4=np.zeros((npts,4)); a5=np.zeros((npts,4))
    for (j,k),n in nedge.items():
        a4[j]+=n; a4[k]-=n; a5[j]+=n; a5[k]-=n
    for b,nB in bnorm.items():
        for j in b:
            a4[j]+=nB/4.0
            a5[j]+=nB/5.0

    # Dimensionless normalization scales.
    vmax=max(float(np.max(np.abs(V_direct))),1e-300)
    edge_scale=max(max(float(np.linalg.norm(n)) for n in nedge.values()),1e-300)
    node_scale=np.zeros(npts)
    for (j,k),n in nedge.items():
        nn=float(np.linalg.norm(n)); node_scale[j]+=nn; node_scale[k]+=nn
    for b,nB in bnorm.items():
        nn=float(np.linalg.norm(nB))/4.0
        for j in b: node_scale[j]+=nn
    node_denom=max(float(np.max(node_scale)),1e-300)

    eps_V=float(np.max(np.abs(V_edge-V_direct))/vmax)
    eps_anti=0.0
    for e,n in nedge.items():
        nrev=nedge_reverse[e]
        eps_anti=max(eps_anti,float(np.linalg.norm(n+nrev))/edge_scale)
    eps_node_4=float(np.max(np.linalg.norm(a4,axis=1))/node_denom)
    eps_node_5=float(np.max(np.linalg.norm(a5,axis=1))/node_denom)
    total_dual_error=abs(float(V_direct.sum())-domain_volume)/max(domain_volume,1e-300)

    rows=[]
    for j in range(npts):
        rows.append({
            'mesh':name,'node':j,'is_boundary':int(j!=0),
            'V_direct':float(V_direct[j]),'V_edge':float(V_edge[j]),
            'V_relative_error':float(abs(V_edge[j]-V_direct[j])/max(abs(V_direct[j]),1e-300)),
            'closure_norm_nB_over_4':float(np.linalg.norm(a4[j])),
            'closure_norm_nB_over_5':float(np.linalg.norm(a5[j])),
        })

    summary={
        'mesh':name,
        'vertices':npts,
        'pentatopes':len(cells),
        'boundary_tetrahedra':len(boundary),
        'edges':len(nedge),
        'domain_hypervolume':domain_volume,
        'sum_dual_hypervolumes':float(V_direct.sum()),
        'epsilon_V':eps_V,
        'epsilon_anti':eps_anti,
        'epsilon_node_nB_over_4':eps_node_4,
        'epsilon_node_nB_over_5':eps_node_5,
        'total_dual_volume_relative_error':total_dual_error,
        'minimum_edge_orientation_dot':float(min(orientation_dots)),
        'maximum_edge_orientation_dot':float(max(orientation_dots)),
    }
    return summary,rows


def main() -> None:
    A=np.array([
        [1.00, 0.22,-0.10, 0.05],
        [0.04, 0.87, 0.18,-0.08],
        [0.12,-0.03, 1.15, 0.15],
        [-0.05,0.09, 0.07, 0.92],
    ])
    if np.linalg.det(A)<=0: raise RuntimeError('Affine transform must preserve orientation')
    tests=[('regular_16_cell',None),('affine_skew_16_cell',A)]
    summaries=[]; rows=[]
    for name,T in tests:
        p,c,b=cross_polytope_ball(T)
        s,r=run_mesh(name,p,c,b); summaries.append(s); rows.extend(r)
        print(json.dumps(s,indent=2))

    out_json=HERE/'data'/'median_dual_gate_a_preflight.json'
    out_csv=HERE/'data'/'median_dual_gate_a_nodes.csv'
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summaries,indent=2),encoding='utf-8')
    with out_csv.open('w',newline='',encoding='utf-8') as fh:
        w=csv.DictWriter(fh,fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    digest=hashlib.sha256(out_json.read_bytes()).hexdigest()
    print(f'Wrote {out_json} (sha256 {digest}) and {out_csv}')

if __name__=='__main__': main()
