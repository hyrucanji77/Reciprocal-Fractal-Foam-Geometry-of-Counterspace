"""Construct a bounded-L2 witness for the central scheme's earlier response.

Run python central_witness.py from any directory to write data/central_witness.csv.
The complete central FV system is solved on its spatially uniform Fourier mode.
The independent forcing construction uses only the four-point face stencil.
"""
import csv
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import splu

from fv_system import mode_matrix, time_weights


EARLY_END = 0.25
LATE_START = 0.75
SLABS = (258, 514, 1026, 2050, 4098)
# These ramps stay fixed in physical time along every listed refinement.
RAMPS = ((25 / 32, 31 / 32), (49 / 64, 63 / 64), (97 / 128, 127 / 128))


def witness(n_steps, start, stop):
    dt = 1.0 / n_steps
    t = np.arange(n_steps + 1) * dt
    weights = time_weights(n_steps, dt)
    dual_faces = np.r_[0.0, (t[:-1] + t[1:]) / 2.0, 1.0]
    early = dual_faces[1:] <= EARLY_END + 1e-14
    late = dual_faces[:-1] >= LATE_START - 1e-14
    assert np.isclose(weights[early].sum(), EARLY_END)
    assert np.isclose(weights[late].sum(), 1.0 - LATE_START)

    rho = 3.0 - 2.0 * np.sqrt(2.0)
    n = np.arange(n_steps + 1)
    carrier = np.where(n % 2 == 0, 1.0, -1.0) + rho**n
    envelope = np.clip((stop - t) / (stop - start), 0.0, 1.0)
    exact_state = carrier * envelope

    # Interior F_i(v)=(-v_{i-1}+5v_i+5v_{i+1}-v_{i+2})/8.
    # F_i(carrier)=0, so subtract a common envelope value in each face.
    # This evaluates the discrete product without cancellation on constant
    # plateaux. The first one-sided face vanishes by the boundary-layer term
    # rho**n, and the last one-sided face and outflux vanish by construction.
    assert np.all(envelope[:3] == 1.0) and np.all(envelope[-3:] == 0.0)
    flux = np.zeros(n_steps + 2)
    middle = np.arange(1, n_steps - 1)
    for offset, coefficient in ((-1, -1.0), (0, 5.0), (1, 5.0), (2, -1.0)):
        j = middle + offset
        flux[middle + 1] += coefficient * carrier[j] * (envelope[j] - envelope[middle]) / 8.0
    integrated_load = np.diff(flux)
    density = integrated_load / weights
    active = np.flatnonzero(density)
    assert active.size and np.all(late[active])
    assert np.all(density[~late] == 0.0)

    # Physical periodic length is one, so its factors disappear on theta=0.
    # Both the incoming flux row and the final outflow row remain in J.
    matrix = mode_matrix(0.0, n_steps, 1 / 6, dt, 1.0, 0.01, "central").real.copy().tocsc()
    input_norm = np.sqrt(weights @ density**2)
    solved = splu(matrix).solve(integrated_load / input_norm)
    earlier_norm = np.sqrt(weights[early] @ solved[early]**2)
    raw_backward_error = np.max(np.abs(matrix @ exact_state - integrated_load))
    max_state_error = np.max(np.abs(solved - exact_state / input_norm))
    residual = np.max(np.abs(matrix @ solved - integrated_load / input_norm))
    assert raw_backward_error < 3e-14
    assert max_state_error < 3e-10
    return {
        "N": n_steps, "dt": dt, "ramp_start": start, "ramp_stop": stop,
        "early_end": EARLY_END, "late_start": LATE_START,
        "support_first_face": dual_faces[active[0]],
        "support_last_face": dual_faces[active[-1] + 1],
        "max_density_outside_later_window": np.max(np.abs(density[~late])),
        "input_physical_L2_before_normalization": input_norm,
        "limiting_input_physical_L2": 2.0 / np.sqrt(stop - start),
        "normalized_input_physical_L2": np.sqrt(weights @ (density / input_norm)**2),
        "earlier_physical_L2_per_unit_input": earlier_norm,
        "limiting_witness_ratio": np.sqrt(EARLY_END * (stop - start)) / 2.0,
        "liminf_lower_bound_using_full_later_window": np.sqrt(EARLY_END * (1 - LATE_START)) / 2.0,
        "independent_integrated_balance_error": raw_backward_error,
        "normalized_solve_max_state_error": max_state_error,
        "normalized_integrated_residual_inf": residual,
    }


def main():
    rows = [witness(n_steps, start, stop)
            for start, stop in RAMPS for n_steps in SLABS]
    out = Path(__file__).resolve().parent / "data" / "central_witness.csv"
    out.parent.mkdir(exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for start, stop in RAMPS:
        finest = next(r for r in rows if r["N"] == SLABS[-1] and r["ramp_start"] == start)
        print(f"[{start:.7f},{stop:.7f}]  N={SLABS[-1]}  "
              f"ratio={finest['earlier_physical_L2_per_unit_input']:.8f}  "
              f"limit={finest['limiting_witness_ratio']:.8f}")


if __name__ == "__main__":
    main()
