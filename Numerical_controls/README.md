# Numerical controls for geometry and vortex filaments

## Matched acceleration responses in V10.16

Use Python 3 and mpmath 1.3.0. Run the following in this directory.

```bash
python3 -m pip install mpmath==1.3.0
python3 tcgs_slope_anisotropy.py > repeated.txt
diff -u tcgs_slope_anisotropy.txt repeated.txt
```

The [script](tcgs_slope_anisotropy.py) uses 80 decimal digits. It inverts the spherical relation by bisection and differentiates with respect to baryonic acceleration and the acceleration scale separately. It also checks a decreasing elliptic law, redshift dependence, a rotated field axis and two flux integrals. A failed tolerance stops the run. A successful comparison with the [recorded output](tcgs_slope_anisotropy.txt) produces no diff.

For each law, the AQUAL and QUMOND calculations use the same spherical curve at total field $y_e=1.8$. The paired Newtonian field $x_e=y_e\mu(y_e)$ changes across rows. The statistic $R_A=R_e^{-2}$ squares the ratio of parallel to transverse internal force, while $R_e$ uses the transverse-to-parallel ratio.

| Law | $x_e$ | $R_A$ | $R_Q$ | $100(1-R_Q/R_A)$ |
|---|---:|---:|---:|---:|
| Standard | 1.57348310 | 1.23584906 | 1.22209760 | 1.112713% |
| Exponential, $\beta=0.45$ | 1.77843348 | 1.11730392 | 1.11387443 | 0.306944% |
| Exponential with diagnostic floor $10^{-4}$ | 1.77843564 | 1.11729205 | 1.11386325 | 0.306885% |

These are dimensionless checks of the linear response at nonzero fields. They use no observational data. The V10.16 methods manuscript gives the derivation in §14.7, Proposition 14.3 and Corollary 14.4. The PDF collection in this repository predates that addition.

## Filament geometry and conservative work controls

Run the following command from the directory containing the script. It recomputes the three CSV tables described below, checks the stated identities and exits with a nonzero status if a tolerance fails.

```sh
OPENBLAS_NUM_THREADS=1 python3 vortex_geometry_controls.py --output data
```

The recorded run used CPython 3.12.16, NumPy 2.3.5, double precision, and a single BLAS thread. The vortex geometry script requires only NumPy. All data are generated from formulas below, with equal weights wherever discrete ensemble averages are taken. The script uses no random numbers, solver archives, downloads, or user data. Regenerating into a fresh directory is supported by replacing `data` with the desired output directory. Last-place differences in reductions can depend on platform and NumPy build.

For the phase and Fourier-shell controls, run `python3 phase_shell_controls.py` from the same directory. The two additional CSV tables, boundary conventions, input fields and refinement errors are documented in [phase_shell_notes.md](phase_shell_notes.md).

## Polygonal line production

A unit circle lies in the $xy$ plane, centered at the origin of a side-four open observation cube. The fixed reference volume is $V=64$. Node $i$ is $(\cos(2\pi i/N),\sin(2\pi i/N),0)$. The imposed field is the smooth affine free-space velocity $u=(2x,0,-2z)$. The cube is an observation volume, so its walls impose no periodic or impermeable condition on this velocity. The line closes periodically in its own parameter and lies in the interior. No velocity filtering is applied. The field supplies a prescribed spatially uniform strain at one instant. The uniform velocity increment is $U=(1/2,0,1/4)$. The reference length and time units are arbitrary and fixed. Velocity is in length/time, strain and each local line-production integrand in inverse time, and the volume-normalized line-production rate in inverse length squared per time.

Let $e_i=x_{i+1}-x_i$, $l_i=|e_i|$, $t_i=e_i/l_i$, and $w_i=(l_{i-1}+l_i)/2$, with cyclic indices. The edge strain is $t_i\cdot(u_{i+1}-u_i)/l_i$. Its length-weighted sum equals the rate of polygonal length. Discrete summation by parts gives the same sum as $-\sum_i w_i c_i\cdot u_i$, where $c_i=(t_i-t_{i-1})/w_i$. Both sums are divided by the same $V$. The continuum benchmark follows because the mean of $2\sin^2\phi$ over a complete circle is one. The polygonal benchmark follows by summing edge stretches over a regular $N$-gon. The targets are

$$
S=\frac{2\pi}{64},\qquad S_N=\frac{2N\sin(\pi/N)}{64}.
$$

For this regular polygon, $c_i=-x_i$ exactly in real arithmetic, so the maximum local change of $-c_i\cdot u_i$ under the boost is $1/2$, whereas edge differences eliminate a constant boost. The two local quantities live on different polygon elements. Their comparison to one another is made only after the corresponding quadratures. The separate boost comparisons each use their own elements.

At $N=16,32,64,128,256$, the absolute continuum error decreases from $6.2960942\times10^{-4}$ to $2.4641389\times10^{-6}$. The final successive-doubling order is $1.9999674$. The maximum edge–node residual and maximum boost change in the integrated nodal rate are both $1.39\times10^{-17}$. The maximum boost change of the edge diagnostic is $9.44\times10^{-15}$, and the maximum absolute boost change of the local nodal quantity is $0.5$ to rounding. The geometric discretization consists entirely of straight chords and the stated dual weights. There is no physical core, viscosity, loss term, or time advance in this kinematic check. Standalone results are in `data/circle_production.csv`.

## Orientation quadratures

Use the six equally weighted directions $\{\pm e_x,\pm e_y,\pm e_z\}$ and prescribe $D(n)=(3nn^{\mathsf T}-I)/2$ in inverse time units. In the product ensemble, $n,t$ are independently selected from this set, giving 36 weighted pairs. In the aligned ensemble $t=n$, giving six pairs. Although $n$ and $-n$ prescribe identical strains, conditioning on either copy gives the same tangent second moment. With conditioning on $D$, the product ensemble gives $\langle tt^{\mathsf T}\mid D\rangle=I/3$ and zero mean $t^{\mathsf T}Dt$. Alignment gives mean one. Both marginal tangent second moments equal $I/3$ exactly in the recorded arithmetic. Columns labeled as moment errors use the maximum absolute componentwise deviation from $I/3$.

This finite ensemble has cubic symmetry and integrates the tangent second moments used in the example. Its continuous analogue takes $n$ uniformly on the sphere and $t=n$. The continuous joint law is invariant under joint rotation and still has $t^{\mathsf T}D(n)t=1$ in every realization. These orientation assignments are statistical controls. No spatial field, line arrangement, transport, boundaries, core model, or dissipation is specified. Results are in `data/orientation_moments.csv`.

## Softened wire energy and skew work

Use free-space Euclidean distances and a smooth periodic filament in its parameter $\phi=2\pi i/N$. With $r=1+0.17\cos(2\phi+0.41)+0.09\sin(3\phi)$, nodes are

$$
x(\phi)=\big(r\cos\phi,r\sin\phi,0.27\sin(2\phi)+0.12\cos(3\phi-0.23)\big).
$$

This energy uses the reference-volume normalization $V=64$, prescribed circulation $\kappa=1$ in length squared/time, and fixed softening radii $a=0.12$, $b=0.65$ in length units. The softening lengths are numerical choices for this test. Fields use free-space distance without periodic images. With edge midpoints $m_i=(x_i+x_{i+1})/2$, define the symmetric functional

$$
E_a=\frac{\kappa^2}{8\pi V}\sum_{i,j}
      (e_i\cdot e_j)(|m_i-m_j|^2+a^2)^{-1/2}.
$$

Each sum includes its diagonal and both orderings of every distinct pair. The units of $E_a$ are length squared/time squared. Writing $K_{ij}=(|m_i-m_j|^2+a^2)^{-1/2}$, $C=\kappa^2/(8\pi V)$, the edge and midpoint partial derivatives are

$$
p_i=2C\sum_j K_{ij}e_j,\qquad
q_i=-2C\sum_j(e_i\cdot e_j)K_{ij}^3(m_i-m_j).
$$

The Euclidean nodal gradient, including the derivatives of the chords and their midpoints, is $g_{a,i}=p_{i-1}-p_i+(q_{i-1}+q_i)/2$. At every tested resolution the energy directional derivative is independently recomputed as the centered difference with step $10^{-5}$ in the direction $(\cos\phi,0.3\sin\phi,0.4\sin2\phi)$. Both derivative estimates and their relative error are retained in the CSV. For the 24-node wire, an independent complex-step evaluation of the energy differentiates all 72 scalar coordinates with step $10^{-25}$. Its gradient agrees with the analytic gradient to $7.59\times10^{-16}$ in relative Euclidean norm. The corresponding CSV entry is blank at other resolutions.

Let $\tau_i=(t_{i-1}+t_i)/|t_{i-1}+t_i|$, with the edge tangents and dual weights defined above. There are no zero denominators on the prescribed mesh. For Euclidean nodal gradients define

$$
(Jg)_i=-\frac V{\kappa w_i}\,\tau_i\times g_i.
$$

The same instantaneous operator and geometry are used for all terms. The factor $1/w_i$ converts the Euclidean node derivative into a discrete line-density derivative. The scalar pairing is $g\cdot v=\sum_i g_i\cdot v_i$. Compute $g_a\cdot Jg_a$ and both work terms generated by the additive decomposition $E_a=E_b+(E_a-E_b)$, namely $g_b\cdot J(g_a-g_b)$ and $(g_a-g_b)\cdot Jg_b$. Skew symmetry requires the first self-work to vanish and the latter pair to cancel. Work rates have units of length squared/time cubed. This split changes the kernel's smoothing length and measures algebraic exchange between the chosen terms. It assigns no Fourier wavenumber or spectral energy flux.

At $N=24,48,96,192$ the maximum relative directional-derivative error is $3.22\times10^{-12}$. The maximum absolute self-work is $3.82\times10^{-20}$ and the maximum mixed-rate cancellation residual is $1.36\times10^{-19}$. At $N=192$ the signed transfer to $E_b$ is $-2.1123867\times10^{-5}$, and its counterpart is positive with the same magnitude to the digits shown. Results are in `data/wire_energy.csv`, including the maximal edge length for each resolution. These are instantaneous semidiscrete identities. No time stepping, filtering, remeshing, reconnection, terminal sink, energy drift measurement, or physical calibration enters this experiment.
