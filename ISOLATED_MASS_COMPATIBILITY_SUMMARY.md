# Isolated mass compatibility: angular flux and absolute-tail controls

V10.7. These are focused controls of a prescribed anisotropic monopole. They do not solve the coupled isolated field/readout equation, repeat the periodic continuation suite, or supply a physical calibration.

## Reproduction

The new script is tcgs_isolated_mass_compatibility.py; its recorded output is tcgs_isolated_mass_compatibility_results.json. It reads the unchanged fixture constants from tcgs_hexagonal_feedback_bifurcation_results.json, recording that input's SHA-256 and its own SHA-256. NumPy and SciPy are required.

    python tcgs_isolated_mass_compatibility.py --fixture tcgs_hexagonal_feedback_bifurcation_results.json --output-dir reproduced_isolated_mass_controls

## Ordinary flux and the shape of the exhaustion

For a symmetric positive-definite tensor $A$, the anisotropic fundamental monopole with the adopted field sign is

\[
u(x)=\frac{GM}{\sqrt{\det A}\sqrt{x^TA^{-1}x}},
\qquad -\nabla\cdot(A\nabla u)=4\pi GM\,\delta_0.
\]

The ordinary-gradient flux across Euclidean spheres is

\[
\int_{\partial B_R}\nabla u\cdot n\,dS
=-\frac{GM}{\sqrt{\det A}}\int_{S^2}\frac{d\Omega}{\sqrt{n^TA^{-1}n}}
=-GM\int_{S^2}\frac{d\Omega}{n^TAn}
=-4\pi GM\,\kappa(A).
\]

For $A=\mu\operatorname{diag}(1,1,1+L)$, $L>0$,

\[
\kappa(A)=\frac{\arctan\sqrt L}{\mu\sqrt L}.
\]

For $L=0$ the continuous extension is $1/\mu$; for $-1<L<0$, replace $\arctan\sqrt L/\sqrt L$ by $\operatorname{artanh}\sqrt{-L}/\sqrt{-L}$.

The same potential has a different ordinary-gradient flux across the ellipsoids $x=A^{1/2}Rn$:

\[
\int_{\partial(A^{1/2}B_R)}\nabla u\cdot n\,dS
=-\frac{4\pi GM}{3}\operatorname{tr}(A^{-1}).
\]

Thus the trace average is not the spherical-flux coefficient; it is the coefficient for this ellipsoidal exhaustion. The $A$-weighted Gauss flux remains $-4\pi GM$ for either shape.

With $GM=1$ and $A=\operatorname{diag}(1,1,2)$, the exact values are

| Quantity | Value |
|---|---:|
| Ordinary spherical flux, $-\pi^2$ | $-9.869604401089358$ |
| Ordinary $A$-metric ellipsoidal flux, $-10\pi/3$ | $-10.471975511965978$ |
| Weighted Gauss flux, $-4\pi$ | $-12.566370614359172$ |

## The absolute-integrability obstruction

Write $t=\cos\theta$ along the axial direction, $a=L/(1+L)$, and $r=|x|$. Then

\[
\Delta u=r^{-3}F(t),\qquad
F(t)=\frac{GM\,a}{\mu\sqrt{1+L}}
\frac{1-(3-2a)t^2}{(1-at^2)^{5/2}}.
\]

The numerator is the derivative structure

\[
\frac{d}{dt}\frac{t(1-t^2)}{(1-at^2)^{3/2}}
=\frac{1-(3-2a)t^2}{(1-at^2)^{5/2}}.
\]

Consequently $\int_{S^2}F\,d\Omega=0$, but

\[
\int_{S^2}|F|\,d\Omega
=\frac{16\pi G|M|\,|L|}{3\sqrt3\,\mu(1+L)}>0
\quad(M\ne0,\ L\ne0).
\]

The exact monopole therefore satisfies

\[
\int_{R_0<|x|<R}|\Delta u|\,dx
=\frac{16\pi G|M|\,|L|}{3\sqrt3\,\mu(1+L)}
\log\frac{R}{R_0}.
\]

For $A=\operatorname{diag}(1,1,2)$ the coefficient per $G|M|$ is $8\pi/(3\sqrt3)=4.836798304624581$. The finite signed spherical flux thus coexists with logarithmic absolute divergence. Its dependence on exhaustion shape is consistent with this failure of $L^1$.

For a Euclidean readout with

\[
J_T-1=-\frac{\lambda}{U_*}\Delta u+\text{integrable higher-order terms},
\]

this angular tail violates the absolute-integrability hypothesis of Proposition 7.1. A differentiated monopole expansion with uniform smaller-order remainder has the same obstruction. An integrable reference excess cannot cancel a nonintegrable leading tail. Therefore the angular-average selector is not an existence result or an admissible nonzero-$L^1$-mass condition in the anisotropic class. The manuscript's separate compatibility theorem states its own precise field and remainder hypotheses.

## Frozen-fixture values

The unchanged fixture has $y_e=1.8$, $\beta=0.45$, $\delta=10^{-4}$, $\mu_e=0.9880198001564251$, and $\mu'_e=0.06438159395937168$. Hence

| Quantity | Value |
|---|---:|
| $L_e=y_e\mu'_e/\mu_e$ | $0.11729205134200915$ |
| $\kappa_e$ | $0.9751250008219875$ |
| $\sqrt{L_e}/\arctan\sqrt{L_e}$ | $1.03794432968941$ |
| Formal selector if $\bar\rho=1/V$ is separately assumed | $3.4539179710676997$ |
| Absolute contrast tail at that formal selector, per $|M|\log(R/R_0)$ | $0.08387915420818735$ |

The conditional substitution $\bar\rho=1/V$ is a code-unit illustration; it does not identify a physical background or transfer the periodic unit-mass probability reference to all of space. The result file explicitly records formal_selector_assumes_background_density_one_over_V as true, physical_background_selected as false, and physical_calibration_supplied as false.

With zero external field and the same positive floor, the isotropic necessary selector under that illustrative background substitution is $0.0003368001764376469$. Removing the floor while keeping the nonzero external fixture changes the *formal* angular-average value to $3.45392619702971$. The dependence on the floor is small in this external-field fixture, but is not identically zero; neither anisotropic value cures the $L^1$ obstruction.

## Executed checks

Five tensors were evaluated, including an isotropic tensor, the supplied axial example, the fixture, a general diagonal tensor and its rotation. Each used three angular resolutions: Gauss-Legendre orders 48, 96 and 192, with twice as many azimuthal nodes. An independent split adaptive quadrature verifies the axial absolute-tail formula across its sign change.

At the final resolution:

- The two spherical ordinary-flux formulas agree within $1.92\times10^{-13}$.
- The weighted Gauss flux agrees with $-4\pi$ within $7.47\times10^{-13}$.
- The ellipsoidal ordinary flux agrees with the trace formula within $1.71\times10^{-13}$.
- The axial absolute-tail closed forms agree with split quadrature within $1.78\times10^{-15}$.

Absolute-value integration on an unsplit spherical grid converges more slowly because the integrand has a cusp at the angular sign change; the recorded exact coefficient uses the closed form and independently split quadrature. The controls verify the stated identities and the nonintegrable angular tail, not existence of an isolated coupled solution.
