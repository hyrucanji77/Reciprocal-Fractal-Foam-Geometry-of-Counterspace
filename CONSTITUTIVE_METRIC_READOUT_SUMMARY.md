# Constant constitutive-metric readout: focused controls

**Revision:** V10.8. **Scope:** a prescribed smooth anisotropic source, constant positive-definite tensors, and fixed positive heat regularization. These controls do not solve the coupled self-source problem, establish existence, rerun periodic continuation, select a physical background, or supply physical calibration.

The executable record is **tcgs_constitutive_metric_readout.py**, with results in **tcgs_constitutive_metric_readout_results.json**. The results record the script and inherited-fixture SHA-256 hashes. No earlier numerical script or result is modified.

## Coordinate transformation and density normalization

Let \(A\) be symmetric positive definite, \(S=A^{1/2}\), \(D=\det S=\sqrt{\det A}\), and \(X=SY\). The prescribed potential and physical density are

\[
u_A(X)=\frac{GM}{D\sqrt{a^2+X^TA^{-1}X}},
\qquad
\rho_X(X)=\frac{3Ma^2}{4\pi D(a^2+X^TA^{-1}X)^{5/2}}.
\]

They satisfy

\[
-\nabla_X\cdot(A\nabla_Xu_A)=4\pi G\rho_X,\qquad
\int_{\mathbb R^3}\rho_X\,dX=M.
\]

The density with respect to \(dY\) is \(\rho_Y(Y)=D\rho_X(SY)\). Consequently,

\[
-\Delta_Yu_A(SY)=4\pi\frac{G}{D}\rho_Y(Y).
\]

The transformed field equation therefore uses \(G/D\) when its source is the mass density per unit \(Y\)-volume. Keeping the same \(G\) and interpreting \(\rho_X(SY)\) as a normalized density would lose the volume factor.

For \(f=-u_A/U_*\), the matched readout is

\[
C_X=2\nu\log\!\left(e^{\nu\Lambda\,\nabla_X\cdot A\nabla_X}
                         e^{f/(2\nu)}\right),
\qquad
T_X=X+\Lambda A\nabla_XC_X.
\]

Writing \(\widetilde C(Y)=C_X(SY)\), the exact transformation laws are

\[
\nabla_XC_X=S^{-1}\nabla_Y\widetilde C,\qquad
D_X^2C_X=S^{-1}D_Y^2\widetilde C\,S^{-1},
\]

\[
T_X(SY)=S\!\left(Y+\Lambda\nabla_Y\widetilde C\right),\qquad
DT_X(SY)=S\!\left(I+\Lambda D_Y^2\widetilde C\right)S^{-1}.
\]

Thus the physical derivative need not be symmetric, while it has the same determinant and eigenvalues as the symmetric derivative in \(Y\). The sampled physical derivative has asymmetry as large as \(0.0117536\); this is consistent with conjugacy.

## Fixed positive-\(\nu\) heat-log calculation

The manufactured parameters are \(G=M=U_*=1\), \(a=1.25\), \(\nu=0.2\), and \(\Lambda=0.3\). Two tensors are used:

\[
A_1=\operatorname{diag}(1,1,2),\qquad
A_2=\begin{pmatrix}1.4&0.2&-0.1\\0.2&0.9&0.15\\-0.1&0.15&1.8\end{pmatrix}.
\]

Tensor-product Gauss-Hermite rules of orders 12, 20, and 32 evaluate the heat expectation at three points for each tensor. Gradients and Hessians are obtained by differentiating the smooth integrand analytically:

\[
\nabla C=\mathbb E_w[\nabla f],\qquad
D^2C=\mathbb E_w[D^2f]+\frac{\operatorname{Cov}_w(\nabla f)}{2\nu}.
\]

Independent weighted-position formulas check the barycenter identity and
\[
I+\Lambda D_Y^2\widetilde C
=\frac{\operatorname{Cov}_w(Q)}{2\nu\Lambda}.
\]

| Check | Maximum absolute discrepancy |
|---|---:|
| Direct gradient coordinate transformation | \(2.78\times10^{-17}\) |
| Direct Hessian coordinate transformation | \(5.00\times10^{-16}\) |
| Heat-log value, gradient, Hessian, map and derivative conjugacy | \(2.39\times10^{-15}\) |
| Barycenter identity | \(1.65\times10^{-14}\) |
| Covariance-Jacobian identity | \(3.91\times10^{-14}\) |
| Order-20 to order-32 increment | \(1.27\times10^{-11}\) |

The sampled symmetric derivatives also satisfy the analytical lower bound
\[
I+\Lambda D_Y^2\widetilde C
\succeq \exp[-\operatorname{osc}(f)/(2\nu)]I.
\]
The numerical samples check the implementation; the global statement follows from the weighted covariance bound and conjugation.

## Tail removal and the auxiliary geometric comparison

For a transparent determinant calculation, the script additionally uses
\[
T_{\mathrm{aux}}(X)=X-\frac{\Lambda}{U_*}B\nabla_Xu_A(X).
\]
This bypasses heat-log processing. It is **not** the \(\nu\downarrow0\) limit of the heat-log map at fixed \(\Lambda\).

For \(B=A\), let \(R=|Y|\), \(h=a^2+R^2\), and \(b=\Lambda GM/(DU_*)\). Then
\[
J_{\mathrm{aux}}-1
=\frac{3ba^2}{h^{5/2}}
 +\frac{3b^2(a^2-R^2)}{h^4}
 +\frac{b^3(a^2-2R^2)}{h^{11/2}}.
\]
Its leading contrast is \(3ba^2R^{-5}\). For the chosen parameters the radial derivative has the positive lower bound
\[
1-\frac{2b}{a^3(5/2)^{5/2}}>0.9780.
\]
This small-parameter observation does not assert global invertibility for arbitrary auxiliary-map parameters.

For the Euclidean choice \(B=I\), on \(X=SRn\), the leading contrast is
\[
-b\left(3n^TA^{-1}n-\operatorname{tr}A^{-1}\right)R^{-3}.
\]
For \(A_1\) it is negative along the transverse ray and positive along the longitudinal ray. Matching the metric removes this nonintegrable angular term. The smooth Plummer source itself has an \(R^{-5}\) density tail, so that is the matched leading power in this control; the nonlinear heat-log and determinant corrections enter at higher order.

Actual fixed-positive-\(\nu\) readouts, evaluated at metric radii \(16,32,64,128\), give:

| Metric and ray | Expected power | Measured power, \(64\to128\) |
|---|---:|---:|
| Matched \(B=A_1\), transverse | 5 | 5.000806 |
| Matched \(B=A_1\), longitudinal | 5 | 5.000806 |
| Euclidean \(B=I\), transverse | 3 | 2.996964 |
| Euclidean \(B=I\), longitudinal | 3 | 2.999905 |

The maximum order-12/order-20 difference in the tail contrasts is \(1.27\times10^{-18}\). These finite-radius tests agree with the analytical asymptotic powers.

## Mass normalization is necessary, not sufficient

The source mass quadrature gives \(M=1\). For the matched auxiliary map, independent radial integration verifies

\[
\bar\rho\int_{\mathbb R^3}(J_{\mathrm{aux}}-1)\,dX
=\frac{4\pi G\bar\rho\Lambda}{U_*}M
\]

to \(8.89\times10^{-16}\). With illustrative \(\bar\rho=1\), the necessary matched selector is
\[
\Lambda_0=\frac{U_*}{4\pi G\bar\rho}
=0.07957747154594767.
\]

At \(\Lambda_0\), the fixed-positive-\(\nu\) readout of this prescribed source is not a coupled solution. At the origin,

\[
\rho_X(0)=0.08643036635108219,\qquad
\bar\rho[J(0)-1]=0.0788454562201958,
\]

so the pointwise residual is \(-0.007584910130886385\). A matching total mass does not establish pointwise feedback.

The existing code fixture gives the formal matched label \(3.3680017643764684\) only if the additional illustrative choice \(\bar\rho=1/(2\pi)^3\) is made. The results explicitly register that assumption and do not identify it with a physical density.

## Heat spread and floor normalization

An initially Gaussian source in \(Y\) with covariance \(\sigma^2I\) has covariance \((\sigma^2+2\nu\Lambda)I\) after heating. The physical covariance is the corresponding scalar multiple of \(A\), and the physical normalization includes \(D\). For \(\sigma=0.7\), the variance grows from \(0.49\) to \(0.61\), while the mass remains 1 to \(1.12\times10^{-16}\). A Gaussian already has full support.

To test heat spread beyond an initial compact support, a separate uniform source on \(|Y|\le1\) is evaluated at \(|Y|=1.5\). At \(\nu\Lambda=0.06\), its heat probability is
\[
0.041947158805326235>0.
\]
The noncentral-\(\chi^2\) formula and direct radial heat-kernel integration agree to \(1.39\times10^{-17}\). The physical heated density there is \(0.007081070904162831\). This establishes heat leakage for this compact source; it does not assign Gaussian tails to every integrable source.

For an isotropic metric \(A=\delta I\), the identity
\[
C_{\Lambda,\delta I}^{\nu}[f]=C_{\delta\Lambda,I}^{\nu}[f],
\qquad
T_{\Lambda,\delta I}^{\nu}[f]=T_{\delta\Lambda,I}^{\nu}[f]
\]
is exact. The numerical check has zero discrepancy. Hence cancellation of \(\delta\) from the matched selector label does not prove independence of the physical map from the constitutive floor. In the inherited anisotropic fixture, changing \(\delta=10^{-4}\) to zero changes the full tangent tensor by a relative Frobenius norm of \(5.91271605661066\times10^{-6}\).

## Reproduction

Run from the package directory:

    python tcgs_constitutive_metric_readout.py \
      --fixture tcgs_hexagonal_feedback_bifurcation_results.json \
      --output-dir reproduced_constitutive_metric_controls

This creates only the new results file in the specified directory. The program contains no periodic solver or coupled self-source iteration.
