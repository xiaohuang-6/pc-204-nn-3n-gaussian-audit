# PC-204: Rigorous Audit, Exact Correlated Gaussian Theory, Identifiability Limits, and 2026 Lattice-QCD 2N/3N Literature Audit

## Scope and Honest `partial result` Boundary

Open problem **PC-000204** (*Constraining the two- and three-nucleon interaction from QCD*) asks whether lattice QCD can compute two-nucleon (2N) scattering and three-nucleon (3N) observables accurately enough to fix the low-energy constants of a nuclear effective field theory (EFT) at physical quark masses, with controlled uncertainties propagated into nuclear structure and reactions (`arXiv:1910.07961v3`; 2023 NSAC Long Range Plan).

This package is strictly a **partial result**:

- It does **not** perform lattice-QCD simulations, continuum extrapolations ($a \to 0$), physical-pion-mass 3N scattering/bound-state calculations, or chiral-EFT derivations of 3N low-energy constants ($c_D, c_E$).
- The archived solver (`archive/solve.cpp`) and 4-shard dataset (`archive/results_0..3.json.gz`, 32,768 rows total) implement a dimensionless scalar central-Gaussian toy model comparing trapped pair expectations and a separable Jacobi-density triplet proxy, without spin, isospin, tensor coupling, pion exchange, or QCD matching.
- Within that clearly bounded scope, we establish: (1) a full forensic audit and portable ISO C++17 repair (`src/solve_fixed.cpp`) of all 32,768 archived rows; (2) **Theorem 1** (exact closed-form 2-body, correlated 3-body, and symmetric 3-pair Gaussian contact integrals, exact finite-$R$ Mills' ratio truncation bound, exact separability bias, and exact unit-rescaling sign reversal of the archived diagnostic $D$); (3) **Theorem 2** (exact Wronskian identifiability, noise-model-conditional D-optimal 2-point trap design proved under $\sigma(b) \propto p(b)$ and explicitly refuted for uniform and column-normalized weighting, zero-range scale-invariance no-go theorem for simultaneous $(C_0, D_0, \alpha)$ estimation, and finite-$r_0$ variance inflation factors); and (4) **Theorem 3** (exact symbolic and numerical audit of primary 2026 lattice-QCD 2N/3N sources: `arXiv:2611.07864v2`, `arXiv:2610.23332v2`, `arXiv:2605.16977v2`, `arXiv:2402.11759v1`, `arXiv:1910.07961v3`, and `nucl-th/9802075`).

---

## 1. Forensic Audit and Portable ISO C++17 Repair (`archive/solve.cpp` $\to$ `src/solve_fixed.cpp`)

All 7 archive files (`problem.json`, `README.md`, `solve.cpp`, and lossless `gzip -9 -n` shards `results_0..3.json.gz`) are verified against SHA-256 digests recorded in `data/archive_manifest.json`. The archived problem branches use $A = 3$, regulator widths $r_0 = 0.30 + 0.16\,t\;\mathrm{fm}$ for $t \in \{0, 1, 2, 3\}$, nuisance parameter $c \sim \mathcal{U}(0, 1)$, and trap width
$$b = (1.2 + 1.1\,U)\left(\frac{3}{76}\right)^{0.08} \mathrm{fm}, \qquad U \sim \mathcal{U}(0, 1),$$
so $b \in [0.9265862667,\, 1.7759570111]\;\mathrm{fm}$ and $b_{\mathrm{eff}} = b(1 + 0.06c)$ reaches $1.8825144317\;\mathrm{fm}$ (observed max across 32,768 draws: $b \in [0.926593082228,\, 1.77591779924]\;\mathrm{fm}$, $b_{\mathrm{eff,max}} = 1.880872234177\;\mathrm{fm}$).

### 1.1 Line-by-line defects in `archive/solve.cpp`

1. **Portability and safety (`L1–L8`):** Non-standard `<bits/stdc++.h>`, POSIX `M_PI` extension, and unguarded `atoi(argv[1..2])` / `ofstream f(argv[3])` dereferencing.
2. **Variable shadowing (`L9, L19`):** Outer row count `int n` is shadowed inside the loop by normalization accumulator `double n=0`.
3. **Dead branches and wasted inner-loop work (`L14, L18–L26`):** Unused `normal_distribution` generator `G`, unused legacy branches for other problem IDs (`3730`, `13862`, `14830`, `5311`), and accumulators `z`, `h` computed across all $N = 65536$ steps even though `L27` overwrites `z = q*q` and `D = 3*(q - p) + z`.
4. **Residual template mass scaling (`L19`):** Retains $(A/76)^{0.08} = (3/76)^{0.08} \approx 0.772155222210$, inherited from an $A = 76$ template, shrinking $b$ by $22.78\%$ relative to $[1.2, 2.3]\;\mathrm{fm}$.
5. **Output truncation (`L15`):** `setprecision(11)` truncates every numeric column, dominating the error against exact closed forms (`max |p_arch - p_exact| = 5.000e-12`, `max |q_arch - q_exact| = 5.001e-12`, `max |z_arch - z_exact| = 5.017e-13`, `max |D_arch - D_exact| = 5.085e-13` at `task=0, row=1856`, `max |D_arch - D_exact| / |D_exact| = 7.680e-10` for $|D_{\mathrm{exact}}| > 10^{-9}$).
6. **Dimensionally mixed diagnostic (`L27`):** $D = 3(q - p) + q^2$ adds $3(q - p)$ (units $\mathrm{fm}^{-3}$) to $z = q^2$ (units $\mathrm{fm}^{-6}$) with no reference length scale.
7. **Over-refined midpoint summation rounding (`L20–L25`):** Because $w(r) = r^2 e^{-r^2/b^2}$ and $k(r) = \pi^{-3/2} r_0^{-3} e^{-r^2/r_0^2}$ are smooth even functions of $r$ decaying super-exponentially at $R = 12\;\mathrm{fm}$, the composite midpoint rule converges exponentially in $N$ and hits the IEEE-754 float64 floor by $N \in [128, 512]$. Increasing $N$ from $512$ to $65536$ ($128\times$ more work) **degrades** accuracy by $169\times$ via sequential floating-point summation rounding error: at `min_b_r030`, $|p_N - p_{\mathrm{exact}}|$ rises from `2.776e-17` at $N = 512$ (`6.939e-18` for $D$) to `4.691e-15` at $N = 65536$ (`1.825e-15` for $D$).
8. **Separable triplet proxy (`L27`):** Uses $z_{\mathrm{sep}} = q^2$ instead of the correlated 3-nucleon Jacobi-coordinate expectation (Theorem 1).

### 1.2 Replay verification across all 32,768 archived rows

`src/solve_fixed.cpp` compiles cleanly with zero warnings under strict ISO C++17 (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, plus optional `-fopenmp` for replay speed), providing `--exact` (17-digit closed forms plus $z_{\mathrm{corr}}$, $z_{\mathrm{3pair}}$, and dimensionless $\tilde{D}_b = 3(q - p)b^3 + z_{\mathrm{corr}} b^6$), `--replay`, and `--convergence`. Across all 32,768 rows (`task=0..3`, 8,192 rows each):

| Task | $r_0$ (fm) | Exact JSON matches | $D > 0$ | $D \le 0$ | Max $|p_{\mathrm{arch}} - p_{\mathrm{exact}}|$ | Max $|D_{\mathrm{arch}} - D_{\mathrm{exact}}|$ | $z_{\mathrm{corr}}/z_{\mathrm{sep}}$ min | $z_{\mathrm{corr}}/z_{\mathrm{sep}}$ max |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 0.30 | 8185 / 8192 | 1308 | 6884 | `4.996e-12` | `5.085e-13` | `1.410483116` | `1.5026340041` |
| 1 | 0.46 | 8189 / 8192 | 1192 | 7000 | `5.000e-12` | `5.077e-13` | `1.301485025` | `1.4586285618` |
| 2 | 0.62 | 8179 / 8192 | 1154 | 7038 | `4.994e-12` | `5.079e-13` | `1.2111600251` | `1.4057441539` |
| 3 | 0.78 | 8183 / 8192 | 1109 | 7083 | `4.961e-12` | `5.034e-13` | `1.1445812273` | `1.3516861143` |
| **All** | — | **32736 / 32768** | **4763** | **28005** | **`5.000e-12`** | **`5.085e-13`** | **`1.1445812273`** | **`1.5026340041`** |

In replay mode (`N = 65536`, `precision = 11`), `max |p_arch - p_rep| = max |q_arch - q_rep| = max |z_arch - z_rep| = 0.000e+00`, and `max |D_arch - D_rep| = 1.000e-13` across the 32 rows where a 1-ULP `exp()` rounding difference crosses a `setprecision(11)` half-way tie.

### 1.3 Convergence and finite-$R$ cutoff sweep (`data/convergence_checks.json`)

For the hardest narrow regulator case `min_b_r030` ($b = 0.9265862666519155\;\mathrm{fm}$, $r_0 = 0.30\;\mathrm{fm}$, $c = 0$):
- $N = 32$: $|p_N - p_{\mathrm{exact}}| = 1.334 \times 10^{-2}$
- $N = 64$: $|p_N - p_{\mathrm{exact}}| = 2.035 \times 10^{-9}$
- $N = 128$: $|p_N - p_{\mathrm{exact}}| = 2.776 \times 10^{-17}$ (float64 floor reached)
- $N = 512$: $|p_N - p_{\mathrm{exact}}| = 2.776 \times 10^{-17}$
- $N = 65536$: $|p_N - p_{\mathrm{exact}}| = 4.691 \times 10^{-15}$ ($169\times$ worse from summation rounding)

For the widest state `max_b_c1_r030` ($b = 1.775957011082838\;\mathrm{fm}$, $c = 1$, $r_0 = 0.30\;\mathrm{fm}$): `q` truncation error falls from `3.784e-06` ($R = 6\;\mathrm{fm}$) to `1.832e-09` ($R = 8\;\mathrm{fm}$), `8.794e-14` ($R = 10\;\mathrm{fm}$), and hits the float64 floor `1.388e-17` at $R = 12\;\mathrm{fm}$.

---

## 2. Theorem 1: Exact 2-Body and Correlated 3-Body Gaussian Contact Integrals, Tail Bound, Separability Bias, and Unit-Rescaling Sign Reversal

**Statement.** Let $g_{r_0}(\mathbf{r}) = (\pi^{3/2} r_0^3)^{-1} e^{-r^2/r_0^2}$ be the normalized 3D Gaussian delta regulator, and let the symmetric 3-particle harmonic-oscillator ground state in orthonormal Jacobi coordinates $\boldsymbol{\xi}_1 = (\mathbf{r}_1 - \mathbf{r}_2)/\sqrt{2}$, $\boldsymbol{\xi}_2 = (\mathbf{r}_1 + \mathbf{r}_2 - 2\mathbf{r}_3)/\sqrt{6}$ be $|\Psi(\boldsymbol{\xi}_1, \boldsymbol{\xi}_2)|^2 = (\pi a^2)^{-3} e^{-(\xi_1^2 + \xi_2^2)/a^2}$ with $a = b/\sqrt{2}$ so that $\mathbf{r}_{12} = \sqrt{2}\,\boldsymbol{\xi}_1$ has marginal density $(\pi b^2)^{-3/2} e^{-r_{12}^2/b^2}$ matching `archive/solve.cpp`. Then for all $b > 0$, $r_0 > 0$, $c \ge 0$, and $R > 0$:

1. **Exact pair expectations:**
   $$p(b, r_0) = \langle g_{r_0}(\mathbf{r}_{12})\rangle = \frac{1}{\pi^{3/2}(b^2 + r_0^2)^{3/2}}, \qquad q(b, r_0, c) = p\bigl(b(1 + 0.06c),\, r_0\bigr).$$
2. **Exact correlated 3-body and symmetric 3-pair expectations:**
   $$z_{\mathrm{corr}}(b, r_0) = \langle g_{r_0}(\mathbf{r}_{12}) g_{r_0}(\mathbf{r}_{23})\rangle = \frac{1}{\pi^3 \left[\left(\frac{1}{2}b^2 + r_0^2\right)\left(\frac{3}{2}b^2 + r_0^2\right)\right]^{3/2}},$$
   $$z_{\mathrm{3pair}}(b, r_0) = \langle g_{r_0}(\mathbf{r}_{12}) g_{r_0}(\mathbf{r}_{23}) g_{r_0}(\mathbf{r}_{31})\rangle = \frac{1}{\pi^{9/2} r_0^3 \left(\frac{3}{2}b^2 + r_0^2\right)^3}.$$
   The extra $r_0^{-3}$ factor in $z_{\mathrm{3pair}}$ reflects the redundant identity $\mathbf{r}_{12} + \mathbf{r}_{23} + \mathbf{r}_{31} = 0$, which forces a coincidence factor $g_{r_0}(0) = (\pi^{3/2} r_0^3)^{-1}$.
3. **Exact separability ratio and universal zero-range deficit:** Comparing $z_{\mathrm{corr}}$ against the archived separable proxy $z_{\mathrm{sep}}(b, r_0) = p(b, r_0)^2$,
   $$\frac{z_{\mathrm{corr}}(b, r_0)}{z_{\mathrm{sep}}(b, r_0)} = \left(1 + \frac{b^4}{(b^2 + 2r_0^2)(3b^2 + 2r_0^2)}\right)^{3/2} \in \left(1,\; \frac{8}{3\sqrt{3}}\right).$$
   As $r_0 / b \to 0$, $z_{\mathrm{corr}} / z_{\mathrm{sep}} \to (4/3)^{3/2} = 8/(3\sqrt{3}) \approx 1.539600717839002$, so the separable approximation strictly underestimates the correlated 3-body contact density, approaching a $1 - 3\sqrt{3}/8 = 35.048095\%$ deficit. Across the 32,768 archived rows, $z_{\mathrm{corr}}(b_{\mathrm{eff}}, r_0)/z_{\mathrm{sep}}(b_{\mathrm{eff}}, r_0) \in [1.1445812273,\, 1.5026340041]$.
4. **Exact finite-$R$ radial moment and Mills' ratio truncation bound:** Writing $I(s, R) = \int_0^R r^2 e^{-r^2/s^2}\,dr = \frac{\sqrt{\pi}}{4} s^3 \operatorname{erf}(R/s) - \frac{1}{2} s^2 R e^{-R^2/s^2}$ and $x = R/s$, the omitted fractional tail satisfies
   $$\tau(x) = \operatorname{erfc}(x) + \frac{2}{\sqrt{\pi}} x e^{-x^2} < \frac{2}{\sqrt{\pi}}\left(x + \frac{1}{2x}\right) e^{-x^2} = \tau_{\mathrm{ub}}(x).$$
   Because $\bar{b}^{-2} = b^{-2} + r_0^{-2} > b^{-2}$ (so $\bar{b} < b$), the numerator tail is strictly smaller than the denominator tail, yielding $|p_R - p| < p\,\tau_{\mathrm{ub}}(x) / (1 - \tau_{\mathrm{ub}}(x))$. At the worst-case archive parameter $b_{\mathrm{eff,max}} = 1.8825144317\;\mathrm{fm}$, $R = 12\;\mathrm{fm}$ ($x = 6.37445312$), and $r_0 = 0.30\;\mathrm{fm}$, 95-dps evaluation yields exact truncation error `4.255e-19` versus Mills' upper bound `4.256e-19` (tightness ratio `0.999856`). Thus the `1.943e-16` figure from float64 subtraction of $p_R - p$ is purely IEEE-754 rounding, not physical truncation.
5. **Exact sign-reversal instability of the mixed-unit diagnostic $D$:** Under a length-unit rescaling $x \mapsto \lambda x$ (leaving physical lengths unchanged), $p, q \mapsto \lambda^{-3} p, \lambda^{-3} q$ while $z = q^2 \mapsto \lambda^{-6} q^2$, so $D(\lambda) = 3(q - p)\lambda^{-3} + q^2 \lambda^{-6}$. For fixed $(b, r_0, c)$ with $c > 0$ (so $p > q$), $D(\lambda)$ vanishes at the unique cube-root scale $\lambda_* = [q^2 / (3(p - q))]^{1/3}$ (corrected from an earlier typographical square root in rev-1; verified identically in `SymPy` and across all 32,768 archived rows, with $D(\lambda) > 0 \iff \lambda < \lambda_*$). At the benchmark point $(b, r_0, c) = (1.2\;\mathrm{fm},\, 0.30\;\mathrm{fm},\, 0.7)$ ($p = 0.094893845127$, $q = 0.084463452407$), $\lambda_* = 0.610902516689$ yields $|D(\lambda_*)| = 0.000\times 10^{0}$ at 50 dps, whereas the erroneous square-root expression gives $0.477482953325$ and leaves $D = 0.314550871806 \ne 0$. Across the 32,768 archived rows (`4,763` with $D > 0$, `28,005` with $D \le 0$):
   - $\lambda = 10$ (length in $0.1\;\mathrm{fm}$ units) flips **`4,759 / 4,763` (`99.92%`)** of positive rows to negative;
   - $\lambda = 0.1$ (length in $10\;\mathrm{fm}$ units) flips **`28,005 / 28,005` (`100.00%`)** of negative rows to positive.

**Proof sketch.** Direct 6D Gaussian factorization per Cartesian coordinate yields quadratic-form matrices
$$M_{\mathrm{corr}} = \begin{pmatrix} a^{-2} + \frac{5}{2}r_0^{-2} & -\frac{\sqrt{3}}{2}r_0^{-2} \\ -\frac{\sqrt{3}}{2}r_0^{-2} & a^{-2} + \frac{3}{2}r_0^{-2} \end{pmatrix}, \qquad M_{\mathrm{3pair}} = \left(a^{-2} + 3r_0^{-2}\right) I_2,$$
since $\mathbf{r}_{23} = -\frac{1}{\sqrt{2}}\boldsymbol{\xi}_1 + \sqrt{\frac{3}{2}}\boldsymbol{\xi}_2$ and $\mathbf{r}_{12}^2 + \mathbf{r}_{23}^2 + \mathbf{r}_{31}^2 = 3(\xi_1^2 + \xi_2^2)$. Evaluating $(\pi a^2)^{-3} (\pi^{3/2} r_0^3)^{-k} [\pi / \sqrt{\det M}]^3$ gives $z_{\mathrm{corr}}$ ($k=2$) and $z_{\mathrm{3pair}}$ ($k=3$). Using $(b^2 + 2r_0^2)(3b^2 + 2r_0^2) + b^4 = 4(b^2 + r_0^2)^2$ yields the separability ratio identity. Mills' inequality $\operatorname{erfc}(x) < e^{-x^2}/(\sqrt{\pi} x)$ for $x > 0$ gives $\tau(x) < \tau_{\mathrm{ub}}(x)$.

**Certification (`data/theorems_exact.json`).** All algebraic identities pass exact `SymPy 1.14.0` verification; the separability ratio identity is enclosed at 95 dps in `python-flint 0.9.0` Arb (`max_ub = 8.890e-95`, all 8 extreme points contain `0`); $p(b, r_0)$ agrees with 50-dps `mpmath` adaptive quadrature to `6.682e-52`; and $z_{\mathrm{corr}}$ agrees with independent 2D `scipy.integrate.dblquad` radial-angular quadrature (bypassing the matrix determinant) to relative error `1.007e-15`.

---

## 3. Theorem 2: Fisher-Information Identifiability, D-Optimal Design, and Zero-Range Nuisance-Collinearity No-Go Theorem

Consider the linear contact-energy model across trap widths $b \in [b_{\min}, b_{\max}]$ at fixed regulator $r_0$:
$$\Delta E(b; C_0, D_0, \alpha) = C_0 \cdot 3\,p\bigl(b(1+\alpha), r_0\bigr) + D_0 \cdot z\bigl(b(1+\alpha), r_0\bigr),$$
with either $z = z_{\mathrm{corr}}$ or $z = z_{\mathrm{sep}} = p^2$, and multiplicative width nuisance $\alpha = 0.06c$.

**Statement.**
1. **Global 2-parameter identifiability and noise-model-conditional D-optimal design:** For every $b > 0$ and $r_0 \ge 0$, the Wronskian $W(p, z) = p z' - p' z < 0$ strictly: for $z_{\mathrm{sep}}$, $d(z_{\mathrm{sep}}/p)/db = -3b\,\pi^{-3/2}(b^2 + r_0^2)^{-5/2} < 0$ and $W(p, z_{\mathrm{sep}}) = -3b\,\pi^{-9/2}(b^2 + r_0^2)^{-11/2} < 0$; for $z_{\mathrm{corr}}$, the exact logarithmic derivative
   $$\frac{W(p, z_{\mathrm{corr}})}{p\,z_{\mathrm{corr}}} = \frac{d}{db}\ln\frac{z_{\mathrm{corr}}}{p} = -3b\,\frac{3b^4 + 6b^2 r_0^2 + 4r_0^4}{(b^2 + r_0^2)(b^2 + 2r_0^2)(3b^2 + 2r_0^2)} < 0$$
   holds identically (verified symbolically in `SymPy` for all $b > 0, r_0 \ge 0$). Hence $(C_0, D_0)$ is uniquely identifiable from any two distinct trap widths $b_1 \ne b_2$.
   - *Endpoint D-optimality under heteroscedastic noise $\sigma(b) = \sigma_0\,p(b)$ (and $\sigma(b) = \sigma_0\,z(b)$):* Under noise standard deviation $\sigma(b) = \sigma_0\,p(b)$ (constant relative uncertainty on the pair density $p(b)$), writing $r(b) = z(b)/p(b)$, the weighted design rows are $\sigma_0^{-1}(3,\, r(b))$. For any probability design measure $\mu$ on $[b_{\min}, b_{\max}]$, the weighted Fisher matrix is $F(\mu) = \sigma_0^{-2}\begin{pmatrix} 9 & 3\,\mathbb{E}_\mu[r] \\ 3\,\mathbb{E}_\mu[r] & \mathbb{E}_\mu[r^2] \end{pmatrix}$ with $\det F(\mu) = 9\sigma_0^{-4}\operatorname{Var}_\mu(r)$. Because $r(b)$ is strictly decreasing on $(0, \infty)$, $r(b) \in [r(b_{\max}),\, r(b_{\min})]$, so by Popoviciu's inequality $\operatorname{Var}_\mu(r) \le \frac{1}{4}\bigl(r(b_{\min}) - r(b_{\max})\bigr)^2$ with **unique equality** at $\mu = \frac{1}{2}\delta_{b_{\min}} + \frac{1}{2}\delta_{b_{\max}}$ (equivalently, $|r(b_2) - r(b_1)|$ is uniquely maximized at $\{b_{\min}, b_{\max}\}$). By symmetry, replacing $\sigma(b) = \sigma_0\,p(b)$ by $\sigma(b) = \sigma_0\,z(b)$ yields $\det F(\mu) = 9\sigma_0^{-4}\operatorname{Var}_\mu(1/r)$ with $1/r(b) = p(b)/z(b)$ strictly increasing, so endpoints are likewise uniquely D-optimal.
   - *Non-optimality under uniform weighting and column normalization:* Endpoints are **not** D-optimal for uniform (homoscedastic) noise $\sigma(b) = \sigma_0$, where $\det(X^\top X) = 9\sigma_0^{-4}|p(b_1) z(b_2) - p(b_2) z(b_1)|^2$, nor for the column-normalized 2-point determinant $|p(b_1) z(b_2) - p(b_2) z(b_1)| / \sqrt{(p(b_1)^2 + p(b_2)^2)(z(b_1)^2 + z(b_2)^2)}$ (corrected in rev-1; `src/audit_and_certify.py` now computes all three global optima directly via grid search + `L-BFGS-B` polish rather than returning a fixed string). Across all 6 values of $r_0 \in \{0.00, 0.15, 0.30, 0.46, 0.62, 0.78\}\;\mathrm{fm}$ and both bases, endpoints are optimal in `6/6` cases under $\sigma(b) \propto p(b)$ and in **`0/6`** cases under uniform weighting or column normalization. At $r_0 = 0.30\;\mathrm{fm}$ with $z_{\mathrm{corr}}$, $|p(b_1) z_{\mathrm{corr}}(b_2) - p(b_2) z_{\mathrm{corr}}(b_1)|$ peaks at $(0.926586, 1.195471)\;\mathrm{fm}$ (`2.509029e-03`) where endpoints achieve only **`54.31%`** (`1.362759e-03`, or `29.50%` in $\det^2$), and the column-normalized determinant peaks at $(1.330578, 1.775957)\;\mathrm{fm}$ (`0.21797174`) where endpoints achieve **`59.59%`** (`0.12989136`).
2. **Exact zero-range scale-invariance no-go theorem:** At $r_0 = 0$, $p(b, 0) \propto b^{-3}$ and $z(b, 0) \propto b^{-6}$ satisfy
   $$\left.\frac{\partial}{\partial \alpha} p(b(1+\alpha), 0)\right|_{\alpha=0} = -3\,p(b, 0), \qquad \left.\frac{\partial}{\partial \alpha} z(b(1+\alpha), 0)\right|_{\alpha=0} = -6\,z(b, 0).$$
   Thus the nuisance derivative $\partial_\alpha \Delta E$ lies **identically** in $\operatorname{span}(p, z)$: the $3 \times 3$ normalized Fisher/Gram matrix $C_3$ for $(C_0, D_0, \alpha)$ has exact rank **2** ($\det C_3 = 0$, $\mathrm{VIF}_\alpha = \infty$) regardless of how many trap widths are sampled. Uniform width drift is an exact renormalization $(C_0, D_0) \mapsto ((1+\alpha)^{-3} C_0, (1+\alpha)^{-6} D_0)$ leaving only the dimensionless ratio $D_0 / C_0^2$ observable.
3. **Finite-$r_0$ symmetry breaking and variance inflation:** For $r_0 > 0$, expanding the orthogonalized nuisance response gives
   $$\frac{\partial_\alpha p + 3p}{p} = 3\frac{r_0^2}{b^2} + \mathcal{O}(r_0^4/b^4), \qquad \frac{\partial_\alpha z_{\mathrm{corr}} + 6z_{\mathrm{corr}}}{z_{\mathrm{corr}}} = 8\frac{r_0^2}{b^2} + \mathcal{O}(r_0^4/b^4), \qquad \frac{\partial_\alpha z_{\mathrm{sep}} + 6z_{\mathrm{sep}}}{z_{\mathrm{sep}}} = 6\frac{r_0^2}{b^2} + \mathcal{O}(r_0^4/b^4),$$
   so $\det C_3 = \mathcal{O}((r_0/b)^4)$ and $\mathrm{VIF}_\alpha = \mathcal{O}((b/r_0)^4)$ as $r_0 \to 0$.

**60-dps continuous $L^2([b_{\min}, b_{\max}])$ Fisher scan (`data/theorems_exact.json`, correlated basis):**

| $r_0$ (fm) | $\rho_{2\times 2}$ | $\mathrm{VIF}_{2\times 2}$ | $\kappa_2(C_2)$ | col-norm ep det | $\lambda_{\min}(C_3)$ | $\det C_3$ | $\mathrm{VIF}_\alpha$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.00 | 0.940657 | 8.683212 | 32.702269 | 0.12061765 | `6.426e-61` ($\to 0$) | `0` | $\infty$ |
| 0.15 | 0.942351 | 8.930649 | 33.692917 | 0.12301687 | `6.950e-07` | `1.215e-07` | `9.219e+05` |
| 0.30 | 0.946717 | 9.640627 | 36.535139 | 0.12989136 | `9.127e-06` | `1.455e-06` | `7.129e+04` |
| 0.46 | 0.952717 | 10.830580 | 41.298106 | 0.14111740 | `3.676e-05` | `5.140e-06` | `1.796e+04` |
| 0.62 | 0.958861 | 12.409029 | 47.615115 | 0.15474027 | `8.114e-05` | `9.937e-06` | `8.110e+03` |
| 0.78 | 0.964599 | 14.378246 | 55.494964 | 0.16886501 | `1.257e-04` | `1.383e-05` | `5.029e+03` |

**Computed 2-point design optima on $[b_{\min}, b_{\max}] = [0.926586, 1.775957]\;\mathrm{fm}$ (correlated basis $z_{\mathrm{corr}}$):**

| $r_0$ (fm) | Uniform $(b_1^*, b_2^*)$ (fm) | Uniform ep/max | Uniform ep/max ($\det^2$) | Col-norm $(b_1^*, b_2^*)$ (fm) | Col-norm ep/max | $\sigma \propto p$ ep/max |
| --- | --- | --- | --- | --- | --- | --- |
| 0.00 | `(0.926586, 1.167426)` | `0.487411` | `0.237569` | `(0.926586, 1.222502)` | `0.544683` | `1.000000` |
| 0.15 | `(0.926586, 1.174643)` | `0.502003` | `0.252007` | `(1.342216, 1.775957)` | `0.557844` | `1.000000` |
| 0.30 | `(0.926586, 1.195471)` | `0.543142` | `0.295003` | `(1.330578, 1.775957)` | `0.595909` | `1.000000` |
| 0.46 | `(0.926586, 1.230493)` | `0.608506` | `0.370280` | `(1.309345, 1.775957)` | `0.659093` | `1.000000` |
| 0.62 | `(0.926586, 1.276278)` | `0.685663` | `0.470134` | `(1.278520, 1.775957)` | `0.737153` | `1.000000` |
| 0.78 | `(0.926586, 1.330915)` | `0.764600` | `0.584613` | `(1.237297, 1.775957)` | `0.819097` | `1.000000` |

Note that for $z_{\mathrm{sep}} = p^2$ (and $z_{\mathrm{corr}}$ at $r_0 = 0$, where $z_{\mathrm{corr}} \propto p^2$), the column-normalized determinant depends only on $u = p(b_2)/p(b_1)$, producing a 1-parameter ridge of equal global maxima `0.221445491` across all $r_0$; finite $r_0 > 0$ breaks this ridge for $z_{\mathrm{corr}}$.

Between $r_0 = 0.15$ and $0.30\;\mathrm{fm}$, the effective log-slope of $\det C_3$ is **`3.582`** (approaching the exact asymptotic exponent $4.0$ as $r_0/b_{\min} \to 0$). Even on the **known-nuisance** 2-parameter problem, $(p, z_{\mathrm{corr}})$ have collinearity $|\rho| \in [0.941, 0.965]$ ($\mathrm{VIF}_{2\times 2} \in [8.68, 14.38]$); if a uniform $6\%$ nuisance drift ($\alpha = 0.06$, $c = 1$) is left unmodeled at $r_0 = 0.30\;\mathrm{fm}$, the 2-parameter least-squares fit biases normalized $(C_0, D_0) = (1, 1)$ to **`(0.831527, 0.746936)`** (`-16.85%` in $C_0$, `-25.31%` in $D_0$, tracking the exact zero-range scaling shift `(1.06^{-3}, 1.06^{-6}) = (0.839619, 0.704961)`).

Note that the separable proxy $z_{\mathrm{sep}}$ gives an even larger nuisance variance inflation at small $r_0$ (`VIF_alpha = 1.687e+06` at $r_0 = 0.15\;\mathrm{fm}$ and `1.161e+05` at $r_0 = 0.30\;\mathrm{fm}$ vs. `9.219e+05` and `7.129e+04` for $z_{\mathrm{corr}}$) because its $r_0^2/b^2$ symmetry-breaking coefficient is $6$ rather than $8$.

---

## 4. Theorem 3: Exact Symbolic and Numerical Audit of Primary Lattice-QCD 2N/3N Literature

All primary sources listed below were opened directly as arXiv LaTeX sources (`data/literature_audit.json`).

### 4.1 Exact equivalence and RG invariance of `arXiv:2611.07864v2` KSW formulas vs. `nucl-th/9802075`

Starting from Kaplan-Savage-Wise (KSW, `nucl-th/9802075`, $\mathcal{A}_{-1}$ and $\mathcal{A}_0^{(I\text{--}V)}$) with the Goldberger-Treiman substitution $g_A^2/(2f^2) = g_{\pi NN}^2/(4 M_N^2)$, expanding $p\cot\delta = ip + 4\pi/(M_N \mathcal{A}_{-1}) - 4\pi \mathcal{A}_0/(M_N \mathcal{A}_{-1}^2)$ through $\mathcal{O}(p^2)$ in `SymPy`:
- The linear imaginary term $i p$ cancels identically (`coeff_p1 == 0`).
- Both $a_0^{-1}$ and $r_0$ match `arXiv:2611.07864v2` End Matter Appendix A (`NNletter.tex:407–424`) identically for arbitrary $\mu_{\mathrm{PDS}} = \mu$.
- Under the leading KSW PDS beta functions $\mu\,dC_0/d\mu = M_N \mu C_0^2/(4\pi)$ and $\mu\,dC_2/d\mu = M_N \mu C_0 C_2/(2\pi)$, $\mu\,dr_0/d\mu = 0$ identically (`exact_zero`).

### 4.2 Quantitative perturbative breakdown in `arXiv:2611.07864v2` `table:KSWfits` ($\overline{\mathrm{MS}}$, $\mu = 300\;\mathrm{MeV}$)

Evaluating the published `table:KSWfits` posteriors ($M_0 = 0.8919\;\mathrm{GeV}$, $c_1 = -0.780\;\mathrm{GeV}^{-1}$, $g_{\pi NN} = 11.2$; $I=0$: $C_0 = 14.6\;\mathrm{fm}^2$, $D_2 = C_2 = 52\;\mathrm{fm}^4$; $I=1$: $C_0 = 13.3\;\mathrm{fm}^2$, $D_2 = C_2 = 76\;\mathrm{fm}^4$) reproduces every published observable closely:
- $I = 0$: $r_0(138.1) = 1.7545\;\mathrm{fm}$ (phys. `1.754`), $da_0^{-1}/dM_\pi = -0.1619$ (pub. `-0.16(11)`), $M_\pi^* = 229.93\;\mathrm{MeV}$ (pub. `228(13)`), $dr_0/dM_\pi = +0.4691\;\mathrm{fm}^2$.
- $I = 1$: $r_0(138.1) = 2.6934\;\mathrm{fm}$ (phys. `2.68`), $da_0^{-1}/dM_\pi = -0.8359$ (pub. `-0.85(15)`), $M_\pi^* = 126.35\;\mathrm{MeV}$ (pub. `127(02)`), $dr_0/dM_\pi = +0.3727\;\mathrm{fm}^2$.
- Note that the identical central values $D_2^{I=0} = C_2^{I=0} = 52$ and $D_2^{I=1} = C_2^{I=1} = 76$ are **not** copy-paste typos: solving Eqs. (A1)–(A2) independently reproduces both physical $a_0^{-1}$ and $r_0$ to within $\sim 1\%$!

However, evaluating the exact NLO/LO bracket ratio $-\mathcal{A}_0(0)/\mathcal{A}_{-1}(0)$ in Eq. (A1) quantifies the severity of the KSW expansion breakdown noted qualitatively in `NNletter.tex:497`:

| Channel | $M_\pi = 138.1\;\mathrm{MeV}$ | $M_\pi = 199.0\;\mathrm{MeV}$ | $M_\pi = 283.0\;\mathrm{MeV}$ |
| --- | --- | --- | --- |
| $I = 0$ NLO/LO | `+0.0433` | `-0.4783` | **`-2.3788`** |
| $I = 1$ NLO/LO | **`-1.2356`** | **`-3.0379`** | **`-7.3684`** |

In $I = 1$, $C_0^{\overline{\mathrm{MS}}} = +13.3(5.6)\;\mathrm{fm}^2$ has the opposite sign to the physical attractive LO value and relies on a $-124\%$ to $-737\%$ NLO cancellation from $D_2 = 76\;\mathrm{fm}^4$ across the entire fitted pion-mass window.

### 4.3 ERE pole self-consistency, derivative Jacobian, and cross-paper comparison

- **Quartic ERE pole check (`2611.07864v2` Table II, all 8 rows):** Solving $-a_0^{-1} - \frac{1}{2} r_0 \kappa^2 + P_0 \kappa^4 + \kappa = 0$ with $\hbar c = 197.3269804\;\mathrm{MeV\cdot fm}$ matches the published $\kappa$ to $\le 0.82\;\mathrm{MeV}$ on 7/8 rows; the largest gap is **`2.18 MeV`** on `I=1` D251 (`-105.18` vs. published `-103(13) MeV`), and the largest reciprocal deviation $a_0 \cdot a_0^{-1} - 1$ is **`+0.170`** on `I=0` J250 ($a_0^{-1} = -0.13(10)$, $a_0 = -9(11)$), reflecting skewness/Jensen bias of nonlinear inversions under broad distributions.
- **Exact ERE pole Jacobian identity (`2611.07864v2` Table `tab:EFTobservables`, all 4 rows):** Differentiating the quartic pole equation gives $(1 - r_0 \kappa + 4 P_0 \kappa^3)\,d\kappa/dM_\pi = da_0^{-1}/dM_\pi + \frac{1}{2}\kappa^2\,dr_0/dM_\pi - \kappa^4\,dP_0/dM_\pi$. With $J = 0.595044$ ($I=0$) and $J = 1.114778$ ($I=1$), $(da_0^{-1}/dM_\pi)/J$ reproduces $d\kappa/dM_\pi$ to max residual **`0.0289`** (`I=0` Weinberg: `-0.5882` vs. `-0.56`; `I=0` KSW: `-0.2689` vs. `-0.24`; `I=1` Weinberg: `-0.3498` vs. `-0.35`; `I=1` KSW: `-0.7625` vs. `-0.77`), with the $I=0$ KSW residual `+0.0289` matching $\frac{1}{2}\kappa^2 (dr_0/dM_\pi)/J \approx +0.0212$ from our computed $dr_0/dM_\pi = +0.4691\;\mathrm{fm}^2$.
- **Cross-check with `arXiv:2605.16977v2` (Zhang et al., $m_\pi \approx 292\;\mathrm{MeV}$):** Table I geometries yield $m_\pi L = 3.7397, 4.9863, 7.4794$ (published `3.75, 5.01, 7.52`), and $2 m_N - E_{\mathrm{pole}} = 6, 10\;\mathrm{MeV}$ (published `6(+5,-3)`, `11(+6,-5) MeV`). Compared with BaSc D251 ($M_\pi \approx 283\;\mathrm{MeV}$, relativistic $B = 2M_N - 2\sqrt{M_N^2 - \kappa^2}$), the $I = 1$ virtual binding energies agree closely (`10.236` vs. `11(+6,-5) MeV`), while the $I = 0$ virtual binding energies show mild tension (`1.179` vs. `6(+5,-3) MeV`; `2605.16977v2` omits $^{3}S_1$–$^{3}D_1$ mixing, whereas it reanalyses its spectra with the Non-Perturbative Hamiltonian framework (NPHF) to include the left-hand cut and reports results consistent with its Lüscher analysis — abstract, Sec. V, and Summary).
- **Verbatim upstream LaTeX/notational quirks (6 recorded in `data/literature_audit.json`):**
  1. `arXiv:2611.07864v2` (`NNletter.tex:181`): stray literal `no ` before `\end{tikzpicture}` inside `\begin{abstract}`.
  2. `arXiv:2611.07864v2` (`NNletter.tex:494`, Eq. B1): uncancelled $\pi/\pi^2$ in $-3\pi g_{\pi NN}^2 M_\pi^3 / (32\pi^2 M_0^2)$.
  3. `arXiv:2611.07864v2` (`NNletter.tex:526`, `table:KSWfits`): caption omits $\mu = 300\;\mathrm{MeV}$ (stated only in line 496).
  4. `arXiv:2605.16977v2` (`main_v4.tex:635`): misspelling `L\"ushcer` for `L\"uscher`.
  5. `arXiv:2402.11759v1` (`BB3.tex:592`): typo `liner setup` for `linear setup`.
  6. `nucl-th/9802075` (`NNdraft_060398.tex:1180`): duplicate superscript `{\cal A}_0^{(II)}+{\cal A}_0^{(II)}` instead of `{\cal A}_0^{(II)}+{\cal A}_0^{(III)}`.
