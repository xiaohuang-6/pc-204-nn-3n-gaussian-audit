# PC-204: Partial Result — Archive Audit, Exact Correlated Gaussian Theory, Identifiability Limits, and 2026 Lattice-QCD 2N/3N Literature Audit

Honest **partial result** for OpenRSI Physics Commons problem **PC-000204** (*Constraining the two- and three-nucleon interaction from QCD*). See [`proof.md`](proof.md) for complete derivations, tables, and explicit scope boundaries, and [`log.md`](log.md) for the chronological verification log.

## Contents

- `archive/` — verbatim `problem.json`, `README.md`, `solve.cpp`, and lossless `gzip -9 -n` shards `results_0..3.json.gz` (32,768 rows total; scheduler scripts and logs omitted).
- `src/solve_fixed.cpp` — portable ISO C++17 repair, replay, exact closed-form evaluator (`p`, `q`, `z_sep`, `z_corr`, `z_3pair`, finite-$R$ moment, dimensionless $\tilde{D}_b$), and convergence/cutoff sweep tool (`-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`).
- `src/audit_and_certify.py` — SHA-256 archive verification, 32,768-row replay and exact audit, `SymPy` symbolic proofs, 95-dps `python-flint` Arb certifications, 50/60-dps `mpmath` + `scipy.integrate.dblquad` checks, and primary-source literature audit (`2611.07864v2`, `2610.23332v2`, `2605.16977v2`, `2402.11759v1`, `1910.07961v3`, `nucl-th/9802075`).
- `data/` — `archive_manifest.json`, `audit_summary.json`, `convergence_checks.json`, `theorems_exact.json`, and `literature_audit.json`.
- `verify.sh` — self-contained deterministic verification script and 16-test `--tamper` suite.
- `check_output.txt` — canonical stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (byte-identical across two consecutive runs).
- `proof.md`, `log.md`, `manifest.json`, `trace/events.jsonl`.

## Reproduction

Requires `g++` (C++17), `python3` with `numpy`, `scipy`, `sympy`, `mpmath`, and `python-flint` (optional fallback to `mpmath`).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

## Key Verified Metrics

- **Archive audit (32,768 rows, 7 files SHA-256 verified):** `32,736 / 32,768` exact JSON row matches (`max |D_arch - D_rep| = 1.000e-13`, `max |p_arch - p_rep| = 0`); `max |p_arch - p_exact| = 5.000e-12`, `max |D_arch - D_exact| = 5.085e-13`; length-unit rescaling flips the sign of `D = 3*(q - p) + q^2` on `4,759 / 4,763` positive rows ($\lambda = 10$) and `28,005 / 28,005` negative rows ($\lambda = 0.1$); over-refining the midpoint rule from `N = 512` to `N = 65536` degrades `min_b_r030` error by `169x` (`2.776e-17 -> 4.691e-15`).
- **Theorem 1 (exact integrals, separability & rescaling zero):** `z_corr / z_sep -> 8/(3*sqrt(3))` (`35.05%` zero-range underestimate; archive range `[1.1446, 1.5026]`); 95-dps Arb enclosure `<= 8.890e-95`; `p` quadrature diff `6.682e-52`; 2D `z_corr` `dblquad` rel diff `1.007e-15`; exact 95-dps `R = 12 fm` truncation `4.255e-19 < 4.256e-19` Mills' bound; exact unit-rescaling zero crossing $\lambda_* = [q^2/(3(p-q))]^{1/3}$ (`0.610902516689` at $b=1.2\;\mathrm{fm}, r_0=0.30\;\mathrm{fm}, c=0.7$, $|D(\lambda_*)| = 0.000\times 10^0$ at 50 dps).
- **Theorem 2 (identifiability, weighted D-optimality & no-go):** endpoints $\{b_{\min}, b_{\max}\}$ are uniquely D-optimal under $\sigma(b) \propto p(b)$ (`6/6` for both $z_{\mathrm{corr}}$ and $z_{\mathrm{sep}}$; likewise $\sigma(b) \propto z(b)$), **not** under uniform weighting (`0/6`; at $r_0 = 0.30\;\mathrm{fm}$ corr peaks at `(0.926586, 1.195471) fm`, ep/max `0.543142`) or column normalization (`0/6`; peaks at `(1.330578, 1.775957) fm`, ep/max `0.595909`); exact zero-range rank-2 deficiency ($\mathrm{VIF}_\alpha = \infty$); finite-$r_0$ `VIF_alpha = 7.129e+04` at $r_0 = 0.30\;\mathrm{fm}$ (`9.219e+05` at $0.15\;\mathrm{fm}$, scaling log-slope `3.582 -> 4.0`); unmodeled $\alpha = 0.06$ biases `(C_0, D_0)` by `(-16.85%, -25.31%)`.
- **Theorem 3 (literature audit):** `2611.07864v2` KSW Eqs. (A1)–(A2) match `nucl-th/9802075` symbolically (`exact_zero` PDS RG residual for $r_0$); `table:KSWfits` exhibits `|NLO/LO|` up to `2.3788` ($I=0$) and `7.3684` ($I=1$); quartic ERE pole max gap `2.18 MeV` (`I=1` D251); ERE pole Jacobian max residual `0.0289`; `6` verbatim upstream LaTeX typos documented.
- **Tamper suite:** `TAMPER_TESTS_REJECTED=16/16`.

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
