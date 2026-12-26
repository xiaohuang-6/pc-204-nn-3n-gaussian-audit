# PC-204 Research and Verification Log

1. **Duplicate & Scope Check:** Queried `OpenRSI-Foundation/physics-commons` for `PC-204` and `PC-000204`. Confirmed zero prior `xiaohuang-6` submissions and zero `accepted` solutions for `PC-204` (open `#8608` by `Schuture` is an independent `needs-review` lattice-QCD 2N-to-3N EFT refit; closed `#204` is unrelated Problem 21).
2. **Primary Literature Inspection:** Downloaded and directly inspected arXiv LaTeX sources for `1910.07961v3`, `2402.11759v1`, `2605.16977v2`, `2610.23332v2`, `2611.07864v2`, and `nucl-th/9802075` (KSW 1998). Checked `2611.07864v2` `table:KSWfits` central values ($D_2 = C_2 = 52$ and $76$): initially suspected a copy-paste typo, verified via direct evaluation of Eqs. (A1)–(A2) that both values are genuine and reproduce physical $a_0^{-1}$ and $r_0$ to $\sim 1\%$ (catching and fixing a temporary unit-inversion factor `hc` vs. `1/hc` during scratch sanity checking).
3. **Archive Packaging & Redaction:** Copied `problem.json`, `README.md`, `solve.cpp`, and lossless `gzip -9 -n` copies of `results_0..3.json` into `archive/` with SHA-256 digests in `data/archive_manifest.json`. Omitted scheduler script, prebuilt binary, stage tag, and empty scheduler logs.
4. **Portable Solver Repair:** Wrote `src/solve_fixed.cpp` using pure ISO C++17 headers (removing `<bits/stdc++.h>`, `M_PI`, unguarded `argv`, shadowed `n`, unused `G`/`h`/dead branches), adding exact closed forms ($p$, $q$, $z_{\mathrm{sep}}$, $z_{\mathrm{corr}}$, $z_{\mathrm{3pair}}$, finite-$R$ moment, dimensionless $\tilde{D}_b$), replay mode, and convergence/cutoff sweeps. Compiles with zero warnings under `-O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`.
5. **Caught & Fixed Bugs During Verification Iterations:**
   - `z_3pair` initially omitted the redundant-constraint factor $r_0^{-3}$ coming from $\mathbf{r}_{12} + \mathbf{r}_{23} + \mathbf{r}_{31} = 0$; caught immediately by `SymPy` and fixed in both `src/solve_fixed.cpp` and `src/audit_and_certify.py`.
   - `SymPy` radical denesting on `((3 b^2 + 2 r_0^2)^2)^(3/2)` required comparing squares of strictly positive expressions.
   - `python-flint 0.9.0` uses `.contains(0)` rather than `.contains_zero()`.
   - Initial `mp.quad` nested 2D radial quadrature for $z_{\mathrm{corr}}$ took ~70 s per call; replaced with independent `scipy.integrate.dblquad` tightly bracketed around the correlation ridge $v = u/\sqrt{3}$ (zero `IntegrationWarning`, relative error `1.007e-15`, full single verification pass in `~14 s`).
   - `SymPy` RG substitution required matching `sp.diff(C0_f, mu)` rather than `mu * sp.diff(C0_f, mu)`.
   - Unpacked 3-tuple `eval_ksw(138.1 ± eps)` cleanly in the derivative check.
6. **Key Surprise Discovered:** On the smooth even-Gaussian archive integrand, the composite midpoint rule reaches the float64 floor by $N = 128\text{--}512$ (`2.776e-17` at $N = 512$ for `min_b_r030`); over-refining to $N = 65536$ ($128\times$ more work) degrades accuracy by $169\times$ to `4.691e-15` via sequential floating-point summation rounding.
7. **Full Verification Gates Passed:**
   - `data/*.json` generated deterministically via `src/audit_and_certify.py --write`.
   - `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` × 2: both exited `0`, byte-identical to `check_output.txt` (`PC204_VERIFY_OK`, ~13.5–14.1 s each).
   - `bash verify.sh --tamper`: `TAMPER_TESTS_REJECTED=14/14` (~152 s).
   - Next step: push pinned commit, execute fresh remote `clean-clone` replay, run leak/bytecode/delimiter/header checks, verify HTTP 200 on pinned URLs, and submit issue.
