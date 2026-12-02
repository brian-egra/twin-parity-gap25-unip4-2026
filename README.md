# Two-Sided Localization of Twin-Prime Parity Defects, Zero-Exception Kloosterman Matrix Bounds via Unipotent Monodromy, and Structural Barriers for Bounded Prime Gaps

**Author:** Brian Daley (Egra, `brian@egra.ai`)  
**Date:** December 2, 2026  
**License:** MIT

This repository contains the complete LaTeX manuscript (`paper/main.tex`), deterministically compiled PDF (`paper/main.pdf`), exact rational and degree-$24$, $265$-bit interval-arithmetic certificates (`certificates/`), and a standalone zero-solver verifier (`scripts/verify_records.py`) for five results in analytic number theory.

---

## Summary of Results and Dependency Classification

We separate (i) published refereed theorems, (ii) unrefereed companion and September 2026 (revised October 3, 2026) UCLA bundle components that do not use Hypothesis~A4 (`AstraSharifi2026P1`, `AstraSharifi2026P3`), and (iii) Hypothesis~A4 itself (`AstraSharifi2026P4`, Proposition~3.1):

| Result | Status / Dependencies | Standing Benchmark (Dec 2, 2026) | This Paper |
| :--- | :--- | :--- | :--- |
| **Theorem 1** (`\mathcal{P}_3`) | **Unconditional** (published Weil Type~I, BFI 1986 Thm. $5^*$, Maynard 2025 Lemmas 8.5 & 20.4–20.7 + unrefereed companion `Daley2026a` for $\mathcal{P}_1$) | Pouly (`hexagon:2611.01206v1`): gap $2/13$, area $1/312$; Daley (`5652e4f`): gap $1/5$, area $1/140$ | **Reflection gap $1/4$** ($+62.5\%$ over Pouly), opposite-sign rate $e^{(7/8)m}$, edge $(1/2, 9/14)$ / $(5/14)^j$, equal-order base $(55/288)^j$, **excluded area $197/21560 \approx 2.851\times$ Pouly** |
| **Theorem 2** (`(4/7, 4/7)`) | **100% Unconditional** (published theorems only) | Open diagonal wall | Exact reduction under (I1)–(I3) to a dyadically restricted piece of shifted ternary divisor correlation $\sum_{n \sim X} d_3(n)d_3(n+2)$ |
| **Theorem 3** (`C^{(3)}`) | **100% Unconditional (published $\ell$-adic sheaf theory ONLY, zero unrefereed inputs)** | Rank-$4$ $\|D_p\|_{\mathrm{op}}$ bound (`AstraSharifi2026P3`, Prop. 3.1) | Exact 1D unitary factorization $F_- D_p^{(h,\nu)} F_-^* = U_{-h\nu^{-1}} P_{\nu^2}^* \mathbf{B}_p P_{\nu^2} U_{-h\nu^{-1}}^*$ and **zero-exception bound $|C^{(3)}_{a,b}(t_1,t_2,t_3;p)| \le C_3 p^{11.5}$** for all odd $p > 2$ (explicit threshold $p_0 = 41$) |
| **Theorem 4(a)** (`\theta_{\mathrm{pure}}, H_m`, Zero A4) | **Zero Hypothesis A4** (Theorem 3 + Polymath8a 2014 published Thm. 2.8(v) Type~III + unrefereed Sept. 2026 UCLA bundle `AstraSharifi2026P1`, `AstraSharifi2026P3`) | $\theta_{\mathrm{pure}} = 21/40$ (Stadlmann 2025); $H_m$: $3.8075$ (Stadlmann 2025), $3.80428$ (Giraudin Nov 4) | **$\theta_{\mathrm{pure}} = 1439/2740 = 0.52518248\ldots > 21/40$**; **$H_m \ll \exp(3.80230\,m)$** (baseline zero-A4) and **$H_m \ll \exp(3.80135\,m)$** (with Theorem 3) |
| **Theorem 4(b)** (`\theta_H, H_m`, With A4) | **Conditional on Hypothesis A4** (`AstraSharifi2026P4`, Prop. 3.1) **+ unrefereed Sept. 2026 UCLA bundle** (`AstraSharifi2026P1`, `AstraSharifi2026P3`) | $\theta_H = 93/176$ (UCLA bundle); $H_m$: $3.7877$ (UCLA bundle), $3.78532$ (Daley `5652e4f`) | **$\theta_H = 1593/3014 = 0.52853351\ldots > 93/176$**; **$H_m \ll \exp(3.78440\,m)$** ($C \le 3.784399138553953547$) |
| **Theorem 5** (`H_1 \le 176` barriers) | **100% Unconditional** (exact $\mathbb{Q}$ 7D polytope + convex geometry) | $H_1 \le 186$ (OpenAI, uncond.), $H_1 \le 180$ (Allahyar–Yianni, cond.) | Conjectural full $S_\infty$ limit caps at $\theta_H = 327/616 < 0.53204$; linear weighting on bipartite conflict graphs cannot beat $\mathrm{DHL}[k-1,2]$, whereas dynamic 2D Selberg quadratic pair-exclusion bypasses the linear polytope |

---

## Independent Verification (Zero External LP Solvers)

The standalone script `scripts/verify_records.py` requires **only** Python 3 standard library (`fractions`, `cmath`, `math`) plus `mpmath` (zero `numpy`, zero `scipy`, zero `sympy`, zero external LP solvers). It contains **zero `assert` statements** (verified via AST inspection) and uses explicit `RuntimeError` guards so it is immune to `PYTHONOPTIMIZE=1` / `python3 -O`.

Run full verification together with live finite-field checks across $p \in \{7, 11, 13\}$ (including Eq.~(5) at both $(h, \nu) = (0, 1)$ and $(2, 3)$) and all 10 mathematical tamper-rejection negative controls:

```bash
PYTHONOPTIMIZE=1 python3 -O scripts/verify_records.py --negative-controls
```

Run an individual uncaught tamper test (must raise `RuntimeError` and exit non-zero):

```bash
PYTHONOPTIMIZE=1 python3 -O scripts/verify_records.py --tamper-test NC7_understate_zeroA4_C_hi
PYTHONOPTIMIZE=1 python3 -O scripts/verify_records.py --tamper-test NC5_p0_below_41
```

Verify file integrity against `SHA256SUMS.txt`:

```bash
shasum -a 256 -c SHA256SUMS.txt
```

---

## Repository Contents

- `paper/main.tex` — Complete LaTeX manuscript with deterministic build preamble (`\pdfinfoomitdate=1`, `\pdftrailerid{}`, `\pdfsuppressptexinfo=-1`).
- `paper/main.pdf` — Deterministically compiled PDF (3-pass `pdflatex`, zero warnings, zero overfull/underfull boxes, byte-identical rebuild verified).
- `certificates/parity_defect_gap25_exact.json` — Exact rational vertices, Maynard Lemma 20.7 $Q_2$-intervals, excluded areas, reflection gap, error bases, and $(4/7, 4/7)$ coincidences for Theorems 1 and 2.
- `certificates/unip4_C3_Hm_and_barriers_265bit_cert.json` — Self-contained published-only norm/telescope constants, algebraic data ($P_1, P_2$, $\mathrm{SL}_2$ Clebsch–Gordan blocks, $p_0 = 41$), 10D continuous $\mathbb{Q}$ polytope (Cone 1 + Cone 2), 3-simplex $P_E$ triangulation, $3 \times 18$ exact $\mathbb{Q}$ margins, degree-$24$ $265$-bit strict outward-rounded `mpmath.iv` enclosures, and admissible $t_{38}/t_{39}/t_{40}$ conflict graphs for Theorems 3–5.
- `scripts/verify_records.py` — Standalone zero-solver verifier + live finite-field checks ($p \in \{7, 11, 13\}$) + 10 negative controls.
- `SHA256SUMS.txt` — SHA-256 checksums for all tracked files.
- `LICENSE` — MIT License.
