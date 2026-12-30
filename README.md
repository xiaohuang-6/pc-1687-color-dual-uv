# PC-1687 — Power-Counting Bounds, Lower-Loop Reconstruction, Five-Loop Jacobi Audit, and Exact-ℚ Obstruction Certificate

[![License: Apache-2.0](https://img.shields.io/badge/code-Apache--2.0-blue.svg)](LICENSE)
[![License: CC BY 4.0](https://img.shields.io/badge/text%20%26%20data-CC%20BY%204.0-lightgrey.svg)](LICENSE)

This repository delivers a self-contained, independently verified **partial result** toward OpenRSI Physics Commons problem **[PC-1687 (`PC-001687`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1687)**: *"Color-dual four-point integrands with manifest ultraviolet power counting bounds"* (specifically, maximally supersymmetric Yang-Mills theory at five loops and beyond).

> **Honest scope:** Whether a strictly manifest off-shell color-dual four-point $\mathcal{N}=4$ sYM integrand exists at five loops (for $k_{\max} \in \{4,5,6\}$ without the $D=24/5$ supergravity pole hypothesis, or $k_{\max} \in \{5,6\}$ for pure $\mathcal{N}=4$ sYM) and beyond ($L \ge 6$) remains strictly **open** as of 27 Dec 2026 (`arXiv:2612.43655v1`, Sec. I).

---

## Summary of Certified Results (T1–T6)

| Theorem | Script | Derived Output | Headline Certified Result |
| --- | --- | --- | --- |
| **T1** | [`scripts/prove_t1_power_counting.py`](scripts/prove_t1_power_counting.py) | [`data/results_t1.json`](data/results_t1.json) | Exact $L=1\text{–}10$ critical-dimension ladder ($D_c = 4+6/L$, $k_{\max}^{\mathrm{SYM}}=2(L-2)$, $k_{\max}^{\mathrm{DC}}=L-2$); $L=5$ separation ($k_{\max}\le 3$: $\omega_{\mathrm{GR}}(24/5)\le -2$; $k=4$: $0$; $k=5,6$: $+2,+4$); 28 Weinberg subgraph pairs; SymPy checks of 4-loop masters `N18`/`N28` (`arXiv:1201.5366`); Arb 80-dps error `2.19e-79`. |
| **T2** | [`scripts/prove_t2_lower_loops.py`](scripts/prove_t2_lower_loops.py) | [`data/results_t2.json`](data/results_t2.json), [`data/t2_l3_verify.json`](data/t2_l3_verify.json) | Exact-$\mathbb{Q}$ (`flint.fmpq_mat` + independent sparse `Fraction` check) cubic enumeration & BCJ reconstruction: $L=2$ (`3` graphs = `2` 1PI + `1` 1PR, unique $k=0$ `[-s, s]`); $L=3$ (`17` graphs closed under flips, exact `12` core graphs; $k=0$ hom `dim ker=2`, $k=1$ hom `dim ker=3` for both `12g` and `17g` so extra `5` vanish identically; independent 10-prop rung-rule cut $s(p_5+p_2)^2$ kills $k=0$ via **4-row exact Farkas `y^T b = 4545`** and together with $N_{G_{12}[2]}=s^2$ uniquely selects `arXiv:1909.01358` Table 15, `denom=3`). |
| **T3** | [`scripts/prove_t3_t4_five_loop_audit.py`](scripts/prove_t3_t4_five_loop_audit.py) | [`data/results_t3.json`](data/results_t3.json) | Forensic audit of `arXiv:1804.09311` (`anc/N4YM_5loop.m`, SHA-256 `d5ded300...`, not redistributed): `752` diagrams (`410+342`), `94` zero numerators, `170,170` terms, `0` homogeneity/Aut/comb/forbidden-bubble errors, **`27` chordless 1-loop $n$-gon violations** (`0` boxes out of `1,350`; `7` pentagons `deg=2`, `11` hexagons `deg=3`, `2` hexagons `deg=4` [`G[320]`, `G[329]`], `7` heptagons `deg=4`). |
| **T4** | [`scripts/prove_t3_t4_five_loop_audit.py`](scripts/prove_t3_t4_five_loop_audit.py) | [`data/results_t4.json`](data/results_t4.json) | Full `12,032`-edge Jacobi census: `5,313` 2-term + `6,719` 3-term (`451` zero, `6,268` nonzero; `2,111` unique triples, `1,950` nonzero), `0` unlisted partners, `0` 1-term fails. Off-shell 2-term passes `2,046/2,046` on `G[1..202]` and breaks **`2,029/5,313`** (`38.2%`) on `G[203..752]`; `63/63` (`100%`) spread samples vanish identically on the 15-prop NMC (contact terms). |
| **T5** | [`scripts/prove_t5_five_loop_unsat.py`](scripts/prove_t5_five_loop_unsat.py) | [`data/results_t5.json`](data/results_t5.json), [`data/t5_minimal_core.json`](data/t5_minimal_core.json) | Self-contained **1-graph exact-$\mathbb{Q}$ obstruction core** on 1PI bipartite 5-loop graph **`G[280]`** (`3` independent 1-loop boxes, `0` forbidden subdiagrams, `270` vars at $K=3$, `0.13s` first-principles rebuild). Closed-form 16-prop rung-rule cut $s^2((p_{18}-p_{13})^2)^2$ yields a **41-row pure-`MC` integer Farkas certificate** (`y^T A = 0`, `y^T b != 0`, `74` digits; zero reliance on Jacobi, symmetry, or $s,t$). Relaxing either $K=3\to 4$ or $n$-gon $\le n-4 \to n-3$ flips `UNSAT` to `SAT`. |
| **T6** | [`scripts/prove_t6_literature_audit.py`](scripts/prove_t6_literature_audit.py) | [`data/results_t6.json`](data/results_t6.json) | Deterministic dynamic audit of 17 primary arXiv records (`5` `checked_by_calculation`, `12` `manual_reading_only`; `--verify-local-cache` separately confirms `17/17` local PDFs). Verifies `1804.09311` Eq. (6.11) = `-17.8804` vs `-17.9`, Table II, `1207.6666` ratio `45.0272` vs `45.0`, `2112.05178` Table I sums, `1201.5366` `43×2=86`, and upheld challenge `#6734`. |

---

## Independent Verification & Reproducibility

Run the full self-contained pipeline (requires Python 3.10+, `sympy`, `python-flint`, `mpmath`, and `g++` with C++17; **no** private arXiv PDFs, `.tex` sources, or `N4YM_5loop.m` required):

```bash
./reproduce.sh
```

What `./reproduce.sh` verifies:
1. Refuses `PYTHONOPTIMIZE` / `-O` / `-OO` with literal exit code `2` so assertions cannot be stripped.
2. Executes `T1`, `T2`, `T3+T4` (`--verify-derived`, or `--source $PC1687_N4YM_5LOOP` when supplied privately), `T5`, and `T6` with `PYTHONDONTWRITEBYTECODE=1`.
3. Compiles and runs [`cpp/verify_pc1687.cpp`](cpp/verify_pc1687.cpp) with `-std=c++17 -O2 -Wall -Wextra -Werror` (zero warnings, zero runtime Python dependency), independently verifying T1 exact rationals/Weinberg bounds/Eq. (6.11), T2 `L=3 k=0` Farkas & `k=1` 2,969-equation solution across 5 large primes, and T5 `G[280]` cubic topology & 74-digit Farkas certificate across 5 large primes.
4. Runs the **43-test adversarial tamper suite** [`tests/test_tamper.py`](tests/test_tamper.py) (asserting 100% rejection of optimization flags, Farkas `y`/`b`/`A`/row/`n_vars` edits, solution/RHS edits, topology/orientation edits, closed-form MC RHS edits, T3/T4/T6 cross-checks, and SHA-256 manifest edits).
5. Asserts `PYC_COUNT=0`.

See [`docs/proof.md`](docs/proof.md) for derivations and [`log.md`](log.md) for chronological bug-catch notes and Slurm run IDs.

## Licensing & Redistribution

Code is licensed under **Apache-2.0**; original text, analytical derivations, and derived JSON verification artifacts are licensed under **CC BY 4.0** (see [`LICENSE`](LICENSE)). **No** third-party arXiv PDFs, LaTeX sources, or ancillary files (`N4YM_5loop.m`) are redistributed in this repository.
