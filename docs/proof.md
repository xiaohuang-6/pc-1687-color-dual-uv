# Analytical Derivations & Certified Results for PC-1687

This document summarizes the six certified results (**T1–T6**) in our **partial result** toward OpenRSI Physics Commons problem **PC-1687** (*Color-dual four-point integrands with manifest ultraviolet power counting bounds*). Whether a strictly manifest off-shell color-dual four-point $\mathcal{N}=4$ sYM integrand exists at five loops (for $k_{\max} \in \{4,5,6\}$ without the $D=24/5$ generalized-double-copy constraint, or $k_{\max} \in \{5,6\}$ for pure $\mathcal{N}=4$ sYM) and beyond ($L \ge 6$) remains strictly **open**.

---

## Theorem 1 — Exact Power-Counting Ladder, $L=5$ Separation, and Weinberg Subdiagram Bounds (`scripts/prove_t1_power_counting.py`)

For connected cubic four-point graphs at loop order $L \ge 1$, Euler's formula and trivalence yield:
$$V = 2L + 2, \qquad P = 3L + 1, \qquad 3V = 2P + 4, \qquad P - V + 1 = L.$$
With maximal loop-momentum numerator degree $k$ (in $p_i \cdot p_j$ counts of degree $L-1$ in Mandelstam/loop invariants, so mass dimension of $N$ is $2(L-1)$ and loop-momentum power is $k \in \{0, \dots, 2(L-1)\}$):
$$\omega_{\mathrm{SYM}}(L, D, k) = LD + k - 2(3L+1), \qquad \omega_{\mathrm{GR}}(L, D, k) = LD + 2k - 2(3L+1).$$
Comparing against the established four-point critical dimension $D_c(L) = 4 + 6/L$ for $L \ge 2$ (`arXiv:1804.09311` Table II; $D_c(1) = 8$):

- **Manifest $\mathcal{N}=4$ sYM bound:** $k_{\max}^{\mathrm{SYM}}(L) = 2(L-2)$ (for $L=5$: $k_{\max}^{\mathrm{SYM}} = 6$, $\omega_{\mathrm{SYM}}(26/5) = 0$).
- **Manifest naive double-copy bound ($\omega_{\mathrm{GR}}(D_c) \le 0$):** $k_{\max}^{\mathrm{DC}}(L) = L - 2$ (saturated at $L=2,3,4$ with $k=0,1,2$; for $L=5$: $k_{\max}^{\mathrm{DC}} = 3$, giving $D_c^{\mathrm{GR}} = 26/5$).
- **$D^8 R^4$ line ($D_c = 2 + 14/L$):** $k_{\max} = 2L - 6$ (for $L=5$: $k_{\max} = 4$ gives $D_c^{\mathrm{GR}} = 24/5$).

At $L = 5$, evaluating at the nonvanishing $D = 24/5$ five-loop $\mathcal{N}=8$ supergravity UV pole coefficient of `arXiv:1804.09311` Eqs. (6.9)–(6.11):
$$-\frac{16 \times 629}{25}\left(\frac{0.563}{48} + \frac{0.523}{16}\right) \approx -17.8804 \quad (\text{printed } -17.9),$$
we obtain exact separation across $k_{\max} = 0, \dots, 8$:
- $k_{\max} \le 3$: $\omega_{\mathrm{GR}}(24/5) = -2$ (for $k=3$), $-4$ ($k=2$), $-6$ ($k=1$), $-8$ ($k=0$); overall convergent in $D = 24/5$ (and strictly convergent under the explicit Weinberg subdiagram hypothesis $k'(L', E') < E' - 3 + \frac{3}{5}L'$ for $1 \le L' \le 4$, $2 \le E' \le 8$; note global $k \le 3$ alone does not automatically imply every $(L', E')$ bound, and all 28 pairs are tabulated explicitly in `data/results_t1.json`).
- $k_{\max} = 4$: $\omega_{\mathrm{GR}}(24/5) = 0$ (marginal; logarithmic divergence permitted in $D=24/5$) and $\omega_{\mathrm{GR}}(22/5) = -2 < 0$ (manifestly finite in $D=22/5$).
- $k_{\max} \in \{5, 6\}$: $\omega_{\mathrm{GR}}(24/5) \in \{+2, +4\}$ (power divergence permitted), while $\omega_{\mathrm{SYM}}(26/5) \in \{-1, 0\}$ (still compatible with pure-SYM $D_c = 26/5$).
- $k_{\max} \ge 7$: violates pure-SYM $D_c = 26/5$ per graph (and odd $k_{\max} \ge 7$ cannot retain an even $(s,t)$ factor).

Cross-check: SymPy `1.14.0` verifies the 4-loop master numerators $N^{(18)}$ (25 terms) and $N^{(28)}$ (28 terms) from `arXiv:1201.5366` Eqs. (4.20)–(4.21): total degree 3, loop degree $\le 2$, $\deg_{\ell_5}, \deg_{\ell_6} \le 1$, $\deg_{\ell_7} = \deg_{\ell_8} = 0$, vanishing at $s = t = 0$, and exact simultaneous-substitution automorphism invariance of $N^{(28)}$. Arb 80-dps verification yields maximum enclosure error `2.19e-79`.

---

## Theorem 2 — Exact Lower-Loop Enumeration & Color-Dual Reconstruction ($L = 1, 2, 3$) (`scripts/prove_t2_lower_loops.py`)

Enumerating connected cubic four-point multigraphs with no 1-loop tadpoles, bubbles, or triangles (closed under Jacobi edge flips) and solving over exact $\mathbb{Q}$ (`Fraction`):
- **$L = 2$:** 3 no-triangle cubic graphs (2 1PI double boxes + 1 1PR $2L$-2pt graph). On the 2 1PI graphs at $k_{\max} = 0$ with $N_{\mathrm{planar}} = s$, exact elimination yields the unique solution $(-s, +s)$ (`dim ker = 0`); on all 3 graphs homogeneously, `dim ker = 1`.
- **$L = 3$:** Jacobi edge-flip closure yields all **17** no-triangle cubic graphs (`arXiv:1909.01358` Sec. 6.4). Excluding subdiagrams `{2L_2pt, 3L_2pt, 2L_3pt, bridge_vac}` isolates the exact **12** core graphs (`G3[0,1,2,3,5,6,7,9,10,12,13,14]`), excluding 5 (`G3[4,8,11,15,16]`).
  - At $k_{\max} = 0$ (`n_vars = 36`, `n_eqs = 197`), homogeneous Jacobi + Automorphism + box-bound constraints admit a **2D** pure-$(s,t,u)$ kernel (`dim ker = 2`), so fixing only $N_{\mathrm{ladder}} = s^2$ still leaves a unique pure-$(s,t,u)$ Jacobi solution (`dim ker = 0`).
  - Imposing the independent 10-propagator rung-rule maximal cut $N_{G_{12}[4]}|_{\mathrm{MC}} = s(p_5 + p_2)^2 = s(2p_5 \cdot p_2)$ on the unique `(c4,c5,c6) = (2,1,1)` graph renders $k_{\max} = 0$ strictly **UNSAT**, certified by a **4-row** exact integer Farkas vector ($y^\top A = 0, y^\top b = 4545 \ne 0$), cross-checked across 5 large primes in ISO C++17.
  - At $k_{\max} = 1$ (`n_vars = 252`, `n_eqs = 2969`, `jac_stats = {2-term: 82, 3-term: 38}`), both the 12-graph and full 17-graph homogeneous systems have **`dim ker = 3`** (so all 5 excluded graphs vanish identically: 2 pure-$(s,t,u)$ $k=0$ families + 1 physical $k=1$ direction). Also `require_st=False` and `use_ngon=False` both stay `dim ker = 3`. Imposing the two independent maximal cuts $N_{G_{12}[2]} = s^2$ and $N_{G_{12}[4]}|_{\mathrm{MC}} = s(p_5 + p_2)^2$ pins a **unique** solution (`dim ker = 0`, common denominator `3`), matching `arXiv:1909.01358` Table 15 (`(a)–(d)` = $\pm s^2$, `(j)–(l)` = $\pm s(t-u)/3$, `(e)–(i)` degree $k=1$ with denominator `3`), verified across all 2,969 equations modulo 5 large primes in ISO C++17.

---

## Theorem 3 — Forensic Audit of `arXiv:1804.09311` (`anc/N4YM_5loop.m`, 752 Diagrams) (`scripts/prove_t3_t4_five_loop_audit.py`)

Using a zero-recursion shunting-yard parser on the private cached copy of `anc/N4YM_5loop.m` (SHA-256 `d5ded300c829760f8561b9469f2925c0eca0c3400498b9ea8e54e1a45aeb1252`, **not** redistributed):
- **752 diagrams** (`410` original + `342` additional); **94** identically zero numerators (all in `411..752`); **170,170** total numerator terms (`min = 0, median = 83, max = 2159`).
- **Loop-momentum degree histogram:** `{zero: 94, 0: 9, 1: 14, 2: 172, 3: 298, 4: 165}` (`1..410`: `{0:9, 1:9, 2:51, 3:200, 4:141}`; `411..752`: `{zero:94, 1:5, 2:121, 3:98, 4:24}`).
- **Consistency passes:** `homogeneity_errors = 0`, `missing_st_errors = 0`, `comb_mismatches = 0`, `aut_sym_failures = 0`, `forbidden_true_bubbles_hits = 0`, `color_odd_graphs = 23`.
- **Structural flags:** `1PR_dangling_tree = 293`, `4L_2pt_doubleprop = 21`, `5L_1pt = 6`.
- **Finding 1 — 27 chordless 1-loop $n$-gon violations ($\deg_q > n - 4$):** `0` box violations out of `1,350`, but `27/27` chordless violations occur at $n \in \{5, 6, 7\}$: `7` pentagons (`deg = 2`), `11` hexagons (`deg = 3`), `2` hexagons (`deg = 4`, excess `+2`: **`G[320]`** and **`G[329]`**), and `7` heptagons (`deg = 4`). Leading $q^4$ terms of `G[320]` and `G[329]` vanish on `q^2 = 0` (proportional to $(q^2)^2 s(u-t)$). We note explicitly that this does **not** invalidate the dim-reg integrated UV pole coefficients in `arXiv:1804.09311` Eqs. (6.7) and (6.9).

---

## Theorem 4 — Full 12,032-Edge Jacobi Census (`scripts/prove_t3_t4_five_loop_audit.py`)

Testing all $752 \times 16 = 12,032$ internal-edge flips:
- `5,313` **2-term** relations (`1L_triangle: 4,993`, `2L_3pt: 1,177` excluded partners), `6,719` **3-term** relations, `0` self-loops, `0` 1-term, `0` unlisted partners, `0` `one_term_fails`.
- **3-term relations:** `451` identically zero, **`6,268` nonzero** (`93.3%`; `2,111` unique triples, `1,950` nonzero). Nonzero max-partner $k$ histogram: `{1:4, 2:857, 3:2928, 4:2479}`.
- **Finding 2 — 2-term off-shell discrepancy (contact terms):** `3,284 / 5,313` (`61.8%`) vanish identically off-shell (including **`2,046 / 2,046` = `100%`** inside `G[1..202]`), while **`2,029 / 5,313` (`38.2%`)** fail globally off-shell starting at `G[203] e=8 -> G[204]`. Crucially, in a spread sample across `G[203..752]` (`step = 5`), **`63 / 63` (`100%`)** of the broken off-shell 2-term flips vanish identically on the 15-propagator next-to-maximal cut (i.e., `anc/N4YM_5loop.m` obeys those relations modulo inverse-propagator contact terms rather than globally off-shell).

---

## Theorem 5 — Self-Contained 1-Graph Exact-$\mathbb{Q}$ Obstruction Core at $L=5$, $k_{\max} = 3$ (`scripts/prove_t5_five_loop_unsat.py`)

Consider the single 1PI, bipartite, zero-repeated-propagator, zero-pentagon 5-loop cubic 4-point graph **`G[280]`** (`12` vertices, `16` internal edges, `CombYM = 4`, cycle-length multiset `{4:3, 6:4, 8:14, 10:4, 12:3}`, `has_forbidden_1804 = None`):
- Three independent 1-loop boxes `[7,11,12,19]`, `[8,15,17,19]`, `[9,14,15,16]` carry loop momenta $\ell_7, \ell_8, \ell_9$ respectively. Under the standard 1-loop box power-counting rule ($\deg_q \le 4 - 4 = 0$), $\ell_7, \ell_8, \ell_9$ are absent, leaving exactly **270** degree-4 monomials in $(\ell_5, \ell_6)$ with $k \le 3$ and an $s$ or $u$ factor (and `414` at $k \le 4$).
- Embedding the 3-loop planar triple box (`G3[3]` / `(a)` of `arXiv:1909.01358` Table 15) between two $s$-channel rungs (`5`, `6`), `G[280]`'s universal 16-propagator $\mathcal{N}=4$ sYM maximal cut is:
  $$N_{280}\big|_{\mathrm{MC}} = s^2 \bigl((p_{18} - p_{13})^2\bigr)^2 = \bigl(2 k_1 \cdot k_2\bigr)^2 \bigl(2 p_{18} \cdot p_{13}\bigr)^2,$$
  verified identically over exact $\mathbb{Q}$ against `NumerYM[280]` from `anc/N4YM_5loop.m` on **41/41** support rows (and rebuilt purely from `G[280]`'s solved edge momenta inside `prove_t5_five_loop_unsat.py`, with all $41 \times 16 = 656$ propagator checks $p_e^2 = 0$ verified identically).
- **Exact-$\mathbb{Q}$ Farkas certificate:** A **41-row** integer vector $y \in \mathbb{Z}^{41}$ (100% pure `MC` rows — **zero** reliance on color-kinematics duality, 2-term Jacobi, 3-term Jacobi, automorphisms, or $(s,t)$ factorization!) satisfies $y^\top A = 0$ identically in all 270 columns and $y^\top b \ne 0$ (**74-digit** exact integer), independently verified in Python (`0.13s`) and modulo 5 large primes in ISO C++17.
- **Relaxation sweep (`data/results_t5.json`):**
  - `baseline` ($K=3$, $n$-gon $\le n-4$): **UNSAT** (`vars=270, eqs=269, rk=168`)
  - `relax_K_plus1` ($K=4$, $n$-gon $\le n-4$): **SAT** (`vars=414, eqs=269, rk=177`) — matched by `NumerYM[280]` itself (`max_ldeg=4`, `max(deg_q - (n-4)) = 0` across all 28 cycles)
  - `relax_ngon_n_minus_3` ($K=3$, $n$-gon $\le n-3$): **SAT** (`vars=1719, eqs=230, rk=230`) — allows trading $\ell_5 \cdot \ell_6$ for $\ell_7, \ell_8, \ell_9$ on the 16-prop cut via $p_{12}^2 = p_{15}^2 = p_{19}^2 = 0$
  - `relax_no_ngon` ($K=3$, no $n$-gon bound): **SAT** (`vars=2520, eqs=230, rk=230`)
  - `relax_no_st`: **UNSAT** | `relax_no_sym`: **UNSAT** | `relax_no_2term`: **UNSAT** | `relax_no_mc`: **SAT**

**Implication:** Even **before** imposing color-kinematics duality, any five-loop $\mathcal{N}=4$ sYM integrand respecting standard 1-loop box power counting ($\deg_q \le 0$) cannot stay within the naive manifest double-copy ceiling $k_{\max} \le 3$ (needed to make $\mathcal{N}=8$ supergravity manifestly finite in $D = 24/5$ under the Theorem 1 Weinberg subdiagram hypothesis).

---

## Theorem 6 — Dynamic Primary-Source Literature & Metadata Audit (`scripts/prove_t6_literature_audit.py`)

Cross-checks 17 primary arXiv PDFs (downloaded and visually inspected outside `repo/`; SHA-256 verified separately via `--verify-local-cache` so `data/results_t6.json` stays byte-identical on remote clean clones). Confirms:
- `arXiv:1804.09311` Eq. (6.11) = `-17.8804` vs printed `-17.9`, Eq. (6.8) vs `1207.6666`, Table II vs $D_c = 4 + 6/L$.
- `arXiv:1207.6666` vacuum ratio = `45.0272` vs printed `45.0`.
- `arXiv:2112.05178` Table I sums (`1,144,595` cuts, `1,047,950` box cuts, `151,653` nonzero).
- `arXiv:1201.5366` 4-loop ansatz term count (`4+9+9+18+3 = 43`, $\times 2 = 86$).
- Upheld OpenRSI metadata challenge `#6734` (`arXiv:1909.01358` title corrected from `"Abstract"` to *"The Duality Between Color and Kinematics and its Applications"*).
- Open status confirmed through **27 Dec 2026** by `arXiv:2612.43655v1` Sec. I.
