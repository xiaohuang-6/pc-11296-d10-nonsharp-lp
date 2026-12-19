# Work Log — PC-11296

1. **Duplicate and literature check:**
   - Inspected `problem.json` for `PC-011296` (sharpness of the two-point Cohn–Elkies bound $L_d$ vs $\Delta_d$ for $d > 2$, $d \notin \{8, 24\}$), plus the earlier local continuum sign review of archived finite-grid Laguerre LP trials (which did not optimize the LP or prove non-sharpness).
   - Ran `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "PC-11296" --limit 30`: zero matching issues. Checked accepted registry and live `commons_contributions.json`: zero entries for `PC-11296`.
   - Queried arXiv API and inspected the source files of `1909.04772v2` (Cohn–Triantafillou), `2206.15373v1` (Cohn–de Laat–Salmon), `2206.09876v3` (Rupert Li), `2211.09044v4` (de Courcy-Ireland–Dostert–Viazovska), and `2607.11319v2` (Jumagulov, July 2026), plus Henry Cohn's online sphere-packing table.
   - Identified two high-value gaps: (a) strict non-sharpness $L_d > \Delta_d$ for odd weight $k = d/2$ in $d \in \{10, 14\}$ where arXiv:2206.15373v1 provides Arb-verified three-point upper bounds ($\Delta_3^+(10) \le 0.143411$, $\Delta_3^+(14) \le 0.045062$) and no prior dual bound reaches them; (b) a dual lower bound in $d = 40$ (highlighted as open in arXiv:2607.11319v2). Prioritized (a) at $d = 10$ because strict non-sharpness directly resolves a new dimension of the conjecture.

2. **Exploratory modular-form scouts in $d = 10$ ($k = 5$):**
   - Computed Cohen–Oesterle dimensions for $M_k(\Gamma_0(N), \chi_{-D})$ across $k \in \{3, 5, 7\}$, $D \in \{3, 4, 8\}$, and $N \le 96$.
   - First scout failed on an array slice off-by-one (`g1[::m] = e1[:M//m + 1]`); fixed with a `stretch()` helper.
   - Floating-point LP scout results (target: Cohn–de Laat–Salmon center density $0.143411 / (\pi^5/120) \approx 0.05623599$, LP upper bound $\approx 0.05801744$):
     - $N=16, \chi_{-4}$: best `0.051032` ($T=4$).
     - $N=24, \chi_{-3}$: best `0.056043` ($T=5$, $0.34\%$ below target; note float SVD gave spurious rank 21 vs true dim 20 due to unscaled growth).
     - $N=24, \chi_{-4}$: best `0.055561` ($T=5$).
     - $N=24, \chi_{-3} \oplus \chi_{-4}$: best `0.055843` ($T=6$).
     - $N=36, \chi_{-4}$: best `0.056095` ($T=5$).
     - $N=36, \chi_{-3} \oplus \chi_{-4}$: `0.056332` ($T=5$, float).
     - **$N=48, \chi_{-3}$** (dim 38 = 12 Eis + 26 cusp, **pure $\mathbb{Q}$** because $48^{5/2} \propto \sqrt{3}$ cancels $\chi_{-3}$!): `0.056388` ($T=5$), `0.056482` ($T=6$), **`0.056621` ($T=7$)**, with tiny sampled residuals (`min_a = -3.5e-10`, `min_b = -2.6e-8`). Cancelled the slow $N=48, \chi_{-3}\oplus\chi_{-4}$ scout once pure-$\mathbb{Q}$ $N=48, \chi_{-3}$ cleared the target cleanly.
   - Web check for any prior proof of strict non-sharpness in $d=10$ via $M_5(\Gamma_0(N), \chi)$ found none.

3. **Exact rational basis and LP vertex recovery ($N=48, \chi_{-3}$):**
   - Verified the $12$ Eisenstein series include the $2$ imprimitive-level-factorization series $E_{5,\chi_{-4},\chi_{12}}$ and $E_{5,\chi_{12},\chi_{-4}}$ (since $4 \cdot 12 = 48$ and $\chi_{-4}\chi_{12} = \chi_{-3}$). Verified exact Fricke factors $9216, 1024/9, 9, 1/9$ both analytically (Lipschitz summation + Gauss sums) and to $\le 3.4 \times 10^{-49}$ in 50-digit `mpmath`.
   - Built an exact spanning set of all $38$ dimensions using the $12$ Eisenstein series plus $26$ holomorphic $\eta$-quotients.
   - Bug caught by 30-digit $w_{48}$ check: when also adding the dual $\eta$-quotient to the basis, passed `fac * g_dual` instead of unscaled `g_dual` as the primal vector (giving relative error $0.00902$). Fixed immediately; all $38$ basis elements then passed $w_{48}$ to $\le 1.47 \times 10^{-30}$ (and $\le 2.37 \times 10^{-47}$ in the final 256-bit Arb verifier).
   - Exact rational LP vertex recovery via `flint.fmpq_mat`:
     - $T = 5$: $b_0 \approx 9.216818$, $\delta \approx 0.05638686$, $\Delta \approx 0.14379575$ (no negatives $\le 200$).
     - $T = 6$: $b_0 \approx 3.710284$, $\delta \approx 0.05648204$, $\Delta \approx 0.14403846$ (**failed** at $b_{176} \approx -1961.13 < 0$ — rejected).
     - $T = 7$: $b_0 = 7402597955980397613976358527156276561397 / 4301723312771656359229016351410301936652$ ($40/40$ digits), $\delta \approx 0.05662117$, $\Delta \approx 0.14439326$ ($0$ negatives through $n = 1000$, then $0$ negatives through $n = 5400$ using Euler pentagonal + certified Newton power-series inversion in `flint.fmpz_poly` in $1.53$ s).

4. **Exact Hecke split, Eisenstein floors, and newform-lift Deligne bound:**
   - Computed exact $T_5, T_7, T_{11}, T_{13}$ matrices on $M_5(\Gamma_0(48), \chi_{-3})$ (verified on $0 \le n \le 99$, Sturm bound $40$). Confirmed $T_5(E_j) = \pm 624 E_j$ and $\operatorname{rank}(T_5^2 - 624^2 I) = 26$.
   - Caught and fixed two small `flint` API issues (`fmpq_mat` slicing unsupported; `rref()` returns `(R, rk)`, not `(rk, R)`).
   - Caught and fixed a character-factor bug in the draft Eisenstein profile script (`e_m4_12` has $u$-factor $\chi_{12}(u) S(u)$, not $\chi_{-4}(u) S(u)$). Derived the exact common factorization $h_{\mathrm{eis}}(n) = n^4 S(u) F_h(a,b,s_3,s_4)$ with $S(u) \ge 191/192$. Both $g$ and $\widetilde{g}$ turned out strictly positive on every residue class: $c_E(g) \ge 4.159824 \times 10^{-5}$, $c_E(\widetilde{g}) \ge 3.714861 \times 10^{-4}$.
   - Factored $\chi_{T_5|_{S_5}}(x) = x^4 (x^2+288)^5 (x^4+2272x^2+541696)^3$: only 3 base newforms ($f_B$ level 6 over $\mathbb{Q}[t]/(t^2+2)$, $f_A$ level 12 over $\mathbb{Q}$, $f_C$ level 24 over $\mathbb{Q}[\alpha]/(\alpha^4+2272\alpha^2+541696)$) and their $\chi_{-4}$-twists at level 48.
   - Caught and fixed two bugs during newform-basis verification: (i) sign typo $+12 a_5$ instead of $-12 a_5$ in solving for $a_3(f_C)$ (caught immediately by `err9 = 58.8`), and (ii) wrap-around index typo `fAtw_q[0][n-1]` instead of `fAtw_q[0][n]` (caught immediately by out-of-sample residual $4.101 \times 10^3$ on $n \equiv 1 \pmod 4$; dropped to $2.15 \times 10^{-70}$ in Arb, and identically $0$ in exact algebraic reconstruction).
   - Found explicit sublevel holomorphic $\eta$-quotient bases for $M_5(\Gamma_0(M), \chi_{-3})$ at $M = 6, 12, 24$ (ranks $6, 11, 20$).
   - Computed $C_w(g) \le 44.733159485342$ (vs naive $\ell_1$ constant $249.02$) and $C_w(\widetilde{g}) \le 46.875107311114$ (vs naive $454.77$).

5. **Standalone verifier construction and self-audit:**
   - Wrote compact `certificate.json` (9 KB) and self-contained `verify.py` (stdlib + `python-flint` only).
   - Caught and fixed three bugs in early runs of `verify.py`:
     1. Cohen–Oesterle elliptic-order-3 coefficient $\mu_k = \lfloor k/3 \rfloor - (k-1)/3$ (gave $-1/3$ at $k=5$, fixing `lvl=3` where $\nu_3=1$ whereas even levels had $\nu_3=0$).
     2. `Q_eis.transpose().rref()` picked pivot rows instead of pivot columns; changed to `Q_eis.rref()`.
     3. **Critical bug caught by reading printed output:** `find_n0` checked $c_E n^3 > 4 C_w^2$ (giving $n_0 = 577$) instead of $c_E^2 n^3 > 4 C_w^2$! Fixed immediately to $c_E^2 n^3 > 4 C_w^2$, giving the true certified crossovers $n_0(g) = 16661$ and $n_0(\widetilde{g}) = 3993$, and verifying exact Eisenstein-over-Deligne dominance across all $5401 \le n \le 16661$.
   - Also switched `arb_upper_frac` / `arb_lower_frac` to exact `man_exp()` dyadic extraction (tested on $1/3$ and $3/2$) and added explicit `W * W == I38` check.
   - Final run `python3 -B verify.py | tee check_output.txt` exited `0` in `4.47 s` with `"status": "VERIFIED"`.
   - Removed temporary downloaded reference files and scratch scripts, leaving a spotless self-contained directory.

6. **Independent referee audit fixes (revising priority claim and rounding directions):**
   - Independent audit confirmed 100% soundness of the modular-form certificate, exact rational arithmetic, complex Fricke transformation, Eisenstein lower bounds, newform decomposition, and infinite-tail closure, but flagged 4 blocking items before publication:
     1. **Missed prior art (`arXiv:2610.24944v1`, Oct 18, 2026, *Épi*):** Had appeared in our initial arXiv query under a non-sphere-packing title and was skipped. Live-fetched `https://arxiv.org/html/2610.24944v1` and confirmed Table 2 already proved strict non-sharpness in $d = 10$ ($\delta_{\mathrm{LP}}(10) \ge 0.056433853144 > 0.05623600$) and $d = 11$ ($\ge 0.057731808202 > 0.05664550$) via discrete reduction. Reframed `proof.md`, `README.md`, and `candidate.json` honestly as `improvement of the published record` — beating `arXiv:2610.24944v1` by $> +0.000187314112$ ($> +0.3319\%$) in center density and nearly doubling the certified gap above $\Delta_3^+(10)$ via an independent pure-$\mathbb{Q}$ modular-form construction.
     2. **Rounding-direction bugs from `float` formatting:** Replaced all `f"{float(...):.Nf}"` / `:.Ne` formatting of certified bounds in `verify.py` with exact `decimal.Decimal` `ROUND_FLOOR` / `ROUND_CEILING` helpers (`frac_floor_str`, `frac_ceil_str`, `frac_floor_sci`) verified by exact `Fraction(d) <= fr` / `Fraction(d) >= fr` assertions:
        - `density_lower`: corrected `0.144393264633688` (rounded up) to strict floor `0.144393264633687`.
        - `density_margin_lower`: corrected `0.000982264634` (rounded up) to strict floor `0.000982264633`.
        - `Cw_gtilde_upper`: corrected `46.875107311114` (rounded down) to strict ceiling `46.875107311115`.
     3. Added `prior_best_dual_bound` (`0.056433853144`) to `certificate.json` and explicit comparison assertions in `verify.py`.
     4. Added hardening assertions in `verify.py`: `fB[0] == 1`, `fB[1] == a2_B`, `fB[2] == a3_B`, `fC[0] == 1`, `fC[1] == 0`, `fC[2] == a3_C`, `fC[4] == a_C`, `fC[6] == a7_C`, and explicit `T_5`/`T_7` eigenrelations on the $q$-expansions of `fA`, `fB`, and `fC`.
   - Re-ran `python3 -B verify.py | tee check_output.txt`: exit `0` in `4.65 s`, `"status": "VERIFIED"`.
