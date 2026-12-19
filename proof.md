# Improved Modular-Form Dual Lower Bound on the Two-Point Sphere-Packing Bound in Dimension 10

**Problem:** PC-011296 (*Sharpness of the two-point sphere-packing bound beyond dimensions 8 and 24*)

**Claim type:** Improvement of the published record (improves the certified dual lower bound on $\delta_{\mathrm{LP}}(10)$ and gives an independent modular-form proof of strict non-sharpness $L_{10} > \Delta_{10}$)

---

## 1. Main Result

Let $\Delta_d$ be the optimal sphere-packing density in $\mathbb{R}^d$, and let
$$L_d = \inf_f |B_{1/2}| \frac{f(0)}{\widehat{f}(0)}$$
be the Cohn–Elkies two-point linear programming bound, where the infimum runs over real radial Schwartz functions $f : \mathbb{R}^d \to \mathbb{R}$ with $\widehat{f}(0) > 0$, $\widehat{f}(\xi) \ge 0$ for all $\xi \in \mathbb{R}^d$, and $f(x) \le 0$ for $|x| \ge 1$, under the Fourier convention $\widehat{f}(\xi) = \int_{\mathbb{R}^d} f(x) e^{-2\pi i x \cdot \xi}\,dx$. Here $|B_{1/2}| = \frac{\pi^{d/2}}{\Gamma(d/2+1) 2^d}$ is the volume of a $d$-ball of radius $1/2$. Equivalently, $\delta_{\mathrm{LP}}(d) = L_d / \operatorname{vol}(B_1)$ is the linear programming bound on the center density.

**Theorem 1.** *In dimension $d = 10$, the Cohn–Elkies two-point linear programming bound satisfies*
$$\delta_{\mathrm{LP}}(10) \ge \frac{16807\,b_0}{294912\sqrt{3}} > 0.056621167256610,$$
*where*
$$b_0 = \frac{7402597955980397613976358527156276561397}{4301723312771656359229016351410301936652} = 1.720844744710186\ldots$$
*is an explicit rational number. In terms of packing density (using $|B_1| = \pi^5/120$),*
$$L_{10} > 0.144393264633687.$$

**Corollary 2 (Improved dual bound and independent proof of strict non-sharpness in dimension 10).**
1. *Comparison with the published dual record.* The best previously published dual lower bound in dimension $10$ of which we are aware is $\delta_{\mathrm{LP}}(10) \ge 0.056433853144$ ($L_{10} \ge 0.14391558\ldots$), obtained by Huang et al. (*Épi*, arXiv:2610.24944v1, Table 2, October 2026) via discrete reduction, which had already established strict non-sharpness in dimensions $10$ and $11$ (extending the previously settled set $\{3, 4, 5, 6, 12, 16\}$ to $\{3, 4, 5, 6, 10, 11, 12, 16\}$). Theorem 1 improves on this center-density lower bound by more than $0.000187314112$ (a factor $> 1.0033191799$, i.e. $+0.3319\%$), using a completely independent method: an explicit pure-$\mathbb{Q}$ modular form in $M_5(\Gamma_0(48), \chi_{-3})$.
2. *Comparison with the three-point upper bound.* Combining Theorem 1 with the rigorously verified truncated three-point upper bound $\Delta_{10} \le \Delta_3^+(10) \le 0.143411$ of Cohn, de Laat, and Salmon (arXiv:2206.15373v1, Table 1.1; verified in Arb ball arithmetic), we obtain
   $$L_{10} - \Delta_{10} > 0.000982264633, \qquad \frac{L_{10}}{\Delta_{10}} > 1.0068492977,$$
   and a center-density gap $> 0.000385177038$ above $\Delta_3^+(10)/|B_1|$ (nearly double the gap $\approx 0.00019786$ from arXiv:2610.24944v1). This provides an independent modular-form proof that no Cohn–Elkies auxiliary function is sharp in $\mathbb{R}^{10}$.

(Note: Cohn's online sphere-packing table, `https://cohn.mit.edu/sphere-packing/`, lists an even tighter 2026 upper bound $0.1430208453022719$ for $d=10$, which Theorem 1 clears by an even wider margin. We use the arXiv:2206.15373v1 bound $0.143411$ as our primary comparison because its Arb-verified proof is directly inspected and cited in the problem statement.)

---

## 2. Prior Submissions and Literature Checked

- **Physics Commons GitHub issues:** `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "PC-11296" --limit 30` returned no issues.
- **Accepted contributions registry:** No entry for `PC-11296` (nor in the live `commons_contributions.json` feed).
- **Local prior work:** A previous continuum sign review in the local workspace verified 3,072 finite-grid Laguerre LP trials without optimizing the LP or proving non-sharpness in any new dimension.
- **Published dual bounds checked:**
  - Cohn and Triantafillou (arXiv:1909.04772v2; *Math. Comp.* 91, 2022): modular-form dual bounds in $d \in \{12, 16, 20, 28, 32\}$.
  - Cohn, de Laat, and Salmon (arXiv:2206.15373v1): rigorous truncated three-point upper bounds in $d \in \{3..7, 9..16\}$, proving strict non-sharpness for $d \in \{12, 16\}$ via Cohn–Triantafillou. For $d=10$, Table 1.1 gives $\Delta_{10} \le \Delta_3^+(10) \le 0.143411$ ($R = 1.331593$).
  - Li (arXiv:2206.09876v3; *Adv. Math.* 460, 2024): discrete-reduction dual bounds for $3 \le d \le 13$ ($d \neq 8$), proving strict non-sharpness for $d \in \{3, 4, 5\}$. In $d=10$, Li's dual center-density bound is $1/24 \approx 0.041667$ (density $\approx 0.106257$, below $\Delta_3^+(10) \le 0.143411$).
  - de Courcy-Ireland, Dostert, and Viazovska (arXiv:2211.09044v4; *Math. Comp.* 93, 2024): odd-weight modular-form dual bound in $M_3(\Gamma_0(48), \chi_3) \oplus M_3(\Gamma_0(48), \chi_4)$, proving strict non-sharpness in $d = 6$ ($L_6 \ge 0.410948 > 0.410304$, relative margin $0.157\%$).
  - Jumagulov (arXiv:2607.11319v2, July 2026): dual bound in $M_{18}(\Gamma_0(24))$ for $d = 36$ (exceeding the Kschischang–Pasupathy packing density, leaving strict non-sharpness open).
  - Huang et al. (*Épi*, arXiv:2610.24944v1, October 2026, Table 2): discrete-reduction dual bounds in $d \in \{9, 10, 11, 13\}$, establishing strict non-sharpness in $d = 10$ ($\delta_{\mathrm{LP}}(10) \ge 0.056433853144 > 0.05623600$) and $d = 11$ ($\delta_{\mathrm{LP}}(11) \ge 0.057731808202 > 0.05664550$).

---

## 3. Modular-Form Duality Principle

Following Cohn–Triantafillou (arXiv:1909.04772v2, Proposition 2.2) and de Courcy-Ireland–Dostert–Viazovska (arXiv:2211.09044v4, Proposition 2.1), fix $d = 10$, $k = d/2 = 5$, and $N = 48$. Let $g(z) = \sum_{n=0}^{\infty} a_n q^n$ ($q = e^{2\pi i z}$, $\operatorname{Im}(z) > 0$) be a holomorphic modular form in $M_5(\Gamma_0(48), \chi_{-3})$, where $\chi_{-3}(n) = \left(\frac{-3}{n}\right)$ is the primitive odd quadratic Dirichlet character of conductor $3$, and define its normalized Fricke transform
$$\widetilde{g}(z) = (-iz)^{-5} 48^{-5/2} g\!\left(\frac{-1}{48z}\right) = \sum_{n=0}^{\infty} b_n q^n.$$
Note that $\widetilde{\widetilde{g}} = g$ because $(-iz) \cdot \frac{i}{48z} = \frac{1}{48} > 0$, and $z \mapsto -1/(48z)$ preserves $M_5(\Gamma_0(48), \chi_{-3})$ since $\chi_{-3}$ is real.

**Lemma 3 (Summation formula).** *For any real radial Schwartz function $h : \mathbb{R}^{10} \to \mathbb{R}$,*
$$\sum_{n=0}^{\infty} a_n h(\sqrt{n}) = \left(\frac{2}{\sqrt{48}}\right)^5 \sum_{n=0}^{\infty} b_n \widehat{h}\!\left(\frac{2\sqrt{n}}{\sqrt{48}}\right).$$

*Proof sketch.* Because $g, \widetilde{g} \in M_5(\Gamma_0(48), \chi_{-3})$, both $|a_n|$ and $|b_n|$ grow at most polynomially ($O(n^4)$), so both sides define tempered distributions on $\mathbb{R}^{10}$. It therefore suffices to check the identity on Gaussians $h(x) = e^{2\pi i |x|^2 z}$ with $\operatorname{Im}(z) > 0$, whose Fourier transform is $\widehat{h}(\xi) = (-2iz)^{-5} e^{\pi i |\xi|^2 (-1/(2z))}$. The left-hand side is $\sum_{n \ge 0} a_n e^{2\pi i n z} = g(z)$. On the right-hand side, substituting $|\xi|^2 = 4n/48$ gives
$$\left(\frac{2}{\sqrt{48}}\right)^5 2^{-5} (-iz)^{-5} \sum_{n=0}^{\infty} b_n e^{2\pi i n (-1/(48z))} = (-iz)^{-5} 48^{-5/2} \widetilde{g}\!\left(\frac{-1}{48z}\right) = \widetilde{\widetilde{g}}(z) = g(z). \quad \square$$

**Corollary 4.** *Suppose $a_0 = 1$, $a_1 = \dots = a_{T-1} = 0$, $a_n \ge 0$ for all $n \ge T$, and $b_n \ge 0$ for all $n \ge 0$, with $b_0 > 0$. Then*
$$\delta_{\mathrm{LP}}(10) \ge b_0 \left(\frac{2}{\sqrt{48}}\right)^5 \left(\frac{\sqrt{T}}{2}\right)^{10} = \frac{T^5\,b_0}{2^5 \cdot 48^{5/2}} = \frac{T^5\,b_0}{294912\sqrt{3}}.$$

*Proof.* Given any admissible Cohn–Elkies function $f$, apply Lemma 3 to $h(x) = f(x/\sqrt{T})$, which satisfies $\widehat{h}(\xi) = T^5 \widehat{f}(\sqrt{T}\,\xi) \ge 0$ everywhere and $h(x) \le 0$ for $|x| \ge \sqrt{T}$. Dropping the nonpositive terms $n \ge T$ on the left and the nonnegative terms $n \ge 1$ on the right gives
$$f(0) = a_0 h(0) \ge \left(\frac{2}{\sqrt{48}}\right)^5 b_0 T^5 \widehat{f}(0).$$
Dividing by $\widehat{f}(0) > 0$ and multiplying by $|B_{1/2}| / |B_1| = 2^{-10}$ yields the bound (noting $2^5 \cdot 48^{5/2} = 2^5 \cdot (2^4 \cdot 3)^{5/2} = 2^{15} \cdot 3^2 \sqrt{3} = 294912\sqrt{3}$). $\square$

---

## 4. Rational Basis and Exact Fricke Involution on $M_5(\Gamma_0(48), \chi_{-3})$

Because $48 = 3 \cdot 4^2$ and $k = 5$ is odd, the $\sqrt{3}$ factor in $48^{5/2} = 9216\sqrt{3}$ cancels the $\sqrt{3}$ arising from the character $\chi_{-3}$, so the Fricke transform $g \mapsto \widetilde{g}$ is defined **entirely over $\mathbb{Q}$** — no quadratic field extension is required (in contrast to $M_3(\Gamma_0(48), \chi_3) \oplus M_3(\Gamma_0(48), \chi_4)$ in arXiv:2211.09044v4, which works over $\mathbb{Q}(\sqrt{3})$).

### 4.1 Dimensions and Sturm bound

The Cohen–Oesterle dimension formula gives (verified directly in `verify.py`):

| Level $M$ | $[\mathrm{SL}_2(\mathbb{Z}) : \Gamma_0(M)]$ | $\dim E_5(\Gamma_0(M), \chi_{-3})$ | $\dim S_5(\Gamma_0(M), \chi_{-3})$ | $\dim M_5(\Gamma_0(M), \chi_{-3})$ |
| ---: | ---: | ---: | ---: | ---: |
| $3$ | $4$ | $2$ | $0$ | $2$ |
| $6$ | $12$ | $4$ | $2$ | $6$ |
| $12$ | $24$ | $6$ | $5$ | $11$ |
| $24$ | $48$ | $8$ | $12$ | $20$ |
| $48$ | $96$ | $12$ | $26$ | $38$ |

Since $\chi_{-3}^2 = \mathbf{1}$, for any $f \in M_5(\Gamma_0(48), \chi_{-3})$ we have $f^2 \in M_{10}(\Gamma_0(48))$ (trivial character). By the classical Sturm / valence bound for $\Gamma_0(48)$,
$$\operatorname{ord}_\infty(f) = \frac{1}{2}\operatorname{ord}_\infty(f^2) \le \frac{1}{2} \cdot \frac{10}{12} \cdot 96 = 40.$$
Thus any $f \in M_5(\Gamma_0(48), \chi_{-3})$ whose $q$-expansion vanishes for $0 \le n \le 40$ is identically zero.

### 4.2 The 12 Eisenstein series and their exact Fricke transforms

For primitive characters $\psi, \varphi$ of conductors $u, v$ with $\psi(-1)\varphi(-1) = (-1)^k$ ($k = 5$), set
$$E_{5,\psi,\varphi}(z) = \delta_{\psi,\mathbf{1}}\frac{L(-4,\varphi)}{2} + \sum_{n=1}^{\infty}\left(\sum_{d\mid n}\psi(n/d)\varphi(d)d^4\right)q^n \in M_5(\Gamma_0(uv), \psi\varphi).$$
Here $L(-4, \chi_{-3}) = -B_{5,\chi_{-3}}/5 = 2/3$, so the constant term of $E_{5,\mathbf{1},\chi_{-3}}$ is $1/3$ (verified in `verify.py` from $B_5(x) = x^5 - \frac{5}{2}x^4 + \frac{5}{3}x^3 - \frac{1}{6}x$). Let $\chi_{-4}$ be the primitive odd character mod $4$ and $\chi_{12} = \chi_{-3}\chi_{-4}$ the primitive even character mod $12$. The $12$ Eisenstein basis elements of $E_5(\Gamma_0(48), \chi_{-3})$ are:
- $E_{5,\mathbf{1},\chi_{-3}}(mz)$ and $E_{5,\chi_{-3},\mathbf{1}}(mz)$ for $m \in \{1, 2, 4, 8, 16\}$ ($10$ forms),
- $E_{5,\chi_{-4},\chi_{12}}(z)$ and $E_{5,\chi_{12},\chi_{-4}}(z)$ ($2$ forms, since $4 \cdot 12 = 48$ and $\chi_{-4}\chi_{12} = \chi_{-3}$ modulo $48$).

**Exact Fricke action (proved by Lipschitz summation).** For real primitive $\psi \bmod u$, $\varphi \bmod v$ with $\psi(-1)\varphi(-1) = -1$, define the absolutely convergent lattice sum
$$G_{5,\psi,\varphi}(z) = \sum_{(m,n)\in\mathbb{Z}^2\setminus\{(0,0)\}} \frac{\psi(m)\varphi(n)}{(mvz + n)^5}.$$
Writing $\varphi(n) = \frac{1}{\tau(\varphi)} \sum_{b \bmod v} \varphi(b) e^{2\pi i bn/v}$ and applying Lipschitz summation $\sum_{r\in\mathbb{Z}} (w+r)^{-5} = \frac{(-2\pi i)^5}{4!} \sum_{d\ge 1} d^4 e^{2\pi i d w}$ (plus the functional equation of $L(s, \varphi)$ for the $m=0$ term when $\psi = \mathbf{1}$) gives
$$G_{5,\psi,\varphi}(z) = 2\tau(\varphi)\left(\frac{-2\pi i}{v}\right)^5 \frac{1}{4!} E_{5,\psi,\varphi}(z).$$
Replacing $z$ by $-1/(uvz)$ and re-indexing $(m', n') = (n, -m)$ yields $G_{5,\psi,\varphi}(-1/(uvz)) = \psi(-1)(uz)^5 G_{5,\varphi,\psi}(z)$, hence
$$(-iz)^{-5}(uv)^{-5/2} E_{5,\psi,\varphi}\!\left(\frac{-1}{uvz}\right) = \psi(-1)\,i^5 \left(\frac{v}{u}\right)^{5/2} \frac{\tau(\psi)}{\tau(\varphi)} E_{5,\varphi,\psi}(z).$$
Using $\tau(\mathbf{1}) = 1$, $\tau(\chi_{-3}) = i\sqrt{3}$, $\tau(\chi_{-4}) = 2i$, and $\tau(\chi_{12}) = 2\sqrt{3}$, we obtain:
1. For $m \in \{1, 2, 4, 8, 16\}$ and $m' = 16/m$:
   $$\widetilde{E_{5,\mathbf{1},\chi_{-3}}(m\,\cdot)}(z) = \frac{9 \cdot 1024}{m^5} E_{5,\chi_{-3},\mathbf{1}}(m'z), \qquad \widetilde{E_{5,\chi_{-3},\mathbf{1}}(m\,\cdot)}(z) = \frac{1024}{9 m^5} E_{5,\mathbf{1},\chi_{-3}}(m'z).$$
2. At $u=4, v=12$:
   $$\widetilde{E_{5,\chi_{-4},\chi_{12}}}(z) = 9\,E_{5,\chi_{12},\chi_{-4}}(z), \qquad \widetilde{E_{5,\chi_{12},\chi_{-4}}}(z) = \frac{1}{9}\,E_{5,\chi_{-4},\chi_{12}}(z).$$

### 4.3 The 26 holomorphic $\eta$-quotients

The remaining $26$ basis elements listed in `certificate.json` are holomorphic $\eta$-quotients $f(z) = \prod_{\delta \mid 48} \eta(\delta z)^{r_\delta}$. Every one satisfies the Gordon–Hughes–Newman / Ligozat conditions checked in `verify.py`:
1. $\sum_{\delta \mid 48} r_\delta = 2k = 10$ (weight $5$);
2. $\sum_{\delta \mid 48} \delta r_\delta \equiv 0 \pmod{24}$ and $\sum_{\delta \mid 48} (48/\delta) r_\delta \equiv 0 \pmod{24}$ (trivial multiplier at $\infty$ and $0$);
3. $\prod_{\delta \mid 48} \delta^{r_\delta} \in 3(\mathbb{Q}^\times)^2$, i.e. $v_2(\prod \delta^{r_\delta})$ even and $v_3(\prod \delta^{r_\delta})$ odd (character $\chi_{-3}$, since $(-1)^5 \cdot 3 = -3$);
4. For every divisor $c \mid 48$, $\sum_{\delta \mid 48} \gcd(c, \delta)^2 (48/\delta) r_\delta \ge 0$ (holomorphy at all cusps).

From $\eta(-1/\tau) = (-i\tau)^{1/2}\eta(\tau)$ (positive real branch for $\tau = it$, $t > 0$), each $\eta$-quotient transforms as
$$\widetilde{f}(z) = 48^{5/2}\left(\prod_{\delta \mid 48} \delta^{-r_\delta/2}\right) \prod_{\delta \mid 48} \eta\!\left(\frac{48}{\delta}z\right)^{r_\delta},$$
where the prefactor equals $2^{10 - v_2/2} 3^{(5 - v_3)/2} \in \mathbb{Q}_{>0}$.

In `verify.py`, exact rational rank computation on $0 \le n \le 40$ proves that these $12 + 26 = 38$ forms are linearly independent, hence form an exact $\mathbb{Q}$-basis of $M_5(\Gamma_0(48), \chi_{-3})$. An independent 256-bit Arb evaluation at $z = i/\sqrt{48}$ confirms $\widetilde{B}_j(i/\sqrt{48}) = B_j(i/\sqrt{48})$ on all $38$ basis elements to relative error $\le 2.37 \times 10^{-47}$, and the exact Fricke matrix $W \in \mathrm{GL}_{38}(\mathbb{Q})$ satisfies $W^2 = I$.

Similarly, `certificate.json` supplies explicit Eisenstein + holomorphic $\eta$-quotient bases of full rank $6$, $11$, and $20$ for $M_5(\Gamma_0(M), \chi_{-3})$ at $M = 6, 12, 24$, respectively (all verified by Ligozat conditions and exact rational rank in `verify.py`).

---

## 5. Exact Dual Certificate ($T = 7$)

The exact rational coefficient vector $x = (x_0, \dots, x_{37}) \in \mathbb{Q}^{38}$ stored in `certificate.json` (found via floating-point LP over $n \le 150$ followed by exact rational inversion of the active $38 \times 38$ basis: $a_0 = 1$, $a_1 = \dots = a_6 = 0$, $a_n = 0$ for $n \in \{8,9,10,11,12,16,23,28,40,41,70\}$, and $b_n = 0$ for $n \in \{1,2,3,4,5,6,7,10,11,12,13,14,18,19,21,28,35,39,44,50\}$) defines $g = \sum_{j=0}^{37} x_j B_j$ and $\widetilde{g} = \sum_{j=0}^{37} x_j \widetilde{B}_j$.

Exact verification in `verify.py` gives:
- $a_0 = 1$, $a_1 = a_2 = a_3 = a_4 = a_5 = a_6 = 0$;
- $b_0 = \frac{7402597955980397613976358527156276561397}{4301723312771656359229016351410301936652}$ ($40/40$ digits, $\approx 1.720844744710186$);
- $a_n \ge 0$ for all $7 \le n \le 5400$ and $b_n \ge 0$ for all $0 \le n \le 5400$, checked in **exact integer arithmetic** after clearing denominators. (Every $\eta$-quotient expansion uses Euler's pentagonal theorem and Newton power-series inversion in `flint.fmpz_poly`, self-certified by verifying $D \cdot D^{-1} \equiv 1 \pmod{q^{\deg+1}}$ and cross-checked against naive schoolbook multiplication for $0 \le n \le 120$.)

---

## 6. Proof of Nonnegativity for All $n \ge 0$

### 6.1 Exact Hecke split $M_5 = E_5 \oplus S_5$

For $p = 5$, $\chi_{-3}(5) = -1$, so the Hecke operator $T_5$ acts on $q$-expansions by $(T_5 f)_n = a_{5n} - 625 a_{n/5}$ (with $a_{n/5} = 0$ if $5 \nmid n$). Computing the exact $38 \times 38$ matrix of $T_5$ (and similarly $T_7$, with $(T_7 f)_n = a_{7n} + 2401 a_{n/7}$) and verifying every entry on all $0 \le n \le 100$ (2.5 times the Sturm bound $40$) certifies both matrices identically.

On the $12$ Eisenstein basis elements, `verify.py` confirms directly that $T_5 E_j = -624 E_j$ for $E_{5,\mathbf{1},\chi_{-3}}(m\,\cdot)$ and $E_{5,\chi_{-4},\chi_{12}}$, and $T_5 E_j = +624 E_j$ for $E_{5,\chi_{-3},\mathbf{1}}(m\,\cdot)$ and $E_{5,\chi_{12},\chi_{-4}}$. On the $26$-dimensional cuspidal subspace $S_5$, every $T_5$-eigenvalue satisfies $|\lambda| \le 2 \cdot 5^2 = 50 < 624$ by Deligne's theorem, so $Q = T_5^2 - 624^2 I$ annihilates $E_5$ and is invertible on $S_5$. Confirming $\operatorname{rank}(Q) = 26$ therefore gives the exact direct-sum decomposition $M_5 = E_5 \oplus S_5 = E_5 \oplus \operatorname{im}(Q)$, yielding exact rational Eisenstein and cuspidal parts $g = g_{\mathrm{eis}} + g_{\mathrm{cusp}}$ and $\widetilde{g} = \widetilde{g}_{\mathrm{eis}} + \widetilde{g}_{\mathrm{cusp}}$.

### 6.2 Uniform Eisenstein lower bounds

Write any positive integer $n = 2^a 3^b u$ with $a, b \ge 0$ and $\gcd(u, 6) = 1$, and set $s_3 = \chi_{-3}(u) \in \{\pm 1\}$, $s_4 = \chi_{-4}(u) \in \{\pm 1\}$, and $S(u) = \sum_{w \mid u} \chi_{-3}(w) w^{-4}$. Re-indexing $d' = n/(md)$ in the four Eisenstein divisor sums yields an exact common factorization:
- $[E_{5,\mathbf{1},\chi_{-3}}(2^v\,\cdot)]_n = n^4 S(u) \cdot \mathbf{1}_{v \le a}\, 2^{-4v} 3^{-4b} s_3 \sum_{i=0}^{a-v} (-1)^{a-v-i} 16^{-i}$,
- $[E_{5,\chi_{-3},\mathbf{1}}(2^v\,\cdot)]_n = n^4 S(u) \cdot \mathbf{1}_{v \le a}\, 2^{-4v} \sum_{i=0}^{a-v} (-1)^i 16^{-i}$,
- $[E_{5,\chi_{-4},\chi_{12}}]_n = n^4 S(u) \cdot \mathbf{1}_{a=0}\, (-1)^b 3^{-4b} s_3 s_4$,
- $[E_{5,\chi_{12},\chi_{-4}}]_n = n^4 S(u) \cdot \mathbf{1}_{a=0}\, (-1)^b s_4$.

Hence $h_{\mathrm{eis}}(n) = n^4 S(u) F_h(a, b, s_3, s_4)$ for both $h \in \{g, \widetilde{g}\}$. By multiplicativity, for each prime power $p^r \parallel u$ ($p \ge 5$), the Euler factor $\sum_{t=0}^r \chi_{-3}(p)^t p^{-4t}$ is at least $1$ if $\chi_{-3}(p) = 1$ and at least $1 - p^{-4}$ if $\chi_{-3}(p) = -1$. Therefore
$$S(u) \ge \prod_{p \ge 5} (1 - p^{-4}) \ge 1 - \sum_{m=5}^{\infty} m^{-4} > 1 - \int_4^{\infty} x^{-4}\,dx = \frac{191}{192}.$$
In `verify.py`, exact rational evaluation of $F_h$ over all $a \in \{0,\dots,7\}$, $b \in \{0,1,2\}$, $s_3, s_4 \in \{\pm 1\}$, combined with the exact tail bounds $3^{-4b} \le 3^{-12}$ (for $b \ge 3$, both parities) and $|\sum_{i=0}^{a-v}(-1/16)^i - 16/17| \le 16^{v-8}/17$ (for $a \ge 8$, both parities, where the two $a=0$ terms vanish), establishes strictly positive uniform rational floors valid for **all $n \ge 1$**:
$$g_{\mathrm{eis}}(n) \ge c_E^{(a)} n^4, \quad c_E^{(a)} > 4.1598240087 \times 10^{-5} \quad (\text{attained at } (a,b,s_3,s_4) = (3, 0, -1, 1)),$$
$$\widetilde{g}_{\mathrm{eis}}(n) \ge c_E^{(b)} n^4, \quad c_E^{(b)} > 3.7148614545 \times 10^{-4} \quad (\text{attained at } (a,b,s_3,s_4) = (1, 0, 1, 1)).$$

### 6.3 Exact newform-lift decomposition and lift-aware Deligne bound

The characteristic polynomial of $T_5|_{S_5}$ factors over $\mathbb{Q}$ as
$$\chi_{T_5|_{S_5}}(x) = x^4\,(x^2 + 288)^5\,(x^4 + 2272x^2 + 541696)^3,$$
and the joint eigenspaces of $(T_5|_{S_5}, T_7|_{S_5})$ decompose the $26$-dimensional space $S_5(\Gamma_0(48), \chi_{-3})$ into $6$ invariant subspaces of dimensions $1, 3, 2, 8, 4, 8$ generated by just **three** base newforms and their $\chi_{-4}$-twists:

| Newform | Level $M$ | Field | $a_2$ | $a_3$ | $a_5$ | $a_7$ | Lifts $e$ | Dim |
| :--- | ---: | :--- | :--- | :--- | :--- | :--- | :--- | ---: |
| $f_B$ | $6$ | $K_B = \mathbb{Q}[t]/(t^2+2)$ | $-2t$ | $-3+6t$ | $-12t$ | $26$ | $\{1,2,4,8\}$ | $8$ |
| $f_A$ | $12$ | $\mathbb{Q}$ | $0$ | $9$ | $0$ | $-94$ | $\{1,2,4\}$ | $3$ |
| $f_C$ | $24$ | $K_C = \mathbb{Q}[\alpha]/(\alpha^4+2272\alpha^2+541696)$ | $0$ | $\frac{-48-12\alpha-7a_7}{\alpha-46}$ | $\alpha$ | $\frac{\alpha^2+1256}{20}$ | $\{1,2\}$ | $8$ |
| $f_B^{\mathrm{tw}} = f_B \otimes \chi_{-4}$ | $48$ | $K_B$ | $0$ | $3-6t$ | $-12t$ | $-26$ | $\{1\}$ | $2$ |
| $f_A^{\mathrm{tw}} = f_A \otimes \chi_{-4}$ | $48$ | $\mathbb{Q}$ | $0$ | $-9$ | $0$ | $94$ | $\{1\}$ | $1$ |
| $f_C^{\mathrm{tw}} = f_C \otimes \chi_{-4}$ | $48$ | $K_C$ | $0$ | $-a_3(f_C)$ | $\alpha$ | $-a_7(f_C)$ | $\{1\}$ | $4$ |

In `verify.py`, we verify on $0 \le n \le 60$ (strictly exceeding the level-$48$ Sturm bound $40$):
1. **Exact sublevel membership:** $f_B \in S_5(\Gamma_0(6), \chi_{-3})$ (both $\mathbb{Q}$-components), $f_A \in S_5(\Gamma_0(12), \chi_{-3}) \setminus S_5(\Gamma_0(6), \chi_{-3})$, and $f_C \in S_5(\Gamma_0(24), \chi_{-3}) \setminus S_5(\Gamma_0(12), \chi_{-3})$. Since $\dim S_5(\Gamma_0(3), \chi_{-3}) = 0$, $\dim S_5(\Gamma_0(6), \chi_{-3}) = 2$, $\dim S_5(\Gamma_0(12), \chi_{-3}) = 5 = 2 \cdot 2 + 1$, and $\dim S_5(\Gamma_0(24), \chi_{-3}) = 12 = 2 \cdot 3 + 1 \cdot 2 + 4$, and the $T_5$-minimal polynomials are irreducible (hence separable) and pairwise distinct across levels $6, 12, 24$, by Atkin–Lehner newform theory each embedding of $f_B, f_A, f_C$ is a normalized primitive newform of its exact level and character $\chi_{-3}$.
2. **Exact twist identities:** For every $1 \le n \le 60$, $f_X^{\mathrm{tw}}(n) = \chi_{-4}(n) f_X(n)$ holds identically in $\mathbb{Q}, K_B, K_C$ for $X \in \{A, B, C\}$. Since twisting a level-$M$ form ($M \in \{6,12,24\}$) with character of conductor $3$ by $\chi_{-4}$ (conductor $4$) lies in $S_5(\Gamma_0(\operatorname{lcm}(M, 12, 16)), \chi_{-3}) = S_5(\Gamma_0(48), \chi_{-3})$, the Sturm bound $40$ makes these twist identities exact for all $n \ge 1$.
3. **Uniform coefficient bound:** For each primitive newform $f \in \{f_A, f_B, f_C\}$ (and every Galois embedding), $a_f$ is multiplicative with:
   - $p \ge 5$ ($p \nmid M$): $|a_f(p)| \le 2p^2$ by Deligne's theorem, hence $|a_f(p^r)| \le (r+1)p^{2r}$;
   - $p = 3$ ($3 \parallel M$ and $3 = \operatorname{cond}(\chi_{-3})$): $a_f(3^r) = a_f(3)^r$ with $|a_f(3)| = 3^2 = 9$ (verified identically as $|a_3|^2 = 81$ in $\mathbb{Q}, K_B, K_C$), hence $|a_f(3^r)| = 3^{2r} \le (r+1)3^{2r}$;
   - $p = 2$: for $f_B$ ($2 \parallel 6$, $2 \nmid 3$), $a_f(2^r) = a_f(2)^r$ with $|a_f(2)| = 2^{3/2} < 2^2$ (verified identically as $|a_2|^2 = 8 < 16$); for $f_A, f_C$ ($4 \mid M$, $2 \nmid 3$), $a_f(2^r) = 0$.
   Thus $|a_f(m)| \le \sigma_0(m) m^2$ for every $m \ge 1$. The twists immediately inherit $|a_{f^{\mathrm{tw}}}(m)| = |\chi_{-4}(m)| |a_f(m)| \le |a_f(m)| \le \sigma_0(m) m^2$.
4. **Lift-aware Deligne bound** (as in Jumagulov, arXiv:2607.11319v2, Lemma 4.1): for any $e \ge 1$, $|[f(ez)]_n| = |a_f(n/e)| \le \sigma_0(n/e)(n/e)^2 \le e^{-2}\sigma_0(n) n^2$ when $e \mid n$ (and $0$ otherwise), so writing $h_{\mathrm{cusp}} = \sum_{f,e} \lambda_{f,e} f(ez)$ implies
   $$|h_{\mathrm{cusp}}(n)| \le C_w\,\sigma_0(n) n^2, \qquad C_w = \sum_{f,e} |\lambda_{f,e}| e^{-2}.$$
5. **Exact algebraic reconstruction & certified Arb bounds:** Projecting $g_{\mathrm{cusp}}$ and $\widetilde{g}_{\mathrm{cusp}}$ onto the $6$ eigenspaces over $\mathbb{Q}$ and solving for the exact algebraic coordinates $\lambda_{f,e}$ in $\mathbb{Q}, K_B, K_C$ via the trace basis yields **identically zero residual** across all $1 \le n \le 60$ (hence for all $n \ge 1$ by the Sturm bound $40$). Enclosing the exact radical roots $\pm i\sqrt{2}$ of $t^2+2=0$ and $\pm i\sqrt{1136 \mp 240\sqrt{13}}$ of $\alpha^4 + 2272\alpha^2 + 541696 = 0$ in pairwise disjoint 256-bit `flint.acb` balls and rounding the resulting sums outward to exact dyadic rationals gives:
   $$C_w^{(a)} \le 44.733159485342, \qquad C_w^{(b)} \le 46.875107311115.$$

### 6.4 Closing the infinite tail

Since $\sigma_0(n) \le 2\sqrt{n}$ for every $n \ge 1$ (pairing divisors $(d, n/d)$ with $\min(d, n/d) \le \sqrt{n}$), we have $h(n) \ge c_E n^4 - 2 C_w n^{5/2} > 0$ whenever $c_E^2 n^3 > 4 C_w^2$. Exact rational checks in `verify.py` yield:
- For $g$: $n_0^{(a)} = 16661$, so $a_n > 0$ for all $n \ge 16662$.
- For $\widetilde{g}$: $n_0^{(b)} = 3993$, so $b_n > 0$ for all $n \ge 3994$.

Finally, `verify.py` checks:
- Exact integer nonnegativity $a_n \ge 0$ for all $7 \le n \le 5400$ and $b_n \ge 0$ for all $0 \le n \le 5400$ (which already covers $n_0^{(b)} = 3993$ completely);
- Exact integer inequality $g_{\mathrm{eis}}(n) \ge C_w^{(a),\mathrm{up}} \sigma_0(n) n^2$ for every $5401 \le n \le 16661$, proving $a_n \ge g_{\mathrm{eis}}(n) - |g_{\mathrm{cusp}}(n)| \ge 0$ in this entire interval as well.

Therefore $a_0 = 1$, $a_1 = \dots = a_6 = 0$, $a_n \ge 0$ for all $n \ge 7$, and $b_n \ge 0$ for all $n \ge 0$. Theorem 1 and Corollary 2 follow immediately from Corollary 4. $\square$

---

## 7. Scope, Honest Limitations, and Trusted Computing Base

- **What is proved:** An improved certified dual lower bound $\delta_{\mathrm{LP}}(10) > 0.056621167256610$ ($L_{10} > 0.144393264633687$), beating the prior published record $\delta_{\mathrm{LP}}(10) \ge 0.056433853144$ of Huang et al. (arXiv:2610.24944v1, Table 2) by more than $0.000187314112$ ($> +0.3319\%$), and providing an independent modular-form proof of strict non-sharpness $L_{10} > \Delta_{10}$ (conditional only on the standard theorems cited below and on the published Arb-verified upper bound $\Delta_{10} \le 0.143411$ from arXiv:2206.15373v1, Table 1.1).
- **What is not proved:** This does not determine the exact value of $L_{10}$ (numerical two-point LP upper bound $\approx 0.147954$), does not improve the upper bound on $\Delta_{10}$, and does not settle any dimension other than $d = 10$ (leaving $d = 7, 9, 13, 14, 15, \dots$ open for strict non-sharpness, and $d = 2$ open for sharpness).
- **Trusted computing base:** Exact rational arithmetic (`fractions.Fraction`, `flint.fmpz_poly`, `flint.fmpq_mat`) handles basis rank, Ligozat checks, $T_5/T_7$ matrices, $E_5 \oplus S_5$ split, Eisenstein floors, newform algebraic identities, zero-residual cusp reconstruction, crossover checks, and all $n \le 16661$ sign/dominance checks. Outward-rounded 256-bit `flint.arb` / `flint.acb` ball arithmetic handles the radical root enclosures for $C_w$, the numerical sanity check of $w_{48}$ at $z = i/\sqrt{48}$, and the evaluation of $\pi^5 / (120 \cdot 294912 \sqrt{3}) \cdot 16807 b_0 > 0.143411$; all displayed decimal inequalities are rounded strictly outward using `decimal.Decimal` (`ROUND_FLOOR` / `ROUND_CEILING`) with explicit exact assertions. Standard external theorems invoked: Deligne's Ramanujan–Petersson bound, Atkin–Lehner newform theory (local Euler factors at $p \parallel M$ and $p^2 \mid M$, and character twisting), Ligozat's $\eta$-quotient criteria, the Cohen–Oesterle dimension formula, the Sturm valence bound, and the $\Delta_3^+(10) \le 0.143411$ upper bound of arXiv:2206.15373v1.

---

## 8. Sources

1. H. Cohn, *A Conceptual Breakthrough in Sphere Packing*, Notices Amer. Math. Soc. **64** (2017), 102–115, `https://doi.org/10.1090/noti1474` (problem origin).
2. H. Cohn and N. Triantafillou, *Dual linear programming bounds for sphere packing via modular forms*, Math. Comp. **91** (2022), 491–508, `https://arxiv.org/abs/1909.04772` (modular-form dual framework).
3. H. Cohn, D. de Laat, and A. Salmon, *Three-point bounds for sphere packing*, `https://arxiv.org/abs/2206.15373` (rigorous truncated three-point upper bound $\Delta_3^+(10) \le 0.143411$, Table 1.1 and Section 6.3).
4. R. Li, *Dual Linear Programming Bounds for Sphere Packing via Discrete Reductions*, Adv. Math. **460** (2024), 110043, `https://arxiv.org/abs/2206.09876` (prior dual bounds for $3 \le d \le 13$).
5. M. de Courcy-Ireland, M. Dostert, and M. Viazovska, *Six-dimensional sphere packing and linear programming*, Math. Comp. **93** (2024), 1993–2029, `https://arxiv.org/abs/2211.09044` (odd-weight modular-form duality and Deligne-tail verification framework).
6. R. Jumagulov, *A dual linear programming bound for sphere packing in dimension 36*, `https://arxiv.org/abs/2607.11319` (lift-aware Deligne constant, Lemma 4.1).
7. Y. Huang et al., *Épi: Towards a Persistent, Self-Improving Agent for Autonomous Research*, `https://arxiv.org/abs/2610.24944` (prior published discrete-reduction dual bound $\delta_{\mathrm{LP}}(10) \ge 0.056433853144$, Table 2; strict non-sharpness in $d = 10, 11$).
8. A. O. L. Atkin and W.-C. W. Li, *Twists of newforms and pseudo-eigenvalues of W-operators*, Invent. Math. **48** (1978), 221–243 (local Fourier-coefficient facts for newforms and twists).
9. H. Cohn, *Sphere packing bounds* (online table), `https://cohn.mit.edu/sphere-packing/` (checked for dimension-10 upper bound and dimension-40 record context).
