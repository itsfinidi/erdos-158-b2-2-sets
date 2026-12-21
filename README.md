# Erdős Problem #158 — Exact Sidon-Minus-One Difference Loci, Short-Difference Divergence, and Density Ceilings for Infinite $B_2[2]$ Sets

Partial theoretical and computational results on **Erdős Problem #158** (*infinite $B_2[2]$ sets and whether $\liminf_{N \to \infty} |A \cap \{1, \dots, N\}| / N^{1/2} = 0$*).

> **Status:** Erdős Problem #158 itself remains **open** ([public review: PARTIAL](https://erdosproblemaday.com/submission/zp4hsg)). This repository separates (i) **unconditional** structural results (Theorem 1 on Sidon-minus-one difference loci and Theorem 3 giving the elementary constant ceiling $\liminf A(N)/\sqrt{N} \le 4/\sqrt{\pi}$), (ii) a **conditional** resolution of #158 for sparse-heavy-difference $B_2[2]$ families (Theorem 2 & Corollary 2.1), and (iii) exhaustive canonical optimal-set certification for $k = 1 \dots 16$.

## Main Results

1. **Theorem 1 (Exact Sidon-Minus-One Structure of Every Difference Locus $S_d$):**
   For every $B_2[2]$ set $A \subset \mathbb{Z}$ and every integer $d \ge 1$, the difference locus $S_d := \{a \in A : a + d \in A\}$ contains at most one pair-sum collision (namely $x_0 + (x_0 + 2d) = 2(x_0 + d)$ from a unique 4-term step-$d$ AP in $A$). Deleting at most **one element** turns $S_d$ into an **exact Sidon ($B_2[1]$) set** $S_d'$ ($|S_d'| \ge |S_d| - 1$; sharp at $\{1, 2, 3, 4\}, d = 1$). Hence for every $X > d$,
   $$\delta_{A \cap [1, X]}(d) \le F_1(X - d) + 1 < \sqrt{X - d} + (X - d)^{1/4} + 2,$$
   and for every infinite $B_2[2]$ set and fixed $d \ge 1$, $\liminf_{N \to \infty} \delta_{A \cap [1, N]}(d)/\sqrt{N/\log N} < \infty$.

2. **Theorem 2 & Corollary 2.1 (Conditional Resolution of #158 via Dyadic Short-Difference Divergence):**
   *(Conditional on the sparse-heavy-difference hypothesis $o(\log X_T)$ heavy short differences; distinct from the unconditional constant ceiling in Theorem 3.)* For any infinite $B_2[g]$ set with $c = \liminf A(N)/\sqrt{N} > 0$, letting $M_T = 2^{\lfloor T/2 \rfloor}$,
   $$\liminf_{T \to \infty} \frac{D_A(2^T, M_T)}{M_T \cdot T} \ge \frac{3 - 2\sqrt{2}}{4}\, c^2 \approx 0.042893\, c^2.$$
   Combined with Theorem 1, this resolves Erdős #158 unconditionally for all infinite $B_2[2]$ sets with $o(\log X_T)$ heavy short differences (including all $R$-Golomb $B_2[2]$ sets with explicit rate $\liminf A(N)\sqrt{\log_2 N}/\sqrt{N} \le 2(1 + \sqrt{2})\sqrt{R+2}$, and all finite-shift Sidon constructions such as $(2S)\cup(2S+1)$), and traps any counterexample with $c > 0$ into producing $\ge \bigl(\frac{3-2\sqrt{2}}{4\sqrt{2}}c^2 - o(1)\bigr)\log_2 X_T$ distinct heavy differences below $\sqrt{X_T}$.

3. **Theorem 3 (Unconditional Elementary $\liminf$ Ceiling for All Infinite $B_2[g]$ Sets):**
   Via exact discrete Abel summation, every infinite $B_2[g]$ set satisfies
   $$\liminf_{N \to \infty} \frac{A(N)}{N^{1/2}} \le \sqrt{\frac{8g}{\pi}}, \qquad \text{so for } B_2[2]:\quad \liminf_{N \to \infty} \frac{A(N)}{N^{1/2}} \le \frac{4}{\sqrt{\pi}} = 2.2567583\ldots$$

4. **Exhaustive Computational Classification ($k = 1 \dots 16$):**
   Certifies from scratch $L_{2,2}(1 \dots 16) = (0, 1, 2, 3, 5, 7, 10, 13, 17, 21, 26, 30, 36, 43, 50, 57)$ and all **80** canonical optimal $B_2[2]$ sets (unique at $k = 13$ and $k = 16$).

## Files

- `theorems_and_proofs.md` — Complete self-contained proofs of Theorems 1–3 and Corollary 2.1.
- `bitset_b22_158.py` — 28-core Numba zero-malloc 2-bitset exact $B_2[2]$ solver.
- `certified_b22.json` — All 80 canonical optimal $B_2[2]$ sets ($k = 1 \dots 16$), counts, difference multiplicities, and timings.
- `verify_158_independent.py` — Independent from-scratch pure-Python verifier with brute-force completeness ($k = 2 \dots 7$), randomized stress tests, shifted-Sidon checks, and 5 negative controls.
- `submission.md` — Verbatim submission text for `erdosproblemaday.com/submit`.

## Quick Verification

```bash
# Pure-Python independent verification (zero external dependencies):
python3 verify_158_independent.py

# Include live Numba solver re-certification for k = 2..13:
uv run --with numba python3 verify_158_independent.py --with-solvers
```

## License

MIT License — see `LICENSE`.
