# Submission Draft — Erdős Problem #158 (`erdosproblemaday.com/submit`)

- **Problem:** `158`
- **Claim:** `partial`
- **Name:** `itsfinidi`
- **Links:** `https://github.com/itsfinidi/erdos-158-b2-2-sets`
- **Tools (<= 400 chars):**
```
AI-assisted research and proof verification using Google Antigravity (Gemini) with Python 3.14, NumPy, and a 28-core Numba JIT 2-bitset exact B_2[2] solver, cross-checked against pure-Python brute force (k=2..7), randomized stress tests, and an independent exact verifier. All theorems, edge cases, literature attribution, and code audits were reviewed by the human author.
```

---

## Body (Verbatim Submission Text — `< 20,000` chars)

### 1. Problem Statement and Scope

**Problem (Erdős #158, verbatim from `erdosproblemaday.com/problem/158` & `FormalConjectures`):**
A set $A \subseteq \mathbb{N}$ is said to be a **$B_2[g]$ set** if for all $n$, the equation $a + a' = n$ ($a \le a'$, $a, a' \in A$) has at most $g$ solutions (defined in Erdős–Sárközy–Sós 1994, [ESS94]). Let $A$ be an infinite $B_2[2]$ set. Must
$$\liminf_{N \to \infty} \frac{|A \cap \{1, \dots, N\}|}{N^{1/2}} = 0?$$

We write $A(N) := |A \cap \{1, \dots, N\}|$ ($A(0) := 0$), $r_A^*(n) := |\{(a_1, a_2) \in A^2 : a_1 \le a_2,\; a_1 + a_2 = n\}|$, $F_1(M)$ for the maximum size of a Sidon ($B_2[1]$) subset of $\{1, \dots, M\}$, and $L_{2,2}(k) := \min\{\max(A) - \min(A) : A \subset \mathbb{Z},\; |A| = k,\; A \text{ is } B_2[2]\}$.

**Status and Honest Scope:** Erdős Problem #158 itself remains **open**. We submit verified partial results combining three unconditional, self-contained elementary theorems (explaining precisely where Erdős's classical Sidon proof fails for $B_2[2]$ and what structural conditions still force $\liminf A(N)/\sqrt{N} = 0$) with an exhaustive computational classification of optimal finite $B_2[2]$ sets for $k = 1 \dots 16$:

- **(a) Exact Sidon-minus-one structure of every difference locus $S_d$ in any $B_2[2]$ set (Theorem 1):** For every $B_2[2]$ set $A \subset \mathbb{Z}$ and every integer $d \ge 1$, the difference locus $S_d := \{a \in A : a + d \in A\}$ has at most *one* pair-sum collision (namely $x_0 + (x_0 + 2d) = 2(x_0 + d)$ when $A$ contains a unique 4-term step-$d$ AP $\{x_0, x_0+d, x_0+2d, x_0+3d\}$). Hence deleting at most **one single element** from $S_d$ turns $S_d$ into an **exact Sidon ($B_2[1]$) set** $S_d'$ ($|S_d'| \ge |S_d| - 1$; sharp at $A = \{1, 2, 3, 4\}, d = 1$). Consequently, every difference multiplicity obeys $\delta_{A \cap [1, X]}(d) \le F_1(X - d) + 1 < \sqrt{X - d} + (X - d)^{1/4} + 2$ ($X > d$), and for every infinite $B_2[2]$ set and every fixed $d \ge 1$, $\liminf_{N \to \infty} \delta_{A \cap [1, N]}(d)/\sqrt{N / \log N} < \infty$ (hence $\liminf \delta_{A \cap [1, N]}(d)/\sqrt{N} = 0$).
- **(b) Quantitative dyadic short-difference divergence & resolution of Erdős #158 for all sparse-heavy-difference $B_2[2]$ families (Theorem 2, Corollary 2.1):** For every infinite $B_2[g]$ set with $c := \liminf A(N)/\sqrt{N} > 0$, letting $X_T = 2^T$ and $M_T = 2^{\lfloor T/2 \rfloor}$, the short-difference sum $D_A(X_T, M_T) := \sum_{d=1}^{M_T - 1} \delta_{A \cap [1, X_T]}(d)$ must diverge at least logarithmically:
  $$\liminf_{T \to \infty} \frac{D_A(2^T, M_T)}{M_T \cdot T} \ge \frac{3 - 2\sqrt{2}}{4}\, c^2 \approx 0.042893\, c^2.$$
  Combining this with Theorem 1 proves $\liminf A(N)/\sqrt{N} = 0$ unconditionally for every infinite $B_2[2]$ set whose heavy-difference count $H_{R_T}(T) := |\{1 \le d < M_T : \delta_{A \cap [1, X_T]}(d) > R_T\}|$ satisfies $\liminf H_{R_T}(T)/T = 0$ for some $R_T = o(T)$ — resolving #158 for all bounded-difference-multiplicity ($R$-Golomb) sets (with explicit quantitative rate $\liminf A(N)\sqrt{\log_2 N}/\sqrt{N} \le 2(1 + \sqrt{2})\sqrt{R + 2}$) and all finite-shift Sidon $B_2[2]$ sets such as $A = (2S) \cup (2S + 1)$ (where $\delta_A(1) = \infty$ breaks Erdős's $B_2[1]$ proof). Contrapositively, any counterexample to #158 with $c > 0$ must generate at least $\bigl(\frac{3 - 2\sqrt{2}}{4\sqrt{2}} c^2 - o(1)\bigr) \log_2 X_T$ distinct heavy differences below $\sqrt{X_T}$ exceeding every fixed multiplicity $R$.
- **(c) Unconditional elementary ceiling $\liminf A(N)/\sqrt{N} \le \sqrt{8g/\pi}$ for all infinite $B_2[g]$ sets (Theorem 3):** Via exact discrete Abel summation on $a_1 + a_2 \le X$, every infinite $B_2[g]$ set satisfies $\liminf A(N)/\sqrt{N} \le \sqrt{8g/\pi}$. For $g = 2$ (Erdős #158), this yields
  $$\liminf_{N \to \infty} \frac{A(N)}{N^{1/2}} \le \frac{4}{\sqrt{\pi}} = 2.2567583\ldots$$
  in 10 elementary lines, strictly sharper than elementary finite $B_2[2]$ bounds ($2\sqrt{2} \approx 2.8284$, Cilleruelo–Ruzsa–Trujillo $2.6361$, Cilleruelo $\sqrt{6} \approx 2.4495$) and even below the finite $L^\infty$ autoconvolution barrier $\sqrt{4/0.75496} \approx 2.3018$ (Matolcsi–Vinuesa 2010).
- **(d) Exhaustive computational certification of $L_{2,2}(1 \dots 16)$ and all 80 canonical optimal $B_2[2]$ sets:** Using a 28-core Numba zero-malloc 2-bitset solver (`bitset_b22_158.py`), we certify from scratch $L_{2,2}(1 \dots 16) = (0, 1, 2, 3, 5, 7, 10, 13, 17, 21, 26, 30, 36, 43, 50, 57)$ and enumerate all **80** canonical optimal $B_2[2]$ sets (counts `1, 1, 1, 1, 2, 3, 7, 7, 17, 14, 10, 3, 1, 9, 2, 1`), proving uniqueness at $k = 13$ ($D = 36$) and $k = 16$ ($D = 57$: $A_{16}^* = \{0, 1, 3, 4, 16, 19, 21, 24, 28, 34, 43, 45, 50, 51, 56, 57\}$, which has $\max_d \delta(d) = 4$ and zero 4-term APs, empirically illustrating the multi-difference dispersion predicted by Theorems 1 and 2).

---

### 2. Literature Context and Attribution

- **Sidon ($B_2[1]$) case ([ESS94], Erdős in Stöhr 1955 / Halberstam–Roth 1966):** Every infinite Sidon set satisfies $\liminf A(N)\sqrt{\log N}/\sqrt{N} < \infty$, hence $\liminf A(N)/\sqrt{N} = 0$. Erdős, Sárközy, and Sós (*J. Number Theory* 47 (1994), 329–347) asked whether $\liminf A(N)/\sqrt{N} = 0$ extends to infinite $B_2[2]$ sets.
- **Finite $B_2[g]$ upper bounds:** For finite $B_2[2]$ subsets of $\{1, \dots, N\}$, the trivial bound $2\sqrt{2}\sqrt{N}$ was improved by Cilleruelo (2000, $\sqrt{6N + 1}$), Cilleruelo–Ruzsa–Trujillo (2002, $1.864\sqrt{2N}$), Green (2001), Habsieger–Plagne (2002, 2018), and Yu (2007). For finite sets on $[0, 1]$, Matolcsi–Vinuesa (2010) proved $\inf_{f \ge 0,\; \operatorname{supp}(f) \subseteq [0, 1],\; \int f = 1} \|f * f\|_\infty \le 0.75496$, capping pure $L^\infty$ finite autoconvolution bounds at $\sqrt{4 / 0.75496} \approx 2.3018$. By exploiting the multi-scale lower bound $A(t) \ge c\sqrt{t}$ of *infinite* $B_2[2]$ sets (where the scale-invariant profile $f(u) = \frac{1}{2\sqrt{u}}$ satisfies $(f * f)(s) = \frac{\pi}{4} \approx 0.7854 > 0.75496$ on $(0, 1]$), Theorem 3 bypasses the finite $L^\infty$ barrier elementarily.

---

### 3. Complete Self-Contained Proofs

#### Theorem 1 (Exact Sidon-Minus-One Structure of Every Difference Locus $S_d$)
Let $A \subset \mathbb{Z}$ be any $B_2[2]$ set ($r_A^*(n) \le 2$ for all $n \in \mathbb{Z}$), fix an integer $d \ge 1$, and set $S_d := \{a \in A : a + d \in A\}$, $\delta_A(d) := |S_d|$, and $\delta_{A \cap [1, X]}(d) := |S_d \cap [1, X - d]|$. Then:
1. $A$ contains no 5-term AP of step $d$, and $S_d$ contains at most *one* 3-term AP $\{x_0, x_0 + d, x_0 + 2d\}$ of step $d$ (equivalently, $A$ contains at most one 4-term AP of step $d$).
2. If $(x_1, x_2) \ne (y_1, y_2)$ in $S_d^2$ satisfy $x_1 \le x_2$, $y_1 \le y_2$, $x_1 + x_2 = y_1 + y_2$, and (WLOG) $x_1 < y_1$, then necessarily $y_1 = y_2 = x_1 + d$ and $x_2 = x_1 + 2d$.
3. Deleting at most *one* element from $S_d$ ($x_0 + d$, if the unique 3-term AP exists) yields an exact Sidon ($B_2[1]$) set $S_d' \subseteq S_d$ with $|S_d'| \ge |S_d| - 1$. Sharpness holds at $A = \{1, 2, 3, 4\}$, $d = 1$ ($|S_1| = 3 = F_1(3) + 1$).
4. For every $X > d$, $\delta_{A \cap [1, X]}(d) \le F_1(X - d) + 1 < \sqrt{X - d} + (X - d)^{1/4} + 2$ (and $0$ for $X \le d$). For every infinite $B_2[2]$ set $A \subseteq \mathbb{N}$ and every fixed $d \ge 1$, $\liminf_{N \to \infty} \delta_{A \cap [1, N]}(d)/\sqrt{N/\log N} < \infty$, hence $\liminf_{N \to \infty} \delta_{A \cap [1, N]}(d)/\sqrt{N} = 0$.

*Proof.*
**(1)** If $\{x, x+d, x+2d, x+3d, x+4d\} \subseteq A$, then $\{x, x+4d\}$, $\{x+d, x+3d\}$, $\{x+2d, x+2d\}$ have strictly increasing minimum elements $x < x+d < x+2d$ and all sum to $2x + 4d$, violating $r_A^*(2x+4d) \le 2$. If $S_d$ contains two distinct 3-term step-$d$ APs starting at $x < y$, then $y \ne x + d$ (else $\{x, x+d, x+2d, x+3d, x+4d\} \subseteq A$, impossible). Consider the three unordered pairs $\{x, y+2d\}$, $\{x+d, y+d\}$, $\{x+2d, y\}$ in $S_d \subseteq A$, all summing to $x + y + 2d$. Their respective minimum elements are $x$ (since $x < y < y+2d$), $x+d$ (since $x < y$), and $\min(x+2d, y)$. Because $x < y$ and $x < x+2d$, $\min(x+2d, y) > x$; because $x+2d > x+d$ and $y \ne x+d$, $\min(x+2d, y) \ne x+d$. Thus the three minimum elements are pairwise distinct, yielding three distinct unordered pairs summing to $x + y + 2d$, violating $r_A^*(x+y+2d) \le 2$.

**(2)** Set $s := x_1 + x_2 = y_1 + y_2$ with $x_1 < y_1 \le y_2 < x_2$ in $S_d$. Since $x_i, y_i, x_i+d, y_i+d \in A$, the four unordered pairs $P_1 = \{x_1, x_2 + d\}$, $P_2 = \{x_2, x_1 + d\}$, $P_3 = \{y_1, y_2 + d\}$, $P_4 = \{y_2, y_1 + d\}$ in $A$ all sum to $s + d$. Because $x_1 < y_1 \le y_2 < x_2$ and $d \ge 1$, every element of $P_2, P_3, P_4$ is strictly greater than $x_1 = \min(P_1)$, so $P_1 \notin \{P_2, P_3, P_4\}$. Since $r_A^*(s + d) \le 2$, we must have $P_2 = P_3 = P_4$. Equating minima in $P_3 = P_4$ gives $y_1 = \min(y_2, y_1 + d)$, forcing $y_1 = y_2 =: y$ (as $y_1 < y_1 + d$). Then $P_2 = P_3$ says $\{x_2, x_1 + d\} = \{y, y + d\}$; since $x_1 + d < y + d$, equating maxima forces $x_2 = y + d$ and $x_1 + d = y$, so $y_1 = y_2 = x_1 + d$ and $x_2 = x_1 + 2d$.

**(3)** By (1)–(2), removing $x_0 + d$ (if the unique 3-term step-$d$ AP in $S_d$ exists) eliminates all pair-sum collisions, leaving a Sidon set $S_d' \subseteq S_d$ with $|S_d'| \ge |S_d| - 1$.

**(4)** For $X > d$, $S_d' \cap [1, X - d]$ is a Sidon subset of $\{1, \dots, X - d\}$, so Lindström's bound $F_1(M) < \sqrt{M} + M^{1/4} + 1$ (1969) yields $\delta_{A \cap [1, X]}(d) \le |S_d' \cap [1, X - d]| + 1 \le F_1(X - d) + 1 < \sqrt{X - d} + (X - d)^{1/4} + 2$. For an infinite $B_2[2]$ set and fixed $d \ge 1$, if $S_d'$ is finite then $\delta_{A \cap [1, N]}(d) = O(1)$; if $S_d'$ is infinite, Erdős's theorem on infinite Sidon sets (`erdos_158.variants.isSidon'`) gives $\liminf |S_d' \cap [1, N]|/\sqrt{N/\log N} < \infty$, hence the same for $\delta_{A \cap [1, N]}(d) \le |S_d' \cap [1, N]| + 1$. $\square$

---

#### Theorem 2 (Dyadic Short-Difference Divergence) & Corollary 2.1 (Sparse-Heavy-Difference Resolution of #158)
Let $A \subseteq \mathbb{N}$ be any $B_2[g]$ set ($g \ge 1$), $\alpha := 1 - 2^{-1/2} = \frac{\sqrt{2}-1}{\sqrt{2}}$ ($\alpha^2 = \frac{3 - 2\sqrt{2}}{2}$), and $D_A(X, M) := \sum_{d=1}^{M-1} \delta_{A \cap [1, X]}(d)$.
1. **(Exact finite dyadic bound):** For integers $1 \le s < t_1 \le T$, with $M := 2^s$, $L := T - t_1 + 1$, $u_t := |A \cap (2^{t-1}, 2^t]|$, and $B := A(2^{t_1 - 1})$,
   $$D_A(2^T, M) \ge M \sum_{t = t_1}^T \frac{u_t^2}{2^t} - \frac{1}{2} A(2^T).$$
   If $A(2^t) \ge c_0 \cdot 2^{t/2}$ for all $t \in [t_1, T]$ and $\alpha c_0 L \ge B \cdot 2^{-t_1/2}$, then $\sum_{t=t_1}^T \frac{u_t^2}{2^t} \ge (\alpha c_0 L - B \cdot 2^{-t_1/2})^2 / L$.
2. **(Asymptotic divergence):** If $A$ is an infinite $B_2[g]$ set with $c := \liminf A(N)/\sqrt{N} > 0$ and $M_T := 2^{\lfloor T/2 \rfloor}$, then
   $$\liminf_{T \to \infty} \frac{D_A(2^T, M_T)}{M_T \cdot T} \ge \frac{\alpha^2}{2}\, c^2 = \frac{3 - 2\sqrt{2}}{4}\, c^2 \approx 0.042893\, c^2.$$
3. **(Corollary 2.1 — Heavy-difference trap for $B_2[2]$):** For an infinite $B_2[2]$ set $A$, $X_T = 2^T$, $M_T = 2^{\lfloor T/2 \rfloor}$, and $H_R(T) := |\{1 \le d < M_T : \delta_{A \cap [1, X_T]}(d) > R\}|$:
   $$\frac{3 - 2\sqrt{2}}{4}\, c^2 \le \liminf_{T \to \infty} \left(\sqrt{2}\,\frac{H_{R_T}(T)}{T} + \frac{R_T}{T}\right)$$
   for every sequence $R_T \ge 0$. Hence $\liminf A(N)/\sqrt{N} = 0$ whenever $\liminf H_{R_T}(T)/T = 0$ for some $R_T = o(T)$ — in particular for all $R$-Golomb $B_2[2]$ sets (with $\liminf A(N)\sqrt{\log_2 N}/\sqrt{N} \le 2(1 + \sqrt{2})\sqrt{R + 2}$) and all finite-shift Sidon $B_2[2]$ sets $A \subseteq \bigcup_{j=1}^q (S + b_j)$ ($S$ Sidon). Conversely, any counterexample to #158 with $c > 0$ must satisfy $H_R(T) \ge \bigl(\frac{3 - 2\sqrt{2}}{4\sqrt{2}} c^2 - o(1)\bigr) T \approx 0.03033\, c^2 \log_2 X_T$ for every fixed $R \ge 1$.

*Proof.*
**(1)** For each $t \in [t_1, T]$, $K_t := 2^{t-1}/M$ is an integer; partitioning $(2^{t-1}, 2^t]$ into $K_t$ length-$M$ blocks with counts $n_{t,j}$ summing to $u_t$ yields at least $\sum_{j=1}^{K_t} \binom{n_{t,j}}{2} \ge \frac{u_t^2}{2K_t} - \frac{u_t}{2} = M\frac{u_t^2}{2^t} - \frac{u_t}{2}$ intra-block pairs (all with $0 < a - b < M$). Summing over disjoint shells $t_1 \dots T$ gives the first inequality. Setting $v_t := u_t/2^{t/2}$, summing $c_0 \le B \cdot 2^{-t/2} + \sum_{r=t_1}^t v_r 2^{-(t-r)/2}$ over $t = t_1 \dots T$ gives $c_0 L \le (B \cdot 2^{-t_1/2} + \sum_{r=t_1}^T v_r)/\alpha$, whence $\sum_{r=t_1}^T v_r \ge \alpha c_0 L - B \cdot 2^{-t_1/2} \ge 0$ and Cauchy–Schwarz yields $\sum_{r=t_1}^T v_r^2 \ge (\alpha c_0 L - B \cdot 2^{-t_1/2})^2/L$.

**(2)** Since $A$ is $B_2[g]$, $\binom{A(N)+1}{2} \le g(2N-1) < 2gN$, so $A(N) < 2\sqrt{gN}$ for all $N \ge 1$. For any $\eta \in (0, c)$, put $c_0 := c - \eta$, choose $N_0$ with $A(N) \ge c_0\sqrt{N}$ ($N \ge N_0$), and for large $T$ set $s = \lfloor T/2 \rfloor$, $M_T = 2^s$, $t_1 = s + 1$ ($L = \lceil T/2 \rceil \ge T/2$). Then $B \cdot 2^{-t_1/2} < 2\sqrt{g \cdot 2^s} \cdot 2^{-(s+1)/2} = \sqrt{2g}$ and $\frac{1}{2}A(2^T) < \sqrt{2g} M_T$. Applying (1), dividing by $M_T \cdot T$, taking $\liminf_{T \to \infty}$, and letting $\eta \to 0^+$ proves (2).

**(3)** By Theorem 1(4), with $\varepsilon_T := (X_T^{1/4} + 2)/M_T = O(2^{-T/4}) \to 0$ and $\sqrt{X_T}/M_T \le \sqrt{2}$, $\frac{D_A(X_T, M_T)}{M_T T} \le \frac{H_{R_T}(T)}{T}(\sqrt{2} + \varepsilon_T) + \frac{R_T}{T} \le (1 + \varepsilon_T/\sqrt{2})(\sqrt{2}\frac{H_{R_T}(T)}{T} + \frac{R_T}{T})$; taking $\liminf_{T \to \infty}$ and comparing with (2) proves the universal inequality unconditionally. For $\delta_A(d) \le R$: if $\liminf A(N)\sqrt{\log_2 N}/\sqrt{N} > \gamma > 0$, then for all sufficiently large $T$, $A(2^t) \ge (\gamma/\sqrt{T})2^{t/2}$ on $[t_1, T]$, so (1) with $g = 2$ yields $R \ge \frac{D_A(2^T, M_T)}{M_T} \ge \frac{(\alpha \gamma L/\sqrt{T} - 2)^2}{L} - 2 \to \frac{\alpha^2 \gamma^2}{2} - 2$, giving $\gamma \le \sqrt{2(R + 2)}/\alpha = 2(1 + \sqrt{2})\sqrt{R + 2}$. For $A \subseteq \bigcup_{j=1}^q (S + b_j)$ ($S$ Sidon): every $d \notin \{b_i - b_j\}$ satisfies $\delta_A(d) \le q^2$, so $H_{q^2}(T) \le \binom{q}{2} = O(1) = o(T)$, forcing $c = 0$. $\square$

---

#### Theorem 3 (Unconditional Elementary Ceiling $\liminf A(N)/\sqrt{N} \le \sqrt{8g/\pi}$)
For every $g \ge 1$ and every infinite $B_2[g]$ set $A \subseteq \mathbb{N}$, $\liminf_{N \to \infty} A(N)/\sqrt{N} \le \sqrt{8g/\pi}$ (in particular $\le 4/\sqrt{\pi} = 2.2567583\ldots$ for $B_2[2]$).

*Proof.* Assume $c := \liminf A(N)/\sqrt{N} > 0$, fix $\eta \in (0, c)$, set $c_0 := c - \eta$, and choose $t_0 \ge 1$ so that $A(n) \ge c_0\sqrt{n}$ for all $n \ge t_0$. For any integer $X > 2 t_0$, every $n \in [2, X]$ has at most $2 r_A^*(n) \le 2g$ ordered representations $a_1 + a_2 = n$ in $A \cap [1, X]$, so $\sum_{1 \le a \le X,\, a \in A} A(X - a) \le 2g(X - 1) < 2gX$. On the other hand, restricting to $1 \le a \le X - t_0$ and applying discrete Abel summation with $A(0) = 0$:
$$\sum_{\substack{a \in A \\ 1 \le a \le X - t_0}} A(X - a) \ge c_0 \sum_{n=1}^{X - t_0} \bigl(A(n) - A(n-1)\bigr)\sqrt{X - n} = c_0 A(X - t_0)\sqrt{t_0} + c_0 \sum_{n=1}^{X - t_0 - 1} A(n)\bigl(\sqrt{X - n} - \sqrt{X - n - 1}\bigr).$$
Using $\sqrt{X - n} - \sqrt{X - n - 1} = \frac{1}{\sqrt{X - n} + \sqrt{X - n - 1}} > \frac{1}{2\sqrt{X - n}}$, dropping $n < t_0$ and $A(X - t_0)\sqrt{t_0}$, substituting $A(n) \ge c_0\sqrt{n}$, and comparing the increasing function $h(u) = \sqrt{u/(X - u)}$ with its integral ($h(n) \ge \int_{n-1}^n h(u)\, du$):
$$2g X > \frac{c_0^2}{2} \sum_{n=t_0}^{X - t_0 - 1} \sqrt{\frac{n}{X - n}} \ge \frac{c_0^2}{2}\, X \int_{(t_0 - 1)/X}^{1 - (t_0 + 1)/X} \sqrt{\frac{t}{1 - t}}\, dt.$$
Dividing by $X$, letting $X \to \infty$ (where $\int_0^1 \sqrt{\frac{t}{1-t}}\, dt = \frac{\pi}{2}$), and letting $\eta \to 0^+$ yields $\frac{\pi}{4} c^2 \le 2g$, i.e., $c \le \sqrt{8g/\pi}$. $\square$

---

### 4. Exhaustive Computational Certification of Optimal Finite $B_2[2]$ Sets ($k = 1 \dots 16$)

Using a 28-core zero-malloc 2-bitset Numba solver (`bitset_b22_158.py`), we certified from scratch the exact minimum diameters $L_{2,2}(k)$ and enumerated **all 80 canonical optimal $B_2[2]$ sets** (up to translation and reflection $a \mapsto D - a$) for $k = 1 \dots 16$:

| $k$ | $L_{2,2}(k)$ | # Canon. Opt. | Representative Canonical Optimum | $k / \sqrt{D}$ | $\max_d \delta(d)$ across optima | Sidon del. needed |
|---:|---:|---:|---|---:|---|---|
| 1 | 0 | 1 | `[0]` | — | `0` | `0` |
| 2 | 1 | 1 | `[0, 1]` | `2.0000` | `1` | `0` |
| 3 | 2 | 1 | `[0, 1, 2]` | `2.1213` | `2` | `0` |
| 4 | 3 | 1 | `[0, 1, 2, 3]` | `2.3094` | `3` | `1` |
| 5 | 5 | 2 | `[0, 1, 2, 3, 5]` | `2.2361` | `3` | `0, 1` |
| 6 | 7 | 3 | `[0, 1, 2, 3, 5, 7]` | `2.2678` | `3, 4` | `0, 1` |
| 7 | 10 | 7 | `[0, 1, 2, 3, 6, 7, 10]` | `2.2136` | `3, 4` | `0, 1` |
| 8 | 13 | 7 | `[0, 1, 2, 3, 8, 9, 12, 13]` | `2.2188` | `4, 5` | `0, 1` |
| 9 | 17 | 17 | `[0, 1, 2, 3, 5, 10, 11, 14, 17]` | `2.1828` | `4, 5` | `0, 1` |
| 10 | 21 | 14 | `[0, 1, 2, 3, 5, 7, 12, 15, 18, 21]` | `2.1822` | `4, 5` | `0, 1` |
| 11 | 26 | 10 | `[0, 1, 2, 3, 6, 7, 10, 15, 21, 23, 26]` | `2.1573` | `4, 5` | `0, 1` |
| 12 | 30 | 3 | `[0, 1, 2, 3, 16, 17, 20, 21, 24, 26, 28, 30]` | `2.1909` | `5` | `0, 1` |
| 13 | 36 | **1** | `[0, 1, 2, 3, 8, 10, 20, 21, 24, 25, 29, 33, 36]` | `2.1667` | `5` | `1` |
| 14 | 43 | 9 | `[0, 1, 2, 3, 9, 10, 23, 24, 27, 29, 35, 39, 40, 43]` | `2.1350` | `5, 6` | `0, 1` |
| 15 | 50 | 2 | `[0, 1, 6, 7, 10, 16, 18, 19, 22, 36, 41, 43, 46, 48, 50]` | `2.1213` | `4, 5` | `0, 1` |
| 16 | 57 | **1** | `[0, 1, 3, 4, 16, 19, 21, 24, 28, 34, 43, 45, 50, 51, 56, 57]` | `2.1193` | `4` | `0` |

Notice the structural transition: at $k = 16$ ($D = 57$), the unique canonical optimal $B_2[2]$ set drops its maximum difference multiplicity to $\max_d \delta(d) = 4$ and avoids 4-term APs altogether (`0` deletions needed for every $S_d$ to be Sidon), dispersing its pairs across multiple small differences just as Theorems 1–2 predict.

---

### 5. Reproducibility and Independent Verification

The public MIT repository `https://github.com/itsfinidi/erdos-158-b2-2-sets` contains:
- `theorems_and_proofs.md`: full proofs of Theorems 1–3 and Corollary 2.1.
- `bitset_b22_158.py`: 28-core Numba zero-malloc 2-bitset exact $B_2[2]$ solver (`k = 1..16` reproduces in ~15 seconds).
- `certified_b22.json`: all 80 canonical optimal $B_2[2]$ sets ($k = 1 \dots 16$), exact counts, difference multiplicities, and timings.
- `verify_158_independent.py`: independent from-scratch pure-Python verifier. Running `python3 verify_158_independent.py` (or `--with-solvers`) passes:
  1. Pure-Python `itertools.combinations` brute-force completeness for $k = 2 \dots 7$ (zero bitsets, zero symmetry assumptions).
  2. Exhaustive Theorem 1 & full JSON audit across all 80 canonical optimal $B_2[2]$ sets ($k = 1 \dots 16$).
  3. Exact finite verification of Theorems 1–3 & Corollary 2.1 on a shifted-Sidon $B_2[2]$ set $A = (2S) \cup (2S + 1)$ ($X = 4096$).
  4. Randomized Theorem 1 stress test across 150 dense $B_2[2]$ sets.
  5. Five negative controls (5-term AP, two disjoint 3-term APs, non-$B_2[2]$ needing $\ge 2$ Sidon deletions, shrunk $A_{16}^*$, malformed inputs), all rejected as expected.
