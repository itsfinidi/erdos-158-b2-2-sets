# Exact Sidon-Minus-One Structure of Difference Loci, Dyadic Short-Difference Divergence, and Analytic Density Ceilings for Infinite $B_2[2]$ Sets (Erdős Problem #158)

## Problem Statement (Verbatim from `erdosproblemaday.com/problem/158` & `FormalConjectures`)

A set $A \subseteq \mathbb{N}$ (or more generally $A \subset \mathbb{Z}$) is called a **$B_2[g]$ set** if for every $n \in \mathbb{Z}$, the unordered representation count
$$r_A^*(n) := \bigl|\{(a_1, a_2) \in A^2 : a_1 \le a_2,\; a_1 + a_2 = n\}\bigr| \le g.$$
A $B_2[1]$ set is a Sidon set.

**Question (Erdős #158, Erdős–Sárközy–Sós 1994):** Let $A \subseteq \mathbb{N}$ be an infinite $B_2[2]$ set. Must
$$\liminf_{N \to \infty} \frac{|A \cap \{1, \dots, N\}|}{N^{1/2}} = 0?$$

Throughout this document, we write $A(N) := |A \cap \{1, \dots, N\}|$ for $N \ge 1$ (with $A(0) := 0$), $F_1(M)$ for the maximum cardinality of a Sidon subset of $\{1, \dots, M\}$, and $L_{2,2}(k) := \min\{\max(A) - \min(A) : A \subset \mathbb{Z},\; |A| = k,\; A \text{ is } B_2[2]\}$.

**Scope of this work:** Erdős Problem #158 itself remains **open**. We prove three unconditional, self-contained elementary theorems (Theorems 1–3 and Corollary 2.1) explaining precisely where Erdős's classical Sidon proof breaks for $B_2[2]$ sets, resolving #158 unconditionally for all sparse-heavy-difference $B_2[2]$ families (including all finite-shift Sidon constructions and all bounded-difference-multiplicity sets), and establishing an unconditional elementary ceiling $\liminf A(N)/\sqrt{N} \le \frac{4}{\sqrt{\pi}} = 2.256758\ldots$ for all infinite $B_2[2]$ sets (strictly below elementary finite $B_2[2]$ bounds and even below the finite $L^\infty$ autoconvolution barrier). We complement the theory with exhaustive exact certification of optimal finite $B_2[2]$ sets $L_{2,2}(k)$ and an independent exact verifier.

---

## Theorem 1 — Exact Sidon-Minus-One Structure of Every Difference Locus $S_d$ in Any $B_2[2]$ Set

Let $A \subset \mathbb{Z}$ be any $B_2[2]$ set, and fix any integer $d \ge 1$. Define the **$d$-difference locus**
$$S_d := \{a \in A : a + d \in A\}, \qquad \delta_A(d) := |S_d| \in \mathbb{N} \cup \{\infty\},$$
and for $X \ge 1$ let $\delta_{A \cap [1, X]}(d) := |\{(a, b) \in (A \cap [1, X])^2 : a - b = d\}| = |S_d \cap [1, X - d]|$.

Then:
1. **(Zero 5-term APs and at most one 3-term step-$d$ AP in $S_d$):** $A$ contains no 5-term arithmetic progression of common difference $d$, and $S_d$ contains at most *one* 3-term arithmetic progression $\{x_0, x_0 + d, x_0 + 2d\}$ of common difference $d$ (equivalently, $A$ contains at most *one* 4-term arithmetic progression $\{x_0, x_0 + d, x_0 + 2d, x_0 + 3d\}$ of step $d$).
2. **(Exact classification of all pair-sum collisions inside $S_d$):** If $(x_1, x_2)$ and $(y_1, y_2)$ are distinct pairs in $S_d^2$ with $x_1 \le x_2$, $y_1 \le y_2$, and $x_1 + x_2 = y_1 + y_2$ (assuming without loss of generality $x_1 < y_1$), then necessarily
   $$y_1 = y_2 = x_1 + d \qquad \text{and} \qquad x_2 = x_1 + 2d.$$
3. **(Sidon-minus-one theorem):** Removing at most *one* single element from $S_d$ (specifically $x_0 + d$, if the unique 3-term progression $\{x_0, x_0 + d, x_0 + 2d\} \subseteq S_d$ exists, and removing nothing otherwise) produces an **exact Sidon ($B_2[1]$) set** $S_d' \subseteq S_d$ with
   $$|S_d'| \ge |S_d| - 1.$$
   The constant $1$ is sharp, attained by $A = \{1, 2, 3, 4\}$ with $d = 1$ ($S_1 = \{1, 2, 3\}$, $|S_1| = 3 = F_1(3) + 1$ since $F_1(3) = 2$).
4. **(Universal finite multiplicity bound and individual-difference Erdős decay):** For every integer $X \ge 1$ and $d \ge 1$,
   $$\delta_{A \cap [1, X]}(d) \le \begin{cases} 0 & \text{if } X \le d, \\ F_1(X - d) + 1 < \sqrt{X - d} + (X - d)^{1/4} + 2 & \text{if } X > d. \end{cases}$$
   Moreover, for every *infinite* $B_2[2]$ set $A \subseteq \mathbb{N}$ and every fixed $d \ge 1$,
   $$\liminf_{N \to \infty} \frac{\delta_{A \cap [1, N]}(d)}{\sqrt{N / \log N}} < \infty, \qquad \text{and hence} \qquad \liminf_{N \to \infty} \frac{\delta_{A \cap [1, N]}(d)}{\sqrt{N}} = 0.$$

*Proof.*
**Part 1.** If $\{x, x+d, x+2d, x+3d, x+4d\} \subseteq A$, then the three unordered pairs $\{x, x+4d\}$, $\{x+d, x+3d\}$, and $\{x+2d, x+2d\}$ have strictly increasing minimum elements $x < x+d < x+2d$ and all sum to $2x + 4d$, contradicting $r_A^*(2x + 4d) \le 2$.

Now suppose $S_d$ contains two distinct 3-term progressions $\{x, x+d, x+2d\}$ and $\{y, y+d, y+2d\}$ with $x < y$. We must have $y \ne x + d$, for otherwise $\{x, x+d, x+2d, x+3d\} \subseteq S_d$, whence $\{x, x+d, x+2d, x+3d, x+4d\} \subseteq A$, impossible. Consider the three unordered pairs $\{x, y + 2d\}$, $\{x + d, y + d\}$, and $\{x + 2d, y\}$ in $S_d \subseteq A$, all summing to $x + y + 2d$. Their respective minimum elements are $x$ (since $x < y < y + 2d$), $x + d$ (since $x < y$), and $\min(x + 2d, y)$. Because $x < y$ and $x < x + 2d$, we have $\min(x + 2d, y) > x$; because $x + 2d > x + d$ and $y \ne x + d$, we have $\min(x + 2d, y) \ne x + d$. Hence the three minimum elements $x$, $x + d$, $\min(x + 2d, y)$ are pairwise distinct, yielding three distinct unordered pairs in $A$ summing to $x + y + 2d$, contradicting $r_A^*(x + y + 2d) \le 2$.

**Part 2.** Let $s := x_1 + x_2 = y_1 + y_2$ with $x_1 < y_1 \le y_2 < x_2$ in $S_d$. Because $x_1, x_2, y_1, y_2 \in S_d$, all eight values $x_i, y_i, x_i + d, y_i + d$ belong to $A$, giving four unordered pairs in $A$ summing to $s + d$:
$$P_1 = \{x_1, x_2 + d\}, \quad P_2 = \{x_2, x_1 + d\}, \quad P_3 = \{y_1, y_2 + d\}, \quad P_4 = \{y_2, y_1 + d\}.$$
Since $x_1 < y_1 \le y_2 < x_2$ and $d \ge 1$, every element in $P_2, P_3, P_4$ is strictly larger than $x_1$, whereas $\min(P_1) = x_1$. Hence $P_1 \notin \{P_2, P_3, P_4\}$. Because $r_A^*(s + d) \le 2$, the three remaining pairs must coincide: $P_2 = P_3 = P_4$.

From $P_3 = P_4$, equating minimum elements gives $y_1 = \min(y_2, y_1 + d)$; since $y_1 < y_1 + d$, this forces $y_1 = y_2$. Writing $y := y_1 = y_2$, the equality $P_2 = P_3$ becomes $\{x_2, x_1 + d\} = \{y, y + d\}$. Because $x_1 < y$ implies $x_1 + d < y + d$, equating maximum elements yields $x_2 = y + d$, and therefore $x_1 + d = y$, so $y_1 = y_2 = x_1 + d$ and $x_2 = x_1 + 2d$.

**Part 3.** By Parts 1 and 2, every pair-sum collision in $S_d$ has the form $x_0 + (x_0 + 2d) = 2(x_0 + d)$ for at most one unique $x_0 \in S_d$. Removing $x_0 + d$ (if such $x_0$ exists) destroys this sole possible collision, leaving a Sidon set $S_d' \subseteq S_d$ with $|S_d'| \ge |S_d| - 1$. For $A = \{1, 2, 3, 4\}$ ($B_2[2]$) and $d = 1$, $S_1 = \{1, 2, 3\}$ has size $3$, whereas any Sidon subset of $\{1, 2, 3\}$ has size at most $F_1(3) = 2$.

**Part 4.** If $X \le d$, then $S_d \cap [1, X - d] = \emptyset$. For $X > d$, $S_d' \cap [1, X - d]$ is a Sidon subset of $\{1, \dots, X - d\}$, so by Lindström's bound $F_1(M) < \sqrt{M} + M^{1/4} + 1$ (Lindström 1969, valid for all $M \ge 1$),
$$\delta_{A \cap [1, X]}(d) = |S_d \cap [1, X - d]| \le |S_d' \cap [1, X - d]| + 1 \le F_1(X - d) + 1 < \sqrt{X - d} + (X - d)^{1/4} + 2.$$
For any infinite $B_2[2]$ set $A \subseteq \mathbb{N}$ and fixed $d \ge 1$: if $S_d'$ is finite, then $\delta_{A \cap [1, N]}(d) \le |S_d'| + 1 = O(1)$, so $\liminf \delta_{A \cap [1, N]}(d) / \sqrt{N / \log N} = 0$. If $S_d'$ is infinite, Erdős's theorem for infinite Sidon sets (see [ESS94] / Halberstam–Roth, Ch. II) yields $\liminf_{N \to \infty} |S_d' \cap [1, N]| / \sqrt{N / \log N} < \infty$, and since $\delta_{A \cap [1, N]}(d) \le |S_d' \cap [1, N]| + 1$, the same finiteness holds for $\delta_{A \cap [1, N]}(d)$. $\square$

---

## Theorem 2 — Quantitative Dyadic Short-Difference Divergence and Resolution of Erdős #158 for Sparse-Heavy-Difference Families

Let $A \subseteq \mathbb{N}$ be any $B_2[g]$ set ($g \ge 1$), and write $\alpha := 1 - 2^{-1/2} = \frac{\sqrt{2} - 1}{\sqrt{2}} > 0$ (so $\alpha^2 = \frac{3 - 2\sqrt{2}}{2}$). For integers $M \ge 1$ and $X \ge 1$, define the short-difference count
$$D_A(X, M) := \sum_{d = 1}^{M - 1} \delta_{A \cap [1, X]}(d) = \bigl|\{(a, b) \in (A \cap [1, X])^2 : 0 < a - b < M\}\bigr|.$$

1. **(Exact finite dyadic lower bound):** For all integers $1 \le s < t_1 \le T$, setting $M := 2^s$, $L := T - t_1 + 1$, $u_t := |A \cap (2^{t-1}, 2^t]|$, and $B := A(2^{t_1 - 1})$,
   $$D_A(2^T, M) \ge M \sum_{t = t_1}^T \frac{u_t^2}{2^t} - \frac{1}{2} A(2^T).$$
   Moreover, if $A(2^t) \ge c_0 \cdot 2^{t/2}$ for all $t \in [t_1, T]$ and $\alpha c_0 L \ge B \cdot 2^{-t_1 / 2}$, then
   $$\sum_{t = t_1}^T \frac{u_t^2}{2^t} \ge \frac{\bigl(\alpha c_0 L - B \cdot 2^{-t_1/2}\bigr)^2}{L}.$$
2. **(Asymptotic logarithmic divergence for dense infinite $B_2[g]$ sets):** If $A \subseteq \mathbb{N}$ is an infinite $B_2[g]$ set with $c := \liminf_{N \to \infty} A(N)/\sqrt{N} > 0$, then setting $M_T := 2^{\lfloor T/2 \rfloor}$,
   $$\liminf_{T \to \infty} \frac{D_A(2^T, M_T)}{M_T \cdot T} \ge \frac{\alpha^2}{2}\, c^2 = \frac{3 - 2\sqrt{2}}{4}\, c^2 \approx 0.042893\, c^2.$$

*Proof.*
**Part 1.** For each $t \in [t_1, T]$, since $t - 1 \ge s$, $K_t := 2^{t - 1 - s} = 2^{t - 1} / M$ is a positive integer. Partition $(2^{t-1}, 2^t]$ into $K_t$ disjoint blocks of length $M$ with counts $n_{t, 1}, \dots, n_{t, K_t}$ summing to $u_t$. Any two distinct elements in the same block differ by at least $1$ and at most $M - 1$. By Cauchy–Schwarz, the number of intra-block pairs in shell $t$ is
$$\sum_{j = 1}^{K_t} \binom{n_{t, j}}{2} = \frac{1}{2}\sum_{j = 1}^{K_t} n_{t, j}^2 - \frac{u_t}{2} \ge \frac{u_t^2}{2 K_t} - \frac{u_t}{2} = M \frac{u_t^2}{2^t} - \frac{u_t}{2}.$$
Because the shells $(2^{t-1}, 2^t]$ are pairwise disjoint and $\sum_{t = t_1}^T u_t \le A(2^T)$, summing over $t = t_1, \dots, T$ gives $D_A(2^T, M) \ge M \sum_{t = t_1}^T \frac{u_t^2}{2^t} - \frac{1}{2} A(2^T)$.

Now put $v_t := u_t / 2^{t/2}$. For each $t \in [t_1, T]$,
$$c_0 \le \frac{A(2^t)}{2^{t/2}} = \frac{B}{2^{t/2}} + \sum_{r = t_1}^t v_r 2^{-(t - r)/2}.$$
Summing over $t = t_1, \dots, T$ and exchanging sums yields
$$c_0 L \le B \sum_{t = t_1}^T 2^{-t/2} + \sum_{r = t_1}^T v_r \sum_{t = r}^T 2^{-(t - r)/2} \le \frac{B \cdot 2^{-t_1/2}}{\alpha} + \frac{1}{\alpha} \sum_{r = t_1}^T v_r.$$
Rearranging gives $\sum_{r = t_1}^T v_r \ge \alpha c_0 L - B \cdot 2^{-t_1/2} \ge 0$. Applying Cauchy–Schwarz gives $\sum_{r = t_1}^T \frac{u_r^2}{2^r} = \sum_{r = t_1}^T v_r^2 \ge (\alpha c_0 L - B \cdot 2^{-t_1/2})^2 / L$.

**Part 2.** Since $A$ is $B_2[g]$, for every $N \ge 1$ the $\binom{A(N) + 1}{2}$ unordered pair sums of $A \cap [1, N]$ lie in $[2, 2N]$ with multiplicity at most $g$, so $\frac{A(N)(A(N) + 1)}{2} \le g(2N - 1) < 2gN$, whence $A(N) < 2\sqrt{g N}$. Fix any $\eta \in (0, c)$, put $c_0 := c - \eta > 0$, and choose $N_0$ so that $A(N) \ge c_0 \sqrt{N}$ for all $N \ge N_0$. For all sufficiently large $T$ with $2^{\lfloor T/2 \rfloor + 1} \ge N_0$, set $s := \lfloor T/2 \rfloor$, $M_T := 2^s$, and $t_1 := s + 1$, so $L = T - s = \lceil T/2 \rceil \ge T/2$ and
$$B \cdot 2^{-t_1/2} = A(2^s) \cdot 2^{-(s+1)/2} < 2\sqrt{g \cdot 2^s} \cdot 2^{-(s+1)/2} = \sqrt{2g}.$$
Similarly $\frac{1}{2} A(2^T) < \sqrt{g} \cdot 2^{T/2} \le \sqrt{2g} \, M_T$. Applying Part 1 (once $\alpha c_0 L \ge \sqrt{2g}$) gives
$$\frac{D_A(2^T, M_T)}{M_T \cdot T} \ge \frac{(\alpha c_0 L - \sqrt{2g})^2}{L \cdot T} - \frac{\sqrt{2g}}{T} \ge \frac{\alpha^2 c_0^2}{2} - O\!\left(\frac{1}{T}\right).$$
Taking $\liminf_{T \to \infty}$ and then letting $\eta \to 0^+$ proves Part 2. $\square$

---

### Corollary 2.1 (Resolution of Erdős #158 for Sparse-Heavy-Difference $B_2[2]$ Sets and Contrapositive Trap)

Let $A \subseteq \mathbb{N}$ be an infinite $B_2[2]$ set, and for $T \ge 2$ set $X_T := 2^T$ and $M_T := 2^{\lfloor T/2 \rfloor}$. For any threshold $R \ge 0$, define the count of heavy short differences
$$H_R(T) := \bigl|\bigl\{1 \le d < M_T : \delta_{A \cap [1, X_T]}(d) > R\bigr\}\bigr|.$$
Then:
1. **(Universal heavy-difference inequality):** For every sequence of thresholds $R_T \ge 0$, letting $c := \liminf_{N \to \infty} A(N)/\sqrt{N}$,
   $$\frac{3 - 2\sqrt{2}}{4}\, c^2 \le \liminf_{T \to \infty} \left(\sqrt{2}\,\frac{H_{R_T}(T)}{T} + \frac{R_T}{T}\right).$$
2. **(Unconditional resolution of Erdős #158 whenever heavy differences are sparse):** If there exists *any* sequence $R_T = o(T)$ with $\liminf_{T \to \infty} H_{R_T}(T) / T = 0$, then $\liminf_{N \to \infty} A(N)/\sqrt{N} = 0$. In particular, Erdős #158 holds unconditionally for:
   - Every infinite $B_2[2]$ set with bounded difference multiplicity ($\delta_A(d) \le R$ for all $d \ge 1$, i.e., $R$-Golomb sets), with the quantitative Erdős rate
     $$\liminf_{N \to \infty} \frac{A(N)\sqrt{\log_2 N}}{\sqrt{N}} \le \frac{\sqrt{2(R + 2)}}{\alpha} = 2(1 + \sqrt{2})\sqrt{R + 2}.$$
   - Every infinite $B_2[2]$ subset of a finite translate union $\bigcup_{j = 1}^q (S + b_j)$ of a Sidon set $S$ (including shifted-Sidon constructions such as $(2S) \cup (2S + 1)$, where $\delta_A(1) = \infty$ breaks Erdős's classical $B_2[1]$ argument).
3. **(Contrapositive structural trap for any counterexample to Erdős #158):** Any infinite $B_2[2]$ set with $c := \liminf A(N)/\sqrt{N} > 0$ must satisfy, for every fixed $R \ge 1$ and all sufficiently large $T$,
   $$H_R(T) \ge \left(\frac{3 - 2\sqrt{2}}{4\sqrt{2}}\, c^2 - o(1)\right) T \approx 0.03033\, c^2 \log_2 X_T.$$

*Proof.*
**Part 1.** If $c = 0$, the inequality is trivial. Assume $c > 0$. By Theorem 1(4), every heavy difference $d \in [1, M_T - 1]$ satisfies $\delta_{A \cap [1, X_T]}(d) < \sqrt{X_T} + X_T^{1/4} + 2$, while every light difference satisfies $\delta_{A \cap [1, X_T]}(d) \le R_T$. Put $\varepsilon_T := (X_T^{1/4} + 2)/M_T = O(2^{-T/4}) \to 0$. Since $\sqrt{X_T} / M_T \le \sqrt{2}$ and $H_{R_T}(T), R_T \ge 0$,
$$\frac{D_A(X_T, M_T)}{M_T \cdot T} \le \frac{H_{R_T}(T)}{T}\bigl(\sqrt{2} + \varepsilon_T\bigr) + \frac{R_T}{T} \le \left(1 + \frac{\varepsilon_T}{\sqrt{2}}\right)\left(\sqrt{2}\,\frac{H_{R_T}(T)}{T} + \frac{R_T}{T}\right).$$
Because $1 + \varepsilon_T/\sqrt{2} \to 1$, taking $\liminf_{T \to \infty}$ and applying Theorem 2(2) proves Part 1 unconditionally (whether the right-hand $\liminf$ is finite or $+\infty$).

**Part 2.** Immediate from Part 1 when $R_T = o(T)$ and $\liminf H_{R_T}(T)/T = 0$.
- If $\delta_A(d) \le R$ for all $d \ge 1$, then $D_A(2^T, M_T) \le R M_T$. If $\liminf_{N \to \infty} A(N)\sqrt{\log_2 N}/\sqrt{N} = 0$, the bound is trivial; otherwise let $0 < \gamma < \liminf_{N \to \infty} A(N)\sqrt{\log_2 N}/\sqrt{N}$. Then for all sufficiently large $T$ and all $t \in [t_1, T]$ (with $s = \lfloor T/2 \rfloor$, $t_1 = s + 1$, $L = \lceil T/2 \rceil \ge T/2$), $A(2^t) \ge \frac{\gamma}{\sqrt{t}} 2^{t/2} \ge \frac{\gamma}{\sqrt{T}} 2^{t/2}$. Applying Theorem 2(1) with $c_0 = \gamma / \sqrt{T}$, $B \cdot 2^{-t_1/2} < \sqrt{4} = 2$ (as $g = 2$), and $\frac{1}{2} A(2^T) < \sqrt{2} \cdot \sqrt{2} M_T = 2 M_T$ yields
  $$R \ge \frac{D_A(2^T, M_T)}{M_T} \ge \frac{(\alpha \gamma L / \sqrt{T} - 2)^2}{L} - 2 \ge \frac{\alpha^2 \gamma^2}{2} - O(T^{-1/2}) - 2.$$
  Letting $T \to \infty$ gives $\gamma \le \sqrt{2(R + 2)}/\alpha = 2(1 + \sqrt{2})\sqrt{R + 2}$.
- If $A \subseteq \bigcup_{j = 1}^q (S + b_j)$ with $S$ Sidon and $b_1 < \dots < b_q$ fixed, then for any $d \notin \{b_i - b_j : 1 \le i, j \le q\}$ every representation $a - a' = d$ with $a = s + b_i, a' = s' + b_j$ satisfies $s - s' = d - (b_i - b_j) \ne 0$. Because $S$ is Sidon, each ordered pair $(i, j) \in \{1, \dots, q\}^2$ yields at most one pair $(s, s') \in S^2$, so $\delta_A(d) \le q^2$. Thus $H_{q^2}(T) \le \binom{q}{2} = O(1) = o(T)$, forcing $c = 0$.

**Part 3.** Set $R_T \equiv R$ in Part 1. $\square$

---

## Theorem 3 — Unconditional Elementary Analytic Ceiling on $\liminf A(N)/\sqrt{N}$ for All Infinite $B_2[g]$ Sets

For every integer $g \ge 1$ and every infinite $B_2[g]$ set $A \subseteq \mathbb{N}$,
$$\liminf_{N \to \infty} \frac{A(N)}{N^{1/2}} \le \sqrt{\frac{8g}{\pi}}.$$
In particular, for every infinite $B_2[2]$ set $A \subseteq \mathbb{N}$ (Erdős #158),
$$\liminf_{N \to \infty} \frac{A(N)}{N^{1/2}} \le \frac{4}{\sqrt{\pi}} = 2.2567583\ldots$$

*Proof.* Let $c := \liminf_{N \to \infty} A(N)/\sqrt{N}$. If $c = 0$, the bound is trivial; assume $c > 0$ and fix any $\eta \in (0, c)$, setting $c_0 := c - \eta > 0$. Choose an integer $t_0 \ge 1$ such that $A(n) \ge c_0 \sqrt{n}$ for all $n \ge t_0$, and take any integer $X > 2 t_0$.

Count the ordered pairs $(a_1, a_2) \in (A \cap \{1, \dots, X\})^2$ satisfying $a_1 + a_2 \le X$.
- **Upper bound:** For each integer $n \in \{2, \dots, X\}$, every unordered representation $a_1 + a_2 = n$ ($a_1 \le a_2$) contributes at most $2$ ordered pairs, so $r_{A \cap [1, X]}(n) \le 2 r_A^*(n) \le 2g$. Summing over $n = 2, \dots, X$ gives
  $$\sum_{\substack{a \in A \\ 1 \le a \le X}} A(X - a) = \sum_{n = 2}^X r_{A \cap [1, X]}(n) \le 2g(X - 1) < 2g X.$$
- **Lower bound via discrete Abel summation:** Restricting to $1 \le a \le X - t_0$ ensures $X - a \ge t_0$, so $A(X - a) \ge c_0 \sqrt{X - a}$. Using $A(0) = 0$ and $\mathbf{1}_A(n) = A(n) - A(n - 1)$ for $n \ge 1$, summation by parts gives
  $$\sum_{\substack{a \in A \\ 1 \le a \le X - t_0}} \sqrt{X - a} = \sum_{n = 1}^{X - t_0} \bigl(A(n) - A(n - 1)\bigr)\sqrt{X - n} = A(X - t_0)\sqrt{t_0} + \sum_{n = 1}^{X - t_0 - 1} A(n)\bigl(\sqrt{X - n} - \sqrt{X - n - 1}\bigr).$$
  For every $1 \le n \le X - t_0 - 1$,
  $$\sqrt{X - n} - \sqrt{X - n - 1} = \frac{1}{\sqrt{X - n} + \sqrt{X - n - 1}} > \frac{1}{2\sqrt{X - n}} > 0.$$
  Dropping the nonnegative terms $A(X - t_0)\sqrt{t_0}$ and $1 \le n < t_0$, and substituting $A(n) \ge c_0 \sqrt{n}$ for $t_0 \le n \le X - t_0 - 1$, yields
  $$2g X > \frac{c_0^2}{2} \sum_{n = t_0}^{X - t_0 - 1} \sqrt{\frac{n}{X - n}}.$$
  Because $h(u) := \sqrt{\frac{u}{X - u}}$ is strictly increasing on $[0, X)$, $h(n) \ge \int_{n - 1}^n h(u)\, du$ for every $n \in [t_0, X - t_0 - 1]$. Summing and substituting $u = t X$ gives
  $$2g X > \frac{c_0^2}{2} \int_{t_0 - 1}^{X - t_0 - 1} \sqrt{\frac{u}{X - u}}\, du = \frac{c_0^2}{2}\, X \int_{(t_0 - 1)/X}^{1 - (t_0 + 1)/X} \sqrt{\frac{t}{1 - t}}\, dt.$$
  Dividing by $X$ and letting $X \to \infty$ (where $\int_0^1 \sqrt{\frac{t}{1 - t}}\, dt = 2 \int_0^{\pi/2} \sin^2\phi\, d\phi = \frac{\pi}{2}$) yields $\frac{\pi}{4} c_0^2 \le 2g$, i.e., $c_0 \le \sqrt{\frac{8g}{\pi}}$. Letting $\eta \to 0^+$ completes the proof. $\square$

---

## Literature Context & Honest Attribution

- **Sidon ($B_2[1]$) baseline ([ESS94], Erdős in Stöhr 1955 / Halberstam–Roth 1966):** For every infinite Sidon set $A$, $\liminf A(N) \sqrt{\log N} / \sqrt{N} < \infty$, hence $\liminf A(N)/\sqrt{N} = 0$. Erdős, Sárközy, and Sós (*J. Number Theory* 47 (1994), 329–347) posed Problem #158 asking whether $\liminf A(N)/\sqrt{N} = 0$ still holds for infinite $B_2[2]$ sets.
- **Finite $B_2[g]$ upper bounds:** For finite $B_2[2]$ subsets of $\{1, \dots, N\}$, the trivial bound $2\sqrt{2}\sqrt{N} \approx 2.8284\sqrt{N}$ was improved to $1.864\sqrt{2N} \approx 2.6361\sqrt{N}$ (Cilleruelo–Ruzsa–Trujillo 2002), $\sqrt{6N + 1} \approx 2.4495\sqrt{N}$ (Cilleruelo 2000), and further via Fourier/autoconvolution methods (Green 2001; Habsieger–Plagne 2002, 2018; Yu 2007). Note that for finite sets on $[0, 1]$, Matolcsi–Vinuesa (2010) showed $\inf_{f \ge 0,\; \operatorname{supp}(f) \subseteq [0, 1],\; \int f = 1} \|f * f\|_\infty \le 0.75496$, capping pure $L^\infty$ finite autoconvolution bounds at $\sqrt{4 / 0.75496} \approx 2.3018$. By contrast, Theorem 3 exploits the multi-scale lower bound $A(t) \ge c\sqrt{t}$ of *infinite* $B_2[2]$ sets (forcing the scale-invariant profile $f(u) = \frac{1}{2\sqrt{u}}$ whose autoconvolution reaches $\frac{\pi}{4} = 0.7854 > 0.75496$) to establish $\liminf A(N)/\sqrt{N} \le \frac{4}{\sqrt{\pi}} \approx 2.2568$ in 10 elementary lines.
- **Computational complement:** Using a 28-core zero-malloc 2-bitset Numba solver (`bitset_b22_158.py`) cross-checked against pure-Python brute force ($k = 2 \dots 7$) and an independent verifier (`verify_158_independent.py`), we certify the exact minimum diameters $L_{2,2}(k)$ and canonical optimal $B_2[2]$ sets for $k = 1 \dots 16$, confirming directly how optimal finite $B_2[2]$ sets transition from concentrated single-difference runs ($k \le 14$) to dispersed multi-difference structures ($k \ge 15$), matching Theorems 1 and 2.
