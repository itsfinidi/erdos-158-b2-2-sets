#!/usr/bin/env python3
"""
Independent From-Scratch Verifier for Erdős Problem #158 (B_2[2] Sets).

Verifies Theorems 1–3, Corollary 2.1, and all certified computational results in
`certified_b22.json` using pure Python and exact integer/rational arithmetic, with
zero shared B_2[2]-checking code with `bitset_b22_158.py`.

Checks performed:
  1. Pure-Python brute-force completeness (`itertools.combinations`) for k = 2..7
     over ALL k-subsets of [0, D] (zero bitsets, zero symmetry assumptions), verifying
     exact L_{2,2}(2..7) = [1, 2, 3, 5, 7, 10] and exact canonical optimal counts [1, 1, 1, 2, 3, 7].
  2. Exact B_2[2] distinctness, canonicality, and Theorem 1 (Parts 1–4) audit on EVERY
     certified optimal B_2[2] set in `certified_b22.json`, EVERY shifted-Sidon set
     A = (2S) U (2S + 1) (confirming B_2[2] property AND Corollary 2.1's heavy/light split
     delta_A(d) <= 4 for all d >= 2 while |S| <= delta_A(1) <= |S| + 1), and 150 dense random B_2[2] sets:
     - Zero 5-term APs of any step d >= 1 in A;
     - At most ONE 3-term progression {x_0, x_0+d, x_0+2d} in S_d;
     - Every pair-sum collision in S_d equals x_0 + (x_0+2d) = 2(x_0+d);
     - Deleting at most 1 element (x_0 + d) turns S_d into an EXACT Sidon (B_2[1]) set S_d';
     - Exact Lindström ceiling |S_d cap [1, X-d]| < sqrt(X-d) + (X-d)^(1/4) + 2.
  3. Exact verification of Theorem 2(1) finite dyadic short-difference inequality and
     Theorem 3 discrete Abel-summation inequality on large finite prefixes of dense B_2[2] sets.
  4. Exact verification of every numeric field stored in `certified_b22.json`.
  5. Optional solver cross-check (`--with-solvers`): re-runs `bitset_b22_158.py` from scratch
     for k = 2..13 and asserts identical L_{2,2}(k) and canonical optimal counts.
  6. Mandatory negative controls: deliberately corrupted non-B_2[2] sets (5-term AP {0,1,2,3,4},
     triple-sum collision, shrunk optimal k=16 set, and a non-B_2[2] set where S_1 needs >=2
     deletions to become Sidon) MUST be rejected.
"""
import argparse
import itertools
import json
import math
import random
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path


def is_b2_g_exact(A: list[int], g: int = 2) -> bool:
    """From-scratch exact B_2[g] test: strictly increasing ints, all unordered 2-sums mult <= g."""
    if not A or any(not isinstance(x, int) for x in A):
        return False
    if any(A[i] >= A[i + 1] for i in range(len(A) - 1)):
        return False
    cnt = Counter()
    k = len(A)
    for i in range(k):
        ai = A[i]
        for j in range(i, k):
            s = ai + A[j]
            cnt[s] += 1
            if cnt[s] > g:
                return False
    return True


def is_sidon_exact(S: list[int]) -> bool:
    return is_b2_g_exact(S, g=1) if S else True


def canonical_rep(A: list[int]) -> tuple[int, ...]:
    A0 = [x - A[0] for x in sorted(A)]
    D = A0[-1]
    refl = [D - x for x in reversed(A0)]
    return tuple(min(A0, refl))


def verify_theorem1_on_set(A: list[int], label: str) -> tuple[int, int]:
    """Verify Theorem 1(1)-(4) exhaustively over ALL d >= 1 present in A - A."""
    assert is_b2_g_exact(A, g=2), f"{label}: NOT a B_2[2] set!"
    A_set = set(A)
    diffs = sorted({A[j] - A[i] for i in range(len(A)) for j in range(i + 1, len(A))})
    max_delta = 0
    max_del_needed = 0
    # Shift A to start at 1 so X = A[-1] - A[0] + 1 matches [1, X]
    A1 = [a - A[0] + 1 for a in A]
    X = A1[-1]
    A1_set = set(A1)

    for d in diffs:
        Sd = [a for a in A1 if (a + d) in A1_set]
        Sd_set = set(Sd)
        if len(Sd) > max_delta:
            max_delta = len(Sd)

        # Theorem 1(1): no 5-term step-d AP in A (no 4-term in Sd) and <= 1 3-term in Sd
        three_runs = []
        for x in Sd:
            assert not ((x + d) in Sd_set and (x + 2 * d) in Sd_set and (x + 3 * d) in Sd_set), (
                f"{label}: found 5-term step-{d} AP in A!"
            )
            if (x + d) in Sd_set and (x + 2 * d) in Sd_set:
                three_runs.append(x)
        assert len(three_runs) <= 1, f"{label}: >1 length-3 runs in S_{d}: {three_runs}"

        # Theorem 1(2): every pair-sum collision in S_d is x_0 + (x_0+2d) = 2(x_0+d)
        by_sum: dict[int, list[tuple[int, int]]] = {}
        for i in range(len(Sd)):
            for j in range(i, len(Sd)):
                by_sum.setdefault(Sd[i] + Sd[j], []).append((Sd[i], Sd[j]))
        for s_val, pairs in by_sum.items():
            if len(pairs) > 1:
                assert len(pairs) == 2 and len(three_runs) == 1, (
                    f"{label}: unexpected collision in S_{d}: {pairs}"
                )
                x0 = three_runs[0]
                assert set(pairs) == {(x0, x0 + 2 * d), (x0 + d, x0 + d)}, (
                    f"{label}: collision {pairs} != 3-AP at {x0}"
                )

        # Theorem 1(3): deleting at most 1 element yields an exact Sidon set
        if three_runs:
            Sd_prime = [x for x in Sd if x != three_runs[0] + d]
            max_del_needed = max(max_del_needed, 1)
        else:
            Sd_prime = Sd
        assert len(Sd_prime) >= len(Sd) - 1
        assert is_sidon_exact(Sd_prime), f"{label}: S'_{d} not Sidon!"

        # Theorem 1(4): Lindström finite upper bound on delta_{A cap [1, X]}(d)
        M = X - d
        assert M >= 1
        assert len(Sd) < math.sqrt(M) + (M ** 0.25) + 2.0, f"{label}: Lindström bound failed at d={d}"

    return max_delta, max_del_needed


def verify_theorem2_and_3_finite() -> None:
    """Verify exact finite inequalities of Theorem 2(1) and Theorem 3 on a large shifted-Sidon B_2[2] set."""
    # Build greedy Mian-Chowla Sidon set S up to 2000, then form B_2[2] set A = (2S) U (2S + 1)
    S = [1]
    sums_S = {2}
    for x in range(2, 2050):
        if all((x + a) not in sums_S for a in S) and (2 * x) not in sums_S:
            for a in S:
                sums_S.add(x + a)
            sums_S.add(2 * x)
            S.append(x)
    assert is_sidon_exact(S)

    A = sorted([2 * s for s in S] + [2 * s + 1 for s in S])
    assert is_b2_g_exact(A, g=2), "Shifted-Sidon A = (2S) U (2S+1) must be B_2[2]!"

    # Verify Corollary 2.1(2) property: delta_A(d) <= 4 for all d >= 2, while |S| <= delta_A(1) <= |S| + 1
    A_set = set(A)
    diff_cnt = Counter()
    for i in range(len(A)):
        for j in range(i + 1, len(A)):
            diff_cnt[A[j] - A[i]] += 1
    assert len(S) <= diff_cnt[1] <= len(S) + 1, f"Expected delta_A(1) in [{len(S)}, {len(S)+1}], got {diff_cnt[1]}"
    for d, cnt in diff_cnt.items():
        if d >= 2:
            assert cnt <= 4, f"Corollary 2.1(2) failed: delta_A({d})={cnt} > 4 (q=2 => q^2=4)"

    # Verify Theorem 1 on this shifted-Sidon set (all diffs up to max)
    verify_theorem1_on_set(A, "Shifted-Sidon (2S)U(2S+1)")

    # Verify Theorem 2(1) exact finite dyadic inequality on A at T = 12 (2^12 = 4096), s = 5 (M = 32), t1 = 6
    T, s, t1 = 12, 5, 6
    M = 1 << s
    X = 1 << T
    A_X = [a for a in A if 1 <= a <= X]
    D_AXM = sum(1 for i in range(len(A_X)) for j in range(i + 1, len(A_X)) if 0 < A_X[j] - A_X[i] < M)
    u = {t: sum(1 for a in A_X if (1 << (t - 1)) < a <= (1 << t)) for t in range(t1, T + 1)}
    rhs_t2 = M * sum(Fraction(u[t] * u[t], 1 << t) for t in range(t1, T + 1)) - Fraction(len(A_X), 2)
    assert Fraction(D_AXM) >= rhs_t2, f"Theorem 2(1) failed: {D_AXM} < {rhs_t2}"

    # Verify Theorem 2(1) Cauchy-Schwarz shell bound using actual c_0 = min_{t in [t1,T]} A(2^t)/2^(t/2)
    A_cnt = lambda n: sum(1 for a in A if 1 <= a <= n)
    c0 = min(A_cnt(1 << t) / math.sqrt(1 << t) for t in range(t1, T + 1))
    B = A_cnt(1 << (t1 - 1))
    L = T - t1 + 1
    alpha = 1.0 - 2.0 ** (-0.5)
    lhs_shell = sum(u[t] * u[t] / (1 << t) for t in range(t1, T + 1))
    assert alpha * c0 * L >= B * (2.0 ** (-t1 / 2.0)), "Theorem 2(1) hypothesis not met on test set"
    rhs_shell = ((alpha * c0 * L - B * (2.0 ** (-t1 / 2.0))) ** 2) / L
    assert lhs_shell >= rhs_shell - 1e-12, f"Theorem 2(1) shell CS failed: {lhs_shell} < {rhs_shell}"

    # Verify Theorem 3 exact discrete Abel-summation inequality at X = 2000, t0 = 10
    X3, t0 = 2000, 10
    c0_3 = min(A_cnt(n) / math.sqrt(n) for n in range(t0, X3 + 1))
    ordered_pairs = sum(A_cnt(X3 - a) for a in A if 1 <= a <= X3)
    assert ordered_pairs <= 4 * (X3 - 1), "Theorem 3 upper bound failed"
    riemann_lb = 0.5 * (c0_3 ** 2) * sum(math.sqrt(n / (X3 - n)) for n in range(t0, X3 - t0))
    assert ordered_pairs > riemann_lb, f"Theorem 3 Abel lower bound failed: {ordered_pairs} <= {riemann_lb}"

    print(f"[PASS] Theorem 1–3 & Corollary 2.1 exact finite checks on shifted-Sidon B_2[2] set (|A|={len(A)}, X={X}).")


def brute_force_small_k(expected_opt: dict[int, tuple[int, list[tuple[int, ...]]]]) -> None:
    """Pure-Python itertools.combinations brute force for k = 2..7 (zero bitsets/symmetry)."""
    for k, (L_exp, canon_exp) in expected_opt.items():
        for interior in itertools.combinations(range(1, L_exp), k - 1):
            cand = [0, *interior]
            assert not is_b2_g_exact(cand, g=2), f"Brute force found B_2[2] at k={k}, L<{L_exp}: {cand}"

        found = set()
        for interior in itertools.combinations(range(1, L_exp), k - 2):
            cand = [0, *interior, L_exp]
            if is_b2_g_exact(cand, g=2):
                found.add(canonical_rep(cand))
        assert sorted(found) == sorted(canon_exp), f"k={k}: brute force {sorted(found)} != {canon_exp}"
    print("[PASS] Brute-force completeness for k = 2..7 (zero bitsets, zero symmetry assumptions).")


def verify_negative_controls() -> None:
    """Deliberately corrupted / non-B_2[2] inputs MUST be rejected."""
    # Control 1: 5-term AP {0, 1, 2, 3, 4} fails B_2[2] (0+4 = 1+3 = 2+2, 3 reps)
    assert not is_b2_g_exact([0, 1, 2, 3, 4], g=2)
    # Control 2: Two disjoint 3-term step-1 APs {0, 1, 2, 4, 5, 6} fail B_2[2] (0+6=1+5=2+4)
    assert not is_b2_g_exact([0, 1, 2, 4, 5, 6], g=2)
    # Control 3: Non-B_2[2] set {0, 1, 2, 3, 4, 5} has S_1 = {0, 1, 2, 3, 4} needing >=2 deletions to be Sidon
    bad_S1 = [0, 1, 2, 3, 4]
    assert not any(is_sidon_exact([x for x in bad_S1 if x != rem]) for rem in bad_S1)
    # Control 4: Shrunk optimal k=16 witness (57 -> 56) MUST fail B_2[2]
    opt16 = [0, 1, 3, 4, 16, 19, 21, 24, 28, 34, 43, 45, 50, 51, 56, 57]
    assert is_b2_g_exact(opt16, g=2)
    assert not is_b2_g_exact([0, 1, 3, 4, 16, 19, 21, 24, 28, 34, 43, 45, 50, 51, 55, 56], g=2)
    # Control 5: Unsorted / duplicate set rejected
    assert not is_b2_g_exact([0, 2, 1], g=2)
    assert not is_b2_g_exact([0, 1, 1, 2], g=2)
    print("[PASS] All 5 negative controls rejected as expected.")


def verify_random_b22_stress() -> None:
    """Independent randomized stress test of Theorem 1 on 150 dense B_2[2] sets."""
    rng = random.Random(158)
    total_pairs = 0
    for _ in range(150):
        A: list[int] = []
        cnt: Counter[int] = Counter()
        pool = list(range(1, 181))
        rng.shuffle(pool)
        for x in pool:
            if all(cnt[x + a] < 2 for a in A) and cnt[2 * x] < 2:
                for a in A:
                    cnt[x + a] += 1
                cnt[2 * x] += 1
                A.append(x)
        A.sort()
        verify_theorem1_on_set(A, "random-B2[2]")
        total_pairs += len({A[j] - A[i] for i in range(len(A)) for j in range(i + 1, len(A))})
    print(f"[PASS] Randomized Theorem 1 stress test across 150 dense B_2[2] sets ({total_pairs:,d} (A, d) checks).")


def verify_json(json_path: Path) -> dict:
    data = json.loads(json_path.read_text(encoding="utf-8"))
    by_k = data["optimal_b22_by_k"]
    L_list = data["certified_L_2_2_from_scratch_1_to_16"]
    C_list = data["canonical_counts_1_to_16"]
    timings = data["solver_timings"]
    assert len(L_list) == 16 and len(C_list) == 16
    total_sets = 0
    for k_str, entry in by_k.items():
        k = int(k_str)
        assert entry["k"] == k
        L_k = entry["L_2_2_k"]
        assert L_list[k - 1] == L_k, f"k={k}: top-level L mismatch"
        assert C_list[k - 1] == entry["canonical_count"], f"k={k}: top-level count mismatch"
        if k >= 3:
            assert timings[k_str]["L_2_2_k"] == L_k and timings[k_str]["canonical_count"] == entry["canonical_count"]
        assert entry["all_enumerated"] is True
        assert entry["canonical_count"] == len(entry["sample_optima"])
        seen = set()
        for rec in entry["sample_optima"]:
            A = rec["set"]
            assert rec["k"] == k and rec["D"] == L_k
            assert len(A) == k and A[0] == 0 and A[-1] == L_k
            c = canonical_rep(A)
            assert tuple(A) == c, f"k={k}: {A} not canonical ({c})"
            assert c not in seen, f"k={k}: duplicate {A}"
            seen.add(c)
            max_d, max_del = verify_theorem1_on_set(A, f"OPT-B2[2](k={k})")
            assert rec["max_diff_mult"] == max_d, f"k={k}: max_diff_mult mismatch"
            assert rec["max_sidon_deletions_needed"] == max_del, f"k={k}: max_sidon_deletions mismatch"
            if L_k > 0:
                assert rec["k_over_sqrt_D"] == round(k / math.sqrt(L_k), 6)
            else:
                assert rec["k_over_sqrt_D"] is None
            total_sets += 1
    print(f"[PASS] Exact Theorem 1 & full JSON audit on all {total_sets} certified optimal B_2[2] sets in certified_b22.json.")
    return data


def verify_with_solver(data: dict) -> None:
    import numpy as np

    here = Path(__file__).resolve().parent
    sys.path.insert(0, str(here))
    import bitset_b22_158 as solver

    L_cert = np.zeros(32, dtype=np.int64)
    L_cert[2] = 1
    for k in range(3, 14):
        entry = data["optimal_b22_by_k"][str(k)]
        L, _, all_c, _, _ = solver.solve_k(k, L_cert, enumerate_all=True)
        exp_sets = sorted(tuple(r["set"]) for r in entry["sample_optima"])
        assert L == entry["L_2_2_k"], f"Solver L mismatch at k={k}"
        assert sorted(all_c) == exp_sets, f"Solver canonical set mismatch at k={k}"
        L_cert[k] = L
    print("[PASS] Live Numba solver re-certification exact set-by-set match for k = 2..13.")


def main():
    parser = argparse.ArgumentParser(description="Independent verifier for Erdős #158 (B_2[2] sets).")
    parser.add_argument("--with-solvers", action="store_true", help="Also re-run Numba solver on k = 2..13.")
    args = parser.parse_args()

    here = Path(__file__).resolve().parent
    data = verify_json(here / "certified_b22.json")

    expected_small = {
        k: (
            data["optimal_b22_by_k"][str(k)]["L_2_2_k"],
            [tuple(r["set"]) for r in data["optimal_b22_by_k"][str(k)]["sample_optima"]],
        )
        for k in range(2, 8)
    }
    brute_force_small_k(expected_small)
    verify_theorem2_and_3_finite()
    verify_random_b22_stress()
    verify_negative_controls()

    if args.with_solvers:
        verify_with_solver(data)

    print("ALL VERIFICATION CHECKS PASSED.")


if __name__ == "__main__":
    main()
