#!/usr/bin/env python3
"""
Ultra-fast Zero-Malloc 2-Bitset 28-core Numba Exact B_2[2] Solver (Erdős #158).

A set A = {0 = a_0 < a_1 < ... < a_{k-1} <= L} is B_2[2] iff every integer s in [0, 2L]
has at most 2 unordered representations a_i + a_j = s (i <= j).

Exact incremental bitset state (zero false negatives, zero false positives):
- `seen1` (W2 words): bit s is 1 iff cnt[s] >= 1.
- `seen2` (W2 words): bit s is 1 iff cnt[s] == 2 (saturated sum!).
- `forb`  (W  words): bit y (for y > A[r-1]) is 1 iff adding y to A[:r] causes some sum
  to reach count >= 3. Since adding a single y increases cnt[s] by at most 1 for each s
  (y + a_i = y + a_j => a_i = a_j, and 2y != y + a_i since y > a_i), y is forbidden iff:
    (a) y + a_i in seen2  <=>  y = s - a_i  for some s in seen2, a_i in A[:r]
    (b) 2y in seen2       <=>  2y = s       for some s in seen2 (impossible for y > last since s <= 2*last < 2y!).
  WAIT: verify (b)! Every sum in seen2 of A[:r] is <= 2*A[r-1] < 2y for ALL y > A[r-1]!
  So for left-to-right placement, (a) `forb |= seen2 >> a_i` is 100% EXACT (necessary AND sufficient)!
- Exact midpoint reflection symmetry:
  Every B_2[2] set A in [0, L] reflects to A' = D - A in [0, D] <= [0, L].
  - Odd k = 2m+1: WLOG A[m] <= L // 2  =>  A[r] <= (L // 2) - L_{2,2}(m - r + 1) for r <= m.
  - Even k = 2m:  WLOG A[m-1] + A[m] <= L  =>  A[r] <= ((L-1)//2) - L_{2,2}(m - r) for r <= m-1,
                  and A[m] <= L - A[m-1].
- Exact inductively proven gap bounds:
  max_av - A[i] >= L_{2,2}(k - i) and count_allowed_range(forb, lb_j, max_av) >= k - j.
"""
import time
import numpy as np
from numba import njit, prange


@njit
def popcount64(x: np.uint64) -> int:
    x = x - ((x >> np.uint64(1)) & np.uint64(0x5555555555555555))
    x = (x & np.uint64(0x3333333333333333)) + ((x >> np.uint64(2)) & np.uint64(0x3333333333333333))
    x = (x + (x >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return int((x * np.uint64(0x0101010101010101)) >> np.uint64(56))


@njit
def set_bit(arr: np.ndarray, pos: int):
    arr[pos >> 6] |= np.uint64(1) << np.uint64(pos & 63)


@njit
def get_bit(arr: np.ndarray, pos: int) -> int:
    return int((arr[pos >> 6] >> np.uint64(pos & 63)) & np.uint64(1))


@njit
def or_rshift_into(dst: np.ndarray, dst_words: int, src: np.ndarray, src_words: int, shift: int):
    w_shift = shift >> 6
    b_shift = shift & 63
    if b_shift == 0:
        for w in range(dst_words):
            sw = w + w_shift
            if sw < src_words:
                dst[w] |= src[sw]
            else:
                break
    else:
        inv_b = np.uint64(64 - b_shift)
        ub = np.uint64(b_shift)
        for w in range(dst_words):
            sw = w + w_shift
            if sw >= src_words:
                break
            val = src[sw] >> ub
            if sw + 1 < src_words:
                val |= src[sw + 1] << inv_b
            dst[w] |= val


@njit
def count_allowed_range(forb: np.ndarray, lo: int, hi: int) -> int:
    if lo > hi:
        return 0
    w_lo = lo >> 6
    w_hi = hi >> 6
    b_lo = lo & 63
    b_hi = hi & 63
    if w_lo == w_hi:
        mask = (~np.uint64(0)) << np.uint64(b_lo)
        if b_hi < 63:
            mask &= (np.uint64(1) << np.uint64(b_hi + 1)) - np.uint64(1)
        return popcount64((~forb[w_lo]) & mask)
    tot = 0
    mask_lo = (~np.uint64(0)) << np.uint64(b_lo)
    tot += popcount64((~forb[w_lo]) & mask_lo)
    for w in range(w_lo + 1, w_hi):
        tot += popcount64(~forb[w])
    mask_hi = (~np.uint64(0)) if b_hi == 63 else ((np.uint64(1) << np.uint64(b_hi + 1)) - np.uint64(1))
    tot += popcount64((~forb[w_hi]) & mask_hi)
    return tot


@njit
def max_allowed_le(forb: np.ndarray, lo: int, hi: int) -> int:
    if lo > hi:
        return -1
    w_hi = hi >> 6
    w_lo = lo >> 6
    for w in range(w_hi, w_lo - 1, -1):
        avail = ~forb[w]
        if w == w_hi:
            b_hi = hi & 63
            if b_hi < 63:
                avail &= (np.uint64(1) << np.uint64(b_hi + 1)) - np.uint64(1)
        if w == w_lo:
            b_lo = lo & 63
            avail &= (~np.uint64(0)) << np.uint64(b_lo)
        if avail != np.uint64(0):
            pos = 0
            if (avail & np.uint64(0xFFFFFFFF00000000)) != np.uint64(0):
                avail >>= np.uint64(32); pos += 32
            if (avail & np.uint64(0xFFFF0000)) != np.uint64(0):
                avail >>= np.uint64(16); pos += 16
            if (avail & np.uint64(0xFF00)) != np.uint64(0):
                avail >>= np.uint64(8); pos += 8
            if (avail & np.uint64(0xF0)) != np.uint64(0):
                avail >>= np.uint64(4); pos += 4
            if (avail & np.uint64(0xC)) != np.uint64(0):
                avail >>= np.uint64(2); pos += 2
            if (avail & np.uint64(0x2)) != np.uint64(0):
                pos += 1
            return (w << 6) + pos
    return -1


@njit
def midpoint_ub(k: int, L: int, r: int, A: np.ndarray, L_known: np.ndarray) -> int:
    if k < 3:
        return L
    m = k >> 1
    if (k & 1) == 1:
        if r <= m:
            return (L >> 1) - L_known[m - r + 1]
    else:
        if r <= m - 1:
            return ((L - 1) >> 1) - L_known[m - r]
        elif r == m:
            return L - A[m - 1]
    return L


@njit
def dfs_b22(
    k: int,
    L: int,
    W: int,
    W2: int,
    L_known: np.ndarray,
    A: np.ndarray,
    r: int,
    s1_stack: np.ndarray,
    s2_stack: np.ndarray,
    forb_stack: np.ndarray,
    out_sol: np.ndarray,
    found_flag: np.ndarray,
    stop_on_first: int,
    all_sols: np.ndarray,
    sol_count: np.ndarray,
    max_sols: int,
    nodes_arr: np.ndarray,
):
    if stop_on_first != 0 and found_flag[0] != 0:
        return
    nodes_arr[0] += 1
    rem = k - r
    last = A[r - 1]
    lo = last + 1
    for i in range(r - 1):
        lb = A[i] + L_known[r - i + 1]
        if lb > lo:
            lo = lb

    forb = forb_stack[r]
    max_av = max_allowed_le(forb, lo, L)
    if max_av < 0:
        return
    if max_av - last < L_known[rem + 1]:
        return

    # Multi-suffix allowed-count pruning
    for j in range(k - 1, r - 1, -1):
        lb_j = lo
        for i in range(r):
            v = A[i] + L_known[j - i + 1]
            if v > lb_j:
                lb_j = v
        if max_av < lb_j:
            return
        need = k - j
        if need > 1 and count_allowed_range(forb, lb_j, max_av) < need:
            return

    if k >= 3:
        m = k >> 1
        if (k & 1) == 1:
            if r <= m and count_allowed_range(forb, lo, L >> 1) < (m - r + 1):
                return
        else:
            if r <= m - 1 and count_allowed_range(forb, lo, (L - 1) >> 1) < (m - r):
                return

    hi = max_av - L_known[rem]
    sym_hi = midpoint_ub(k, L, r, A, L_known)
    if sym_hi < hi:
        hi = sym_hi
    if lo > hi:
        return

    if rem == 1:
        w_lo = lo >> 6
        w_hi = hi >> 6
        for w in range(w_lo, w_hi + 1):
            avail = ~forb[w]
            if w == w_lo:
                avail &= (~np.uint64(0)) << np.uint64(lo & 63)
            if w == w_hi:
                b_hi = hi & 63
                if b_hi < 63:
                    avail &= (np.uint64(1) << np.uint64(b_hi + 1)) - np.uint64(1)
            while avail != np.uint64(0):
                lsb = avail & (~avail + np.uint64(1))
                x = (w << 6) + popcount64(lsb - np.uint64(1))
                A[r] = x
                if found_flag[0] == 0:
                    for i in range(k):
                        out_sol[i] = A[i]
                    found_flag[0] = 1
                if stop_on_first != 0:
                    return
                idx_s = sol_count[0]
                if idx_s < max_sols:
                    for i in range(k):
                        all_sols[idx_s, i] = A[i]
                sol_count[0] = idx_s + 1
                avail ^= lsb
        return

    s1 = s1_stack[r]
    s2 = s2_stack[r]
    cs1 = s1_stack[r + 1]
    cs2 = s2_stack[r + 1]
    cforb = forb_stack[r + 1]

    w_lo = lo >> 6
    w_hi = hi >> 6
    for w_scan in range(w_lo, w_hi + 1):
        avail = ~forb[w_scan]
        if w_scan == w_lo:
            avail &= (~np.uint64(0)) << np.uint64(lo & 63)
        if w_scan == w_hi:
            b_hi = hi & 63
            if b_hi < 63:
                avail &= (np.uint64(1) << np.uint64(b_hi + 1)) - np.uint64(1)
        while avail != np.uint64(0):
            lsb = avail & (~avail + np.uint64(1))
            x = (w_scan << 6) + popcount64(lsb - np.uint64(1))
            avail ^= lsb

            if count_allowed_range(forb, x + 1, max_av) < rem - 1:
                return

            A[r] = x
            r1 = r + 1

            for w in range(W2):
                cs1[w] = s1[w]
                cs2[w] = s2[w]
            for w in range(W):
                cforb[w] = forb[w]

            # Update cs1, cs2 with new sums x + A[0..r]
            # For every newly saturated sum s (becomes bit 1 in cs2), forbid s - A[j] (j <= r)!
            # Also for all old saturated sums in s2, forbid s - x!
            or_rshift_into(cforb, W, s2, W2, x)

            for i in range(r1):
                s = x + A[i]
                if get_bit(cs1, s) != 0:
                    # s becomes saturated (count 1 -> 2)!
                    set_bit(cs2, s)
                    for j in range(r1):
                        y = s - A[j]
                        if x < y <= L:
                            set_bit(cforb, y)
                else:
                    set_bit(cs1, s)

            dfs_b22(
                k, L, W, W2, L_known, A, r1, s1_stack, s2_stack, forb_stack,
                out_sol, found_flag, stop_on_first, all_sols, sol_count, max_sols, nodes_arr,
            )
            if stop_on_first != 0 and found_flag[0] != 0:
                return


@njit(parallel=True)
def search_b22_numba(k: int, L: int, L_known: np.ndarray, prefixes: np.ndarray, stop_on_first: int, max_sp: int):
    n_pref = prefixes.shape[0]
    r0 = prefixes.shape[1]
    W = (L + 64) // 64
    W2 = (2 * L + 64) // 64

    sols = np.zeros((n_pref, k), dtype=np.int64)
    found_arr = np.zeros(n_pref, dtype=np.int64)
    counts_arr = np.zeros(n_pref, dtype=np.int64)
    nodes_arr = np.zeros(n_pref, dtype=np.int64)
    all_sols_buf = np.zeros((n_pref, max_sp, k), dtype=np.int64)

    for pi in prange(n_pref):
        A = np.zeros(k, dtype=np.int64)
        s1_stack = np.zeros((k + 1, W2), dtype=np.uint64)
        s2_stack = np.zeros((k + 1, W2), dtype=np.uint64)
        forb_stack = np.zeros((k + 1, W), dtype=np.uint64)
        for j in range(r0):
            A[j] = prefixes[pi, j]
        s1 = s1_stack[r0]
        s2 = s2_stack[r0]
        forb = forb_stack[r0]
        for i in range(r0):
            for j in range(i, r0):
                s = A[i] + A[j]
                if get_bit(s1, s) != 0:
                    set_bit(s2, s)
                else:
                    set_bit(s1, s)
        for i in range(r0):
            or_rshift_into(forb, W, s2, W2, A[i])

        lf = np.zeros(1, dtype=np.int64)
        lc = np.zeros(1, dtype=np.int64)
        ln = np.zeros(1, dtype=np.int64)
        dfs_b22(
            k, L, W, W2, L_known, A, r0, s1_stack, s2_stack, forb_stack,
            sols[pi], lf, stop_on_first, all_sols_buf[pi], lc, max_sp, ln,
        )
        found_arr[pi] = lf[0]
        counts_arr[pi] = lc[0]
        nodes_arr[pi] = ln[0]

    return found_arr, sols, counts_arr, all_sols_buf, nodes_arr


def build_prefixes(k: int, L: int, L_known: np.ndarray, r0: int) -> np.ndarray:
    prefs = []
    A = [0]
    cnt = [0] * (2 * L + 1)
    cnt[0] = 1

    def sym_hi(r: int) -> int:
        if k < 3: return L
        m = k // 2
        if k % 2 == 1:
            return (L // 2) - int(L_known[m - r + 1]) if r <= m else L
        else:
            if r <= m - 1: return ((L - 1) // 2) - int(L_known[m - r])
            if r == m: return L - A[m - 1]
            return L

    def rec(r):
        if r == r0:
            prefs.append(tuple(A))
            return
        last = A[-1]
        rem = k - r
        if L - last < int(L_known[rem + 1]): return
        lo = last + 1
        for i in range(r - 1):
            lo = max(lo, A[i] + int(L_known[r - i + 1]))
        hi = min(L - int(L_known[rem]), sym_hi(r))
        for x in range(lo, hi + 1):
            ok = True
            for i in range(r):
                if cnt[x + A[i]] >= 2:
                    ok = False; break
            if ok and cnt[2 * x] >= 2:
                ok = False
            if not ok: continue
            for i in range(r): cnt[x + A[i]] += 1
            cnt[2 * x] += 1
            A.append(x)
            rec(r + 1)
            A.pop()
            cnt[2 * x] -= 1
            for i in range(r): cnt[x + A[i]] -= 1

    rec(1)
    return np.array(prefs, dtype=np.int64) if prefs else np.empty((0, r0), dtype=np.int64)


def solve_k(k: int, L_known: np.ndarray, enumerate_all: bool = False, max_sp: int = 512):
    L_strict = L_known.copy()
    L_strict[k:] = 0
    r0 = 1 if k <= 3 else (2 if k <= 6 else (3 if k <= 10 else (4 if k <= 13 else 5)))
    L = int(L_strict[k - 1]) + 1
    while True:
        t0 = time.time()
        prefs = build_prefixes(k, L, L_strict, r0)
        if prefs.shape[0] == 0:
            L += 1
            continue
        fa, sols, ca, all_buf, na = search_b22_numba(k, L, L_strict, prefs, 0 if enumerate_all else 1, max_sp if enumerate_all else 1)
        dt = time.time() - t0
        nodes = int(na.sum())
        if fa.any():
            canon = set()
            first = None
            for pi in range(prefs.shape[0]):
                if fa[pi] != 0:
                    if first is None: first = sols[pi].tolist()
                    if enumerate_all:
                        c = int(ca[pi])
                        assert c <= max_sp, f"Overflow {c}"
                        for si in range(c):
                            s = all_buf[pi, si].tolist()
                            D = s[-1]
                            refl = [D - v for v in reversed(s)]
                            canon.add(tuple(min(s, refl)))
            return L, first, sorted(list(canon)), nodes, dt
        L += 1


if __name__ == "__main__":
    L_cert = np.zeros(32, dtype=np.int64)
    L_cert[2] = 1
    print("k= 2 | L_{2,2}=  1 | canon=  1 | [0, 1]", flush=True)
    for k in range(3, 17):
        L, first, all_c, nodes, dt = solve_k(k, L_cert, enumerate_all=True)
        L_cert[k] = L
        print(f"k={k:2d} | L_{{2,2}}={L:3d} | canon={len(all_c):4d} | {dt:6.2f}s ({nodes:11,d} nodes) | {all_c[0]}", flush=True)
    print("L_{2,2}(1..16) =", L_cert[1:17].tolist())
