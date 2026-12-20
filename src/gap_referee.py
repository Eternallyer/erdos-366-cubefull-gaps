"""Independent replay for small_gaps.py. Run from project root without -O."""

from math import isqrt, gcd
from time import perf_counter
import numpy as np
import numba as nb
from array import array
from pathlib import Path
import json
import argparse

MASK = (1 << 64) - 1


def make(n):
    limit = 1 << n
    nmax = isqrt(isqrt(limit))
    ok = bytearray(b"\1" * (nmax + 1))
    for p in range(2, isqrt(nmax) + 1):
        p2 = p * p
        ok[p2::p2] = bytes(nmax // p2)
    rows = array("Q")
    nt = no = ne = 0
    for b in range(1, nmax + 1):
        if not ok[b]:
            continue
        base0 = b**4
        c = 0
        while True:
            c += 1
            base = base0 * c**5
            if base > limit:
                break
            if not ok[c] or gcd(b, c) != 1:
                continue
            t = limit // base
            a = round(t ** (1 / 3))
            if a**3 > t:
                a -= 1
            assert a**3 <= t < (a + 1) ** 3
            nt += a
            if base % 2:
                ne += a // 2
                no += (a + base % 8) // 8 + (a + 8 - base % 8) // 8
            else:
                ne += a
            rows.extend([base % 2**64, a, b, c])
    return np.frombuffer(rows, dtype=np.uint64).reshape((-1, 4)), nt, no, ne


@nb.njit(boundscheck=True)
def fill(rows, buf, part):
    # For an odd y the even partner e is unique modulo 2**64.
    # Encode e+1 if e=y+7 and e+2 if e=y-7. Even inputs encode e.
    pos = 0
    for i in range(len(rows)):
        base = rows[i, 0]
        for x in range(1, np.int64(rows[i, 1]) + 1):
            t = np.uint64(x)
            v = t * t * t * base
            r = v & np.uint64(7)
            if r == 1:
                w = v + np.uint64(8)
            elif r == 7:
                w = v - np.uint64(5)
            elif r == 0:
                w = v
            else:
                continue
            if w & np.uint64(50331648) == part:
                buf[pos] = w
                pos += 1
    return pos


@nb.njit
def find(buf):
    # Sorted codes for one e consist of zero or more e, e+1, e+2.
    # Detect the first transition to an odd partner, then decode both signs.
    hits = []
    eq = 0
    for i in range(1, len(buf)):
        k = buf[i]
        if (k & np.uint64(7)) and (buf[i - 1] == k):
            eq += 1
        if (
            (k & np.uint64(7))
            and (buf[i - 1] & np.uint64(7) == 0)
            and k - buf[i - 1] < np.uint64(3)
        ):
            hits.append(buf[i - 1])
    return hits, eq


@nb.njit
def decode(rows, targets):
    out = []
    for i in range(len(rows)):
        base = rows[i, 0]
        for x in range(1, np.int64(rows[i, 1]) + 1):
            t = np.uint64(x)
            v = t * t * t * base
            for key in targets:
                if v == key or v + np.uint64(7) == key or v - np.uint64(7) == key:
                    out.append((i, x))
                    break
    return out


@nb.njit(boundscheck=True)
def ten_keys(rows, size):
    a = np.empty(size, dtype=np.uint64)
    j = 0
    for i in range(len(rows)):
        base = rows[i, 0]
        for x in range(1, np.int64(rows[i, 1]) + 1):
            t = np.uint64(x)
            a[j] = base * t * t * t
            j += 1
    assert j == size
    return a


@nb.njit
def close_keys(a):
    # Compact equal residues, then look forward around the circle.
    m = 0
    for i in range(len(a)):
        if not m or a[m - 1] != a[i]:
            a[m] = a[i]
            m += 1
    out = []
    for i in range(m):
        for j in range(i + 1, i + m):
            k = j if j < m else j - m
            if a[k] - a[i] > np.uint64(10):
                break
            out.append((a[i], a[k]))
    return out


@nb.njit
def select_low(rows, possible):
    out = []
    for i in range(len(rows)):
        base = rows[i, 0]
        for x in range(1, np.int64(rows[i, 1]) + 1):
            t = np.uint64(x)
            v = t * t * t * base
            if possible[(v ^ (v >> np.uint64(32))) & np.uint64(65535)]:
                out.append((i, x))
    return out


def exact(rows, matches):
    return [x**3 * int(rows[i, 2]) ** 4 * int(rows[i, 3]) ** 5 for i, x in matches]


def run(n, seven):
    start = perf_counter()
    name = "seven" if seven else "ten"
    path = Path(f"results/gap_{name}_{n}.json")
    data = json.loads(path.read_text())
    rows, nt, no, ne = make(n)
    assert (len(rows), nt) == (data["bases"], data["total"])
    print(n, name, len(rows), nt, flush=True)
    if seven:
        assert (no, ne) == (data["odd_keys"], data["even"])
        # Bounds-checked buffer, reused for four buckets keyed by bits 24 and 25.
        buf = np.empty(850000000 if n == 87 else 42000, dtype=np.uint64)
        total = repeat = 0
        targets = set()
        for part in range(4):
            p = fill(rows, buf, np.uint64(16777216 * part))
            buf[:p].sort()
            h, eq = find(buf[:p])
            targets.update(h)
            total += p
            repeat += eq
            print(n, part, p, h, eq, total, repeat, perf_counter() - start, flush=True)
        del buf
        assert total == no + ne and repeat == no - data["distinct"]
        matches = decode(rows, np.array(sorted(targets), dtype=np.uint64))
        vals = exact(rows, matches)
        pairs = sorted([x, y] for x in vals for y in vals if (y - x) % (1 << 64) == 7)
    else:
        a = ten_keys(rows, nt)
        a.sort()
        hits = close_keys(a)
        del a
        possible = np.zeros(65536, dtype=np.bool_)
        by_key = {k: [] for pair in hits for k in pair}
        for k in by_key:
            possible[(k ^ (k >> 32)) & 65535] = True
        for v in exact(rows, select_low(rows, possible)):
            if (v & MASK) in by_key:
                by_key[v & MASK].append(v)
        assert all(by_key.values())
        pairs = sorted([x, y] for u, v in hits for x in by_key[u] for y in by_key[v])
    assert all(1 <= v <= 1 << n for pair in pairs for v in pair)
    assert len(set((x & MASK, y & MASK) for x, y in pairs)) == data["residue_pairs"]
    assert pairs == sorted(data["pairs"] + data["collisions"])
    assert all((y - x) & MASK in ([7] if seven else range(1, 11)) for x, y in pairs)
    good = [p for p in pairs if 1 <= p[1] - p[0] <= 10]
    assert good == data["pairs"]
    print("verified", n, len(pairs), good, perf_counter() - start, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "part", choices=["ten", "seven", "all"], default="all", nargs="?"
    )
    args = parser.parse_args()
    if args.part != "seven":
        assert set(
            close_keys(np.array([0, 0, 7, 8, 2**64 - 3], dtype=np.uint64))
        ) == {(0, 7), (0, 8), (7, 8), (2**64 - 3, 0), (2**64 - 3, 7)}
        run(40, False)
        run(80, False)
    if args.part != "ten":
        run(40, True)
        run(87, True)
