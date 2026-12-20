"""Stream all cubefull integers up to LIMIT, including both endpoints."""
from heapq import heapify, heappop, heapreplace
from math import gcd, isqrt
from time import perf_counter, process_time
import hashlib
import json
import platform
import sys


def full_numbers(limit):
    # n = a^3 b^4 c^5. Only b and c must be coprime and squarefree.
    bound = isqrt(isqrt(limit))
    squarefree = bytearray([1]) * (bound + 1)
    for d in range(2, isqrt(bound) + 1):
        for i in range(d*d, bound + 1, d*d):
            squarefree[i] = 0
    streams = []
    for b in range(1, bound + 1):
        if squarefree[b]:
            c = 1
            while (base := b**4 * c**5) <= limit:
                if squarefree[c] and gcd(b, c) == 1:
                    streams.append((base, base, 1))
                c += 1
    heapify(streams)
    while streams:
        n, base, a = streams[0]
        yield n
        nxt = base * (a + 1)**3
        if nxt <= limit:
            heapreplace(streams, (nxt, base, a + 1))
        else:
            heappop(streams)


def trial_full(n):
    p = 2
    while p*p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if 0 < e < 3:
            return False
        p += 1
    return n == 1


if __name__ == "__main__":
    limit = int(sys.argv[1])
    start, cpu = perf_counter(), process_time()
    assert list(full_numbers(10000)) == [n for n in range(1,10001) if trial_full(n)]
    prev, count, pairs = 0, 0, []
    digest = hashlib.sha256()
    for n in full_numbers(limit):
        assert n > prev
        if prev and n == prev + 1:
            pairs.append(prev)
        count += 1
        digest.update(f"{n}\n".encode("ascii"))
        prev = n
    print(json.dumps(dict(limit=limit, last=prev, count=count, pairs=pairs,
                          sha256=digest.hexdigest(), python=sys.version,
                          platform=platform.platform(), cpu_s=process_time()-cpu,
                          wall_s=perf_counter()-start), indent=2))
