"""Finite checks of the two-extrema dissection and denominator conventions.

Run python check_walks.py 15 (no optimization). The test is diagnostic only.
Coordinates are twice the horizontal coordinate and three times row height.
"""
from collections import Counter
from functools import lru_cache
import sys

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

stats = Counter()
height = lambda pt: pt[1]


@lru_cache(None)
def neighbors(pt):
    x, y = pt
    assert y % 3 != 2
    s = 1 if y % 3 == 0 else -1
    return ((x+1, y+s), (x-1, y+s), (x, y-2*s))


def turn(pt):
    return 1-pt[0], 1-pt[1]


def check_path(path):
    assert len(set(path)) == len(path)
    assert all(b in neighbors(a) for a, b in zip(path, path[1:]))


def bottom(ext, center, other):
    x, y = center[0]
    if not ext:
        if y % 3 == 0:
            stats["end P"] += 1
        else:
            stats["end R"] += 1
            center.pop(0)
            assert center[0] == (x, y+2)
            if other and other[-1][1] == y:
                stats["tied R ends"] += 1
                other.pop()
    else:
        assert ext[0] == center[0] and y % 3 == 0
        arm = ext if ext[1][0] > x else center
        pivot = (x+2, y)
        assert arm[1] == (x+1, y+1)
        if pivot in center or pivot in ext or pivot in other:
            stats["occupied neighbor"] += 1
            assert arm[2] == pivot
            del arm[:2]
        else:
            stats["vacant neighbor"] += 1
            arm[0] = pivot
        assert ext[0][1] == center[0][1]
        assert abs(ext[0][0]-center[0][0]) == 2
        assert set(ext).isdisjoint(center)

def singles(path):
    cuts = {}
    for i, (a, b) in enumerate(zip(path, path[1:]), 1):
        if a[0] == b[0]:
            y = (a[1]+b[1])//2
            cuts[y] = None if y in cuts else i
    return {k: v for k, v in cuts.items() if v}


def bridge(path):
    check_path(path)
    lo, hi = path[0][1]-1, path[-1][1]+1
    assert lo % 3 == hi % 3 == 2 and hi > lo
    assert all(lo < v[1] < hi for v in path)
    assert len(path) % 2 == 0
    return hi-lo


def split(path):
    if not path:
        return 0, 0, [(0, 0)]
    check_path(path)
    assert path[0][1] % 3 == 0
    assert min(map(height, path)) == path[0][1]
    cuts = singles(path)
    i = cuts[max(cuts)] if cuts else 0
    h = bridge(path[:i]) if i else 0
    assert not singles(path[i:])
    assert path[i][1] == min(map(height, path[i:])) == path[0][1]+h
    if i:
        stats["nonempty exterior bridge"] += 1
    return i, h, path[i:]


def attached(tail, anchor):
    dx = anchor[0]-tail[0][0]
    dy = anchor[1]-tail[0][1]
    return [(x+dx, y+dy) for x, y in tail]


def test(path):
    lo, hi = min(map(height, path)), max(map(height, path))
    if hi-lo < 7:
        return
    stats["wide walks"] += 1
    n = len(path)
    order = [0, n-1, *range(1, n-1)]
    i = next(k for k in order if path[k][1] == lo)
    j = next(k for k in order if path[k][1] == hi)
    if i > j:
        path = path[::-1]
        i, j = n-1-i, n-1-j
    left = path[i::-1] if i > 0 else []
    middle = path[i:j+1]
    right = path[j:] if j < n-1 else []
    bottom(left, middle, right)
    left = list(map(turn, left))
    middle = list(map(turn, reversed(middle)))
    right = list(map(turn, right))
    bottom(right, middle, left)
    left = list(map(turn, left))
    middle = list(map(turn, reversed(middle)))
    assert not set(middle).intersection(left)
    assert not set(middle).intersection(map(turn, right))
    b = bridge(middle)
    m, a, t = split(left)
    k, c, u = split(right)
    if k and m:
        stats["three bridges"] += 1
    assert abs(m+k+len(middle)+len(t)+len(u)-n) <= 4
    offset = path[-1][1]-path[0][1]-(b-a-c-t[-1][1]+t[0][1]-u[-1][1]+u[0][1]-2)
    assert abs(offset) <= 4
    x, y = middle[0]
    lower = attached(list(map(turn, t)), (x, y-2))
    x, y = middle[-1]
    upper = attached(u, (x, y+2))
    glued = lower[::-1]+middle+upper
    check_path(glued)
    cuts = singles(glued)
    assert cuts[min(cuts)] == len(t)
    assert cuts[max(cuts)] == len(t)+len(middle)


def walk(path, visited, edges):
    if not edges:
        stats["all walks"] += 1
        test(path)
        return
    for p in neighbors(path[-1]):
        if p not in visited:
            visited.add(p)
            path.append(p)
            walk(path, visited, edges-1)
            path.pop()
            visited.remove(p)


edges = int(sys.argv[1]) if len(sys.argv) > 1 else 15
for start in [(0, 0), (1, 1)]:
    walk([start], {start}, edges)
print("edges", edges)
for label, count in sorted(stats.items()):
    print(label, count)
