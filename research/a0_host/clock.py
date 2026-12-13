"""Exact Q1 clock for the stored trajectory. No evolution or floating root finder."""
from fractions import Fraction as F

H = F(1, 40)
WEIGHTS = tuple((2*i+1)**2 for i in range(100))
DEN = 1333300
assert sum(WEIGHTS) == DEN
DEPTH = 32
UNKNOWN = "INDETERMINATE"


def project(values):
    # All binary64 denominators are powers of two.
    if len(values) != 100:
        raise ValueError("wrong projection width")
    total, scale = 0, 1
    for weight, value in zip(WEIGHTS, values):
        n, d = value.as_integer_ratio()
        if d > scale:
            total *= d // scale
            scale = d
        total += weight * n * (scale // d)
    return F(total, scale * DEN)


def split(c):
    a, b, d, e = c
    l, m, r = (a+b)/2, (b+d)/2, (d+e)/2
    x, y = (l+m)/2, (m+r)/2
    z = (x+y)/2
    return (a, l, x, z), (z, y, r, e)


def scan(rows, start=10000, end=14000, audit=None):
    """Closed window. Guards supply two-sided tick certificates."""
    if len(rows) != end-start+3:
        raise ValueError("missing window or guards")
    roots, issues = [], []
    guards = [dict(ticks=[t,t+1], status="GUARD_ONLY", use="unused")
              for t in (start-1,end)]
    if audit is not None:
        audit.append(guards[0])

    def visit(c, lo, hi, depth, tick):
        # Open interior. Endpoints belong to the parent or native tick scan.
        if min(c) >= 0 or max(c) <= 0:
            if not any(c):
                issues.append((tick, "zero interval"))
            else:
                reasons.add("one-signed Bernstein controls")
            return
        speed = [3*(b-a)/(hi-lo) for a, b in zip(c, c[1:])]
        if max(speed) < 0:
            reasons.add("strictly decreasing")
            return
        if depth == DEPTH:
            if min(speed) > 0 and c[0] < 0 < c[3]:
                roots.append((tick, lo, hi, min(speed)))
            else:
                issues.append((tick, "unresolved interior"))
            return
        left, right = split(c)
        mid = (lo+hi)/2
        visit(left, lo, mid, depth+1, tick)
        if left[-1] == 0:
            # C1 polynomial, exact derivative at split, hence both directions.
            p = 6*(right[1]-right[0])/(hi-lo)
            if p > 0:
                roots.append((tick, mid, mid, p))
            elif p == 0:
                issues.append((tick, "stationary zero"))
        visit(right, mid, hi, depth+1, tick)

    def segment(i):
        z, p = rows[i]
        y, q = rows[i+1]
        return z, z+H*p/3, y-H*q/3, y

    for i, tick in enumerate(range(start, end+1), 1):
        first, before = len(roots), len(issues)
        reasons = set()
        guard = guards[0] if tick == start else guards[1] if tick == end else None
        z, p = rows[i]
        if z == 0 and p >= 0:
            if p == 0:
                issues.append((tick, "stationary tick"))
            else:
                if guard is not None:
                    guard["use"] = "unresolved direction"
                left, right = segment(i-1), segment(i)
                for depth in range(DEPTH+1):
                    diffs = [b-a for c in (left, right) for a,b in zip(c,c[1:])]
                    if min(diffs) > 0 and left[0] < 0 < right[-1]:
                        roots.append((tick, tick*H, tick*H, min(diffs)*3*2**depth/H))
                        if guard is not None:
                            guard.update(use="two-sided direction", depth=depth,
                                         speed_lower=roots[-1][-1], endpoint=tick)
                        break
                    left, right = split(left)[1], split(right)[0]
                else:
                    issues.append((tick, "two-sided direction"))
        if tick < end:
            visit(segment(i), tick*H, (tick+1)*H, 0, tick)
        if audit is not None:
            status = ("UNRESOLVED" if len(issues)>before else
                      "CERTIFIED_RISING" if len(roots)>first else "EXCLUDED")
            details = dict(owner=tick, disposition=status, root_ids=list(range(first,len(roots))),
                           issues=issues[before:], exclusions=sorted(reasons))
            if tick == end:
                guards[1]["closed_endpoint"] = details
                audit.append(guards[1])
            else:
                audit.append(dict(ticks=[tick,tick+1], **details))
    return roots, issues


class WindowAmbiguity(ValueError):
    """Valid bounds cannot identify a unique expected set."""


def windows(design, start, end):
    """Index zero is an independent return strictly before the lower edge."""
    def bounds(key):
        pair = design.get(key)
        if type(pair) is not list or len(pair)!=2 or any(type(x) is not str for x in pair):
            raise ValueError(key)
        try:
            return tuple(map(F, pair))
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError("invalid rational in " + key) from exc

    a,b = bounds("anchor")
    p,q = bounds("period")
    if not (a <= b < start*H and 0 < p <= q):
        raise ValueError("need strictly prior anchor and positive period bounds")
    result = []
    for index in range(1,10001):
        lo,hi = a+index*p,b+index*q
        if lo > end*H:
            return result
        if hi < start*H:
            continue
        if lo < start*H or hi > end*H or (result and lo <= result[-1][2]):
            raise WindowAmbiguity("ambiguous edge or overlapping return windows")
        result.append((index,lo,hi))
    raise WindowAmbiguity("window enumeration exhausted")


def assess(rows, expected=None, start=10000, end=14000):
    audit = []
    roots, scan_issues = scan(rows, start, end, audit)
    scan_clear = not scan_issues
    issues = list(scan_issues)
    if expected is None:
        issues.append((None, "independent return windows unavailable"))
    elif len(roots)!=len(expected) or any(
            not (lo <= a <= b <= hi)
            for (_,lo,hi),(_,a,b,_) in zip(expected,roots)):
        issues.append((None, "expected return mismatch"))
    if len(roots) < 2:
        issues.append((None, "no complete period"))
    periods, quarters = [], []
    for (_, a, b, _), (_, c, d, _) in zip(roots, roots[1:]):
        periods.append((c-b, d-a))
        quarters.append(((3*a+c)/4, (3*b+d)/4))
    drift = UNKNOWN
    # Note 3: no anchor is needed to compare consecutive observed periods.
    # A scan ambiguity anywhere invalidates the observed sequence.
    comparisons = 0
    if len(periods) >= 2 and scan_clear:
        lower, upper = periods[0]
        drift = "WITHIN"
        for lo, hi in periods[1:]:
            comparisons += 1
            if lo > F(101,100)*upper or hi < F(99,100)*lower:
                drift = "OUTSIDE"
            elif drift != "OUTSIDE" and (lo < F(99,100)*upper or hi > F(101,100)*lower):
                drift = UNKNOWN
    return dict(structure=UNKNOWN if issues else "CERTIFIED", issues=issues, audit=audit,
                expected=expected, roots=[dict(bracket=t, lo=a, hi=b, speed_lower=p,
                half_width=(b-a)/2) for t,a,b,p in roots],
                width_line=UNKNOWN, width_scope="timing error budget unavailable",
                reconstruction_width_line=UNKNOWN if not roots or not scan_clear else ("WITHIN" if all(
                    b-a <= F(1,100) for _,a,b,_ in roots) else "OUTSIDE"),
                periods=periods, period_line=drift, period_scope="observed set only",
                scan_clear=scan_clear, scan_issues=scan_issues, period_comparisons=comparisons,
                quarter_times=[], reconstruction_quarter_times=[] if issues else quarters,
                dc_native_half_open=sum(z for z,_ in rows[1:-2])/(end-start))
