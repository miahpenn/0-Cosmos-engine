"""Q5 U2 decision only. Caller supplies certified whole-mask energies,
including any Gram cross terms. No capture access or harmonic attribution.
"""
from fractions import Fraction


def masks(band):
    first, last = {"D2": (60, 61), "S3": (89, 92)}[band]
    return tuple(tuple(range(first-left, last+1+right))
                 for left, right in ((0,0), (1,0), (0,1), (1,1)))


def _energy(pair):
    lo, hi = pair
    if any(type(x) not in (int, Fraction) for x in (lo, hi)):
        raise TypeError("use exact rational endpoints")
    if not 0 <= lo <= hi:
        raise ValueError("invalid energy enclosure")
    return Fraction(lo), Fraction(hi)


def decide(band, energies):
    """Map each cell tuple to ((I_lo,I_hi),(O_lo,O_hi)) for one face/ruler."""
    keys = masks(band)
    if set(energies) != set(keys):
        raise ValueError("require exactly the four declared masks")
    rows = []
    for cells in keys:
        incoming, outgoing = energies[cells]
        il, ih = _energy(incoming)
        ol, oh = _energy(outgoing)
        rows.append(dict(cells=cells, incoming=(il, ih), outgoing=(ol, oh),
                         signed=(il-oh/100, ih-ol/100)))
    low = min(row["signed"][0] for row in rows)
    high = max(row["signed"][1] for row in rows)
    positive = all(row["outgoing"][0] > 0 for row in rows)
    status = "INDETERMINATE"
    if positive:
        if high <= 0:
            status = "MET"
        elif low > 0:
            status = "NOT MET"
    return dict(status=status, positive_outgoing=positive, envelope=(low, high),
                masks=rows, union=rows[-1])
