"""In-memory Q5 U2 adapter for one independently bound face, ruler and band."""
from .masks import masks, decide, _energy


def _pair(value):
    if type(value) not in (tuple, list) or len(value) != 2:
        raise ValueError("expected a pair")
    return value


def report(band, certified):
    """None or omitted mask means absent. Present entries must be complete."""
    keys = masks(band)
    if certified is None:
        certified = {}
    if type(certified) is not dict:
        raise TypeError("expected a mask dictionary")
    checked = {}
    for cells, entry in certified.items():
        if (type(cells) is not tuple or any(type(c) is not int for c in cells)
                or cells not in keys):
            raise ValueError("unexpected mask")
        i, o = _pair(entry)
        checked[cells] = (_energy(_pair(i)), _energy(_pair(o)))
    missing = [k for k in keys if k not in checked]
    if missing:
        return dict(band=band, status="INDETERMINATE",
                    reason="missing whole-mask certification", missing=missing)
    result = decide(band, checked)
    reason = None
    if not result["positive_outgoing"]:
        reason = "outgoing lower bound is zero"
    elif result["status"] == "INDETERMINATE":
        reason = "signed envelope spans pass and fail"
    return dict(result, band=band, reason=reason, missing=[])
