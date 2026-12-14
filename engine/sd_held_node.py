"""Static, fixed-action node table from independently reviewed base HB knots.

No held stability claim. Power is a diagnostic only. Do not extrapolate.
H2 archive SHA256: 46ae60ac57d31680b115b9563af60a8b9fd6ed6b400add56540529f39a9cad5e.
Review bundle SHA256: 5f3ab6e023d26a193e096d9faf1749a8ea564596ddff9a48faae2dc10ab4663d.
"""

from functools import lru_cache
from hashlib import sha256
from math import isfinite
from pathlib import Path

import numpy as np
from scipy.interpolate import BPoly

from .sd_populations import CoverageStop, _number, _old_family, family as join1

JLO, JHI = 90.38, 90.43
US = (1.02, 1.04, 1.06, 1.08, 1.10, 1.12, 1.14, 1.16, 1.18)
# Each bracket: (J60, E60, omega, fixed-J E_u, direct P at aperture 40,
# row index in stage2/rows/base{100u}.json, row label). No held-out J0 row.
_KNOTS = (
    ((89.62626205162607, 181.23758370490867, 1.927781952789267, 65.04282419309868, 0.0006992004683537956, 0, 'seed'), (90.43551669806516, 182.79683434105368, 1.9259229896847745, 65.57422237104242, 0.000756046576420951, 30, '60-0-trial')),
    ((89.2516337400395, 181.80651656132892, 1.9417684623172764, 64.33228999382982, 0.0007395311593096124, 0, 'seed'), (90.43660006397451, 184.10570436243995, 1.9390058886273913, 65.10531414284628, 0.0008301144245678784, 89, '40-0')),
    ((88.89282610895302, 182.38708270538933, 1.9556549452804806, 63.645094835883015, 0.0007803957945084605, 0, 'seed'), (90.43155369671624, 185.39334742721036, 1.9520152112196665, 64.64245683773379, 0.0009072511405947919, 31, '60-0-trial')),
    ((88.54886535453596, 182.97829981256803, 1.9694435175323006, 62.98003010238824, 0.0008217356270754133, 0, 'seed'), (90.4377448898583, 186.6938463925497, 1.9649124434917078, 64.1965111898138, 0.0009885587570472756, 145, '80-omega')),
    ((90.27048748966541, 187.6425524463813, 1.9781361861937603, 63.6491770908068, 0.001056955649401689, 1, 'back'), (90.43668239047574, 187.97125740747578, 1.9777423094122393, 63.75536255762904, 0.0010728730234457174, 143, '80-omega')),
    ((89.91731856690168, 188.20798886942634, 1.991734994247163, 62.99408205904933, 0.0011078483166433836, 1, 'back'), (90.43055300081272, 189.22983767129938, 1.99050181679234, 63.320034867387335, 0.0011612744284778898, 32, '60-0-trial')),
    ((89.57805604104976, 188.7835334449164, 2.0052418117148147, 62.3593379405761, 0.0011592794199169817, 1, 'back'), (90.4344451256191, 190.49979479616545, 2.003156614811765, 62.89997311060176, 0.0012563518521788919, 144, '80-omega')),
    ((89.25190687609185, 189.36839128716053, 2.0186584805413483, 61.74370687508622, 0.0012114215456343173, 1, 'back'), (90.43325932804511, 191.75124624923075, 2.0157442723901875, 62.485027661931326, 0.0013563168847604244, 149, '80-omega')),
)


@lru_cache(maxsize=1)
def identity():
    return sha256(Path(__file__).read_bytes()).hexdigest()


def _slice_jet(J, l, r):
    d = r[0] - l[0]
    t = (J - l[0]) / d
    slope = (r[1] - l[1]) / d
    b, c = 3*slope - 2*l[2] - r[2], l[2] + r[2] - 2*slope
    E = l[1] + d*t*(l[2] + t*(b + t*c))
    EJ = l[2] + t*(2*b + 3*t*c)
    Eu = l[3] + t*(r[3] - l[3])
    EuJ = (r[3] - l[3]) / d
    P = l[4] + t*(r[4] - l[4])
    return E, EJ, Eu, EuJ, P


@lru_cache(maxsize=64)
def _polynomial(J):
    E, w, Eu, P = _old_family(J, US[0])
    lower, middle, upper = (_old_family(J, u) for u in (.98, 1., 1.02))
    EuJ = 50*(0.5*lower[1] - 2*middle[1] + 1.5*upper[1])
    Euu = 2500*(lower[0] - 2*middle[0] + upper[0])
    EuuJ = 2500*(lower[1] - 2*middle[1] + upper[1])
    rows = np.array([(E,w,Eu,EuJ,P), *(_slice_jet(J,l,r) for l,r in _KNOTS)])
    first = rows[:,2:4]
    second = np.gradient(first,np.asarray(US),axis=0,edge_order=2)
    second[0] = Euu,EuuJ
    polys = BPoly.from_derivatives(US,np.stack([rows[:,:2],first,second],axis=1),extrapolate=False)
    return polys,rows[:,4]


def family(J, u):
    J,u = _number(J),_number(u)
    if u <= US[0]:
        return join1(J,u)
    bounds = tuple((name,v,span) for name,v,span in
                   (("u",u,(.98,US[-1])),("J",J,(JLO,JHI)))
                   if not span[0] <= v <= span[1])
    if bounds:
        raise CoverageStop(J,u,tuple((name,*span) for name,_,span in bounds))
    polys,power = _polynomial(J)
    E,EJ = map(float,polys(u))
    Eu = float(polys(u,nu=1)[0])
    P = float(np.interp(u,US,power))
    if min(E,EJ,P) <= 0 or not all(map(isfinite,(E,EJ,Eu,P))):
        raise ValueError("invalid P3 node table value")
    return E,EJ,Eu,P
