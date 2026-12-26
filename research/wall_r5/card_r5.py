"""New detached wall-card specification. R4 evidence remains FAIL.
R=12 and flat pulse/clock unchanged; packet start moved inward by 0.30 to give
coarse exclusion guard margin, before any motion. Direct 1:1 joined chart.
No claim comparing DOF ratios. Physical time only on qualified repository host.
"""
import wall_pins as P
import numpy as np
PACKETS_R=np.array([2.85,3.35])
PACKETS_P=np.zeros(2)
ROSTER=tuple((arm,n,per) for arm in P.ARMS for n,per in P.LADDER)
# New weak residuals have different units than r4 point residuals. Caps
# predeclared from exact-sample full-path spatial witness and old raw caps.
# No subtraction of a manufactured interpolation error from actual residual.
HCM_CAP=np.array([1e-7,1e-7,1e-8]) # all Curved meshes; raw transformed units
HCM_FLOOR=1e-13
JUMP_CAP=1e-6
GAUSS_CHECK=1e-10
REPLAY_CAP=2e-10
WEAK_RATE_CAP=1e-5 # at 256 only; 13.8x largest prior exact-sampled rate
WEAK_PREFIX_CAP=1e-6 # at 256 only; >16x largest prior exact-sampled prefix
WEAK_FLOOR=1e-10
VOLUME_RATE_CAP=1e-6
VOLUME_PREFIX_CAP=1e-7
VOLUME_FLOOR=1e-10
ORDER_MIN=2.
RAW_BEND_CAP=1e-12
RAW_REPLAY_CAP=1e-13
# All meshes, both collars and weights: full prefix ledger and hard guards.
# Exact A profile/flux/phase and curved wall ledger retain r4 caps.
# Order gates above floor: A flux/profile/phase and worst phi weak rate/prefix
# separately for both collars/weights; B/Curved each phi,S,D weak rate/prefix,
# volume rate/prefix; Curved H/C/M and ledger. If coarse refuses, whole card
# not passed; no retry/omission. Limits not continuum point tolerances.
