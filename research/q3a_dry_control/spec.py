"""Q3a dry-control fixture: frozen specification (constants only, no logic).

Declaration: Drive 15tIfRo8JBzSHcVHXUtWvolJsaingv_zg (DECLARATION r1, Wright, 2026-12-12),
under Q3a procedure r3 (Drive 1b_ZxVpm5uaoI6if0t3dqQbhaowGBNViJoaL3V5e8QWo),
Amendment 1 (Drive 19anUkeTKQkQXnxIhVsTIpmSto2frWrVn) and Amendment 2
(Drive 1Pz2aq8F0Qo4KwfXI0hp_P5PFlfhqBFDE).

Every module of the fixture reads its constants from here. Readers convert these
binary64 values to exact rationals with fractions.Fraction(float).
"""
import math

EVO_SHA256 = "96bf3bbf104f34a4739820f30a01c7330944f008654256577930b60f4934824c"

# Pinned binary64 bit patterns (declaration Sec 1).
DR_HEX = "0x1.999999999999ap-5"      # 0.05
H_HEX = "0x1.999999999999ap-6"       # 0.025 (dt)
C_HEX = "0x1.6a09e667f3bcdp+0"       # sqrt(2)
PI_HEX = "0x1.921fb54442d18p+1"      # pi
RMAX = 120.0                         # evo.py run() default

DR = float.fromhex(DR_HEX)
H = float.fromhex(H_HEX)
C = float.fromhex(C_HEX)
PI = float.fromhex(PI_HEX)

N_CELLS = 2400                       # int(round(RMAX/DR)) in evo.py
N_STEPS = 40                         # N_s, frozen (declaration Sec 1)
FACES = (300, 800)                   # scored faces J, L = J-1
TUBE_MAX = 802                       # cells 0..802 used by the readers

# Uniform initial data (declaration Sec 1).
S0 = -0.0375
PS0 = 0.164
PD0 = 0.0
# D0 = sqrt(2) computed as numpy computes it in evo.py (np.sqrt(2)); checked equal to C.

# A2 C1 floors on the omitted storage.
F_FLOOR = {300: "0.0094247", 800: "0.0251327"}

# Declaration Sec 2 / Sec 3 predeclared end-state values (paper, before execution).
S_END_LO = "0.0856685"   # minus 1e-8 rounding allowance, see S_ROUND
S_END_HI = "0.0947139"
S_ROUND = "1e-8"


def check_constants():
    """Return a list of problems with the pinned constants (empty if fine)."""
    probs = []
    if float.hex(DR) != DR_HEX or DR != 0.05:
        probs.append("dr pin")
    if float.hex(H) != H_HEX or H != 0.025:
        probs.append("h pin")
    if C != math.sqrt(2.0):
        probs.append("c pin")
    if PI != math.pi:
        probs.append("pi pin")
    if int(round(RMAX / DR)) != N_CELLS:
        probs.append("grid size")
    return probs

# Runtime gate (DECLARATION r1 Amendment D-3: host = this thread's own container, his words 2026-12-12
# 18:33:50Z "Ok let's use yours"; replaces D-1's EPYC). Checked before the first physics step.
HOST_CPU_MODEL = "Intel(R) Xeon(R) Processor @ 2.10GHz"      # exact /proc/cpuinfo model name
HOST_CPU_FLAGS = ("fma", "avx2", "avx512f", "avx512dq", "avx512cd", "avx512bw", "avx512vl")
HOST_GLIBC = "2.39"
PY_VERSION = "3.13.18"
NUMPY_VERSION = "2.5.3"
THREAD_ENV = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
POW_ULP_MAX = 4          # declaration Sec 2c assumption for x**3 (pow within 4 ulp)
