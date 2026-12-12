#!/usr/bin/env python3
"""Build effective_capture.py from effective.py by literal text substitution (PROPOSED, r7 Amendment 2).

Never imports or executes the code it rewrites. Each substitution must match exactly once.
Supersedes the r7 variant effective_capture_PROPOSED.py (3287bb41...).

Changes, and nothing else:
  1. capture_setup(r, sig) right after the sponge line: the actual runtime grid and sigma.
  2. capture_boundary(i, s, d, ps, pd, a, b) before the observer: each boundary's state and
     the cached forces at that boundary, before that boundary's step.
  3. if i==n: break  before the F2 line: stop straight after recording the last boundary,
     so the run takes exactly n steps and never a step n+1.
  4. capture_drift(i, ps, pd) after both first half-kicks and before either drift: the
     actual drift velocities of step i -> i+1.
The hooks are injected through the exec namespace, like cos_phase, sin_phase and omega_v.
"""
import hashlib
import os
import sys

EFFECTIVE_SHA256 = "a8666c743f5dc90a22a4e7468a71c6a42a9e0ccb05516ceee0810e5d3afffa8d"

SUBS = (
    ("    sig=0.3*np.clip((r-sponge)/30,0,1)**2\n",
     "    sig=0.3*np.clip((r-sponge)/30,0,1)**2\n"
     "    capture_setup(r,sig)\n"),
    ("        if i%re==0: observe(i*dt,r,s,d,ps,pd)\n",
     "        capture_boundary(i,s,d,ps,pd,a,b)\n"
     "        if i%re==0: observe(i*dt,r,s,d,ps,pd)\n"),
    ("        F2+=np.array(ff2(s,d,ps,pd))*dt\n",
     "        if i==n: break\n"
     "        F2+=np.array(ff2(s,d,ps,pd))*dt\n"),
    ("        ps+=0.5*dt*a;pd+=0.5*dt*b;s+=dt*ps;",
     "        ps+=0.5*dt*a;pd+=0.5*dt*b;capture_drift(i,ps,pd);s+=dt*ps;"),
)


def build(src_text):
    if hashlib.sha256(src_text.encode()).hexdigest() != EFFECTIVE_SHA256:
        raise SystemExit("effective.py sha256 mismatch")
    out = src_text
    for old, new in SUBS:
        if out.count(old) != 1:
            raise SystemExit("substitution not unique: %r" % old)
        out = out.replace(old, new)
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    src = os.path.join(here, "..", "effective.py")
    dst = os.path.join(here, "effective_capture.py")
    with open(src, encoding="utf-8") as f:
        text = build(f.read())
    with open(dst, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    print(hashlib.sha256(text.encode()).hexdigest(), len(text.encode()), dst)


if __name__ == "__main__":
    sys.exit(main())
