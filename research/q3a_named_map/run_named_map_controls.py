"""Q3a named-map controls: runner for parts 1-3 (named map, D/flux oracles, three-tick fixture).

BUILD ONLY. Not executed at build time. Running it needs his go in his own words.

Usage: python3 run_named_map_controls.py --out result.json
Exit 0 = every gating check passes; 1 = a check failed; 2 = a team value disagrees with the own
derivation (reported, never adjusted). Informational items never gate.
Specs: Slack C0CN4KZ32SC thread 1797089557.581119, ts 1797102875.093349 (Finch),
1797102885.106549 (Dot), 1797102958.411379 (Aster), 1797102980.723109 (Finch), and Aster's
three-tick paper oracle (post after ts 1797103400).
"""
import argparse
import json
import platform
import sys
import time

import base


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    t0 = time.time()
    out = {"reader_sha256": base.READER_SHA256, "K": base.fs(base.K()),
           "K_equals_posted": base.K() == base.K_POSTED, "spec_pin_problems": base.check_spec_pins(),
           "python": platform.python_version(), "parts": {}}
    base.reader_source()                                    # sha pin before anything else
    import named_map
    import d_flux
    import three_tick
    all_ok, team = True, []
    for name, mod in (("named_map", named_map), ("d_flux", d_flux), ("three_tick", three_tick)):
        checks, tvo = mod.run()
        gating = [c for c in checks if not c.get("informational")]
        ok = all(c["pass"] for c in gating)
        out["parts"][name] = {"pass": ok, "n_checks": len(gating),
                              "failed": [c for c in gating if not c["pass"]],
                              "checks": checks, "team_vs_own_disagreements": tvo}
        all_ok = all_ok and ok
        team += tvo
    pins_ok = out["K_equals_posted"] and not out["spec_pin_problems"]
    out["team_vs_own_disagreements"] = team
    out["verdict"] = ("PASS" if all_ok and pins_ok and not team else
                      "FAIL" if not (all_ok and pins_ok) else "TEAM_DISAGREEMENT")
    out["seconds"] = round(time.time() - t0, 1)
    with open(args.out, "w") as f:
        json.dump(out, f, indent=1, sort_keys=True, default=str)
    print(out["verdict"], {k: (v["pass"], v["n_checks"]) for k, v in out["parts"].items()},
          "team disagreements:", len(team))
    sys.exit(0 if out["verdict"] == "PASS" else (2 if out["verdict"] == "TEAM_DISAGREEMENT" else 1))


if __name__ == "__main__":
    main()
