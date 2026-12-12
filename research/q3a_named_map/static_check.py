"""Static checks for research/q3a_named_map (the only thing run at build time).

compile every file, import every module without calling run()/main(), compile (not execute) the
extracted reader text and every mutation of it, compile the whole reader module under each
three-tick mutation, and scan for undefined global names. No control is executed.
"""
import builtins
import importlib
import os
import py_compile
import symtable
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
FILES = ["base.py", "named_map.py", "d_flux.py", "three_tick.py", "run_named_map_controls.py",
         "static_check.py"]


def undefined(src, name, extra=()):
    top = symtable.symtable(src, name, "exec")
    defined = set(dir(builtins)) | set(extra) | {"__file__", "__name__"} | {s.get_name() for s in top.get_symbols()
                                                 if s.is_assigned() or s.is_imported()}
    bad = set()

    def walk(t):
        for s in t.get_symbols():
            if s.is_referenced() and (s.is_global() or t is top) and not (
                    s.is_assigned() and t is top) and s.get_name() not in defined:
                if not (s.is_local() and t is not top):
                    bad.add(s.get_name())
        for c in t.get_children():
            walk(c)
    walk(top)
    return sorted(bad)


def main():
    probs = []
    for f in FILES:
        py_compile.compile(os.path.join(HERE, f), doraise=True)
        src = open(os.path.join(HERE, f)).read()
        u = undefined(src, f)
        if u:
            probs.append("%s undefined %s" % (f, u))
    for m in ("base", "named_map", "d_flux", "three_tick", "run_named_map_controls"):
        importlib.import_module(m)
    import base
    import named_map
    import three_tick
    ns_names = ("Q", "dr", "c", "pi", "Jmax", "MUT_EPS")
    texts = {"intact": base.extract_code()}
    for k, muts in named_map.MUTATIONS.items():
        texts[k] = base.extract_code(muts)
    for k, code in texts.items():
        compile(code, "<extract %s>" % k, "exec")
        u = undefined(code, k, ns_names)
        if u:
            probs.append("extract %s undefined %s" % (k, u))
    src = base.reader_source()
    for k, muts in three_tick.READER_MUTATIONS.items():
        compile(base.apply_mutations(src, muts), "<reader %s>" % k, "exec")
    print("static checks:", "OK" if not probs else probs)
    print("compiled extract variants:", sorted(texts), "reader variants:",
          sorted(three_tick.READER_MUTATIONS))
    sys.exit(1 if probs else 0)


if __name__ == "__main__":
    main()
