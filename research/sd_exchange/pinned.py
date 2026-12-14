"""Read-only verified source loader. No checkout writes or package initializers."""
import hashlib, json, sys, types
from pathlib import Path

PIN = '6ea3ea990c851671cadc4fbd48717ca05d394af7'
here = Path(__file__).resolve().parent
pins = json.loads((here / 'pins.json').read_text())
root = Path(sys.argv[1]) if len(sys.argv)>1 else here.parent / 'engine'

def load_sources():
    data = {}
    for name, expected in pins.items():
        raw = (root / (name+'.py')).read_bytes()
        if hashlib.sha1(b'blob %d\0'%len(raw)+raw).hexdigest()!=expected:
            raise RuntimeError('Git blob mismatch '+name)
        data[name] = raw
    pkg = types.ModuleType('_sd_snapshot')
    pkg.__path__ = []
    sys.modules[pkg.__name__] = pkg
    for name in ('model_constants','valencia','matter_system','matter_rhs','scalar_system','cosmos'):
        module = types.ModuleType(pkg.__name__+'.'+name)
        module.__package__ = pkg.__name__
        sys.modules[module.__name__] = module
        setattr(pkg,name,module)
        exec(compile(data[name],str(root/(name+'.py')),'exec'),module.__dict__)
    return pkg
