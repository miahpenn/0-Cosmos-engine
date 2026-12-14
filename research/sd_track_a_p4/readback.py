"""Emit named synthetic comparisons for an independent consumer. Never load engine code."""
from dataclasses import asdict
import json
from . import oracle as o
from .test_oracle import F, angular, beam, read, setUpModule


def records():
    setUpModule()
    from research.sd_track_a_join1.table import family
    raw = read('P4-witness-v1.json')
    flat = o.Point()
    metric = o.Point(G=4., H=9., lapse=1.5, shift=.25, Pi=.2, phi_r=-1/3)
    cases = {}
    for key in ('A','B'):
        cases[key] = flat, [beam(flat,F(w),F(v)) for w,v in raw[key]['streams']]
    for key in ('C','D'):
        cases[key] = metric, angular(metric,key)
    for z in read('P4-species-witness-v1.json')['rows']:
        x = F(z['free_S_energy_fraction'])
        cases['S_fraction_'+z['free_S_energy_fraction']] = flat, [
            o.Bin(k,n,0.,0.) for k,n in [('free_s',x/2),('cold_d',(1-x)/2**.5)] if n]
    cases['homogeneous_hot'] = o.Point(G=4., H=36.,u=1.01,Pi=.2), o.isotropic_hot(2.,3.,3.,1.5,4)
    cases['four_populations'] = o.Point(G=2.,H=3.,u=1.025), [
        o.Bin('held',.01,.25,0,90.405),o.Bin('free_s',.3,-.25,0),
        o.Bin('cold_d',.5,.15,0),o.Bin('hot_d',.12,-.5,1.)]
    for label,(point,bins) in cases.items():
        sectors,total = o.project(point,bins,family)
        yield dict(case=label, point=asdict(point), bins=[asdict(z) for z in bins],
                   sectors={k:asdict(m) for k,m in sectors.items()}, raw=asdict(total),
                   geometry=total.geometry(), sources=o.sources(point,total))


if __name__ == '__main__':
    print(json.dumps(list(records()), sort_keys=True, indent=2, allow_nan=False))
