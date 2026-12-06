import sys; sys.argv=['x','1e-11']
import importlib.util, math
spec=importlib.util.spec_from_file_location('m','lstar1.py')
src=open('lstar1.py').read().split('out = dict')[0]
exec(src)
for x0 in (1.5,2.0,2.5):
    for g in (3.80,3.85,3.858,3.860,3.87,3.95):
        r=run(g,x0); print(x0,g,r['ringing'],r['zero_crossings'],round(r['efolds'],2),round(r['H_ej'],4),round(r['t_ej'],2),round(r['x_ej'],3))
