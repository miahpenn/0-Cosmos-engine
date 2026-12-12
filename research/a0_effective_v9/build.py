"""Build the effective v9 step/ghost source by text substitution only (no exec, no import of archive code)."""
import hashlib, sys, json
evo_path, out_dir = sys.argv[1], sys.argv[2]
evo = open(evo_path, 'rb').read()
assert hashlib.sha256(evo).hexdigest() == '96bf3bbf104f34a4739820f30a01c7330944f008654256577930b60f4934824c'
evo = evo.decode()
# Substitutions copied literally from run_hb2.py (e01f548c...) load_functions(outgoing_d=True).
old = 'sig=np.where(r>rmax-30,0.3*((r-(rmax-30))/30)**2,0.0)'
assert evo.count(old) == 1
evo = evo.replace('T,rmax=120.0):','T,rmax,sponge,observe):')
evo = evo.replace(old,'sig=0.3*np.clip((r-sponge)/30,0,1)**2')
marker='        if i%re==0: rows.append'
assert evo.count(marker) == 1
evo=evo.replace(marker,'        if i%re==0: observe(i*dt,r,s,d,ps,pd)\n'+marker)
evo=evo.replace('def lap(f,bg=0.0):','def lap(f,bg=0.0,velocity=None):')
old_ghost='q=r*f;e=np.concatenate(([-q[0]],q,[(r[-1]+dr)*bg]))'
new_ghost=(
    'q=r*f; ghost=(r[-1]+dr)*bg; '
    'ghost=ghost if velocity is None else ghost + '
    'cos_phase*r[-1]*(f[-1]-bg) - sin_phase*r[-1]*velocity[-1]/omega_v; '
    'e=np.concatenate(([-q[0]],q,[ghost]))'
)
assert evo.count(old_ghost) == 1
evo=evo.replace(old_ghost,new_ghost).replace('lap(d,np.sqrt(2))','lap(d,np.sqrt(2),pd)')
b = evo.encode()
open(out_dir+'/effective.py','wb').write(b)
print('effective.py', hashlib.sha256(b).hexdigest(), len(b))
