"""Oracle for HF-3c/MINIX: PySCF RHF with Grimme's minix.txt, Cartesian d.

Usage: oracle_minix_pyscf.py PATH_TO_minix.txt OUT.json
Writes tests/fixtures/validation/hf3c_minix_pyscf.json (pass that path as OUT).
"""
import json, re, sys
from pyscf import gto, scf
src=open(sys.argv[1]).read().splitlines()
def block(sym):
    out=[];on=False;cur=None
    for l in src:
        s=l.strip()
        if s==f"{sym} minix": on=True; continue
        if on and (s=='*' and out and cur is None): pass
        if on and re.match(r'^[a-z]+ minix$',s): break
        if not on or not s or s.startswith('#') or s=='*': continue
        m=re.match(r'^(\d+)\s+([spd])$',s)
        if m: out.append([m.group(2).upper(),[]]); continue
        a,c=s.split(); out[-1][1].append((float(a),float(c)))
    return [(k,v) for k,v in out]
basis={}
for e in ['h','c','n','o','f','p','s','cl']:
    basis[e.capitalize()]=[[ {'S':0,'P':1,'D':2}[k], *prims] for k,prims in block(e)]
mols={
 'water':"O 0 0 0.117; H 0 0.757 -0.469; H 0 -0.757 -0.469",
 'methane':"C 0 0 0; H 0.629 0.629 0.629; H -0.629 -0.629 0.629; H -0.629 0.629 -0.629; H 0.629 -0.629 -0.629",
 'h2s':"S 0 0 0.103; H 0 0.962 -0.824; H 0 -0.962 -0.824",
 'hcl':"Cl 0 0 0; H 0 0 1.275",
 'ph3':"P 0 0 0.12; H 0 1.19 -0.67; H 1.03 -0.595 -0.67; H -1.03 -0.595 -0.67",
 'hf':"F 0 0 0; H 0 0 0.917",
 'ammonia':"N 0 0 0.116; H 0 0.939 -0.272; H 0.813 -0.47 -0.272; H -0.813 -0.47 -0.272",
}
res={}
for k,a in mols.items():
    mol=gto.M(atom=a,basis=basis,cart=True,unit='Angstrom',verbose=0)
    mf=scf.RHF(mol); mf.conv_tol=1e-11; mf.run()
    res[k]={'atom':a,'n_basis':mol.nao,'e_rhf':mf.e_tot,'converged':bool(mf.converged)}
    print(k,mol.nao,mf.e_tot,mf.converged)
json.dump({'reference':'PySCF RHF, MINIX (Grimme minix.txt), Cartesian d','molecules':res},open(sys.argv[2],'w'),indent=1)
