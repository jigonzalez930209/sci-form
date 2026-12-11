import json, numpy as np
d = json.load(open('data/data.json'))
def pca(flat):
    P = np.array(flat).reshape(-1, 3); P = P - P.mean(0)
    _, _, Vt = np.linalg.svd(P, full_matrices=False)
    if np.linalg.det(Vt) < 0: Vt[2] *= -1
    return (P @ Vt.T).ravel().tolist()
d['hero']['coords'] = pca(d['hero']['coords'])
e = d['ensemble']; raw = e['raw']
raw[0]['coords'] = pca(raw[0]['coords'])
print('ensemble item keys', list(raw[0].keys()))
confs = [np.array(r['coords']).reshape(-1, 3) for r in raw if r.get('coords')]
def kabsch(P, Q):
    P = P - P.mean(0); Q = Q - Q.mean(0)
    U, S, Vt = np.linalg.svd(P.T @ Q); dd = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1, 1, dd]) @ Vt; return P @ R
ref = confs[0] - confs[0].mean(0)
al = [kabsch(c, ref) for c in confs]
# keep distinct ones (RMSD > 0.5) for the visual, cap 12
keep = []
for c in al:
    if all(np.sqrt(((c - k) ** 2).sum(1).mean()) > 0.5 for k in keep): keep.append(c)
e['confs'] = [k.ravel().tolist() for k in keep[:12]]; e['n_attempts'] = 30; e['n_unique'] = len(keep)
del e['raw']
print('unique', len(keep))
q = d['quantum']; ql = []
for n in ['PM3', 'GFN1-xTB', 'GFN2-xTB']:
    m = q[n]; oe = m['orbital_energies']; no = m['n_electrons'] // 2
    extra = f"ΔHf = {m['heat_of_formation']:.1f} kcal/mol" if n == 'PM3' else f"{m['scc_iterations']} SCC iterations"
    ql.append(dict(name=n, occ=oe[:no], virt=oe[no:], homo=oe[no - 1], lumo=oe[no], gap=oe[no] - oe[no - 1], ms=m['ms'], extra=extra))
d['quantum_list'] = ql; del d['quantum']
pk = sorted(d['ir']['peaks'], key=lambda p: -p['ir_intensity'])[:5]
print([(round(p['frequency_cm1']), p['assignment']) for p in pk])
d['ir']['labels'] = []
print(d['nmr_h']['peaks'])
d['nmr_h']['labels'] = [dict(ppm=p['shift_ppm'], label=f"{p['shift_ppm']:.1f}") for p in d['nmr_h']['peaks']]
u = d['uv']['raw']; xs, ys = [], []
for w, a in zip(u['wavelengths_nm'], u['absorptivity']):
    if 160 <= w <= 400: xs.append(w); ys.append(a)
o = np.argsort(xs); d['uv'] = dict(ms=d['uv']['ms'], x=[xs[i] for i in o], y=[ys[i] for i in o], ticks=[200, 250, 300, 350, 400])
d['ecfp_on'] = d['ecfp_bits']['on_bits']; del d['ecfp_bits']
d['cell_vectors'] = d['cell']['lattice']
open('data/data.js', 'w').write('window.D=' + json.dumps(d) + ';')
