import json, numpy as np

d = json.load(open('data/data2.json'))

def pca(flat):
    P = np.array(flat).reshape(-1, 3)
    P = P - P.mean(0)
    _, _, Vt = np.linalg.svd(P, full_matrices=False)
    if np.linalg.det(Vt) < 0: Vt[2] *= -1
    return (P @ Vt.T).ravel().tolist()

d['stereo']['coords'] = pca(d['stereo']['coords'])
d['elec']['coords'] = pca(d['elec']['coords'])
d['reactivity']['coords'] = pca(d['reactivity']['coords'])
d['spectra2']['anthracene']['coords'] = pca(d['spectra2']['anthracene']['coords'])
d['abinitio']['cisd']['coords'] = pca(d['abinitio']['cisd']['coords'])

# Print key summaries so we verify exact numbers
print("STEREO:", d['stereo']['analysis'])
print("SMIRKS:", d['stereo']['smirks'])
print("UHF O2:", {k: d['abinitio']['uhf'][k] for k in ['total_energy', 's2_expectation', 'spin_contamination', 'gap_ev', 'ms']})
print("ROHF O2:", {k: d['abinitio']['rohf'][k] for k in ['total_energy', 's2_expectation', 'spin_contamination', 'gap_ev', 'ms']})
print("CISD CH2O:", {k: d['abinitio']['cisd'][k] for k in ['scf_energy', 'correlation_energy', 'n_csfs', 'ms']})
print("CISD exc:", d['abinitio']['cisd']['excitations'][:3])
print("DIPOLE Caf:", d['elec']['dipole'])
print("UFF bd:", d['ff']['uff'])
print("MMFF94 bd:", d['ff']['mmff94'])
print("OPT EHT steps:", d['ff']['opt_eht']['n_steps'], "energies[:4]:", d['ff']['opt_eht']['energies'][:4], "energies[-2:]:", d['ff']['opt_eht']['energies'][-2:])
print("PKA:", d['reactivity']['pka'])
print("SOLV water:", {k: v for k, v in d['solvation']['water'].items() if k not in ('born_radii', 'charges')})
print("SOLV chcl3:", {k: v for k, v in d['solvation']['chloroform'].items() if k not in ('born_radii', 'charges')})
print("SOLV benz:", {k: v for k, v in d['solvation']['benzene'].items() if k not in ('born_radii', 'charges')})
print("FLUOR:", {k: v for k, v in d['spectra2']['fluorescence'].items() if k not in ('wavelengths_nm', 'energies_ev', 'intensity', 'notes')})
print("NMR13C peaks:", d['spectra2']['nmr13c']['peaks'])
print("NEB images[0]:", d['dynamics']['neb']['images'][0].keys() if isinstance(d['dynamics']['neb']['images'][0], dict) else d['dynamics']['neb']['images'][0])
print("NEB energies:", [round(im['energy'], 3) if isinstance(im, dict) and 'energy' in im else im for im in d['dynamics']['neb']['images']])
print("MD frames[0]:", d['dynamics']['md']['frames'][0])
print("OPES:", d['dynamics']['opes'])
print("HAPTICITY:", d['hapticity']['result'])
print("WHIM:", {k: d['ml2']['whim'][k] for k in ['anisotropy', 'total_spread', 'kurtosis', 'ms']})
print("CONFORMAL:", d['ml2']['conformal'])

# Trim heavy arrays we don't need in JS
for k in ['alpha_coefficients', 'beta_coefficients']:
    d['abinitio']['uhf'].pop(k, None)
    d['abinitio']['rohf'].pop(k, None)
d['ff']['opt_eht'].pop('positions', None)
for s in ['water', 'chloroform', 'benzene']:
    d['solvation'][s].pop('born_radii', None)
    d['solvation'][s].pop('charges', None)

open('data/data2.js', 'w').write('window.D=' + json.dumps(d) + ';')
print("WROTE data/data2.js", len(open('data/data2.js').read()))
