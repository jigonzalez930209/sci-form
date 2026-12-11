"""Run real sci-form calculations for Video 2 (advanced capabilities, no MOFs) and save to data/data2.json."""
import json, time, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "pylib"))
import sci_form as sf

def attrs(o):
    if isinstance(o, (int, float, str, bool)) or o is None: return o
    if isinstance(o, (list, tuple)): return [attrs(x) for x in o]
    if isinstance(o, dict): return {k: attrs(v) for k, v in o.items()}
    return {k: attrs(getattr(o, k)) for k in dir(o) if not k.startswith("_") and not callable(getattr(o, k))}

def wrap(ms, r):
    a = attrs(r)
    return dict(ms=ms, **a) if isinstance(a, dict) else dict(ms=ms, data=a)

def tm(f, *a, **k):
    print("run", getattr(f, "__name__", f), flush=True)
    t = time.perf_counter(); r = f(*a, **k); return r, (time.perf_counter() - t) * 1000

out = {}

# 1. Stereochemistry, SSSR & SMIRKS
STEREO_SM = "C/C=C/[C@@H](C)C(=O)O"  # (E)-2-methyl-3-pentenoic acid (1 E/Z, 1 R/S)
m_st, t = tm(sf.embed, STEREO_SM)
st_res, st_ms = tm(sf.analyze_stereo, STEREO_SM, coords=list(m_st.coords))
sssr_res, sssr_ms = tm(sf.compute_sssr, "CC(=O)Oc1ccccc1C(=O)O")
smirks_res, smirks_ms = tm(sf.apply_smirks, "[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O-]", "CC(=O)Oc1ccccc1C(=O)O")
out["stereo"] = dict(
    smiles=STEREO_SM, elements=list(m_st.elements), coords=list(m_st.coords), bonds=attrs(m_st.bonds),
    analysis=attrs(st_res), sssr=attrs(sssr_res), smirks=attrs(smirks_res)
)

# 2. Open-shell UHF / ROHF (triplet O2 & doublet methyl radical) + CISD (formaldehyde)
o2_el, o2_xyz = [8, 8], [0.0, 0.0, -0.605, 0.0, 0.0, 0.605]
uhf_o2, t_uhf = tm(sf.compute_uhf, o2_el, o2_xyz, 0, 3)
rohf_o2, t_rohf = tm(sf.compute_rohf, o2_el, o2_xyz, 0, 3)
ch2o = sf.embed("C=O")
cisd_res, t_cisd = tm(sf.compute_cisd, list(ch2o.elements), list(ch2o.coords), 5)
out["abinitio"] = dict(
    uhf=wrap(t_uhf, uhf_o2),
    rohf=wrap(t_rohf, rohf_o2),
    cisd=dict(elements=list(ch2o.elements), coords=list(ch2o.coords), bonds=attrs(ch2o.bonds), **wrap(t_cisd, cisd_res))
)

# 3. Population, Dipole, Bond Orders (on Caffeine - rich N/O/C heterocycles!)
CAF = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
m_caf, _ = tm(sf.embed, CAF)
el_c, xyz_c = list(m_caf.elements), list(m_caf.coords)
pop, t_pop = tm(sf.compute_population, el_c, xyz_c)
dip, t_dip = tm(sf.compute_dipole, el_c, xyz_c)
bo, t_bo = tm(sf.compute_bond_orders, el_c, xyz_c)
out["elec"] = dict(
    smiles=CAF, elements=el_c, coords=xyz_c, bonds=attrs(m_caf.bonds),
    population=wrap(t_pop, pop),
    dipole=wrap(t_dip, dip),
    bond_orders=wrap(t_bo, bo)
)

# 4. Force field breakdown (UFF vs MMFF94) + EHT Geometry Opt
ASP = "CC(=O)Oc1ccccc1C(=O)O"
m_asp, _ = tm(sf.embed, ASP)
el_a, xyz_a = list(m_asp.elements), list(m_asp.coords)
uff_bd, t_uff = tm(sf.compute_uff_energy_breakdown, ASP, xyz_a)
mmff_bd, t_mmff = tm(sf.compute_mmff94_energy_breakdown, ASP, xyz_a)
opt_eht, t_opt = tm(sf.optimize_geometry_eht, el_a, xyz_a, 40)
out["ff"] = dict(
    uff=wrap(t_uff, uff_bd),
    mmff94=wrap(t_mmff, mmff_bd),
    opt_eht=wrap(t_opt, opt_eht)
)

# 5. Reactivity: Fukui + Frontier + pKa (Paracetamol)
PARA = "CC(=O)Nc1ccc(O)cc1"
m_para, _ = tm(sf.embed, PARA)
el_p, xyz_p = list(m_para.elements), list(m_para.coords)
fukui, t_fuk = tm(sf.compute_fukui_descriptors, el_p, xyz_p)
front, t_fr = tm(sf.compute_frontier_descriptors, el_p, xyz_p)
pka, t_pka = tm(sf.compute_empirical_pka, PARA)
out["reactivity"] = dict(
    smiles=PARA, elements=el_p, coords=xyz_p, bonds=attrs(m_para.bonds),
    fukui=wrap(t_fuk, fukui),
    frontier=wrap(t_fr, front),
    pka=wrap(t_pka, pka)
)

# 6. Solvation (GB in Water vs Chloroform vs Benzene)
ch_asp = sf.compute_charges(ASP)
gb_h2o, t_gb = tm(sf.compute_gb_solvation, el_a, xyz_a, list(ch_asp.charges), 78.5)
gb_chcl3, _ = tm(sf.compute_gb_solvation, el_a, xyz_a, list(ch_asp.charges), 4.81)
gb_benz, _ = tm(sf.compute_gb_solvation, el_a, xyz_a, list(ch_asp.charges), 2.27)
out["solvation"] = dict(
    water=wrap(t_gb, gb_h2o),
    chloroform=attrs(gb_chcl3),
    benzene=attrs(gb_benz)
)

# 7. Fluorescence (Anthracene: c1ccc2cc3ccccc3cc2c1) + 13C NMR (Aspirin)
ANT = "c1ccc2cc3ccccc3cc2c1"
m_ant, _ = tm(sf.embed, ANT)
fl_res, t_fl = tm(sf.compute_fluorescence, list(m_ant.elements), list(m_ant.coords), 0.18, 1.0, 6.0, 400, 0.25)
nmr13, t_nmr13 = tm(sf.compute_nmr_spectrum, ASP, coords=xyz_a, nucleus="13C", gamma=0.5, ppm_min=0.0, ppm_max=200.0, n_points=800)
out["spectra2"] = dict(
    anthracene=dict(smiles=ANT, elements=list(m_ant.elements), coords=list(m_ant.coords), bonds=attrs(m_ant.bonds)),
    fluorescence=wrap(t_fl, fl_res),
    nmr13c=wrap(t_nmr13, nmr13)
)

# 8. NEB Reaction Path (Butane conformer rotation) + MD NVT + OPES
BUT = "CCCC"
m_b1, _ = tm(sf.embed, BUT, 42)
m_b2, _ = tm(sf.embed, BUT, 99)
neb_res, t_neb = tm(sf.compute_simplified_neb_path, BUT, list(m_b1.coords), list(m_b2.coords), 9, 40, 0.1, 0.01)
md_res, t_md = tm(sf.compute_md_trajectory_nvt, BUT, list(m_b1.coords), 120, 1.0, 42, 300.0, 50.0)
opes_cfg = json.dumps({"n_steps": 120, "dt_fs": 1.0, "temp_k": 300.0, "cv_atoms": [0, 1, 2, 3], "barrier_kj": 15.0})
try:
    opes_res, t_opes = tm(sf.run_uff_opes, BUT, list(m_b1.coords), opes_cfg)
    opes_d = wrap(t_opes, opes_res)
except Exception as e:
    opes_d = dict(error=str(e))
out["dynamics"] = dict(
    butane=dict(elements=list(m_b1.elements), bonds=attrs(m_b1.bonds)),
    neb=wrap(t_neb, neb_res),
    md=wrap(t_md, md_res),
    opes=opes_d
)

# 9. Hapticity (Ferrocene-like Fe + two Cp rings)
# Build clean ferrocene geometry: Fe at origin, two staggered Cp rings at z = +/- 1.65 A, R_Cp = 1.21 A
import math
fc_el = [26] + [6]*5 + [6]*5 + [1]*5 + [1]*5
fc_xyz = [0.0, 0.0, 0.0]
for z_sign, rot_off in [(1.0, 0.0), (-1.0, math.pi/5)]:
    for k in range(5):
        th = rot_off + 2*math.pi*k/5
        fc_xyz += [1.21*math.cos(th), 1.21*math.sin(th), z_sign*1.65]
for z_sign, rot_off in [(1.0, 0.0), (-1.0, math.pi/5)]:
    for k in range(5):
        th = rot_off + 2*math.pi*k/5
        fc_xyz += [2.29*math.cos(th), 2.29*math.sin(th), z_sign*1.65]
hap_res, t_hap = tm(sf.detect_hapticity, fc_el, fc_xyz)
out["hapticity"] = dict(ms=t_hap, elements=fc_el, coords=fc_xyz, result=attrs(hap_res))

# 10. 3D Descriptors (WHIM, RDF) + Conformal ML
whim_res, t_whim = tm(sf.compute_whim, el_a, xyz_a)
rdf_res, t_rdf = tm(sf.compute_rdf, el_a, xyz_a)
conf_res, t_conf = tm(sf.conformal_calibrate, [1.1, 2.0, 2.5, 0.8, 1.3, 3.1, 1.8, 2.2], [1.2, 1.9, 2.7, 0.7, 1.5, 2.9, 1.7, 2.4], 0.9)
out["ml2"] = dict(
    whim=wrap(t_whim, whim_res),
    rdf=wrap(t_rdf, rdf_res),
    conformal=wrap(t_conf, conf_res)
)

json.dump(out, open(os.path.join(os.path.dirname(__file__), "data/data2.json"), "w"), default=str)
print("SAVED data2.json", os.path.getsize(os.path.join(os.path.dirname(__file__), "data/data2.json")))
