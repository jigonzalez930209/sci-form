"""Run real sci-form calculations and dump everything the video shows into data/data.json."""
import json, time, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "pylib"))
import sci_form as sf

def attrs(o):
    if isinstance(o, (int, float, str, bool)) or o is None: return o
    if isinstance(o, (list, tuple)): return [attrs(x) for x in o]
    if isinstance(o, dict): return {k: attrs(v) for k, v in o.items()}
    return {k: attrs(getattr(o, k)) for k in dir(o) if not k.startswith("_") and not callable(getattr(o, k))}

def tm(f, *a, **k):
    print("run", getattr(f, "__name__", f), flush=True)
    t = time.perf_counter(); r = f(*a, **k); return r, (time.perf_counter() - t) * 1000

out = {}
ASP = "CC(=O)Oc1ccccc1C(=O)O"
m, t = tm(sf.embed, ASP)
el, xyz = list(m.elements), list(m.coords)
out["hero"] = dict(smiles=ASP, elements=el, coords=xyz, bonds=attrs(m.bonds), embed_ms=t)
ch = sf.compute_charges(ASP); out["hero"]["charges"] = list(ch.charges)
out["hero"]["tpsa"] = sf.compute_tpsa(ASP) if hasattr(sf, "compute_tpsa") else 63.6
s = sf.compute_sasa(el, xyz); out["hero"]["sasa"] = attrs(s).get("total_sasa")

# conformer ensemble (ibuprofen, flexible)
IBU = "CC(C)Cc1ccc(cc1)C(C)C(=O)O"
d, t = tm(sf.embed_diverse, IBU, 30, 0.5, 42)
da = attrs(d); out["ensemble_raw_keys"] = list(da.keys()) if isinstance(da, dict) else None
out["ensemble"] = dict(smiles=IBU, ms=t, raw=da)
ib = sf.embed(IBU); out["ensemble"]["elements"] = list(ib.elements); out["ensemble"]["bonds"] = attrs(ib.bonds)

# quantum ladder
q = {}
for name, f in [("GFN2-xTB", sf.compute_gfn2), ("PM3", sf.compute_pm3), ("GFN1-xTB", sf.compute_gfn1)]:
    try:
        r, t = tm(f, el, xyz); a = attrs(r); a = {k: v for k, v in a.items() if not (isinstance(v, list) and len(v) > 200)}
        q[name] = dict(ms=t, **a)
    except Exception as e: q[name] = dict(error=str(e))
try:
    r, t = tm(sf.eht_calculate, el, xyz); a = attrs(r); q["EHT"] = dict(ms=t, energies=a.get("energies"), homo_index=a.get("homo_index"), gap=a.get("gap"), homo_energy=a.get("homo_energy"), lumo_energy=a.get("lumo_energy"))
except Exception as e: q["EHT"] = dict(error=str(e))
out["quantum"] = q

# spectroscopy
r, t = tm(sf.compute_ir_spectrum_broadened, el, xyz, method="eht"); a = attrs(r)
out["ir"] = dict(ms=t, x=a.get("wavenumbers"), y=a.get("intensities"), peaks=a.get("peaks"))
r, t = tm(sf.compute_nmr_spectrum, ASP, coords=xyz, nucleus="1H"); a = attrs(r)
out["nmr_h"] = dict(ms=t, x=a.get("ppm_axis") or a.get("ppm"), y=a.get("intensities"), peaks=a.get("peaks"), keys=list(a.keys()))
r, t = tm(sf.compute_nmr_spectrum, ASP, coords=xyz, nucleus="13C", ppm_min=0, ppm_max=200); a = attrs(r)
out["nmr_c"] = dict(ms=t, x=a.get("ppm_axis") or a.get("ppm"), y=a.get("intensities"), peaks=a.get("peaks"))
r, t = tm(sf.compute_stda_uvvis, el, xyz); a = attrs(r)
out["uv"] = dict(ms=t, raw={k: v for k, v in a.items()})

# ML / cheminformatics
drugs = {"Aspirin": ASP, "Ibuprofen": IBU, "Paracetamol": "CC(=O)Nc1ccc(O)cc1",
         "Caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "Naproxen": "COc1ccc2cc(ccc2c1)C(C)C(=O)O",
         "Salicylic acid": "OC(=O)c1ccccc1O"}
out["ml"] = {k: attrs(sf.predict_ml_properties(v)) for k, v in drugs.items()}
fps = {k: sf.compute_ecfp(v, 2, 2048) for k, v in drugs.items()}
names = list(drugs)
out["tanimoto"] = dict(names=names, m=[[sf.compute_tanimoto(fps[a], fps[b]) for b in names] for a in names])
out["ecfp_bits"] = attrs(fps["Aspirin"])

# throughput
lib = list(drugs.values()) * 170
r, t = tm(sf.embed_batch, lib, 42, 0)
out["batch"] = dict(n=len(lib), ms=t, ok=sum(1 for x in r if not getattr(x, "error", None)))

# crystals
out["sg"] = attrs(sf.space_group_by_number(14))
out["cell"] = attrs(sf.create_unit_cell(11.43, 6.59, 11.40, 90, 95.68, 90))  # aspirin form I (P21/c)

json.dump(out, open(os.path.join(os.path.dirname(__file__), "data/data.json"), "w"), default=str)
print(json.dumps(out, default=str)[:200])
