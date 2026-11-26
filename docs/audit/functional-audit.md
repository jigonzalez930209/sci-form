# Functional audit

Review of every user-facing functionality: behaviour, documentation,
diagrams and cross-surface parity. Each row is checked one by one.

## Method

1. Run the catalogue example and inspect the output semantics.
2. Check edge cases and error paths.
3. Compare CLI, Rust/Python/WASM where the capability is exposed.
4. Read the API/algorithm page; add a diagram if the flow is not visible.
5. Fix defects at the owning layer and add a regression test.

## Inventory

- CLI commands: 120
- Audited: 120
- Pending: 0

## CLI catalogue

| ID | Command | Category | Docs | Status | Notes |
|---|---|---|---|---|---|
| CLI-001 | `embed` | Getting started | docs/algorithm/conformer-ensembles.md, docs/api/cli.md | PASS | CLI/Python/WASM paridad exacta (max diff 0.0), seed determinista, C-C 1.516 A, C-O 1.373 A, formatos JSON/XYZ/SDF; docs y diagrama Mermaid. |
| CLI-002 | `batch` | Getting started | docs/api/cli.md, docs/guide/cli.md | FIXED | Exit code era 0 con fallos parciales; ahora 1. Registros por molecula con error, stdin/fichero y XYZ/SDF verificados; docs actualizadas; test guide. |
| CLI-003 | `parse` | Getting started | docs/algorithm/cif-io.md, docs/api/cli.md | FIXED | C1CC (cierre de anillo abierto) se aceptaba; ahora error Unclosed ring closure. Radicales [H]/[O]/[OH] y O3 correctos; test guide. |
| CLI-004 | `info` | Getting started | docs/api/cli.md | FIXED | info mostraba 2.0.0 y una lista de features obsoleta; actualizado a 2.2.0 con GCMC, redes/kMC, sampling, active learning, Raman/VCD/ROA, XPS, EPR; docs alineadas. |
| CLI-005 | `canonical-smiles` | Structure & chemistry | docs/algorithm/canonical-smiles.md, docs/api/cli.md | PASS | Idempotente y estable al reordenar (C(F)(Cl)(Br)I/IC(Cl)(Br)F -> FC(Cl)(Br)I); [O]/[OH]/O=O[O] preservados; paridad CLI/Python; pagina canonica y diagrama anadidos. |
| CLI-006 | `sssr` | Structure & chemistry | docs/algorithm/rings-stereo.md, docs/api/cli.md | PASS | Naftaleno 2 anillos de 6 con carbonos fusionados en ambos; benceno 1x6; CCO 0; histograma y atom_ring_count coherentes; pagina rings-stereo y diagrama anadidos. |
| CLI-007 | `stereo` | Structure & chemistry | docs/algorithm/rings-stereo.md, docs/api/cli.md | PASS | Topologia: centro C(F)(Cl)(Br)I con prioridades I>Br>Cl>F y configuracion nula; con coordenadas tetraedricas devuelve S; E/Z y descriptores extra documentados; pagina rings-stereo. |
| CLI-008 | `charges` | Structure & chemistry | docs/algorithm/descriptors.md, docs/api/cli.md | FIXED | El default max_iter=6 nunca convergia (converged=false). Ahora max_iter=100 con parada temprana; etanol converge en 30 iteraciones, suma 0, O -0.397 e; F21 RDKit PASS; docs actualizadas. |
| CLI-009 | `charges-configured` | Structure & chemistry | docs/algorithm/descriptors.md, docs/api/cli.md | PASS | Configuracion explicita de max_iter/damping/tolerancia; max_iter=0 rechazado con exit 1; --max-iter 12 devuelve converged=false honesto; docs coherentes. |
| CLI-010 | `tpsa` | Structure & chemistry | docs/algorithm/descriptors.md, docs/api/cli.md | PASS | TPSA Ertl: etanol 20.23, benceno 0.00, acido acetico 37.30 A^2; pagina descriptors con metodo y tabla anadida. |
| CLI-011 | `ecfp` | Structure & chemistry | docs/algorithm/descriptors.md, docs/api/cli.md | PASS | ECFP radius/n_bits respetados (128/2), determinista, raw_features y on_bits; pagina descriptors con diagrama Morgan. |
| CLI-012 | `ecfp-batch` | Structure & chemistry | docs/algorithm/descriptors.md, docs/api/cli.md | PASS | Batch JSON en orden, mismas opciones radius/n_bits por registro, longitudes correctas. |
| CLI-013 | `tanimoto` | Structure & chemistry | docs/algorithm/descriptors.md, docs/api/cli.md | PASS | Identicos 1.000000, CCO/CCN 0.280000, simetrico; SMILES invalido exit 1; formula documentada. |
| CLI-014 | `rmsd` | Structure & chemistry | docs/algorithm/molecular-alignment.md, docs/api/cli.md | PASS | Traslacion 0.0, rotacion Kabsch correcta, longitudes distintas exit 1; pagina molecular-alignment con SVG. |
| CLI-015 | `embed-diverse` | Conformers | docs/algorithm/conformer-ensembles.md, docs/api/cli.md | FIXED | SMILES invalido devolvia [] y exit 0; ahora conserva errores por intento y CLI exit 1; n_conformers=0 y cutoff&lt;=0 rechazados; semilla determinista; 3 tests Rust + 2 guide; pagina conformer-ensembles y diagrama; WASM requiere base_seed bigint. |
| CLI-016 | `filter-diverse` | Conformers | docs/algorithm/conformer-ensembles.md, docs/api/cli.md | FIXED | Aceptaba longitudes distintas y cutoff 0; ahora exige misma longitud multiplo de 3, no vacio y cutoff>0; indices Butina correctos a cutoff 0.5/0.2; 2 tests guide; docs actualizadas. |
| CLI-017 | `ensemble` | Conformers | docs/algorithm/property-ensemble.md, docs/api/cli.md | FIXED | pKa_basico se asignaba a etanol (sin N) y la aromaticidad no llegaba a descriptores. Ahora exige N real y propaga flags aromaticos: etanol base null, metilamina 11.1, piridina 5.2, acido acetico 4.15; tests unitarios y guide; pagina property-ensemble y diagrama. |
| CLI-018 | `ensemble-j-couplings` | Conformers | docs/api/cli.md, docs/guide/cli.md | FIXED | Aceptaba energias desacompasadas, coords no multiplas de 3 y T=0, cayendo al primer conformero o generando NaN. Ahora valida longitudes, coords, energias finitas y T>0; test unitario y guide; seccion Boltzmann con diagrama en nmr-spectroscopy. |
| CLI-019 | `eht` | Quantum chemistry | docs/api/cli.md, docs/guide/cli.md | PASS | Agua EHT: 6 orbitales, 8 electrones, HOMO -14.800, LUMO -8.437, gap 6.363 eV; casos vacio/longitud/Z=119/k&lt;=0 rechazados; paridad CLI/Python/WASM; F86 vs oraculo numpy PASS; docs con SVG. |
| CLI-020 | `pm3` | Quantum chemistry | docs/algorithm/semiempirical-gradients.md, docs/api/cli.md | PASS | PM3 agua: Hof -53.235 kcal/mol, gap 16.410 eV, 11 iteraciones, convergido; fallback legacy Z>17 anotado; Z=119 rechazado; paridad CLI/Python/WASM; F42 MOPAC PASS; docs con diagramas. |
| CLI-021 | `xtb` | Quantum chemistry | docs/algorithm/semiempirical-gradients.md, docs/api/cli.md | PASS | xtb ejecuta GFN2: total -137.9718 eV, gap 14.6297, convergido; misma energia que gfn2; documentacion corregida (no es salida identica, gfn2 anade multipolos). |
| CLI-022 | `gfn1` | Quantum chemistry | docs/api/cli.md, docs/guide/cli.md | PASS | GFN1 agua: total -156.9727 eV, gap 9.3271, convergido; campos dispersion/e6/e8/halogeno/shell_charges; Z=119 rechazado; F44 vs tblite PASS; paridad Python. |
| CLI-023 | `gfn2` | Quantum chemistry | docs/algorithm/semiempirical-gradients.md, docs/api/cli.md | PASS | GFN2 agua: total -137.9718 eV, gap 14.6297, dispersion_2_body y multipolos; Z=119 rechazado; F45 vs tblite PASS; paridad Python/WASM. |
| CLI-024 | `hf3c` | Quantum chemistry | docs/api/cli.md, docs/guide/cli.md | FIXED | HF-3c con Z=119 hacia panic (slice fuera de rango, exit 101). Ahora valida H/C/N/O/F/P/S/Cl y devuelve error exit 1; test unitario + guide; docs indican el conjunto soportado. |
| CLI-025 | `uhf` | Quantum chemistry | docs/algorithm/open-shell-hf.md, docs/api/cli.md | PASS | CH3 doblete: total -39.06969 Ha, S2 0.75863 (contaminacion 0.00863), gap 18.898 eV, 33 iteraciones; agua singlete -74.963023 Ha coincide con HF; multiplicidad 0/incompatible y coords mal rechazadas; Python/WASM paridad; pagina open-shell-hf. |
| CLI-026 | `rohf` | Quantum chemistry | docs/algorithm/open-shell-hf.md, docs/api/cli.md | FIXED | ROHF reportaba la energia UHF tras proyectar densidades (total identico a UHF). Ahora reconstruye Fock y energia desde la densidad proyectada: -39.066274 Ha (> UHF), S2=0.75 exacto, e_elec+e_nuc=total; test de regresion y pagina open-shell-hf con caveat de proyeccion. |
| CLI-027 | `cisd` | Quantum chemistry | docs/algorithm/configuration-interaction.md, docs/api/cli.md | FIXED | CISD aceptaba n_states=0, radicales de capa abierta y elementos sin base STO-3G (Z=119 panico, exit 101); dominant_transition devolvia (virtual, ocupado) al reves. Ahora comparte compute_cisd_from_geometry con CLI/Python/WASM, exige n_states>=1, capa cerrada y H/C/N/O/F/P/S/Cl, y devuelve (ocupado, virtual): agua HOMO 4 -> LUMO 5, E_corr -0.04885002 Ha (PySCF -0.04885003), 141 CSFs, aproximacion full; tests Rust/CLI y pagina configuration-interaction. |
| CLI-028 | `ani` | Quantum chemistry | docs/algorithm/machine-learning-potentials.md, docs/api/cli.md | FIXED | El CLI ani solo construia redes para H/C/N/O, aunque ANI_ELEMENTS y la documentacion incluyen F/S/Cl: esos tres elementos fallaban con 'No model weights'. Ahora usa ANI_ELEMENTS (7 elementos); agua 0.240398 Ha y fuerzas identicas en CLI/Python/WASM; 22 tests ANI (incluye fuerzas vs diferencias finitas); Python devuelve ValueError para elementos no soportados; docs con ejemplo real y unidades Hartree corregidas. |
| CLI-029 | `eeq` | Quantum chemistry | docs/api/cli.md, docs/guide/cli.md | FIXED | eeq aceptaba geometria vacia o coords desacompasadas y devolvia cargas [] con exit 0; Z=119 producia carga 0; -t -1 no se parseaba. Ahora compute_eeq_charges_checked valida geometria, Z=1..86 y carga finita (CLI/Python/WASM), -t -1 funciona; agua O -0.546085, H +0.273043, suma 0; Python ValueError y paridad WASM. Docs: ejemplo real, rango de elementos, firmas API corregidas y tabla de validacion separa EEQ base (sin gate externo) de EEQ-BC (multicharge). |
| CLI-030 | `population` | Quantum chemistry | docs/algorithm/population-analysis.md, docs/api/cli.md | FIXED | population validaba CLI/core, pero Python no exponia mulliken_populations (documentado) y devolvia RuntimeError en coords malas; la pagina population-analysis tenia firmas inexistentes (compute_population("O", None), population("O"), gross_populations/bond_orders) y afirmaba que elementos sin EHT se avisaban, cuando el CLI falla. Anadido campo y ValueError en Python, ejemplos CLI/Python/WASM/Rust corregidos, ejemplo real de agua (cargas Mulliken -1.17214/+0.58607, 6 poblaciones AO) y aclarado warnings; paridad CLI/Python/WASM. |
| CLI-031 | `dipole` | Quantum chemistry | docs/algorithm/dipole-moments.md, docs/api/cli.md | FIXED | dipole funciona y valida geometria/EHT (vacio, mismatch y Z=119 exit 1; paridad CLI/Python/WASM), pero la pagina dipole-moments tenia API inexistente (compute_dipole("O", None), components, population("O")), llamaba e·Å 'atomic units', usaba Z nuclear completo en vez de valencia y afirmaba un gate 1.5-2.5 D cuando el test real es 0.3-10 D. Docs corregidas con formula nuclear/electronica, descomposicion, ejemplo real de agua 3.302018 D y caveat EHT vs 1.85 D; test CLI de coherencia |mu| y descomposicion. |
| CLI-032 | `esp` | Quantum chemistry | docs/algorithm/electrostatic-potential.md, docs/api/cli.md | FIXED | esp validaba el grid y geometria, pero -s -1 / -p -1 se parseaban como flags (exit 2) y la pagina electrostatic-potential tenia API inexistente (compute_esp("O",...,None), grid.to_cube(), campos elements/positions), formula floor en vez de ceil, paralelo con argumentos falsos y validacion 1.5-2.5 D. Ahora allow_hyphen_values con error claro, esp_grid_to_colors reexportado, docs con formula Mulliken de valencia, struct real, export_cube, ejemplo de agua 5x7x6 (210 valores) y gate F78; Python ValueError. Test CLI de grid y errores. |
| CLI-033 | `dos` | Quantum chemistry | docs/algorithm/density-of-states.md, docs/api/cli.md | FIXED | dos aceptaba e_min==e_max y producia 500 puntos degenerados en el mismo valor; -s -0.3 y --e-min -20 se parseaban como flags. Ahora validate_dos_params exige e_max>e_min, allow_hyphen_values en sigma/e_min/e_max, test CLI de ventana y errores. La pagina density-of-states tenia API inexistente (compute_dos("O",...), grid_points), defaults falsos (1000), ventana 'automatica', peso PDOS sin overlap y export JSON mal atribuido; reescrita con compute_dos/compute_pdos reales, formula Mulliken S, ejemplo CLI -20..-5 (1.152776 en -8 eV) y reexports dos_mse/export_dos_json; Python ValueError y test. |
| CLI-034 | `dos-multimethod` | Quantum chemistry | docs/api/cli.md, docs/guide/cli.md | FIXED | dos-multimethod tenia los mismos flags negativos mal parseados; el CLI serializaba method como 'Eht' mientras Python/docs usan 'eht'; Python no validaba coords y devolvia RuntimeError en ventana igual. Ahora allow_hyphen_values, DosMethod con serde lowercase, validate_dos_params publico y usado por Python (ValueError + coords), test CLI de eht/xtb/hf3c con gaps, y docs con ejemplo real -20..-5, method lowercase y errores. |
| CLI-035 | `ir-spectrum-broadened` | Quantum chemistry | docs/api/cli.md, docs/guide/cli.md | FIXED | ir-spectrum-broadened: (1) el fallback de asignacion era ciego a elementos y etiquetaba agua como C-H/C-O; ahora el fallback con elementos es 'unassigned' y el indice de asignacion ya no se desplaza por modos &lt;400. (2) n_points&lt;2 se clampeaba, gamma&lt;=0 se clampeaba a 1e-6, wn_min>=wn_max generaba rejilla descendente, step_size&lt;=0 no se validaba; ahora validate_ir_spectrum_params y validacion de step_size devuelven exit 1. (3) flags negativos se parseaban como opciones; allow_hyphen_values. Python expone assignment y ValueError; WASM ya no trata step negativo como default. Docs corregidas (step 0.005, firmas HessianMethod/compute_pdos, O(N^2), APIs Python/WASM, assignments) y tests CLI/unitarios. |
| CLI-036 | `pm3-gradient` | Gradients & optimisation | docs/algorithm/semiempirical-gradients.md, docs/api/cli.md | FIXED | pm3-gradient funciona (agua: energy -324.898755 eV = pm3 total, Hof -53.234595, suma de fuerzas ~1.7e-10; F80 vs diferencias finitas PASS) y valida geometria/Z. Docs: ejemplo obsoleto, coste decia '6N SCF runs' (son 6N rebuilds + 1 SCF), y afirmaba que open-shell devuelve error cuando puede usar el fallback legacy; corregido. Test CLI de energia/suma y errores. |
| CLI-037 | `xtb-gradient` | Gradients & optimisation | docs/algorithm/semiempirical-gradients.md, docs/api/cli.md | PASS | xtb-gradient: agua energy -137.971811 eV = xtb total, suma de fuerzas ~3.3e-7, paridad CLI/Python/WASM; F80 vs diferencias finitas PASS. Documentacion compartida corregida en CLI-036 (coste 6N SCC calientes + 1 referencia, step 5e-4 A). |
| CLI-038 | `eht-gradient` | Gradients & optimisation | docs/api/cli.md, docs/guide/cli.md | FIXED | eht-gradient funciona (agua energy 92.5777 eV, RMS 78.0930, suma ~1e-8; F80 vs diferencias finitas PASS) y valida geometria/EHT. Defectos: Python devolvia RuntimeError para Z=119 (ahora ValueError); la pagina extended-huckel-theory tenia APIs inexistentes con SMILES (eht_calculate("C6H6", None), eht_orbital_mesh(...)), no documentaba gradientes; anadida seccion con diagrama, paso 1e-5 A, coste 6N, invariancia traslacional y ejemplos reales Rust/Python/WASM. Test CLI de RMS/suma/errores. |
| CLI-039 | `optimize-geometry-eht` | Gradients & optimisation | docs/api/cli.md, docs/guide/cli.md | FIXED | optimize-geometry-eht: el campo step_size se ignoraba (max_step fijo 0.2), max_steps=0 y thresholds=0 se aceptaban, flags negativos fallaban al parsear y Python devolvia RuntimeError. Ahora EhtOptConfig::validate exige max_steps>=1, thresholds>0 y step_size>0; step_size se mapea a max_step con default 0.2 (preserva el comportamiento previo), allow_hyphen_values, Python ValueError, tests unitarios (traza y efecto real de step_size) y CLI; docs con default 0.2 y nota de converged=false/exit 0. |
| CLI-040 | `optimize-framework` | Gradients & optimisation | docs/algorithm/framework-optimization.md, docs/api/cli.md | FIXED | optimize-framework aceptaba max_iter=0, tolerancias/step 0, indices fixed-atoms fuera de rango (p.ej. [99]) e ignoraba silenciosamente una celda parcial (--a solo); angulos/longitudes invalidos solo avisaban y producian volumen no positivo. Ahora FrameworkOptConfig::validate (max_iter>=1, tols/step>0, fixed&lt;n, lattice finita/no singular) y CellParameters::validate (longitudes>0, angulos 0..180, volumen>0) se aplican en CLI/Python/WASM; --a/--b/--c deben ir juntos; allow_hyphen_values. Anadida pagina framework-optimization con diagrama BFGS/SD, PBC (solo wrap), salida y limites; docs CLI actualizadas; tests unitarios y CLI; paridad Python/WASM. |
| CLI-041 | `uff` | Gradients & optimisation | docs/api/cli.md, docs/guide/cli.md | FIXED | uff funciona (CCO: 6.993048 kcal/mol, coincide con el ejemplo) y valida SMILES/coords; un defecto de taxonomia Python hacia RuntimeError en coords mal y lo etiquetaba como error de SMILES. Ahora smiles_or_engine_error devuelve ValueError con el mensaje de coords; test Python y CLI; docs correctas (kcal/mol). |
| CLI-042 | `uff-breakdown` | Gradients & optimisation | docs/api/cli.md | PASS | uff-breakdown: CCO terms bond 0.597978, angle 5.446584, torsion 0.021754, vdw 0.926732; suma 6.99304843290388 = uff total; errores SMILES/coords exit 1. Docs aclaran que solo se emiten terminos no nulos y ejemplo real; test CLI de suma. |
| CLI-043 | `mmff94-breakdown` | Gradients & optimisation | docs/api/cli.md | PASS | mmff94-breakdown: CCO terms bond 1.391349, angle 3.127397, stretch_bend -0.732929, torsion -2.216336, vdw 0.755909 (oop/electrostatic omitidos por ser cero); suma 2.3253890756250906 = compute_mmff94_energy; docs aclaran omision de ceros y ejemplo real; test CLI de suma. |
| CLI-044 | `sasa` | Surface, solvation & dispersion | docs/algorithm/surface-area.md, docs/api/cli.md | FIXED | sasa: -p -1 se parseaba como flag y no habia validacion de probe; WASM trataba probe&lt;=0 como 'usar default' (0 no daba superficie vdW y -1 se ignoraba). Ahora allow_hyphen_values, compute_sasa valida probe finito >=0, WASM pasa Some siempre; agua 121.689738 A^2, probe 0 -> 36.206395, Z>86 usa fallback 1.70 documentado. Docs: nueva pagina surface-area (Shrake-Rupley, radios Bondi/fallback, F28 60 moleculas 1.53% vs 2%, SAS no SES) y ejemplo real; tests CLI. |
| CLI-045 | `solvation` | Surface, solvation & dispersion | docs/algorithm/implicit-solvation.md, docs/api/cli.md | FIXED | solvation: el camino GB usaba una integral HCT propia que para agua daba Born radii 50 A (fallback) y electrostatica -0.0001 kcal/mol. Ahora compute_born_radii delega en la implementacion HCT/OBC validada de solvation_alpb (radios 1.756/1.712/1.712 A), GB con cargas EEQ -2.57856 kcal/mol y TIP3P -6.01436; no-polar -8.474218 y total -11.05278. Test b4 exige igualdad GB/ALPB; CLI test de sumas/radios/errores; nueva pagina implicit-solvation con diagrama, formulas y limites; docs CLI con ejemplo real; paridad Python/WASM. |
| CLI-046 | `alpb` | Surface, solvation & dispersion | docs/api/cli.md, docs/guide/cli.md | FIXED | alpb (feature experimental-alpb): -d -1 se parseaba como flag y el ejemplo de docs tenia born radii obsoletos (2.742). Ahora allow_hyphen_values, dielectric>=1, ejemplo real de agua (radios 1.7556/1.7117, electrostatica -2.57810, nonpolar 0.60845, total -1.96965), nota de feature/cargas cero/fallback 1.70; seccion ALPB en implicit-solvation; F84 vs tblite PASS; test CLI feature-gated y paridad Python/WASM. |
| CLI-047 | `d4` | Surface, solvation & dispersion | docs/api/cli.md, docs/guide/cli.md | FIXED | d4: geometria vacia devolvia ceros, coords desacompasadas paniqueaban (src/xtb/d4.rs:675) y Z=119 devolvia ceros. Ahora compute_d4_energy_checked valida geometria y Z=1..118 en CLI/Python/WASM (ValueError/exit1); agua e2 -0.000356543 Ha, total -0.2237338 kcal/mol, ATM 1.5e-10. La pagina experimental/d4 tenia formula CN Fermi incorrecta (es erf + factor EN con k4/k5/k6 reales), afirmaba C6 sin CN/carga (falso), campos two_body_energy inexistentes y ejemplo obsoleto; corregida con F46 25 moleculas 6.2e-10 Ha, cobertura Z y limites. Tests CLI feature-gated y paridad Python/WASM. |
| CLI-048 | `cpm` | Surface, solvation & dispersion | docs/api/cli.md, docs/guide/cli.md | FIXED | cpm: geometria vacia paniqueaba (nalgebra), coords desacompasadas se truncaban silenciosamente (3 elementos -> 1 carga), Z=119 usaba parametros C por defecto y dielectric -1 se aceptaba; -m -5 se parseaba como flag. Ahora compute_cpm_charges_checked valida geometria, elementos soportados (H,C,N,O,F,P,S,Cl,Fe,Cu,Zn,Br,I), dielectric>=1, mu/charge_tol finitos, max_iter>=1 y mu_per_atom; allow_hyphen_values. Docs: J_ij estaba en kcal/mol (es eV), ejemplo real de agua (total -5.41563, electrostatica -8.51522), cobertura y limite LAMMPS; tests CLI y paridad Python/WASM. |
| CLI-049 | `simplified-neb-path` | Reaction paths & kinetics | docs/api/cli.md, docs/guide/cli.md | FIXED | simplified-neb-path: spring_k negativo/NaN y step_size negativo/NaN no se validaban (NaN pasaba el &lt;=0), los flags negativos se parseaban como opciones y las coords no se comprobaban finitas. Ahora validacion finita con spring_k>=0, step>0, coords finitas y allow_hyphen_values; CCO start=end n=3 genera 3 imagenes con energias finitas y nota de que no es CI-NEB. Docs con limites de opciones; test CLI de imagenes y errores; Python usa el mismo core. |
| CLI-050 | `neb-energy` | Reaction paths & kinetics | docs/api/cli.md, docs/guide/cli.md | FIXED | neb-energy: los 7 backends funcionan (uff 6.9930, mmff94 2.3254, pm3 -14379.22, xtb/gfn2 -7146.24, gfn1 -7629.47, hf3c -94898.47 kcal/mol) y validan SMILES/coords; se anadio validacion de coords finitas (NaN/Inf) en el core. Docs con backends y energias absolutas no comparables; nueva pagina neb-paths con diagrama y limites. |
| CLI-051 | `neb-gradient` | Reaction paths & kinetics | docs/api/cli.md, docs/guide/cli.md | FIXED | neb-gradient: devuelve la energia del mismo backend y 3N gradientes en kcal/mol/A; energia coincide con neb-energy en uff/mmff94/pm3/xtb/gfn1/gfn2/hf3c (test CLI, 53 s), errores de metodo/SMILES/coords exit 1; validacion de coords finitas anadida; documentado que usa los gradientes ya validados (analitico/estacionario/diferencias) y que no es CI-NEB. |
| CLI-052 | `gsm-backend-plan` | Reaction paths & kinetics | docs/api/cli.md, docs/guide/cli.md | FIXED | gsm-backend-plan: SMILES vacio devolvia un plan con todos los backends en vez de error; ahora elements_from_smiles exige >=1 atomo. Ejemplo CCO con 9 backends, uff disponible/suitable y eht marcado no suitable. Docs con salida real; test CLI con vacio/error. |
| CLI-053 | `gsm-compare-backends` | Reaction paths & kinetics | docs/api/cli.md, docs/guide/cli.md | FIXED | gsm-compare-backends: metodos vacio/ausente evalua todos (documentado), metodo desconocido/coords mal/SMILES vacio dan exit1; coords no finitas ahora se validan en validate_flat_coords. Ejemplo uff: energy_kcal_mol 6.993048, raw kcal/mol, status success; docs con salida y lista de backends (incluye eht no suitable/reaxff); test CLI. |
| CLI-054 | `htst-rate` | Reaction paths & kinetics | docs/algorithm/transition-state-theory.md, docs/api/cli.md | FIXED | htst-rate: los valores negativos (activacion, reaccion, temperatura) se parseaban como flags; allow_hyphen_values anadido. El core ya validaba activation>=0, reaction finita y T>0. Verificado ejemplo Eyring: kf 21953.948275 s^-1, kr 1076124.509121, K 0.020400936963; F87a CODATA 1.9e-16/8e-16. Nueva pagina transition-state-theory con ecuaciones, reglas y limites; test CLI feature-gated. |
| CLI-055 | `extract-kinetics-diagnostics` | Reaction paths & kinetics | docs/api/cli.md | PASS | extract-kinetics-diagnostics: demo A&lt;->B devuelve is_steady_state false, mass_conservation_error 2.22e-16, max_population 0.980007, max_rate_of_change 7.95e-6, total_population 1.0; red JSON valida y errores de red vacia/JSON invalido exit 1; docs con salida y schema en nueva pagina microkinetic-networks. |
| CLI-056 | `solve-microkinetic-network` | Reaction paths & kinetics | docs/api/cli.md, docs/guide/cli.md | PASS | solve-microkinetic-network: --n-steps 5 produce 5 frames, 1 rate, final_time 0.001 s, poblaciones que suman 1.0; red JSON custom funciona; docs con ejemplo real y schema. |
| CLI-057 | `solve-microkinetic-steady-state` | Reaction paths & kinetics | docs/api/cli.md | FIXED | solve-microkinetic-steady-state ignoraba --n-steps (siempre 200 frames) y --tol no afectaba el campo converged (usaba is_steady_state con umbral fijo 1e-10). Ahora propaga exactamente n_frames y converged = residual &lt;= tol; con 3 frames false, con 200 y tol 1e-5 true (residual 4.337e-6); docs distinguen ambos umbrales; test CLI feature-gated. |
| CLI-058 | `analyze-gsm-mbh-htst-step` | Reaction paths & kinetics | docs/api/cli.md | FIXED | analyze-gsm-mbh-htst-step con endpoints identicos (ejemplo del catalogo) devolvia activation 9.3e36 kcal/mol, ts_coords ~1e16 A, frecuencias MBH a cero y rates 0 con exit 0. Causa: grow_string y refine_saddle aplicaban step_size*gradiente sin tope; ahora el desplazamiento se limita a step_size A, el backend rechaza caminos/TS no finitos o >1e4 A y activation no fisica, y el adaptador exige endpoints distintos y un TS interior por encima de ambos endpoints. Ejemplo del catalogo cambiado a etano staggered/120 (Ea 2.0818, Ea_rev 2.0971, TS 5.8435, imag -127.42 cm^-1); H2 monotono y endpoints identicos dan error claro. Docs con ejemplo real y caveat; tests CLI y unitarios GSM. |
| CLI-059 | `whim` | Descriptors & machine learning | docs/algorithm/whim.md, docs/api/cli.md | FIXED | whim: geometria vacia o coords desacompasadas devolvian eigenvalores 0 y exit 0 (n=min(elements,positions)). Ahora compute_whim_checked valida geometria y CLI/Python/WASM devuelven error; agua planar da eigenvalues [0.0641619,0.0341862,0], total_spread 0.0983481, anisotropy 1.0; pesos unit/mass/volume/electronegativity/polarizability. Docs: nueva pagina whim con formulas y limites; ejemplo real; tests CLI y paridad Python/WASM. |
| CLI-060 | `rdf` | Descriptors & machine learning | docs/algorithm/rdf-descriptors.md, docs/api/cli.md | FIXED | rdf: beta&lt;=0/r_max&lt;=0 se sustituian por 100/12, n_points 0/1 devolvia curvas vacias, charges cortas se rellenaban con 0 y n&lt;2 devolvia vacio; ahora compute_rdf_checked valida geometria, >=2 atomos, charges exactas/finitas, beta/r_max finitos >0 y n_points>=2 en CLI/Python/WASM. allow_hyphen_values para negativos. Docs: nueva pagina rdf-descriptors (formula, curvas, limites) y ejemplo real de agua n=3 (n_pairs 3); tests CLI y paridad Python/WASM. |
| CLI-061 | `getaway` | Descriptors & machine learning | docs/algorithm/getaway.md, docs/api/cli.md | FIXED | getaway: en moleculas planas (agua) X^T X es singular, invert_3x3 devolvia ceros y todos los leverages/autocorrelaciones salian 0; ahora usa pseudo-inversa de Moore-Penrose via eigenvalores (agua: leverages 2/3, hat_total 1.0, r_total 0.916166, H info 1.098612). Ademas geometria vacia/mismatch devolvian ceros o truncaban, y max_lag=0, bonds fuera de rango o self-bonds se aceptaban; compute_getaway_checked valida todo en CLI/Python/WASM. Nueva pagina getaway con formulas y limites; ejemplo real; tests CLI y paridad. |
| CLI-062 | `aevs-tm` | Descriptors & machine learning | docs/algorithm/machine-learning-potentials.md, docs/api/cli.md | FIXED | aevs-tm: geometria vacia/mismatch devolvia AEVs vacios o truncaba (n=min) y elementos no soportados se saltaban con warning; ahora compute_aevs_tm_checked valida geometria y los 24 elementos ANI-TM en CLI/Python/WASM. Agua: 3 atomos, aev_length 176256 (radial 3456 + angular 172800); Z=119/He/mismatch exit1. Docs con layout, elementos y ejemplo real en machine-learning-potentials y CLI; tests CLI y paridad Python/WASM. |
| CLI-063 | `train-random-forest` | Descriptors & machine learning | docs/algorithm/tree-models.md, docs/api/cli.md | FIXED | train-random-forest: features vacio paniqueaba en bootstrap (% n), filas ragged se aceptaban, y n_trees=0/max_depth=0/min_samples_split&lt;2/min_samples_leaf=0/sample_fraction&lt;=0 o >1 se aceptaban; sample-fraction negativo no parseaba. Ahora RandomForestConfig::validate + train_random_forest_checked validan matriz finita/no vacia/regular, targets y hiperparametros en CLI/Python/WASM; allow_hyphen_values. Ejemplo 4 muestras sigue dando 2.505 y RMSE 1.118045; docs con reglas y pagina tree-models; tests CLI/Python/WASM. |
| CLI-064 | `train-gradient-boosting` | Descriptors & machine learning | docs/algorithm/tree-models.md, docs/api/cli.md | FIXED | train-gradient-boosting: mismos huecos (features vacio/ragged, n_estimators=0, learning_rate&lt;=0, profundidad/splits/leaf invalidos, subsample&lt;=0 o >1, negativos como flags). Ahora GradientBoostingConfig::validate + train_gradient_boosting_checked; ejemplo 100 etapas da 2.510925865628069 y RMSE 1.118087; reglas y limites documentados en tree-models; tests CLI y paridad Python/WASM. |
| CLI-065 | `assign-peaks` | Descriptors & machine learning | docs/algorithm/ir-peak-assignment.md, docs/api/cli.md | FIXED | assign-peaks: frecuencias/intensidades desacompasadas se aceptaban (intensidad 0 implicita), arrays vacios/elementos vacios no se validaban y Python convertia triples mal formados a [0,0,0]; modes con distinto numero de atomos tambien pasaban. Ahora assign_peaks_checked valida longitudes, finitud, elementos y displacements (1 modo por frecuencia, 1 xyz por atomo) en CLI/Python/WASM. Ejemplo del catalogo da 2 asignaciones (C-O 1000, O-H 3000); nueva pagina ir-peak-assignment; tests CLI/Python/WASM. |
| CLI-066 | `cell` | Crystals & materials | docs/algorithm/materials-assembly.md, docs/api/cli.md | FIXED | cell: longitudes &lt;=0 producian NaN/volume 0, angulos 0/180 solo avisaban y devolvian celdas degeneradas con parametros incoherentes, y negativos no parseaban. Ahora usa CellParameters::validate (longitudes>0, angulos (0,180), volumen>0), allow_hyphen_values, salida JSON pretty con componentes ~0 normalizados; cubo 5.43 da volume 160.103007 y lattice diagonal limpia; docs con validacion y ejemplo; test CLI. |
| CLI-067 | `assemble` | Crystals & materials | docs/algorithm/materials-assembly.md, docs/api/cli.md | FIXED | assemble: --a 0/negativo producia celda cero y estructura incompleta, metal 0/119 se aceptaba, supercell 0 se trataba como 1 y negativos no parseaban. Ahora valida a finito>0, metal 1..118 y supercell>=1, allow_hyphen_values; default pcu sigue dando 7 atomos/7 labels, supercell 2 da 56; docs con reglas; test CLI. |
| CLI-068 | `space-group` | Crystals & materials | docs/api/cli.md, docs/guide/cli.md | FIXED | space-group: --number y --symbol juntos elegian number en silencio y --number -1 se parseaba como flag. Ahora son mutuamente excluyentes (clap conflicts_with) y allow_hyphen_values; numeros 1-230 validados, simbolos con/sin espacio (P21/c) resuelven; P1=1 op, P-1=2, P21/c=4, Fm-3m=192, Ia-3d=96. Docs actualizadas; test CLI. |
| CLI-069 | `all-space-groups` | Crystals & materials | docs/api/cli.md, docs/guide/cli.md | PASS | all-space-groups: 230 entradas, primera [1,'P 1'], ultima [230,'I a -3 d'], JSON valido; docs muestran el formato compacto [numero,simbolo]. Test CLI. |
| CLI-070 | `periodic-molecule` | Crystals & materials | docs/api/cli.md, docs/guide/cli.md | FIXED | periodic-molecule: a=0 producia celda cero, angulos invalidos solo avisaban, elementos/coords desacompasados paniqueaban en src/periodic.rs:102, elementos extra se ignoraban y Z=119 se aceptaba. Ahora build_periodic_molecule_checked valida geometria 1..118, frac coords 1:1 finitas, volumen de celda>0 y bond_tolerance>=0; CLI valida CellParameters y allow_hyphen_values; Python/WASM idem. Ejemplo 2 atomos da cart [0,0,0] y [2.5,2.5,2.5]; docs y tests. |
| CLI-071 | `hapticity` | Crystals & materials | docs/algorithm/hapticity.md, docs/api/cli.md | FIXED | hapticity: geometria vacia/mismatch y bonds fuera de rango/self-bonds podian indexar fuera de rango (find_ring_atoms) y Z=119 se aceptaba. Ahora detect_hapticity_checked valida geometria, Z=1..118 y bonds en CLI/Python/WASM. Ferroceno Fe(Cp)2 generado: 2 interacciones eta5, is_metallocene true, centroides z=+/-1.65; agua 0 interacciones. Nueva pagina hapticity con metodo/cutoff y limites; ejemplo/docs y tests CLI + paridad Python/WASM. |
| CLI-072 | `parse-cif` | Crystals & materials | docs/algorithm/cif-io.md, docs/api/cli.md | FIXED | parse-cif: celdas a=0/negativas se aceptaban, atomos con elemento desconocido daban Z=0, CIF sin atomos se aceptaba, occupancy negativa pasaba, y filas de atomos cortas se saltaban en silencio; write-cif no validaba. Ahora parse_cif valida CellParameters, exige atomos, elemento conocido, occupancy (0,1] y filas completas; CifStructure::validate se usa tambien en write-cif/CLI/Python/WASM. Roundtrip Na1 parse->write->parse OK; docs nuevas cif-io; tests CLI y paridad. |
| CLI-073 | `write-cif` | Crystals & materials | docs/algorithm/cif-io.md, docs/api/cli.md | FIXED | write-cif: serializaba cualquier CifStructure deserializada sin validar (celda degenerada, sin atomos, Z=0, occupancy fuera de (0,1]). Ahora CifStructure::validate se aplica en Rust/CLI/Python/WASM y escribe solo estructuras validas; roundtrip parse->write->parse conserva Na1 y parametros de celda; JSON invalido exit1; test CLI cubre parse/write/roundtrip. |
| CLI-074 | `kmesh` | Crystals & materials | docs/api/cli.md, docs/experimental/alpha.md | FIXED | kmesh (feature alpha-periodic-linear): el CLI solo devolvia grid/n_points/weights_sum y descartaba los k-points, y el centering era case-sensitive (MP fallaba) pese a que el parser admite alias. Ahora usa KMeshCentering::parse (case-insensitive), valida grid>0 y devuelve centering + points completos (fractional/index/weight). Default 4x4x1: 16 puntos, suma 1.0; gamma 3x3x1 incluye Gamma. Docs y test CLI feature-gated. |
| CLI-075 | `compute-periodic-dos` | Crystals & materials | docs/api/cli.md | FIXED | compute-periodic-dos: order=0 paniqueaba en Chebyshev (moments vec vacio), ventana e_min>=e_max se aceptaba y generaba DOS invertido/cero, y los k-DOS de Hamiltonianos 1x1 se calculaban con bounds por operador (a=0 o picos mas finos que la rejilla). Ahora valida order>=1, ventana finita e_max>e_min, n_points>=2 y fermi finito; usar bounds espectrales globales y margin para ancho cero; allow_hyphen_values. Ejemplo 2-band 4x1x1 -3..1: 7 puntos con DOS>0 (max 8.832), order0/ventana mala/grid0 exit1. Test CLI y unitario 1-banda. |
| CLI-076 | `solve-periodic-randnla` | Crystals & materials | docs/api/cli.md | FIXED | solve-periodic-randnla: --sketch-size 0 paniqueaba en nalgebra, 2x2x2 por defecto daba k-points degenerados para una cadena (cos(pi/2)=0) y parecia no dispersivo, y centering era case-sensitive. Ahora sketch_size>=1 o ausente, parse_centering usa FromStr (MP/Gamma), allow_hyphen_values; ejemplo del catalogo con nx4/ny1/nz1 da 4 k-points, homo -0.684597, lumo -0.816976, gap 0.476301. Docs con caveat de malla y test CLI. |
| CLI-077 | `bloch-phase` | Crystals & materials | docs/api/cli.md | FIXED | bloch-phase: no aceptaba k ni traslaciones negativas (clap trataba -0.25 como flag), NaN/inf se serializaban como null y la documentacion no daba la formula. Ahora allow_hyphen_values, validacion de k finito, docs con exp(2*pi*i k.R), periodo y ejemplo, y test CLI con k/t negativos, diagonal y nan/inf. |
| CLI-078 | `build-bloch-hamiltonian` | Crystals & materials | docs/api/cli.md | FIXED | build-bloch-hamiltonian: k negativa rechazada, NaN producia matriz null, bloques de dimension distinta paniqueaban en la suma nalgebra; Python/WASM solo validaban matrices cuadradas. Ahora parse_blocks (CLI+Python+WASM) exige dimension uniforme ademas de cuadrada/no vacia, k finito, y docs explican que el adapter es real y usa sum_R H_R cos(2*pi*k.R) (hay que aportar +R y -R). Tests CLI de k=0/0.25/0.5/-0.25 y errores, unitario de la convencion coseno, Python y WASM. |
| CLI-079 | `assemble-periodic-operators` | Crystals & materials | docs/api/cli.md | FIXED | assemble-periodic-operators: sin overlap devolvia matrices 0x0 (JSON overlaps [[],[]]) en vez de la identidad, y en Python el default overlap='[]' hacia fallar la funcion; tampoco validaba dimensiones H/S. Ahora kmesh::assemble_periodic_operators devuelve identidad n_basis cuando no hay S, Python/WASM tratan '' y '[]' como sin overlap, se validan dimensiones y docs describen la salida y la identidad. Tests libreria/CLI/Python/WASM. |
| CLI-080 | `validate-electron-count` | Crystals & materials | docs/api/cli.md | FIXED | validate-electron-count: usaba n_bands*n_kpoints e ignoraba la degeneracion de spin (2 electrones por banda y k-point), y aceptaba 0 bandas/k-points como validos. Ahora CLI/Python/WASM usan 2*n_bands*n_kpoints con multiplicacion saturante y exigen n_bands>0 y n_kpoints>0; docs aclaran la capacidad y que no inspecciona energias. Tests CLI/Python/WASM de 64/65 electrones y dimensiones cero. |
| CLI-081 | `edl-profile` | Electrochemistry | docs/api/cli.md, docs/experimental/alpha.md | FIXED | edl-profile: el argumento se llamaba --potential pero se pasaba como carga (C/m2) a Helmholtz/GCS, de modo que 0.05 V producia una caida de ~0.28 V; tampoco validaba potential finito ni permitia negativos. Ahora el dispatcher publico compute_edl_profile es potential-based para todos los modelos (conversion sigma=C_H*phi e inversion numerica GCS), la CLI/Python/WASM usan esa semantica, se rechazan potenciales no finitos y se documenta la conversion y surface_charge_c_per_m2. Tests lib/CLI/Python/WASM. |
| CLI-082 | `edl-capacitance-scan` | Electrochemistry | docs/api/cli.md, docs/experimental/alpha.md | FIXED | edl-capacitance-scan: scan_edl_capacitance trataba v_min/v_max como cargas aunque la CLI/docs los llamaban potenciales, asi que la curva C(V) era en realidad C(sigma). Ahora scan_edl_capacitance recorre potenciales y se anadio scan_edl_capacitance_from_charge para el barrido en carga; se validan endpoints finitos y negativos, y CLI/Python/WASM/docs/tests usan la semantica correcta. Paridad GPU conservada convirtiendo a carga en el kernel. |
| CLI-083 | `edl-helmholtz` | Electrochemistry | docs/api/cli.md, docs/experimental/alpha.md | FIXED | edl-helmholtz: pasaba el potencial en V como densidad de carga C/m2 a compute_helmholtz_profile; con 0.1 V daba 0.1 C/m2 y una caida de 0.565 V. Ahora usa el dispatcher potential-based, acepta potenciales negativos, valida configuracion y reporta surface_charge_c_per_m2. Docs y tests CLI/Python/WASM. |
| CLI-084 | `edl-gouy-chapman` | Electrochemistry | docs/api/cli.md, docs/experimental/alpha.md | FIXED | edl-gouy-chapman: no validaba potential finito y el modelo era correcto en unidades (potencial) pero la documentacion lo mezclaba con carga; ahora rechaza NaN/inf y configuracion no positiva, acepta potenciales negativos y reporta la carga Grahame surface_charge_c_per_m2. Docs y tests CLI/Python/WASM. |
| CLI-085 | `edl-gcs` | Electrochemistry | docs/api/cli.md, docs/experimental/alpha.md | FIXED | edl-gcs: pasaba el potencial en V como carga C/m2, con lo que 0.1 V daba una caida de 0.565 V; ahora convierte potencial a carga invirtiendo phi=sigma/C_H+2V_T asinh(sigma/sigma_ref), acepta negativos, valida Stern/dielectricos/ionic strength y reporta carga y caida total igual al potencial. Docs y tests CLI/Python/WASM. |
| CLI-086 | `edl-chart` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | edl-chart: --potential negativo se rechazaba como flag, NaN/inf se colaban hasta el chart (Gouy-Chapman no validaba potential finito) y ionic strength&lt;=0 solo fallaba aguas abajo. Ahora allow_hyphen_values, compute_gouy_chapman_profile/helmholtz/gcs validan entrada finita, se rechaza ionic strength no positiva y docs describen las series potential/charge_density. Tests CLI. |
| CLI-087 | `capacitance-chart` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | capacitance-chart: v-max negativo rechazado, y la serie Q(phi) integraba la densidad de carga truncada a 12 A, dando valores enormes (12905 C/m2 a -0.5 V) en vez de la carga superficial; ahora usa surface_charge_from_potential (Q exacta, 0.0142877 C/m2 a 0.1 V GCS), admite rango descendente, valida n>=2/ionic/potential y la paridad GPU/CPU se conserva. Docs/tests. |
| CLI-088 | `arrhenius-chart` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | arrhenius-chart: T=0 dividia por cero, temperaturas negativas y rates&lt;=0 producian ln invalido/NaN y arrays vacios generaban un chart vacio. Ahora exige arrays no vacios, misma longitud, temperaturas finitas >0 y rates finitos >0; docs y test CLI de los rechazos. |
| CLI-089 | `thermal-prop-chart` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | thermal-prop-chart: reaction free energy negativa requeria '=' (clap la tomaba como flag), una lista de temperaturas vacia producia un chart vacio y los errores del sweep no cubrian el caso vacio. Ahora allow_hyphen_values en ambas energias, rechazo de lista vacia y docs/tests de AFE negativa, T&lt;=0 y lista vacia. |
| CLI-090 | `phase-portrait-chart` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | phase-portrait-chart: --n-steps se ignoraba cuando la red JSON traia n_frames>=2 y 0/1 se convertian silenciosamente en 2. Ahora exige n_steps>=2 y lo aplica siempre como n_frames; red demo y red custom de 10 frames con --n-steps 3 dan 3 puntos. Docs/tests. |
| CLI-091 | `band-structure-chart` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | band-structure-chart: coords con longitud no multiple de 3 se truncaban en silencio, lattice con NaN pasaba y --n-kpoints-per-segment 0 generaba un k-path con divisiones por cero. Ahora exige 3*N coords, lattice finita de 9 componentes, al menos un atomo y n>=1. Tests CLI con C (4 bandas, 10 k-points). |
| CLI-092 | `dos-chart` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | dos-chart: no validaba longitudes, finitud, orden de energias ni signo del DOS; un par mal formado producia series x/y descuadradas o null. Ahora exige arrays no vacios e iguales, finitos, energias estrictamente crecientes y DOS>=0. Docs/tests. |
| CLI-093 | `kpoint-path-chart` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | kpoint-path-chart: --n-points-per-segment 0 se clampaba en silencio a 1 en kpath_from_path. Ahora el CLI lo rechaza (>=1) y el test comprueba 4 vertices/16 puntos con n=5. Docs. |
| CLI-094 | `fermi-surface-chart` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | fermi-surface-chart: n-kx/n-ky &lt;2 se clampaban en silencio y una energia de Fermi negativa se rechazaba por clap. Ahora valida n>=2, allow_hyphen_values y finitud de la energia (negativa permitida); docs/tests con cadena 1D y E_F=-1.0. |
| CLI-095 | `trajectory-chart` | Charts (JSON for plotting) | docs/api/cli.md | PASS | trajectory-chart: el ejemplo CCO->CCO produce 2 series (path_energy y path_distance) de 5 nodos; method invalido, SMILES invalido y coords de longitud incorrecta salen 1. La documentacion se reescribio junto con las demas chart utilities y el test CLI cubre salida y errores. |
| CLI-096 | `reaction-coordinate-chart` | Charts (JSON for plotting) | docs/api/cli.md | PASS | reaction-coordinate-chart: produce la serie reaction_coordinate con x=distancia acumulada e y=energia (5 nodos en el ejemplo CCO->CCO); entradas invalidas salen 1. Documentacion y test CLI anadidos. |
| CLI-097 | `chart-to-json` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | chart-to-json: el argumento opcional no leia stdin (solo fallaba con JSON vacio), y la validacion solo comparaba longitudes x/y. Ahora ChartPayload::validate (libreria) exige series_id no vacio y unico, x/y iguales y valores finitos; CLI/Python/WASM la usan, el argumento omitido lee stdin y se documenta el contrato. Test CLI/Python/WASM. |
| CLI-098 | `chart-from-json` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | chart-from-json: una entrada invalida imprimia {"error":...} pero salia 0, el ejemplo del catalogo era el placeholder [JSON] y no leia stdin. Ahora sale 1 con el error en stderr, lee stdin cuando se omite el argumento, valida series_id unico/no vacio y x/y, y el catalogo/docs usan un payload real. Test CLI/Python/WASM. |
| CLI-099 | `validate-chart-schema` | Charts (JSON for plotting) | docs/api/cli.md | FIXED | validate-chart-schema: solo comprobaba longitudes x/y y el ejemplo del catalogo era [JSON]; ahora usa ChartPayload::validate (serie no vacia/unica, x/y iguales, valores finitos), lee stdin cuando falta el argumento, mantiene exit 0 y {"valid":false}; catalogo/docs/tests actualizados. |
| CLI-100 | `pka` | Electrochemistry | docs/algorithm/redox-pka.md, docs/api/cli.md | FIXED | pka: el ciclo relativo funciona (acido acetico como referencia da exactamente 4.76) y valida referencias parciales, pKa no finita, method, n_conformers y SMILES; pero docs/algorithm/redox-pka seguia diciendo 'feat/wave-a' y 'wrappers en progreso', no habia referencia CLI y el error de method listaba pbe0 sin alpha-dft-hybrid. Docs actualizadas (estado, ciclo, opciones, errores), mensaje condicional y tests CLI/Python/WASM. Limite conocido: UHF/STO-3G y benchmark pequeno. |
| CLI-101 | `redox` | Electrochemistry | docs/algorithm/redox-pka.md, docs/api/cli.md | FIXED | redox: el ciclo absoluto cumple E_abs - E_ref = 4.44 V (SHE) y el relativo contra el mismo par da 0 V; valida n_electrons 1..4, referencias parciales, method y potencial finito. Faltaba seccion CLI y la pagina redox-pka estaba desactualizada; docs/tests CLI/Python/WASM anadidos y mensaje de method corregido para pbe0 feature-gated. |
| CLI-102 | `epr` | Spectroscopy | docs/algorithm/epr.md, docs/api/cli.md | FIXED | epr: el calculo H da a_iso=1420.405751 MHz y densidad 0.394694; docs/algorithm/epr seguia en feat/wave-c, decia 'no wrapper yet' y listaba wrappers como pendientes. Ademas coords no multiplo de 3 se truncaban en parse_elems_coords (ahora error central), un nucleo explicito sin g-factor da error y multiplicidad 0/incompatible se rechaza. Docs y tests CLI/Python/WASM. |
| CLI-103 | `mp2` | Quantum chemistry | docs/algorithm/mp2.md, docs/api/cli.md | FIXED | mp2: H2O da HF -74.962977684 Ha, correlacion -0.0355206635 Ha (-22.2896 kcal/mol), 7 bases/5 ocupados/2 virtuales; open-shell, atomo sin virtuales y geometria invalida salen 1. docs/algorithm/mp2 seguia en feat/wave-c y decia 'no wrapper'; actualizado, y parse_elems_coords ahora exige 3*N coords. Tests CLI/Python/WASM. |
| CLI-104 | `xps` | Spectroscopy | docs/algorithm/xps.md, docs/api/cli.md | FIXED | xps: C 1s de metano 300.148 eV (localizacion 0.985); --multiplicity 0 se convertia silenciosamente en 1 via max(1), filtros vacios/desconocidos solo daban bindings vacios y no habia seccion CLI. Ahora XpsConfig rechaza multiplicity=0, filtro sin orbital core da error, coords 3N validadas, docs actualizadas y tests CLI/Python/WASM. |
| CLI-105 | `gcmc` | Crystals & materials | docs/algorithm/gcmc.md | FIXED | gcmc: la caja vacia daba &lt;N>=0.0685 a 1 bar/300 K frente al gas ideal 0.0241 (factor ~2.8). La causa era que insercion y borrado no tenian probabilidad de propuesta constante: al estar vacia solo se proponia insercion, rompiendo el balance detallado en N=0 (y el max_guests forzaba borrado). Ahora se lanza la moneda insert/delete siempre (no-op si no aplica) y translation es un no-op con caja vacia; &lt;N>=0.025 vs 0.0241 (3.6%). Docs actualizadas (estado, gate ideal 5%, propuestas) y tests libreria/CLI/Python/WASM; validacion de payloads (sigma>0, presiones, pasos, celda) intacta. |
| CLI-106 | `network` | Reaction networks | docs/algorithm/reaction-networks.md, docs/api/cli.md | FIXED | network: el ejemplo C->CC funciona (2 especies, 1 edge, barrera 0.05), pero TemplateRule deserializado saltaba el constructor: reactants vacios, products vacios, barrier_ev=-1 y prefactor=0 se aceptaban y producian redes vacias/silenciosas. Ahora ReactionRule::validate (TemplateRule y SmirksRule) se ejecuta en discover_reaction_network y rechaza nombre vacio, aridad !=1/2, barrera no finita/negativa, prefactor&lt;=0, productos vacios y SMIRKS invalido. docs/algorithm/reaction-networks actualizado (estado y siguientes pasos), seccion CLI anadida y tests libreria/CLI/Python/WASM. |
| CLI-107 | `raman` | Spectroscopy | docs/algorithm/raman.md, docs/api/cli.md | FIXED | raman: el calculo de agua da 3 modos (1757.46/3706.05/3759.69 cm-1) con actividades finitas; --step -0.01 lo rechazaba clap como flag antes de la validacion, la nota del resultado decia que VCD/ROA 'no estan implementados' (falso, tienen modelos propios) y la pagina seguia en feat/wave-a. Ahora allow_hyphen_values, nota corregida, docs de estado/bindings y tests CLI/Python/WASM. Gap conocido F105: polarizabilidad acoplada ~21%. |
| CLI-108 | `vcd` | Spectroscopy | docs/algorithm/vcd-roa.md, docs/api/cli.md | FIXED | vcd: agua produce 3 modos con rotational_strength finito; --min-frequency negativo se rechazaba como flag, y docs/algorithm/vcd-roa seguia en feat/wave-a, decia 'no wrapper' y listaba wrappers como pendientes. Ahora allow_hyphen_values, validacion >=0 llega al motor, docs actualizadas y tests CLI/Python/WASM; se documenta que es el modelo nuclear charge-current. |
| CLI-109 | `roa` | Spectroscopy | docs/algorithm/vcd-roa.md, docs/api/cli.md | FIXED | roa: agua produce 3 modos con circular_intensity y raman_activity finitos; mismo problema de --min-frequency negativo, docs desactualizadas y 'no wrapper'. Ahora allow_hyphen_values, docs actualizadas (ROA = R_k * A_k, screening) y tests CLI/Python/WASM. |
| CLI-110 | `qmmm` | Multiscale | docs/algorithm/qmmm.md, docs/api/cli.md | FIXED | qmmm: el ejemplo da QM -47039.9787 kcal/mol, QM-MM 0.21693 y MM-MM 0 (1 MM); las longitudes/finitud se validaban, pero cargas MM coincidentes con un atomo QM o entre si se saltaban en silencio (r&lt;=1e-10) en vez de ser singulares. Ahora dan error de geometria, y docs (estado feat/wave-b, 'no wrapper', next steps) y la seccion CLI ausente se corrigieron. Tests libreria/CLI/Python/WASM; mechanical embedding documentado. |
| CLI-111 | `free-energy` | Thermodynamics | docs/algorithm/free-energy.md, docs/api/cli.md | FIXED | free-energy: FEP/BAR/MBAR recuperan el offset 1.5 kBT (0.888727 kcal/mol a 298.15 K) y validan muestras/origen/longitudes; pero FreeEnergyConfig no tenia #[serde(default)], asi que un --config parcial como {"tolerance":1e-8} fallaba por campos faltantes. Ahora los campos omitidos usan defaults; docs/algorithm/free-energy seguia en feat/wave-b y no habia seccion CLI. Docs/tests CLI/Python/WASM; FEP exige 2 estados y muestras del estado 0, BAR/MBAR todos los estados. |
| CLI-112 | `metadynamics` | Free energy & sampling | docs/api/cli.md, docs/validation/full-matrix.md | FIXED | metadynamics: CCO 200 pasos da 201 puntos de traza, 3 gaussianas y superficies finitas; --steps 0 se rechaza. MetaDynamicsConfig no tenia #[serde(default)], por lo que un --config parcial fallaba; ahora usa defaults. docs/enhanced-sampling decia 'CLI not exposed', seguia en feat/wave-a y listaba wrappers como pendientes. Docs/tests CLI/Python/WASM. |
| CLI-113 | `opes` | Free energy & sampling | docs/api/cli.md | FIXED | opes: CCO 200 pasos da 201 puntos, 2 kernels y superficies finitas; OpesConfig tampoco tenia serde(default) para configs parciales. Docs actualizadas (CLI metadynamics/opes, estado, limitacion >2 CV pendiente) y tests CLI/Python/WASM; --steps 0, sigma&lt;=0, bias_factor&lt;=1 y pace 0 se rechazan. |
| CLI-114 | `conformal` | Machine learning | docs/algorithm/active-learning.md, docs/api/cli.md | FIXED | conformal: el ejemplo [1,2,3]/[1.1,2.1,3.1] da radio 0.1, coverage 0.9 y n=3; valida longitudes, arrays vacios, finitud y coverage en (0,1). docs/algorithm/active-learning seguia en feat/wave-b y decia 'model-bound bindings pending' pese a existir CLI/Python/WASM, y no habia seccion CLI. Docs/tests CLI/Python/WASM. |
| CLI-115 | `rism` | Solvation | docs/algorithm/rism.md, docs/api/cli.md | FIXED | rism: el ejemplo 2x2x2 ideal-gas converge en 1 iteracion con mean_g=max_g=1 y residual 0; las longitudes/finitud y parametros se validaban. RismConfig no tenia serde(default) (un config parcial fallaba) y nx*ny*nz podia desbordar usize; ahora defaults y checked_mul con error. docs/algorithm/rism seguia en feat/wave-c, decia 'no wrapper' y listaba wrappers pendientes; se anadieron estado, seccion CLI y tests CLI/Python/WASM. |
| CLI-116 | `kmc` | Reaction networks | docs/algorithm/kmc.md, docs/api/cli.md | FIXED | kmc: el ejemplo A->B conserva masa (10 eventos, final [0,10], 3 frames, stopped_on_limit false) y el mismo seed reproduce el JSON; valida indices/coeficientes/limites. KmcConfig no tenia serde(default), asi que un config parcial fallaba; ahora usa defaults. docs/algorithm/kmc seguia en feat/wave-c y listaba wrappers pendientes; se anadieron estado, seccion CLI y tests CLI/Python/WASM (masa, determinismo, errores). |
| CLI-117 | `pbe0` | Quantum chemistry | docs/algorithm/hybrid-dft.md, docs/api/cli.md | FIXED | pbe0: agua converge en 6 iteraciones (E=-75.245483 Ha, gap 14.5227 eV, 10 e-, 7 bases); pero --max-iterations 0 devolvia un resultado con energia 0 y converged=false con exit 0, y con 1 iteracion imprimia un resultado no convergido como exito. Ahora DftConfig valida max_iterations>=1, multiplicity>=1 y thresholds finitos/positivos, y la CLI solo imprime si converged=true (si no, exit1). docs/algorithm/hybrid-dft seguia en feat/wave-c y pedia exponer wrappers; docs/seccion CLI y tests CLI/Python/WASM actualizados. |
| CLI-118 | `nmr-all` | Spectroscopy | docs/algorithm/nmr-all.md, docs/api/cli.md | FIXED | nmr-all: agua devuelve nucleos 1H (2 atomos) y 17O (1 atomo), SCF convergido, sin failures; max_scf_iterations=0, multiplicity=0, geometria invalida y Z=119 salen 1. GiaoNmrConfig no tenia serde(default) (un config parcial fallaba) y docs/nmr-all seguia en feat/wave-c con 'no wrapper' y wrappers como pendientes. Ahora defaults, docs/seccion CLI y tests CLI/Python/WASM. |
| CLI-119 | `nmr-isotopes` | Spectroscopy | docs/algorithm/nmr-all.md, docs/api/cli.md | FIXED | nmr-isotopes: 6 -> [{element:6,mass_number:13,label:'13C'}], 0 -> [] (consulta valida sin isotopos); no habia seccion CLI ni se documentaba el [] y docs/nmr-all decia que no existia wrapper. Docs actualizadas y tests CLI/Python/WASM. |
| CLI-120 | `active-learning` | Machine learning | docs/algorithm/active-learning.md, docs/api/cli.md | FIXED | active-learning: el ejemplo distance propone [2]; pero n=0 devolvia [] con exit0, un hybrid weight 1.5 se aceptaba, features ragged/longitudes distintas y valores no finitos se colaban (RF usa get().unwrap_or(0)), y distance sin labeled devolvia el primer candidato. Ahora propose_active_learning exige n>=1, dimension unica para labeled/candidates, valores finitos, weight en [0,1] y labeled para distance/hybrid. En Python el JSON invalido ahora es ValueError (antes RuntimeError). Docs/CLI y tests CLI/Python/WASM anadidos. |

## Audit log

### CLI-001 `embed`

- Category: Getting started
- Example: `sci-form embed "CCO"`
- Docs: docs/algorithm/conformer-ensembles.md, docs/api/cli.md
- Status: **PASS**
- Notes: CLI/Python/WASM paridad exacta (max diff 0.0), seed determinista, C-C 1.516 A, C-O 1.373 A, formatos JSON/XYZ/SDF; docs y diagrama Mermaid.

### CLI-002 `batch`

- Category: Getting started
- Example: `printf 'CCO\nc1ccccc1\n' | sci-form batch -f xyz`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: Exit code era 0 con fallos parciales; ahora 1. Registros por molecula con error, stdin/fichero y XYZ/SDF verificados; docs actualizadas; test guide.

### CLI-003 `parse`

- Category: Getting started
- Example: `sci-form parse "c1ccccc1"`
- Docs: docs/algorithm/cif-io.md, docs/api/cli.md
- Status: **FIXED**
- Notes: C1CC (cierre de anillo abierto) se aceptaba; ahora error Unclosed ring closure. Radicales [H]/[O]/[OH] y O3 correctos; test guide.

### CLI-004 `info`

- Category: Getting started
- Example: `sci-form info`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: info mostraba 2.0.0 y una lista de features obsoleta; actualizado a 2.2.0 con GCMC, redes/kMC, sampling, active learning, Raman/VCD/ROA, XPS, EPR; docs alineadas.

### CLI-005 `canonical-smiles`

- Category: Structure & chemistry
- Example: `sci-form canonical-smiles "C(F)(Cl)(Br)I"`
- Docs: docs/algorithm/canonical-smiles.md, docs/api/cli.md
- Status: **PASS**
- Notes: Idempotente y estable al reordenar (C(F)(Cl)(Br)I/IC(Cl)(Br)F -> FC(Cl)(Br)I); [O]/[OH]/O=O[O] preservados; paridad CLI/Python; pagina canonica y diagrama anadidos.

### CLI-006 `sssr`

- Category: Structure & chemistry
- Example: `sci-form sssr "c1ccc2ccccc2c1"`
- Docs: docs/algorithm/rings-stereo.md, docs/api/cli.md
- Status: **PASS**
- Notes: Naftaleno 2 anillos de 6 con carbonos fusionados en ambos; benceno 1x6; CCO 0; histograma y atom_ring_count coherentes; pagina rings-stereo y diagrama anadidos.

### CLI-007 `stereo`

- Category: Structure & chemistry
- Example: `sci-form stereo "C(F)(Cl)(Br)I"`
- Docs: docs/algorithm/rings-stereo.md, docs/api/cli.md
- Status: **PASS**
- Notes: Topologia: centro C(F)(Cl)(Br)I con prioridades I>Br>Cl>F y configuracion nula; con coordenadas tetraedricas devuelve S; E/Z y descriptores extra documentados; pagina rings-stereo.

### CLI-008 `charges`

- Category: Structure & chemistry
- Example: `sci-form charges "CCO"`
- Docs: docs/algorithm/descriptors.md, docs/api/cli.md
- Status: **FIXED**
- Notes: El default max_iter=6 nunca convergia (converged=false). Ahora max_iter=100 con parada temprana; etanol converge en 30 iteraciones, suma 0, O -0.397 e; F21 RDKit PASS; docs actualizadas.

### CLI-009 `charges-configured`

- Category: Structure & chemistry
- Example: `sci-form charges-configured "CCO" --max-iter 12`
- Docs: docs/algorithm/descriptors.md, docs/api/cli.md
- Status: **PASS**
- Notes: Configuracion explicita de max_iter/damping/tolerancia; max_iter=0 rechazado con exit 1; --max-iter 12 devuelve converged=false honesto; docs coherentes.

### CLI-010 `tpsa`

- Category: Structure & chemistry
- Example: `sci-form tpsa "CCO"`
- Docs: docs/algorithm/descriptors.md, docs/api/cli.md
- Status: **PASS**
- Notes: TPSA Ertl: etanol 20.23, benceno 0.00, acido acetico 37.30 A^2; pagina descriptors con metodo y tabla anadida.

### CLI-011 `ecfp`

- Category: Structure & chemistry
- Example: `sci-form ecfp "c1ccccc1"`
- Docs: docs/algorithm/descriptors.md, docs/api/cli.md
- Status: **PASS**
- Notes: ECFP radius/n_bits respetados (128/2), determinista, raw_features y on_bits; pagina descriptors con diagrama Morgan.

### CLI-012 `ecfp-batch`

- Category: Structure & chemistry
- Example: `sci-form ecfp-batch '["CCO", "c1ccccc1"]'`
- Docs: docs/algorithm/descriptors.md, docs/api/cli.md
- Status: **PASS**
- Notes: Batch JSON en orden, mismas opciones radius/n_bits por registro, longitudes correctas.

### CLI-013 `tanimoto`

- Category: Structure & chemistry
- Example: `sci-form tanimoto "c1ccccc1" "Cc1ccccc1"`
- Docs: docs/algorithm/descriptors.md, docs/api/cli.md
- Status: **PASS**
- Notes: Identicos 1.000000, CCO/CCN 0.280000, simetrico; SMILES invalido exit 1; formula documentada.

### CLI-014 `rmsd`

- Category: Structure & chemistry
- Example: `sci-form rmsd '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/molecular-alignment.md, docs/api/cli.md
- Status: **PASS**
- Notes: Traslacion 0.0, rotacion Kabsch correcta, longitudes distintas exit 1; pagina molecular-alignment con SVG.

### CLI-015 `embed-diverse`

- Category: Conformers
- Example: `sci-form embed-diverse "CCO" --n-conformers 2`
- Docs: docs/algorithm/conformer-ensembles.md, docs/api/cli.md
- Status: **FIXED**
- Notes: SMILES invalido devolvia [] y exit 0; ahora conserva errores por intento y CLI exit 1; n_conformers=0 y cutoff&lt;=0 rechazados; semilla determinista; 3 tests Rust + 2 guide; pagina conformer-ensembles y diagrama; WASM requiere base_seed bigint.

### CLI-016 `filter-diverse`

- Category: Conformers
- Example: `sci-form filter-diverse '[[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]]'`
- Docs: docs/algorithm/conformer-ensembles.md, docs/api/cli.md
- Status: **FIXED**
- Notes: Aceptaba longitudes distintas y cutoff 0; ahora exige misma longitud multiplo de 3, no vacio y cutoff>0; indices Butina correctos a cutoff 0.5/0.2; 2 tests guide; docs actualizadas.

### CLI-017 `ensemble`

- Category: Conformers
- Example: `sci-form ensemble "CCO"`
- Docs: docs/algorithm/property-ensemble.md, docs/api/cli.md
- Status: **FIXED**
- Notes: pKa_basico se asignaba a etanol (sin N) y la aromaticidad no llegaba a descriptores. Ahora exige N real y propaga flags aromaticos: etanol base null, metilamina 11.1, piridina 5.2, acido acetico 4.15; tests unitarios y guide; pagina property-ensemble y diagrama.

### CLI-018 `ensemble-j-couplings`

- Category: Conformers
- Example: `sci-form ensemble-j-couplings "CCO" '[[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]]' '[0.0]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: Aceptaba energias desacompasadas, coords no multiplas de 3 y T=0, cayendo al primer conformero o generando NaN. Ahora valida longitudes, coords, energias finitas y T>0; test unitario y guide; seccion Boltzmann con diagrama en nmr-spectroscopy.

### CLI-019 `eht`

- Category: Quantum chemistry
- Example: `sci-form eht '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **PASS**
- Notes: Agua EHT: 6 orbitales, 8 electrones, HOMO -14.800, LUMO -8.437, gap 6.363 eV; casos vacio/longitud/Z=119/k&lt;=0 rechazados; paridad CLI/Python/WASM; F86 vs oraculo numpy PASS; docs con SVG.

### CLI-020 `pm3`

- Category: Quantum chemistry
- Example: `sci-form pm3 '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/semiempirical-gradients.md, docs/api/cli.md
- Status: **PASS**
- Notes: PM3 agua: Hof -53.235 kcal/mol, gap 16.410 eV, 11 iteraciones, convergido; fallback legacy Z>17 anotado; Z=119 rechazado; paridad CLI/Python/WASM; F42 MOPAC PASS; docs con diagramas.

### CLI-021 `xtb`

- Category: Quantum chemistry
- Example: `sci-form xtb '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/semiempirical-gradients.md, docs/api/cli.md
- Status: **PASS**
- Notes: xtb ejecuta GFN2: total -137.9718 eV, gap 14.6297, convergido; misma energia que gfn2; documentacion corregida (no es salida identica, gfn2 anade multipolos).

### CLI-022 `gfn1`

- Category: Quantum chemistry
- Example: `sci-form gfn1 '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **PASS**
- Notes: GFN1 agua: total -156.9727 eV, gap 9.3271, convergido; campos dispersion/e6/e8/halogeno/shell_charges; Z=119 rechazado; F44 vs tblite PASS; paridad Python.

### CLI-023 `gfn2`

- Category: Quantum chemistry
- Example: `sci-form gfn2 '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/semiempirical-gradients.md, docs/api/cli.md
- Status: **PASS**
- Notes: GFN2 agua: total -137.9718 eV, gap 14.6297, dispersion_2_body y multipolos; Z=119 rechazado; F45 vs tblite PASS; paridad Python/WASM.

### CLI-024 `hf3c`

- Category: Quantum chemistry
- Example: `sci-form hf3c '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: HF-3c con Z=119 hacia panic (slice fuera de rango, exit 101). Ahora valida H/C/N/O/F/P/S/Cl y devuelve error exit 1; test unitario + guide; docs indican el conjunto soportado.

### CLI-025 `uhf`

- Category: Quantum chemistry
- Example: `sci-form uhf '[6,1,1,1]' '[0,0,0,1.09,0,0,-0.36,1.03,0,-0.36,-0.52,0.89]' --multiplicity 2`
- Docs: docs/algorithm/open-shell-hf.md, docs/api/cli.md
- Status: **PASS**
- Notes: CH3 doblete: total -39.06969 Ha, S2 0.75863 (contaminacion 0.00863), gap 18.898 eV, 33 iteraciones; agua singlete -74.963023 Ha coincide con HF; multiplicidad 0/incompatible y coords mal rechazadas; Python/WASM paridad; pagina open-shell-hf.

### CLI-026 `rohf`

- Category: Quantum chemistry
- Example: `sci-form rohf '[6,1,1,1]' '[0,0,0,1.09,0,0,-0.36,1.03,0,-0.36,-0.52,0.89]' --multiplicity 2`
- Docs: docs/algorithm/open-shell-hf.md, docs/api/cli.md
- Status: **FIXED**
- Notes: ROHF reportaba la energia UHF tras proyectar densidades (total identico a UHF). Ahora reconstruye Fock y energia desde la densidad proyectada: -39.066274 Ha (> UHF), S2=0.75 exacto, e_elec+e_nuc=total; test de regresion y pagina open-shell-hf con caveat de proyeccion.

### CLI-027 `cisd`

- Category: Quantum chemistry
- Example: `sci-form cisd '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]' --n-states 1`
- Docs: docs/algorithm/configuration-interaction.md, docs/api/cli.md
- Status: **FIXED**
- Notes: CISD aceptaba n_states=0, radicales de capa abierta y elementos sin base STO-3G (Z=119 panico, exit 101); dominant_transition devolvia (virtual, ocupado) al reves. Ahora comparte compute_cisd_from_geometry con CLI/Python/WASM, exige n_states>=1, capa cerrada y H/C/N/O/F/P/S/Cl, y devuelve (ocupado, virtual): agua HOMO 4 -> LUMO 5, E_corr -0.04885002 Ha (PySCF -0.04885003), 141 CSFs, aproximacion full; tests Rust/CLI y pagina configuration-interaction.

### CLI-028 `ani`

- Category: Quantum chemistry
- Example: `sci-form ani '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/machine-learning-potentials.md, docs/api/cli.md
- Status: **FIXED**
- Notes: El CLI ani solo construia redes para H/C/N/O, aunque ANI_ELEMENTS y la documentacion incluyen F/S/Cl: esos tres elementos fallaban con 'No model weights'. Ahora usa ANI_ELEMENTS (7 elementos); agua 0.240398 Ha y fuerzas identicas en CLI/Python/WASM; 22 tests ANI (incluye fuerzas vs diferencias finitas); Python devuelve ValueError para elementos no soportados; docs con ejemplo real y unidades Hartree corregidas.

### CLI-029 `eeq`

- Category: Quantum chemistry
- Example: `sci-form eeq '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: eeq aceptaba geometria vacia o coords desacompasadas y devolvia cargas [] con exit 0; Z=119 producia carga 0; -t -1 no se parseaba. Ahora compute_eeq_charges_checked valida geometria, Z=1..86 y carga finita (CLI/Python/WASM), -t -1 funciona; agua O -0.546085, H +0.273043, suma 0; Python ValueError y paridad WASM. Docs: ejemplo real, rango de elementos, firmas API corregidas y tabla de validacion separa EEQ base (sin gate externo) de EEQ-BC (multicharge).

### CLI-030 `population`

- Category: Quantum chemistry
- Example: `sci-form population '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/population-analysis.md, docs/api/cli.md
- Status: **FIXED**
- Notes: population validaba CLI/core, pero Python no exponia mulliken_populations (documentado) y devolvia RuntimeError en coords malas; la pagina population-analysis tenia firmas inexistentes (compute_population("O", None), population("O"), gross_populations/bond_orders) y afirmaba que elementos sin EHT se avisaban, cuando el CLI falla. Anadido campo y ValueError en Python, ejemplos CLI/Python/WASM/Rust corregidos, ejemplo real de agua (cargas Mulliken -1.17214/+0.58607, 6 poblaciones AO) y aclarado warnings; paridad CLI/Python/WASM.

### CLI-031 `dipole`

- Category: Quantum chemistry
- Example: `sci-form dipole '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/dipole-moments.md, docs/api/cli.md
- Status: **FIXED**
- Notes: dipole funciona y valida geometria/EHT (vacio, mismatch y Z=119 exit 1; paridad CLI/Python/WASM), pero la pagina dipole-moments tenia API inexistente (compute_dipole("O", None), components, population("O")), llamaba e·Å 'atomic units', usaba Z nuclear completo en vez de valencia y afirmaba un gate 1.5-2.5 D cuando el test real es 0.3-10 D. Docs corregidas con formula nuclear/electronica, descomposicion, ejemplo real de agua 3.302018 D y caveat EHT vs 1.85 D; test CLI de coherencia |mu| y descomposicion.

### CLI-032 `esp`

- Category: Quantum chemistry
- Example: `sci-form esp '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]' --spacing 1.0 --padding 2.0`
- Docs: docs/algorithm/electrostatic-potential.md, docs/api/cli.md
- Status: **FIXED**
- Notes: esp validaba el grid y geometria, pero -s -1 / -p -1 se parseaban como flags (exit 2) y la pagina electrostatic-potential tenia API inexistente (compute_esp("O",...,None), grid.to_cube(), campos elements/positions), formula floor en vez de ceil, paralelo con argumentos falsos y validacion 1.5-2.5 D. Ahora allow_hyphen_values con error claro, esp_grid_to_colors reexportado, docs con formula Mulliken de valencia, struct real, export_cube, ejemplo de agua 5x7x6 (210 valores) y gate F78; Python ValueError. Test CLI de grid y errores.

### CLI-033 `dos`

- Category: Quantum chemistry
- Example: `sci-form dos '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]' -n 3`
- Docs: docs/algorithm/density-of-states.md, docs/api/cli.md
- Status: **FIXED**
- Notes: dos aceptaba e_min==e_max y producia 500 puntos degenerados en el mismo valor; -s -0.3 y --e-min -20 se parseaban como flags. Ahora validate_dos_params exige e_max>e_min, allow_hyphen_values en sigma/e_min/e_max, test CLI de ventana y errores. La pagina density-of-states tenia API inexistente (compute_dos("O",...), grid_points), defaults falsos (1000), ventana 'automatica', peso PDOS sin overlap y export JSON mal atribuido; reescrita con compute_dos/compute_pdos reales, formula Mulliken S, ejemplo CLI -20..-5 (1.152776 en -8 eV) y reexports dos_mse/export_dos_json; Python ValueError y test.

### CLI-034 `dos-multimethod`

- Category: Quantum chemistry
- Example: `sci-form dos-multimethod '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]' -n 3`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: dos-multimethod tenia los mismos flags negativos mal parseados; el CLI serializaba method como 'Eht' mientras Python/docs usan 'eht'; Python no validaba coords y devolvia RuntimeError en ventana igual. Ahora allow_hyphen_values, DosMethod con serde lowercase, validate_dos_params publico y usado por Python (ValueError + coords), test CLI de eht/xtb/hf3c con gaps, y docs con ejemplo real -20..-5, method lowercase y errores.

### CLI-035 `ir-spectrum-broadened`

- Category: Quantum chemistry
- Example: `sci-form ir-spectrum-broadened '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]' --n-points 3`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: ir-spectrum-broadened: (1) el fallback de asignacion era ciego a elementos y etiquetaba agua como C-H/C-O; ahora el fallback con elementos es 'unassigned' y el indice de asignacion ya no se desplaza por modos &lt;400. (2) n_points&lt;2 se clampeaba, gamma&lt;=0 se clampeaba a 1e-6, wn_min>=wn_max generaba rejilla descendente, step_size&lt;=0 no se validaba; ahora validate_ir_spectrum_params y validacion de step_size devuelven exit 1. (3) flags negativos se parseaban como opciones; allow_hyphen_values. Python expone assignment y ValueError; WASM ya no trata step negativo como default. Docs corregidas (step 0.005, firmas HessianMethod/compute_pdos, O(N^2), APIs Python/WASM, assignments) y tests CLI/unitarios.

### CLI-036 `pm3-gradient`

- Category: Gradients & optimisation
- Example: `sci-form pm3-gradient '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/semiempirical-gradients.md, docs/api/cli.md
- Status: **FIXED**
- Notes: pm3-gradient funciona (agua: energy -324.898755 eV = pm3 total, Hof -53.234595, suma de fuerzas ~1.7e-10; F80 vs diferencias finitas PASS) y valida geometria/Z. Docs: ejemplo obsoleto, coste decia '6N SCF runs' (son 6N rebuilds + 1 SCF), y afirmaba que open-shell devuelve error cuando puede usar el fallback legacy; corregido. Test CLI de energia/suma y errores.

### CLI-037 `xtb-gradient`

- Category: Gradients & optimisation
- Example: `sci-form xtb-gradient '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/semiempirical-gradients.md, docs/api/cli.md
- Status: **PASS**
- Notes: xtb-gradient: agua energy -137.971811 eV = xtb total, suma de fuerzas ~3.3e-7, paridad CLI/Python/WASM; F80 vs diferencias finitas PASS. Documentacion compartida corregida en CLI-036 (coste 6N SCC calientes + 1 referencia, step 5e-4 A).

### CLI-038 `eht-gradient`

- Category: Gradients & optimisation
- Example: `sci-form eht-gradient '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: eht-gradient funciona (agua energy 92.5777 eV, RMS 78.0930, suma ~1e-8; F80 vs diferencias finitas PASS) y valida geometria/EHT. Defectos: Python devolvia RuntimeError para Z=119 (ahora ValueError); la pagina extended-huckel-theory tenia APIs inexistentes con SMILES (eht_calculate("C6H6", None), eht_orbital_mesh(...)), no documentaba gradientes; anadida seccion con diagrama, paso 1e-5 A, coste 6N, invariancia traslacional y ejemplos reales Rust/Python/WASM. Test CLI de RMS/suma/errores.

### CLI-039 `optimize-geometry-eht`

- Category: Gradients & optimisation
- Example: `sci-form optimize-geometry-eht '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: optimize-geometry-eht: el campo step_size se ignoraba (max_step fijo 0.2), max_steps=0 y thresholds=0 se aceptaban, flags negativos fallaban al parsear y Python devolvia RuntimeError. Ahora EhtOptConfig::validate exige max_steps>=1, thresholds>0 y step_size>0; step_size se mapea a max_step con default 0.2 (preserva el comportamiento previo), allow_hyphen_values, Python ValueError, tests unitarios (traza y efecto real de step_size) y CLI; docs con default 0.2 y nota de converged=false/exit 0.

### CLI-040 `optimize-framework`

- Category: Gradients & optimisation
- Example: `sci-form optimize-framework "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]' --max-iter 20`
- Docs: docs/algorithm/framework-optimization.md, docs/api/cli.md
- Status: **FIXED**
- Notes: optimize-framework aceptaba max_iter=0, tolerancias/step 0, indices fixed-atoms fuera de rango (p.ej. [99]) e ignoraba silenciosamente una celda parcial (--a solo); angulos/longitudes invalidos solo avisaban y producian volumen no positivo. Ahora FrameworkOptConfig::validate (max_iter>=1, tols/step>0, fixed&lt;n, lattice finita/no singular) y CellParameters::validate (longitudes>0, angulos 0..180, volumen>0) se aplican en CLI/Python/WASM; --a/--b/--c deben ir juntos; allow_hyphen_values. Anadida pagina framework-optimization con diagrama BFGS/SD, PBC (solo wrap), salida y limites; docs CLI actualizadas; tests unitarios y CLI; paridad Python/WASM.

### CLI-041 `uff`

- Category: Gradients & optimisation
- Example: `sci-form uff "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: uff funciona (CCO: 6.993048 kcal/mol, coincide con el ejemplo) y valida SMILES/coords; un defecto de taxonomia Python hacia RuntimeError en coords mal y lo etiquetaba como error de SMILES. Ahora smiles_or_engine_error devuelve ValueError con el mensaje de coords; test Python y CLI; docs correctas (kcal/mol).

### CLI-042 `uff-breakdown`

- Category: Gradients & optimisation
- Example: `sci-form uff-breakdown "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]'`
- Docs: docs/api/cli.md
- Status: **PASS**
- Notes: uff-breakdown: CCO terms bond 0.597978, angle 5.446584, torsion 0.021754, vdw 0.926732; suma 6.99304843290388 = uff total; errores SMILES/coords exit 1. Docs aclaran que solo se emiten terminos no nulos y ejemplo real; test CLI de suma.

### CLI-043 `mmff94-breakdown`

- Category: Gradients & optimisation
- Example: `sci-form mmff94-breakdown "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]'`
- Docs: docs/api/cli.md
- Status: **PASS**
- Notes: mmff94-breakdown: CCO terms bond 1.391349, angle 3.127397, stretch_bend -0.732929, torsion -2.216336, vdw 0.755909 (oop/electrostatic omitidos por ser cero); suma 2.3253890756250906 = compute_mmff94_energy; docs aclaran omision de ceros y ejemplo real; test CLI de suma.

### CLI-044 `sasa`

- Category: Surface, solvation & dispersion
- Example: `sci-form sasa '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/surface-area.md, docs/api/cli.md
- Status: **FIXED**
- Notes: sasa: -p -1 se parseaba como flag y no habia validacion de probe; WASM trataba probe&lt;=0 como 'usar default' (0 no daba superficie vdW y -1 se ignoraba). Ahora allow_hyphen_values, compute_sasa valida probe finito >=0, WASM pasa Some siempre; agua 121.689738 A^2, probe 0 -> 36.206395, Z>86 usa fallback 1.70 documentado. Docs: nueva pagina surface-area (Shrake-Rupley, radios Bondi/fallback, F28 60 moleculas 1.53% vs 2%, SAS no SES) y ejemplo real; tests CLI.

### CLI-045 `solvation`

- Category: Surface, solvation & dispersion
- Example: `sci-form solvation '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/implicit-solvation.md, docs/api/cli.md
- Status: **FIXED**
- Notes: solvation: el camino GB usaba una integral HCT propia que para agua daba Born radii 50 A (fallback) y electrostatica -0.0001 kcal/mol. Ahora compute_born_radii delega en la implementacion HCT/OBC validada de solvation_alpb (radios 1.756/1.712/1.712 A), GB con cargas EEQ -2.57856 kcal/mol y TIP3P -6.01436; no-polar -8.474218 y total -11.05278. Test b4 exige igualdad GB/ALPB; CLI test de sumas/radios/errores; nueva pagina implicit-solvation con diagrama, formulas y limites; docs CLI con ejemplo real; paridad Python/WASM.

### CLI-046 `alpb`

- Category: Surface, solvation & dispersion
- Example: `sci-form alpb '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: alpb (feature experimental-alpb): -d -1 se parseaba como flag y el ejemplo de docs tenia born radii obsoletos (2.742). Ahora allow_hyphen_values, dielectric>=1, ejemplo real de agua (radios 1.7556/1.7117, electrostatica -2.57810, nonpolar 0.60845, total -1.96965), nota de feature/cargas cero/fallback 1.70; seccion ALPB en implicit-solvation; F84 vs tblite PASS; test CLI feature-gated y paridad Python/WASM.

### CLI-047 `d4`

- Category: Surface, solvation & dispersion
- Example: `sci-form d4 '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: d4: geometria vacia devolvia ceros, coords desacompasadas paniqueaban (src/xtb/d4.rs:675) y Z=119 devolvia ceros. Ahora compute_d4_energy_checked valida geometria y Z=1..118 en CLI/Python/WASM (ValueError/exit1); agua e2 -0.000356543 Ha, total -0.2237338 kcal/mol, ATM 1.5e-10. La pagina experimental/d4 tenia formula CN Fermi incorrecta (es erf + factor EN con k4/k5/k6 reales), afirmaba C6 sin CN/carga (falso), campos two_body_energy inexistentes y ejemplo obsoleto; corregida con F46 25 moleculas 6.2e-10 Ha, cobertura Z y limites. Tests CLI feature-gated y paridad Python/WASM.

### CLI-048 `cpm`

- Category: Surface, solvation & dispersion
- Example: `sci-form cpm '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]' --mu-ev=-4.44`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: cpm: geometria vacia paniqueaba (nalgebra), coords desacompasadas se truncaban silenciosamente (3 elementos -> 1 carga), Z=119 usaba parametros C por defecto y dielectric -1 se aceptaba; -m -5 se parseaba como flag. Ahora compute_cpm_charges_checked valida geometria, elementos soportados (H,C,N,O,F,P,S,Cl,Fe,Cu,Zn,Br,I), dielectric>=1, mu/charge_tol finitos, max_iter>=1 y mu_per_atom; allow_hyphen_values. Docs: J_ij estaba en kcal/mol (es eV), ejemplo real de agua (total -5.41563, electrostatica -8.51522), cobertura y limite LAMMPS; tests CLI y paridad Python/WASM.

### CLI-049 `simplified-neb-path`

- Category: Reaction paths & kinetics
- Example: `sci-form simplified-neb-path "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]' '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]' --n-images 3 --n-iter 3`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: simplified-neb-path: spring_k negativo/NaN y step_size negativo/NaN no se validaban (NaN pasaba el &lt;=0), los flags negativos se parseaban como opciones y las coords no se comprobaban finitas. Ahora validacion finita con spring_k>=0, step>0, coords finitas y allow_hyphen_values; CCO start=end n=3 genera 3 imagenes con energias finitas y nota de que no es CI-NEB. Docs con limites de opciones; test CLI de imagenes y errores; Python usa el mismo core.

### CLI-050 `neb-energy`

- Category: Reaction paths & kinetics
- Example: `sci-form neb-energy "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: neb-energy: los 7 backends funcionan (uff 6.9930, mmff94 2.3254, pm3 -14379.22, xtb/gfn2 -7146.24, gfn1 -7629.47, hf3c -94898.47 kcal/mol) y validan SMILES/coords; se anadio validacion de coords finitas (NaN/Inf) en el core. Docs con backends y energias absolutas no comparables; nueva pagina neb-paths con diagrama y limites.

### CLI-051 `neb-gradient`

- Category: Reaction paths & kinetics
- Example: `sci-form neb-gradient "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: neb-gradient: devuelve la energia del mismo backend y 3N gradientes en kcal/mol/A; energia coincide con neb-energy en uff/mmff94/pm3/xtb/gfn1/gfn2/hf3c (test CLI, 53 s), errores de metodo/SMILES/coords exit 1; validacion de coords finitas anadida; documentado que usa los gradientes ya validados (analitico/estacionario/diferencias) y que no es CI-NEB.

### CLI-052 `gsm-backend-plan`

- Category: Reaction paths & kinetics
- Example: `sci-form gsm-backend-plan "CCO"`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: gsm-backend-plan: SMILES vacio devolvia un plan con todos los backends en vez de error; ahora elements_from_smiles exige >=1 atomo. Ejemplo CCO con 9 backends, uff disponible/suitable y eht marcado no suitable. Docs con salida real; test CLI con vacio/error.

### CLI-053 `gsm-compare-backends`

- Category: Reaction paths & kinetics
- Example: `sci-form gsm-compare-backends "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]' --methods '["uff"]'`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: gsm-compare-backends: metodos vacio/ausente evalua todos (documentado), metodo desconocido/coords mal/SMILES vacio dan exit1; coords no finitas ahora se validan en validate_flat_coords. Ejemplo uff: energy_kcal_mol 6.993048, raw kcal/mol, status success; docs con salida y lista de backends (incluye eht no suitable/reaxff); test CLI.

### CLI-054 `htst-rate`

- Category: Reaction paths & kinetics
- Example: `sci-form htst-rate --activation-free-energy 0.5 --reaction-free-energy 0.1`
- Docs: docs/algorithm/transition-state-theory.md, docs/api/cli.md
- Status: **FIXED**
- Notes: htst-rate: los valores negativos (activacion, reaccion, temperatura) se parseaban como flags; allow_hyphen_values anadido. El core ya validaba activation>=0, reaction finita y T>0. Verificado ejemplo Eyring: kf 21953.948275 s^-1, kr 1076124.509121, K 0.020400936963; F87a CODATA 1.9e-16/8e-16. Nueva pagina transition-state-theory con ecuaciones, reglas y limites; test CLI feature-gated.

### CLI-055 `extract-kinetics-diagnostics`

- Category: Reaction paths & kinetics
- Example: `sci-form extract-kinetics-diagnostics`
- Docs: docs/api/cli.md
- Status: **PASS**
- Notes: extract-kinetics-diagnostics: demo A&lt;->B devuelve is_steady_state false, mass_conservation_error 2.22e-16, max_population 0.980007, max_rate_of_change 7.95e-6, total_population 1.0; red JSON valida y errores de red vacia/JSON invalido exit 1; docs con salida y schema en nueva pagina microkinetic-networks.

### CLI-056 `solve-microkinetic-network`

- Category: Reaction paths & kinetics
- Example: `sci-form solve-microkinetic-network`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **PASS**
- Notes: solve-microkinetic-network: --n-steps 5 produce 5 frames, 1 rate, final_time 0.001 s, poblaciones que suman 1.0; red JSON custom funciona; docs con ejemplo real y schema.

### CLI-057 `solve-microkinetic-steady-state`

- Category: Reaction paths & kinetics
- Example: `sci-form solve-microkinetic-steady-state`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: solve-microkinetic-steady-state ignoraba --n-steps (siempre 200 frames) y --tol no afectaba el campo converged (usaba is_steady_state con umbral fijo 1e-10). Ahora propaga exactamente n_frames y converged = residual &lt;= tol; con 3 frames false, con 200 y tol 1e-5 true (residual 4.337e-6); docs distinguen ambos umbrales; test CLI feature-gated.

### CLI-058 `analyze-gsm-mbh-htst-step`

- Category: Reaction paths & kinetics
- Example: `sci-form analyze-gsm-mbh-htst-step "CC" '[-0.7622005939483643,-0.005560997873544693,-0.06853387504816055,0.7405127882957458,-0.03335829824209213,0.02481810934841633,-1.1345206499099731,-0.16261477768421173,0.9831891059875488,-1.065557837486267,1.0133341550827026,-0.3401004374027252,-1.2027016878128052,-0.8066222071647644,-0.6562017798423767,1.0532429218292236,0.8923130631446838,0.5541571974754333,1.2244774103164673,0.046977680176496506,-0.9764147400856018,1.1467477083206177,-0.94446861743927,0.4790864884853363]' '[-0.7622005939483643,-0.005560997873544693,-0.06853387504816055,0.7405127882957458,-0.03335829824209213,0.02481810934841633,-1.1345206499099731,-0.16261477768421173,0.9831891059875488,-1.065557837486267,1.0133341550827026,-0.3401004374027252,-1.2027016878128052,-0.8066222071647644,-0.6562017798423767,1.0166638527471474,-0.9459421551808677,0.5956059592434211,1.138005458612453,0.8061207930075355,0.6415978722955222,1.2531789627994288,0.038952066795897966,-0.9413357028920126]' --n-nodes 11`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: analyze-gsm-mbh-htst-step con endpoints identicos (ejemplo del catalogo) devolvia activation 9.3e36 kcal/mol, ts_coords ~1e16 A, frecuencias MBH a cero y rates 0 con exit 0. Causa: grow_string y refine_saddle aplicaban step_size*gradiente sin tope; ahora el desplazamiento se limita a step_size A, el backend rechaza caminos/TS no finitos o >1e4 A y activation no fisica, y el adaptador exige endpoints distintos y un TS interior por encima de ambos endpoints. Ejemplo del catalogo cambiado a etano staggered/120 (Ea 2.0818, Ea_rev 2.0971, TS 5.8435, imag -127.42 cm^-1); H2 monotono y endpoints identicos dan error claro. Docs con ejemplo real y caveat; tests CLI y unitarios GSM.

### CLI-059 `whim`

- Category: Descriptors & machine learning
- Example: `sci-form whim '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/whim.md, docs/api/cli.md
- Status: **FIXED**
- Notes: whim: geometria vacia o coords desacompasadas devolvian eigenvalores 0 y exit 0 (n=min(elements,positions)). Ahora compute_whim_checked valida geometria y CLI/Python/WASM devuelven error; agua planar da eigenvalues [0.0641619,0.0341862,0], total_spread 0.0983481, anisotropy 1.0; pesos unit/mass/volume/electronegativity/polarizability. Docs: nueva pagina whim con formulas y limites; ejemplo real; tests CLI y paridad Python/WASM.

### CLI-060 `rdf`

- Category: Descriptors & machine learning
- Example: `sci-form rdf '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]' --n-points 3`
- Docs: docs/algorithm/rdf-descriptors.md, docs/api/cli.md
- Status: **FIXED**
- Notes: rdf: beta&lt;=0/r_max&lt;=0 se sustituian por 100/12, n_points 0/1 devolvia curvas vacias, charges cortas se rellenaban con 0 y n&lt;2 devolvia vacio; ahora compute_rdf_checked valida geometria, >=2 atomos, charges exactas/finitas, beta/r_max finitos >0 y n_points>=2 en CLI/Python/WASM. allow_hyphen_values para negativos. Docs: nueva pagina rdf-descriptors (formula, curvas, limites) y ejemplo real de agua n=3 (n_pairs 3); tests CLI y paridad Python/WASM.

### CLI-061 `getaway`

- Category: Descriptors & machine learning
- Example: `sci-form getaway '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/getaway.md, docs/api/cli.md
- Status: **FIXED**
- Notes: getaway: en moleculas planas (agua) X^T X es singular, invert_3x3 devolvia ceros y todos los leverages/autocorrelaciones salian 0; ahora usa pseudo-inversa de Moore-Penrose via eigenvalores (agua: leverages 2/3, hat_total 1.0, r_total 0.916166, H info 1.098612). Ademas geometria vacia/mismatch devolvian ceros o truncaban, y max_lag=0, bonds fuera de rango o self-bonds se aceptaban; compute_getaway_checked valida todo en CLI/Python/WASM. Nueva pagina getaway con formulas y limites; ejemplo real; tests CLI y paridad.

### CLI-062 `aevs-tm`

- Category: Descriptors & machine learning
- Example: `sci-form aevs-tm '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/machine-learning-potentials.md, docs/api/cli.md
- Status: **FIXED**
- Notes: aevs-tm: geometria vacia/mismatch devolvia AEVs vacios o truncaba (n=min) y elementos no soportados se saltaban con warning; ahora compute_aevs_tm_checked valida geometria y los 24 elementos ANI-TM en CLI/Python/WASM. Agua: 3 atomos, aev_length 176256 (radial 3456 + angular 172800); Z=119/He/mismatch exit1. Docs con layout, elementos y ejemplo real en machine-learning-potentials y CLI; tests CLI y paridad Python/WASM.

### CLI-063 `train-random-forest`

- Category: Descriptors & machine learning
- Example: `sci-form train-random-forest "[[1,2],[3,4],[5,6],[7,8]]" "[1.0,2.0,3.0,4.0]"`
- Docs: docs/algorithm/tree-models.md, docs/api/cli.md
- Status: **FIXED**
- Notes: train-random-forest: features vacio paniqueaba en bootstrap (% n), filas ragged se aceptaban, y n_trees=0/max_depth=0/min_samples_split&lt;2/min_samples_leaf=0/sample_fraction&lt;=0 o >1 se aceptaban; sample-fraction negativo no parseaba. Ahora RandomForestConfig::validate + train_random_forest_checked validan matriz finita/no vacia/regular, targets y hiperparametros en CLI/Python/WASM; allow_hyphen_values. Ejemplo 4 muestras sigue dando 2.505 y RMSE 1.118045; docs con reglas y pagina tree-models; tests CLI/Python/WASM.

### CLI-064 `train-gradient-boosting`

- Category: Descriptors & machine learning
- Example: `sci-form train-gradient-boosting "[[1,2],[3,4],[5,6],[7,8]]" "[1.0,2.0,3.0,4.0]"`
- Docs: docs/algorithm/tree-models.md, docs/api/cli.md
- Status: **FIXED**
- Notes: train-gradient-boosting: mismos huecos (features vacio/ragged, n_estimators=0, learning_rate&lt;=0, profundidad/splits/leaf invalidos, subsample&lt;=0 o >1, negativos como flags). Ahora GradientBoostingConfig::validate + train_gradient_boosting_checked; ejemplo 100 etapas da 2.510925865628069 y RMSE 1.118087; reglas y limites documentados en tree-models; tests CLI y paridad Python/WASM.

### CLI-065 `assign-peaks`

- Category: Descriptors & machine learning
- Example: `sci-form assign-peaks "[1000.0,3000.0]" "[10.0,20.0]" "[6,6,8,1,1,1,1,1,1]"`
- Docs: docs/algorithm/ir-peak-assignment.md, docs/api/cli.md
- Status: **FIXED**
- Notes: assign-peaks: frecuencias/intensidades desacompasadas se aceptaban (intensidad 0 implicita), arrays vacios/elementos vacios no se validaban y Python convertia triples mal formados a [0,0,0]; modes con distinto numero de atomos tambien pasaban. Ahora assign_peaks_checked valida longitudes, finitud, elementos y displacements (1 modo por frecuencia, 1 xyz por atomo) en CLI/Python/WASM. Ejemplo del catalogo da 2 asignaciones (C-O 1000, O-H 3000); nueva pagina ir-peak-assignment; tests CLI/Python/WASM.

### CLI-066 `cell`

- Category: Crystals & materials
- Example: `sci-form cell --a 5.43 --b 5.43 --c 5.43`
- Docs: docs/algorithm/materials-assembly.md, docs/api/cli.md
- Status: **FIXED**
- Notes: cell: longitudes &lt;=0 producian NaN/volume 0, angulos 0/180 solo avisaban y devolvian celdas degeneradas con parametros incoherentes, y negativos no parseaban. Ahora usa CellParameters::validate (longitudes>0, angulos (0,180), volumen>0), allow_hyphen_values, salida JSON pretty con componentes ~0 normalizados; cubo 5.43 da volume 160.103007 y lattice diagonal limpia; docs con validacion y ejemplo; test CLI.

### CLI-067 `assemble`

- Category: Crystals & materials
- Example: `sci-form assemble --topology pcu --metal 30 --geometry octahedral --a 10.0`
- Docs: docs/algorithm/materials-assembly.md, docs/api/cli.md
- Status: **FIXED**
- Notes: assemble: --a 0/negativo producia celda cero y estructura incompleta, metal 0/119 se aceptaba, supercell 0 se trataba como 1 y negativos no parseaban. Ahora valida a finito>0, metal 1..118 y supercell>=1, allow_hyphen_values; default pcu sigue dando 7 atomos/7 labels, supercell 2 da 56; docs con reglas; test CLI.

### CLI-068 `space-group`

- Category: Crystals & materials
- Example: `sci-form space-group --number 14`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: space-group: --number y --symbol juntos elegian number en silencio y --number -1 se parseaba como flag. Ahora son mutuamente excluyentes (clap conflicts_with) y allow_hyphen_values; numeros 1-230 validados, simbolos con/sin espacio (P21/c) resuelven; P1=1 op, P-1=2, P21/c=4, Fm-3m=192, Ia-3d=96. Docs actualizadas; test CLI.

### CLI-069 `all-space-groups`

- Category: Crystals & materials
- Example: `sci-form all-space-groups`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **PASS**
- Notes: all-space-groups: 230 entradas, primera [1,'P 1'], ultima [230,'I a -3 d'], JSON valido; docs muestran el formato compacto [numero,simbolo]. Test CLI.

### CLI-070 `periodic-molecule`

- Category: Crystals & materials
- Example: `sci-form periodic-molecule '[8,1,1]' "[[0.1,0.2,0.3],[0.1,0.2,0.3],[0.1,0.2,0.3]]" --a 10 --b 10 --c 10`
- Docs: docs/api/cli.md, docs/guide/cli.md
- Status: **FIXED**
- Notes: periodic-molecule: a=0 producia celda cero, angulos invalidos solo avisaban, elementos/coords desacompasados paniqueaban en src/periodic.rs:102, elementos extra se ignoraban y Z=119 se aceptaba. Ahora build_periodic_molecule_checked valida geometria 1..118, frac coords 1:1 finitas, volumen de celda>0 y bond_tolerance>=0; CLI valida CellParameters y allow_hyphen_values; Python/WASM idem. Ejemplo 2 atomos da cart [0,0,0] y [2.5,2.5,2.5]; docs y tests.

### CLI-071 `hapticity`

- Category: Crystals & materials
- Example: `sci-form hapticity '[8,1,1]' '[0,0,0.1173,0,0.7572,-0.4692,0,-0.7572,-0.4692]'`
- Docs: docs/algorithm/hapticity.md, docs/api/cli.md
- Status: **FIXED**
- Notes: hapticity: geometria vacia/mismatch y bonds fuera de rango/self-bonds podian indexar fuera de rango (find_ring_atoms) y Z=119 se aceptaba. Ahora detect_hapticity_checked valida geometria, Z=1..118 y bonds en CLI/Python/WASM. Ferroceno Fe(Cp)2 generado: 2 interacciones eta5, is_metallocene true, centroides z=+/-1.65; agua 0 interacciones. Nueva pagina hapticity con metodo/cutoff y limites; ejemplo/docs y tests CLI + paridad Python/WASM.

### CLI-072 `parse-cif`

- Category: Crystals & materials
- Example: `printf 'data_test\n_cell_length_a 5.0\n_cell_length_b 5.0\n_cell_length_c 5.0\n_cell_angle_alpha 90.0\n_cell_angle_beta 90.0\n_cell_angle_gamma 90.0\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\nNa1 Na 0.0 0.0 0.0 1.0\n' | sci-form parse-cif -`
- Docs: docs/algorithm/cif-io.md, docs/api/cli.md
- Status: **FIXED**
- Notes: parse-cif: celdas a=0/negativas se aceptaban, atomos con elemento desconocido daban Z=0, CIF sin atomos se aceptaba, occupancy negativa pasaba, y filas de atomos cortas se saltaban en silencio; write-cif no validaba. Ahora parse_cif valida CellParameters, exige atomos, elemento conocido, occupancy (0,1] y filas completas; CifStructure::validate se usa tambien en write-cif/CLI/Python/WASM. Roundtrip Na1 parse->write->parse OK; docs nuevas cif-io; tests CLI y paridad.

### CLI-073 `write-cif`

- Category: Crystals & materials
- Example: `printf 'data_test\n_cell_length_a 5.0\n_cell_length_b 5.0\n_cell_length_c 5.0\n_cell_angle_alpha 90.0\n_cell_angle_beta 90.0\n_cell_angle_gamma 90.0\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\nNa1 Na 0.0 0.0 0.0 1.0\n' | sci-form parse-cif - | sci-form write-cif -`
- Docs: docs/algorithm/cif-io.md, docs/api/cli.md
- Status: **FIXED**
- Notes: write-cif: serializaba cualquier CifStructure deserializada sin validar (celda degenerada, sin atomos, Z=0, occupancy fuera de (0,1]). Ahora CifStructure::validate se aplica en Rust/CLI/Python/WASM y escribe solo estructuras validas; roundtrip parse->write->parse conserva Na1 y parametros de celda; JSON invalido exit1; test CLI cubre parse/write/roundtrip.

### CLI-074 `kmesh`

- Category: Crystals & materials
- Example: `sci-form kmesh`
- Docs: docs/api/cli.md, docs/experimental/alpha.md
- Status: **FIXED**
- Notes: kmesh (feature alpha-periodic-linear): el CLI solo devolvia grid/n_points/weights_sum y descartaba los k-points, y el centering era case-sensitive (MP fallaba) pese a que el parser admite alias. Ahora usa KMeshCentering::parse (case-insensitive), valida grid>0 y devuelve centering + points completos (fractional/index/weight). Default 4x4x1: 16 puntos, suma 1.0; gamma 3x3x1 incluye Gamma. Docs y test CLI feature-gated.

### CLI-075 `compute-periodic-dos`

- Category: Crystals & materials
- Example: `sci-form compute-periodic-dos '[{"matrix":[[-1.0,-0.2],[-0.2,-0.6]],"translation":[0,0,0]},{"matrix":[[-0.3,0.0],[0.0,-0.2]],"translation":[1,0,0]},{"matrix":[[-0.3,0.0],[0.0,-0.2]],"translation":[-1,0,0]}]' --nx 4 --ny 1 --nz 1 --e-min=-3 --e-max=1 --n-points 20`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: compute-periodic-dos: order=0 paniqueaba en Chebyshev (moments vec vacio), ventana e_min>=e_max se aceptaba y generaba DOS invertido/cero, y los k-DOS de Hamiltonianos 1x1 se calculaban con bounds por operador (a=0 o picos mas finos que la rejilla). Ahora valida order>=1, ventana finita e_max>e_min, n_points>=2 y fermi finito; usar bounds espectrales globales y margin para ancho cero; allow_hyphen_values. Ejemplo 2-band 4x1x1 -3..1: 7 puntos con DOS>0 (max 8.832), order0/ventana mala/grid0 exit1. Test CLI y unitario 1-banda.

### CLI-076 `solve-periodic-randnla`

- Category: Crystals & materials
- Example: `sci-form solve-periodic-randnla '[{"matrix":[[-1.0,-0.2],[-0.2,-0.6]],"translation":[0,0,0]},{"matrix":[[-0.3,0.0],[0.0,-0.2]],"translation":[1,0,0]},{"matrix":[[-0.3,0.0],[0.0,-0.2]],"translation":[-1,0,0]}]' '[{"matrix":[[1.0,0.0],[0.0,1.0]],"translation":[0,0,0]}]' --n-electrons 2 --nx 4 --ny 1 --nz 1`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: solve-periodic-randnla: --sketch-size 0 paniqueaba en nalgebra, 2x2x2 por defecto daba k-points degenerados para una cadena (cos(pi/2)=0) y parecia no dispersivo, y centering era case-sensitive. Ahora sketch_size>=1 o ausente, parse_centering usa FromStr (MP/Gamma), allow_hyphen_values; ejemplo del catalogo con nx4/ny1/nz1 da 4 k-points, homo -0.684597, lumo -0.816976, gap 0.476301. Docs con caveat de malla y test CLI.

### CLI-077 `bloch-phase`

- Category: Crystals & materials
- Example: `sci-form bloch-phase --k-x 0.5`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: bloch-phase: no aceptaba k ni traslaciones negativas (clap trataba -0.25 como flag), NaN/inf se serializaban como null y la documentacion no daba la formula. Ahora allow_hyphen_values, validacion de k finito, docs con exp(2*pi*i k.R), periodo y ejemplo, y test CLI con k/t negativos, diagonal y nan/inf.

### CLI-078 `build-bloch-hamiltonian`

- Category: Crystals & materials
- Example: `sci-form build-bloch-hamiltonian '[{"matrix":[[-1.0]],"translation":[0,0,0]},{"matrix":[[-0.5]],"translation":[1,0,0]},{"matrix":[[-0.5]],"translation":[-1,0,0]}]' --k-x 0.25`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: build-bloch-hamiltonian: k negativa rechazada, NaN producia matriz null, bloques de dimension distinta paniqueaban en la suma nalgebra; Python/WASM solo validaban matrices cuadradas. Ahora parse_blocks (CLI+Python+WASM) exige dimension uniforme ademas de cuadrada/no vacia, k finito, y docs explican que el adapter es real y usa sum_R H_R cos(2*pi*k.R) (hay que aportar +R y -R). Tests CLI de k=0/0.25/0.5/-0.25 y errores, unitario de la convencion coseno, Python y WASM.

### CLI-079 `assemble-periodic-operators`

- Category: Crystals & materials
- Example: `sci-form assemble-periodic-operators '[{"matrix":[[-1.0]],"translation":[0,0,0]},{"matrix":[[-0.5]],"translation":[1,0,0]},{"matrix":[[-0.5]],"translation":[-1,0,0]}]' '[{"matrix":[[1.0]],"translation":[0,0,0]}]'`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: assemble-periodic-operators: sin overlap devolvia matrices 0x0 (JSON overlaps [[],[]]) en vez de la identidad, y en Python el default overlap='[]' hacia fallar la funcion; tampoco validaba dimensiones H/S. Ahora kmesh::assemble_periodic_operators devuelve identidad n_basis cuando no hay S, Python/WASM tratan '' y '[]' como sin overlap, se validan dimensiones y docs describen la salida y la identidad. Tests libreria/CLI/Python/WASM.

### CLI-080 `validate-electron-count`

- Category: Crystals & materials
- Example: `sci-form validate-electron-count --n-electrons 2 --n-bands 4 --n-kpoints 8`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: validate-electron-count: usaba n_bands*n_kpoints e ignoraba la degeneracion de spin (2 electrones por banda y k-point), y aceptaba 0 bandas/k-points como validos. Ahora CLI/Python/WASM usan 2*n_bands*n_kpoints con multiplicacion saturante y exigen n_bands>0 y n_kpoints>0; docs aclaran la capacidad y que no inspecciona energias. Tests CLI/Python/WASM de 64/65 electrones y dimensiones cero.

### CLI-081 `edl-profile`

- Category: Electrochemistry
- Example: `sci-form edl-profile`
- Docs: docs/api/cli.md, docs/experimental/alpha.md
- Status: **FIXED**
- Notes: edl-profile: el argumento se llamaba --potential pero se pasaba como carga (C/m2) a Helmholtz/GCS, de modo que 0.05 V producia una caida de ~0.28 V; tampoco validaba potential finito ni permitia negativos. Ahora el dispatcher publico compute_edl_profile es potential-based para todos los modelos (conversion sigma=C_H*phi e inversion numerica GCS), la CLI/Python/WASM usan esa semantica, se rechazan potenciales no finitos y se documenta la conversion y surface_charge_c_per_m2. Tests lib/CLI/Python/WASM.

### CLI-082 `edl-capacitance-scan`

- Category: Electrochemistry
- Example: `sci-form edl-capacitance-scan --v-min=-0.3 --v-max=0.3 -n 5`
- Docs: docs/api/cli.md, docs/experimental/alpha.md
- Status: **FIXED**
- Notes: edl-capacitance-scan: scan_edl_capacitance trataba v_min/v_max como cargas aunque la CLI/docs los llamaban potenciales, asi que la curva C(V) era en realidad C(sigma). Ahora scan_edl_capacitance recorre potenciales y se anadio scan_edl_capacitance_from_charge para el barrido en carga; se validan endpoints finitos y negativos, y CLI/Python/WASM/docs/tests usan la semantica correcta. Paridad GPU conservada convirtiendo a carga en el kernel.

### CLI-083 `edl-helmholtz`

- Category: Electrochemistry
- Example: `sci-form edl-helmholtz`
- Docs: docs/api/cli.md, docs/experimental/alpha.md
- Status: **FIXED**
- Notes: edl-helmholtz: pasaba el potencial en V como densidad de carga C/m2 a compute_helmholtz_profile; con 0.1 V daba 0.1 C/m2 y una caida de 0.565 V. Ahora usa el dispatcher potential-based, acepta potenciales negativos, valida configuracion y reporta surface_charge_c_per_m2. Docs y tests CLI/Python/WASM.

### CLI-084 `edl-gouy-chapman`

- Category: Electrochemistry
- Example: `sci-form edl-gouy-chapman`
- Docs: docs/api/cli.md, docs/experimental/alpha.md
- Status: **FIXED**
- Notes: edl-gouy-chapman: no validaba potential finito y el modelo era correcto en unidades (potencial) pero la documentacion lo mezclaba con carga; ahora rechaza NaN/inf y configuracion no positiva, acepta potenciales negativos y reporta la carga Grahame surface_charge_c_per_m2. Docs y tests CLI/Python/WASM.

### CLI-085 `edl-gcs`

- Category: Electrochemistry
- Example: `sci-form edl-gcs`
- Docs: docs/api/cli.md, docs/experimental/alpha.md
- Status: **FIXED**
- Notes: edl-gcs: pasaba el potencial en V como carga C/m2, con lo que 0.1 V daba una caida de 0.565 V; ahora convierte potencial a carga invirtiendo phi=sigma/C_H+2V_T asinh(sigma/sigma_ref), acepta negativos, valida Stern/dielectricos/ionic strength y reporta carga y caida total igual al potencial. Docs y tests CLI/Python/WASM.

### CLI-086 `edl-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form edl-chart`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: edl-chart: --potential negativo se rechazaba como flag, NaN/inf se colaban hasta el chart (Gouy-Chapman no validaba potential finito) y ionic strength&lt;=0 solo fallaba aguas abajo. Ahora allow_hyphen_values, compute_gouy_chapman_profile/helmholtz/gcs validan entrada finita, se rechaza ionic strength no positiva y docs describen las series potential/charge_density. Tests CLI.

### CLI-087 `capacitance-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form capacitance-chart -n 5`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: capacitance-chart: v-max negativo rechazado, y la serie Q(phi) integraba la densidad de carga truncada a 12 A, dando valores enormes (12905 C/m2 a -0.5 V) en vez de la carga superficial; ahora usa surface_charge_from_potential (Q exacta, 0.0142877 C/m2 a 0.1 V GCS), admite rango descendente, valida n>=2/ionic/potential y la paridad GPU/CPU se conserva. Docs/tests.

### CLI-088 `arrhenius-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form arrhenius-chart --temperatures '[300,400,500]' --rates '[1e-3,1e-1,5]'`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: arrhenius-chart: T=0 dividia por cero, temperaturas negativas y rates&lt;=0 producian ln invalido/NaN y arrays vacios generaban un chart vacio. Ahora exige arrays no vacios, misma longitud, temperaturas finitas >0 y rates finitos >0; docs y test CLI de los rechazos.

### CLI-089 `thermal-prop-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form thermal-prop-chart --activation-free-energy 0.8 --reaction-free-energy=-0.2 --temperatures '[300,400,500]'`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: thermal-prop-chart: reaction free energy negativa requeria '=' (clap la tomaba como flag), una lista de temperaturas vacia producia un chart vacio y los errores del sweep no cubrian el caso vacio. Ahora allow_hyphen_values en ambas energias, rechazo de lista vacia y docs/tests de AFE negativa, T&lt;=0 y lista vacia.

### CLI-090 `phase-portrait-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form phase-portrait-chart --n-steps 5`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: phase-portrait-chart: --n-steps se ignoraba cuando la red JSON traia n_frames>=2 y 0/1 se convertian silenciosamente en 2. Ahora exige n_steps>=2 y lo aplica siempre como n_frames; red demo y red custom de 10 frames con --n-steps 3 dan 3 puntos. Docs/tests.

### CLI-091 `band-structure-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form band-structure-chart '[6]' '[0,0,0]' '[3,0,0,0,3,0,0,0,3]' --n-kpoints-per-segment 3`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: band-structure-chart: coords con longitud no multiple de 3 se truncaban en silencio, lattice con NaN pasaba y --n-kpoints-per-segment 0 generaba un k-path con divisiones por cero. Ahora exige 3*N coords, lattice finita de 9 componentes, al menos un atomo y n>=1. Tests CLI con C (4 bandas, 10 k-points).

### CLI-092 `dos-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form dos-chart --energies '[-1,0,1]' --dos-values '[0.1,0.5,0.1]'`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: dos-chart: no validaba longitudes, finitud, orden de energias ni signo del DOS; un par mal formado producia series x/y descuadradas o null. Ahora exige arrays no vacios e iguales, finitos, energias estrictamente crecientes y DOS>=0. Docs/tests.

### CLI-093 `kpoint-path-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form kpoint-path-chart --n-points-per-segment 5`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: kpoint-path-chart: --n-points-per-segment 0 se clampaba en silencio a 1 en kpath_from_path. Ahora el CLI lo rechaza (>=1) y el test comprueba 4 vertices/16 puntos con n=5. Docs.

### CLI-094 `fermi-surface-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form fermi-surface-chart '[{"matrix":[[-1.0]],"translation":[0,0,0]},{"matrix":[[-0.5]],"translation":[1,0,0]},{"matrix":[[-0.5]],"translation":[-1,0,0]}]' --n-kx 4 --n-ky 4`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: fermi-surface-chart: n-kx/n-ky &lt;2 se clampaban en silencio y una energia de Fermi negativa se rechazaba por clap. Ahora valida n>=2, allow_hyphen_values y finitud de la energia (negativa permitida); docs/tests con cadena 1D y E_F=-1.0.

### CLI-095 `trajectory-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form trajectory-chart "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]' '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]'`
- Docs: docs/api/cli.md
- Status: **PASS**
- Notes: trajectory-chart: el ejemplo CCO->CCO produce 2 series (path_energy y path_distance) de 5 nodos; method invalido, SMILES invalido y coords de longitud incorrecta salen 1. La documentacion se reescribio junto con las demas chart utilities y el test CLI cubre salida y errores.

### CLI-096 `reaction-coordinate-chart`

- Category: Charts (JSON for plotting)
- Example: `sci-form reaction-coordinate-chart "CCO" '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]' '[-0.8930637240409851,0.06926389038562775,0.06360100954771042,0.525542140007019,-0.4220063090324402,-0.14715264737606049,1.3899641036987305,0.4504815340042114,0.46723300218582153,-1.0670149326324463,1.050963044166565,-0.4055410325527191,-1.6034250259399414,-0.6513493061065674,-0.40829432010650635,-1.0958760976791382,0.17840571701526642,1.1490761041641235,0.717086672782898,-0.6168873906135559,-1.2060778141021729,0.5986249446868896,-1.4132779836654663,0.3740762174129486,1.428161859512329,1.354406714439392,0.11307937651872635]'`
- Docs: docs/api/cli.md
- Status: **PASS**
- Notes: reaction-coordinate-chart: produce la serie reaction_coordinate con x=distancia acumulada e y=energia (5 nodos en el ejemplo CCO->CCO); entradas invalidas salen 1. Documentacion y test CLI anadidos.

### CLI-097 `chart-to-json`

- Category: Charts (JSON for plotting)
- Example: `sci-form chart-to-json '{"title":"t","series":[{"series_id":"s","label":"S","x":[0,1],"y":[0,1],"x_unit":"V","y_unit":"A"}]}'`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: chart-to-json: el argumento opcional no leia stdin (solo fallaba con JSON vacio), y la validacion solo comparaba longitudes x/y. Ahora ChartPayload::validate (libreria) exige series_id no vacio y unico, x/y iguales y valores finitos; CLI/Python/WASM la usan, el argumento omitido lee stdin y se documenta el contrato. Test CLI/Python/WASM.

### CLI-098 `chart-from-json`

- Category: Charts (JSON for plotting)
- Example: `sci-form chart-from-json '{"title":"t","series":[{"series_id":"s","label":"S","x":[0,1],"y":[0,1],"x_unit":"V","y_unit":"A"}]}'`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: chart-from-json: una entrada invalida imprimia {"error":...} pero salia 0, el ejemplo del catalogo era el placeholder [JSON] y no leia stdin. Ahora sale 1 con el error en stderr, lee stdin cuando se omite el argumento, valida series_id unico/no vacio y x/y, y el catalogo/docs usan un payload real. Test CLI/Python/WASM.

### CLI-099 `validate-chart-schema`

- Category: Charts (JSON for plotting)
- Example: `sci-form validate-chart-schema '{"title":"t","series":[{"series_id":"s","label":"S","x":[0,1],"y":[0,1],"x_unit":"V","y_unit":"A"}]}'`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: validate-chart-schema: solo comprobaba longitudes x/y y el ejemplo del catalogo era [JSON]; ahora usa ChartPayload::validate (serie no vacia/unica, x/y iguales, valores finitos), lee stdin cuando falta el argumento, mantiene exit 0 y {"valid":false}; catalogo/docs/tests actualizados.

### CLI-100 `pka`

- Category: Electrochemistry
- Example: `sci-form pka "CC(=O)O" "CC(=O)[O-]" --reference-acid "CC(=O)O" --reference-base "CC(=O)[O-]" --reference-pka 4.76 --n-conformers 1`
- Docs: docs/algorithm/redox-pka.md, docs/api/cli.md
- Status: **FIXED**
- Notes: pka: el ciclo relativo funciona (acido acetico como referencia da exactamente 4.76) y valida referencias parciales, pKa no finita, method, n_conformers y SMILES; pero docs/algorithm/redox-pka seguia diciendo 'feat/wave-a' y 'wrappers en progreso', no habia referencia CLI y el error de method listaba pbe0 sin alpha-dft-hybrid. Docs actualizadas (estado, ciclo, opciones, errores), mensaje condicional y tests CLI/Python/WASM. Limite conocido: UHF/STO-3G y benchmark pequeno.

### CLI-101 `redox`

- Category: Electrochemistry
- Example: `sci-form redox "CC(=O)O" "CC(=O)[O-]" --n-electrons 1 --n-conformers 1`
- Docs: docs/algorithm/redox-pka.md, docs/api/cli.md
- Status: **FIXED**
- Notes: redox: el ciclo absoluto cumple E_abs - E_ref = 4.44 V (SHE) y el relativo contra el mismo par da 0 V; valida n_electrons 1..4, referencias parciales, method y potencial finito. Faltaba seccion CLI y la pagina redox-pka estaba desactualizada; docs/tests CLI/Python/WASM anadidos y mensaje de method corregido para pbe0 feature-gated.

### CLI-102 `epr`

- Category: Spectroscopy
- Example: `sci-form epr '[1]' '[0,0,0]' --nucleus 1 --multiplicity 2`
- Docs: docs/algorithm/epr.md, docs/api/cli.md
- Status: **FIXED**
- Notes: epr: el calculo H da a_iso=1420.405751 MHz y densidad 0.394694; docs/algorithm/epr seguia en feat/wave-c, decia 'no wrapper yet' y listaba wrappers como pendientes. Ademas coords no multiplo de 3 se truncaban en parse_elems_coords (ahora error central), un nucleo explicito sin g-factor da error y multiplicidad 0/incompatible se rechaza. Docs y tests CLI/Python/WASM.

### CLI-103 `mp2`

- Category: Quantum chemistry
- Example: `sci-form mp2 '[8,1,1]' '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]'`
- Docs: docs/algorithm/mp2.md, docs/api/cli.md
- Status: **FIXED**
- Notes: mp2: H2O da HF -74.962977684 Ha, correlacion -0.0355206635 Ha (-22.2896 kcal/mol), 7 bases/5 ocupados/2 virtuales; open-shell, atomo sin virtuales y geometria invalida salen 1. docs/algorithm/mp2 seguia en feat/wave-c y decia 'no wrapper'; actualizado, y parse_elems_coords ahora exige 3*N coords. Tests CLI/Python/WASM.

### CLI-104 `xps`

- Category: Spectroscopy
- Example: `sci-form xps '[6,1,1,1,1]' '[0,0,0,0.629,0.629,0.629,0.629,-0.629,-0.629,-0.629,0.629,-0.629,-0.629,-0.629,0.629]' --elements-filter '[6]'`
- Docs: docs/algorithm/xps.md, docs/api/cli.md
- Status: **FIXED**
- Notes: xps: C 1s de metano 300.148 eV (localizacion 0.985); --multiplicity 0 se convertia silenciosamente en 1 via max(1), filtros vacios/desconocidos solo daban bindings vacios y no habia seccion CLI. Ahora XpsConfig rechaza multiplicity=0, filtro sin orbital core da error, coords 3N validadas, docs actualizadas y tests CLI/Python/WASM.

### CLI-105 `gcmc`

- Category: Crystals & materials
- Example: `sci-form gcmc '{"cell":{"lattice":[[10,0,0],[0,10,0],[0,0,10]]},"atoms":[]}' '{"epsilon_kcal_mol":0.0,"sigma_angstrom":3.0,"charge":0.0}' '{"temperature_k":300,"pressures_bar":[1],"equilibration_steps":100,"production_steps":200,"sample_interval":20}'`
- Docs: docs/algorithm/gcmc.md
- Status: **FIXED**
- Notes: gcmc: la caja vacia daba &lt;N>=0.0685 a 1 bar/300 K frente al gas ideal 0.0241 (factor ~2.8). La causa era que insercion y borrado no tenian probabilidad de propuesta constante: al estar vacia solo se proponia insercion, rompiendo el balance detallado en N=0 (y el max_guests forzaba borrado). Ahora se lanza la moneda insert/delete siempre (no-op si no aplica) y translation es un no-op con caja vacia; &lt;N>=0.025 vs 0.0241 (3.6%). Docs actualizadas (estado, gate ideal 5%, propuestas) y tests libreria/CLI/Python/WASM; validacion de payloads (sigma>0, presiones, pasos, celda) intacta.

### CLI-106 `network`

- Category: Reaction networks
- Example: `sci-form network '{"initial_species":["C"],"rules":[{"name":"C1","reactants":["C"],"products":["CC"],"barrier_ev":0.05,"prefactor_s_inv":1e12}],"max_depth":2,"max_species":10}'`
- Docs: docs/algorithm/reaction-networks.md, docs/api/cli.md
- Status: **FIXED**
- Notes: network: el ejemplo C->CC funciona (2 especies, 1 edge, barrera 0.05), pero TemplateRule deserializado saltaba el constructor: reactants vacios, products vacios, barrier_ev=-1 y prefactor=0 se aceptaban y producian redes vacias/silenciosas. Ahora ReactionRule::validate (TemplateRule y SmirksRule) se ejecuta en discover_reaction_network y rechaza nombre vacio, aridad !=1/2, barrera no finita/negativa, prefactor&lt;=0, productos vacios y SMIRKS invalido. docs/algorithm/reaction-networks actualizado (estado y siguientes pasos), seccion CLI anadida y tests libreria/CLI/Python/WASM.

### CLI-107 `raman`

- Category: Spectroscopy
- Example: `sci-form raman O '[8,1,1]' '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]'`
- Docs: docs/algorithm/raman.md, docs/api/cli.md
- Status: **FIXED**
- Notes: raman: el calculo de agua da 3 modos (1757.46/3706.05/3759.69 cm-1) con actividades finitas; --step -0.01 lo rechazaba clap como flag antes de la validacion, la nota del resultado decia que VCD/ROA 'no estan implementados' (falso, tienen modelos propios) y la pagina seguia en feat/wave-a. Ahora allow_hyphen_values, nota corregida, docs de estado/bindings y tests CLI/Python/WASM. Gap conocido F105: polarizabilidad acoplada ~21%.

### CLI-108 `vcd`

- Category: Spectroscopy
- Example: `sci-form vcd O '[8,1,1]' '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]'`
- Docs: docs/algorithm/vcd-roa.md, docs/api/cli.md
- Status: **FIXED**
- Notes: vcd: agua produce 3 modos con rotational_strength finito; --min-frequency negativo se rechazaba como flag, y docs/algorithm/vcd-roa seguia en feat/wave-a, decia 'no wrapper' y listaba wrappers como pendientes. Ahora allow_hyphen_values, validacion >=0 llega al motor, docs actualizadas y tests CLI/Python/WASM; se documenta que es el modelo nuclear charge-current.

### CLI-109 `roa`

- Category: Spectroscopy
- Example: `sci-form roa O '[8,1,1]' '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]'`
- Docs: docs/algorithm/vcd-roa.md, docs/api/cli.md
- Status: **FIXED**
- Notes: roa: agua produce 3 modos con circular_intensity y raman_activity finitos; mismo problema de --min-frequency negativo, docs desactualizadas y 'no wrapper'. Ahora allow_hyphen_values, docs actualizadas (ROA = R_k * A_k, screening) y tests CLI/Python/WASM.

### CLI-110 `qmmm`

- Category: Multiscale
- Example: `sci-form qmmm '{"qm_elements":[8,1,1],"qm_positions":[[0,0,0],[0.9572,0,0],[-0.239987,0.927297,0]],"mm_elements":[8],"mm_positions":[[0,0,5]],"mm_charges":[-0.5]}' '{}'`
- Docs: docs/algorithm/qmmm.md, docs/api/cli.md
- Status: **FIXED**
- Notes: qmmm: el ejemplo da QM -47039.9787 kcal/mol, QM-MM 0.21693 y MM-MM 0 (1 MM); las longitudes/finitud se validaban, pero cargas MM coincidentes con un atomo QM o entre si se saltaban en silencio (r&lt;=1e-10) en vez de ser singulares. Ahora dan error de geometria, y docs (estado feat/wave-b, 'no wrapper', next steps) y la seccion CLI ausente se corrigieron. Tests libreria/CLI/Python/WASM; mechanical embedding documentado.

### CLI-111 `free-energy`

- Category: Thermodynamics
- Example: `sci-form free-energy '[{"origin_state":0,"reduced_potentials":[0,1.5]},{"origin_state":1,"reduced_potentials":[0,1.5]}]' --estimator mbar`
- Docs: docs/algorithm/free-energy.md, docs/api/cli.md
- Status: **FIXED**
- Notes: free-energy: FEP/BAR/MBAR recuperan el offset 1.5 kBT (0.888727 kcal/mol a 298.15 K) y validan muestras/origen/longitudes; pero FreeEnergyConfig no tenia #[serde(default)], asi que un --config parcial como {"tolerance":1e-8} fallaba por campos faltantes. Ahora los campos omitidos usan defaults; docs/algorithm/free-energy seguia en feat/wave-b y no habia seccion CLI. Docs/tests CLI/Python/WASM; FEP exige 2 estados y muestras del estado 0, BAR/MBAR todos los estados.

### CLI-112 `metadynamics`

- Category: Free energy & sampling
- Example: `sci-form metadynamics CCO --steps 200`
- Docs: docs/api/cli.md, docs/validation/full-matrix.md
- Status: **FIXED**
- Notes: metadynamics: CCO 200 pasos da 201 puntos de traza, 3 gaussianas y superficies finitas; --steps 0 se rechaza. MetaDynamicsConfig no tenia #[serde(default)], por lo que un --config parcial fallaba; ahora usa defaults. docs/enhanced-sampling decia 'CLI not exposed', seguia en feat/wave-a y listaba wrappers como pendientes. Docs/tests CLI/Python/WASM.

### CLI-113 `opes`

- Category: Free energy & sampling
- Example: `sci-form opes CCO --steps 200`
- Docs: docs/api/cli.md
- Status: **FIXED**
- Notes: opes: CCO 200 pasos da 201 puntos, 2 kernels y superficies finitas; OpesConfig tampoco tenia serde(default) para configs parciales. Docs actualizadas (CLI metadynamics/opes, estado, limitacion >2 CV pendiente) y tests CLI/Python/WASM; --steps 0, sigma&lt;=0, bias_factor&lt;=1 y pace 0 se rechazan.

### CLI-114 `conformal`

- Category: Machine learning
- Example: `sci-form conformal '[1,2,3]' '[1.1,2.1,3.1]' --coverage 0.9`
- Docs: docs/algorithm/active-learning.md, docs/api/cli.md
- Status: **FIXED**
- Notes: conformal: el ejemplo [1,2,3]/[1.1,2.1,3.1] da radio 0.1, coverage 0.9 y n=3; valida longitudes, arrays vacios, finitud y coverage en (0,1). docs/algorithm/active-learning seguia en feat/wave-b y decia 'model-bound bindings pending' pese a existir CLI/Python/WASM, y no habia seccion CLI. Docs/tests CLI/Python/WASM.

### CLI-115 `rism`

- Category: Solvation
- Example: `sci-form rism '[0,0,0,0,0,0,0,0]' '[0.03,0.03,0.03,0.03,0.03,0.03,0.03,0.03]' '{"nx":2,"ny":2,"nz":2,"box_length_angstrom":8,"temperature_k":300,"bulk_density_angstrom3":0.03,"max_iterations":20,"mixing":0.5,"tolerance":1e-6,"closure":"kh"}'`
- Docs: docs/algorithm/rism.md, docs/api/cli.md
- Status: **FIXED**
- Notes: rism: el ejemplo 2x2x2 ideal-gas converge en 1 iteracion con mean_g=max_g=1 y residual 0; las longitudes/finitud y parametros se validaban. RismConfig no tenia serde(default) (un config parcial fallaba) y nx*ny*nz podia desbordar usize; ahora defaults y checked_mul con error. docs/algorithm/rism seguia en feat/wave-c, decia 'no wrapper' y listaba wrappers pendientes; se anadieron estado, seccion CLI y tests CLI/Python/WASM.

### CLI-116 `kmc`

- Category: Reaction networks
- Example: `sci-form kmc '{"species":[{"id":"A","initial_count":10},{"id":"B","initial_count":0}],"steps":[{"step":{"step_id":"A-to-B","activation_free_energy_ev":0.05,"reaction_free_energy_ev":-0.1,"prefactor_s_inv":1e12},"reactants":[[0,1]],"products":[[1,1]]}],"state":{"temperature_k":500,"pressure_bar":1},"max_events":100,"max_time_s":1,"seed":7,"frame_stride":10}'`
- Docs: docs/algorithm/kmc.md, docs/api/cli.md
- Status: **FIXED**
- Notes: kmc: el ejemplo A->B conserva masa (10 eventos, final [0,10], 3 frames, stopped_on_limit false) y el mismo seed reproduce el JSON; valida indices/coeficientes/limites. KmcConfig no tenia serde(default), asi que un config parcial fallaba; ahora usa defaults. docs/algorithm/kmc seguia en feat/wave-c y listaba wrappers pendientes; se anadieron estado, seccion CLI y tests CLI/Python/WASM (masa, determinismo, errores).

### CLI-117 `pbe0`

- Category: Quantum chemistry
- Example: `sci-form pbe0 '[8,1,1]' '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]' --max-iterations 50`
- Docs: docs/algorithm/hybrid-dft.md, docs/api/cli.md
- Status: **FIXED**
- Notes: pbe0: agua converge en 6 iteraciones (E=-75.245483 Ha, gap 14.5227 eV, 10 e-, 7 bases); pero --max-iterations 0 devolvia un resultado con energia 0 y converged=false con exit 0, y con 1 iteracion imprimia un resultado no convergido como exito. Ahora DftConfig valida max_iterations>=1, multiplicity>=1 y thresholds finitos/positivos, y la CLI solo imprime si converged=true (si no, exit1). docs/algorithm/hybrid-dft seguia en feat/wave-c y pedia exponer wrappers; docs/seccion CLI y tests CLI/Python/WASM actualizados.

### CLI-118 `nmr-all`

- Category: Spectroscopy
- Example: `sci-form nmr-all '[8,1,1]' '[0,0,0,0.9572,0,0,-0.239987,0.927297,0]'`
- Docs: docs/algorithm/nmr-all.md, docs/api/cli.md
- Status: **FIXED**
- Notes: nmr-all: agua devuelve nucleos 1H (2 atomos) y 17O (1 atomo), SCF convergido, sin failures; max_scf_iterations=0, multiplicity=0, geometria invalida y Z=119 salen 1. GiaoNmrConfig no tenia serde(default) (un config parcial fallaba) y docs/nmr-all seguia en feat/wave-c con 'no wrapper' y wrappers como pendientes. Ahora defaults, docs/seccion CLI y tests CLI/Python/WASM.

### CLI-119 `nmr-isotopes`

- Category: Spectroscopy
- Example: `sci-form nmr-isotopes 6`
- Docs: docs/algorithm/nmr-all.md, docs/api/cli.md
- Status: **FIXED**
- Notes: nmr-isotopes: 6 -> [{element:6,mass_number:13,label:'13C'}], 0 -> [] (consulta valida sin isotopos); no habia seccion CLI ni se documentaba el [] y docs/nmr-all decia que no existia wrapper. Docs actualizadas y tests CLI/Python/WASM.

### CLI-120 `active-learning`

- Category: Machine learning
- Example: `sci-form active-learning '{"model":{"trees":[],"n_trees":0,"oob_score":null},"labeled":[{"features":[0.0],"target":0.0},{"features":[1.0],"target":0.0}],"candidates":[[0.0],[0.25],[0.5],[0.75],[1.0]],"acquisition":{"kind":"distance"},"n":1}'`
- Docs: docs/algorithm/active-learning.md, docs/api/cli.md
- Status: **FIXED**
- Notes: active-learning: el ejemplo distance propone [2]; pero n=0 devolvia [] con exit0, un hybrid weight 1.5 se aceptaba, features ragged/longitudes distintas y valores no finitos se colaban (RF usa get().unwrap_or(0)), y distance sin labeled devolvia el primer candidato. Ahora propose_active_learning exige n>=1, dimension unica para labeled/candidates, valores finitos, weight en [0,1] y labeled para distance/hybrid. En Python el JSON invalido ahora es ValueError (antes RuntimeError). Docs/CLI y tests CLI/Python/WASM anadidos.

## Surface inventory (next phase)

All 120 CLI commands are audited. The next phase inventories the public
Rust API, the Python and WASM exports, and every documentation page one
by one, with the same evidence and regression-test standard. Those
surface IDs are appended here as they are completed.

See the [surface audit](./surface-audit) for the Rust/Python/WASM
export counts, the 116-page documentation inventory and the full
[export inventory](./export-inventory).
