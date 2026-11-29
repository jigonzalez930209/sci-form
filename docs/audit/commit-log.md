# Audit commit log

Generated 2026-11-29 18:26 UTC from the repository history with:

```bash
git log --oneline --grep="^audit:"
```

211 audit commits, newest first. The per-function evidence is in [library audit](./library-audit), [CLI audit](./functional-audit) and [surface audit](./surface-audit).

| Commit | Date | Subject |
|---|---|---|
| `0e734f5` | 2026-11-29 | audit: validate connectivity-changing 3D reaction path |
| `ec40b35` | 2026-11-29 | audit: validate 3D reaction path against ASE NEB |
| `fb4a7cf` | 2026-11-28 | audit: strengthen 3D endpoint relaxation |
| `771ac96` | 2026-11-28 | audit: individual PASS checks and formal 3D exclusion |
| `3ac4292` | 2026-11-28 | audit: execute per-row PASS revalidation |
| `7b3eca5` | 2026-11-28 | audit: revalidate PASS rows against named tests |
| `1c68268` | 2026-11-28 | audit: validate 3D reaction dynamics and add WebGPU harness |
| `86f3568` | 2026-11-28 | audit: add checked Rust unit-cell and CIF contracts |
| `60887c6` | 2026-11-28 | audit: map reaction atoms by labelled graph isomorphism |
| `2f50358` | 2026-11-28 | audit: fix periodic triple-bond threshold |
| `3bf1063` | 2026-11-28 | audit: validate GFN, cell and mesh wrappers; document periodic molecules |
| `36ac1d0` | 2026-11-28 | audit: validate EDL profiles, seeds and WASM aliases |
| `7ae92fd` | 2026-11-28 | audit: align kinetics diagnostics and frame counts |
| `3dbd2eb` | 2026-11-28 | audit: validate geometry optimizers and align EHT defaults |
| `0ba141c` | 2026-11-28 | audit: align periodic-molecule validation and tolerance |
| `b85ca76` | 2026-11-28 | audit: validate tree-regressor wrapper counts |
| `db69db0` | 2026-11-28 | audit: validate space-group lookups across surfaces |
| `a9decf0` | 2026-11-28 | audit: reject non-finite GCS profiles and align payloads |
| `2b3e818` | 2026-11-28 | audit: reject non-finite Arrhenius chart points |
| `ee58863` | 2026-11-28 | audit: preserve canonical SMILES fragments and element symbols |
| `8f55934` | 2026-11-28 | audit: validate NMR shift inputs and outputs |
| `b135f55` | 2026-11-28 | audit: refresh reconciliation counts |
| `650d687` | 2026-11-28 | audit: validate ensemble inputs and empty SMILES |
| `b031904` | 2026-11-28 | audit: validate template-network discovery inputs |
| `608ed3b` | 2026-11-28 | audit: validate xTB gradient elements and outputs |
| `5e2ba48` | 2026-11-28 | audit: validate PM3 gradient elements and outputs |
| `a09cb68` | 2026-11-28 | audit: validate framework assembly inputs and supercell cap |
| `e751a34` | 2026-11-28 | audit: reject non-finite EDL chart series |
| `92b8ef6` | 2026-11-28 | audit: validate capacity counts and pin WASM aliases |
| `cd772fb` | 2026-11-28 | audit: validate relative redox references and electron counts |
| `a03efdf` | 2026-11-28 | audit: validate relative pKa references and summaries |
| `d66327c` | 2026-11-28 | audit: harden WebGPU status and experimental-gpu build |
| `b6461e8` | 2026-11-28 | audit: validate HF-3c configuration and closed-shell limits |
| `5debca8` | 2026-11-28 | audit: harden correlated free-energy reweighting |
| `ccb2625` | 2026-11-28 | audit: apply SMIRKS products and validate atom maps |
| `63ca59e` | 2026-11-28 | audit: fix conformer batch rows and ragged input |
| `4eec575` | 2026-11-28 | audit: handle empty worker batches and validate counts |
| `e42d7cd` | 2026-11-28 | audit: map zero-copy buffer errors to ValueError |
| `86c04d8` | 2026-11-28 | audit: correct empty-system capabilities and Python arrays |
| `fe20f47` | 2026-11-28 | audit: correct EHT support metadata and Python arrays |
| `034cf32` | 2026-11-28 | audit: reconcile export inventory with LIB registry |
| `ce5c907` | 2026-11-28 | audit: validate GSM barrier refinement inputs |
| `00f70b9` | 2026-11-28 | audit: validate MLIP model boundary and ONNX outputs |
| `e027536` | 2026-11-28 | audit: validate ANI-TM parameters and AEV contracts |
| `bd87e11` | 2026-11-28 | audit: validate ANI element coverage |
| `da5a439` | 2026-11-28 | audit: validate Gasteiger SMILES and iteration budget |
| `2428dc8` | 2026-11-28 | audit: validate ESP metadata elements and geometry |
| `35164e7` | 2026-11-28 | audit: validate DOS grids, elements and geometry |
| `ef09eca` | 2026-11-28 | audit: validate dipole elements and error taxonomy |
| `9935be7` | 2026-11-28 | audit: validate reactivity descriptor elements |
| `4d6b342` | 2026-11-28 | audit: validate bond-order elements and error taxonomy |
| `d3092d5` | 2026-11-28 | audit: reject invalid atomic numbers in topology |
| `f3da2c5` | 2026-11-28 | audit: validate TPSA graphs and empty SMILES |
| `4fa84db` | 2026-11-28 | audit: validate ECFP controls and Tanimoto compatibility |
| `30662fb` | 2026-11-28 | audit: reject non-finite RMSD inputs and empty SSSR SMILES |
| `0080151` | 2026-11-28 | audit: validate NMR spectrum grids and empty SMILES |
| `a0f2734` | 2026-11-28 | audit: reject empty SMILES in NMR couplings |
| `72454e8` | 2026-11-28 | audit: reject empty SMILES in per-nucleus NMR shifts |
| `caf890b` | 2026-11-28 | audit: validate UFF vibrational geometry and payload |
| `dc7a960` | 2026-11-28 | audit: validate 2D OPES inputs and grids |
| `51428e0` | 2026-11-28 | audit: validate external HOSE databases |
| `bbcaa6b` | 2026-11-28 | audit: validate configurable UHF controls |
| `6861e46` | 2026-11-28 | audit: derive NEB backend availability from element coverage |
| `9087c56` | 2026-11-28 | audit: reject empty SMILES in NEB single-point queries |
| `ce6ad67` | 2026-11-28 | audit: validate UFF NEB wrapper counts and coordinates |
| `b362321` | 2026-11-28 | audit: validate configurable NEB counts and image caps |
| `e06474a` | 2026-11-28 | audit: validate broadened IR grid sizes |
| `791a465` | 2026-11-28 | audit: validate HOSE code radii and document sphere format |
| `7f30154` | 2026-11-28 | audit: validate GIAO charges and iteration counts |
| `80f6a27` | 2026-11-28 | audit: lock GB solvation decomposition parity |
| `d827898` | 2026-11-28 | audit: document and test explicit ESP grid configuration |
| `2a67854` | 2026-11-27 | audit: flatten EHT/UFF fallback payloads and fix mode docs |
| `6f1e61f` | 2026-11-27 | audit: align compare_methods geometry and payloads |
| `9a30752` | 2026-11-27 | audit: add checked multi-linker framework assembly |
| `cad6844` | 2026-11-27 | audit: validate stereo coordinate slices before assignment |
| `3cedb02` | 2026-11-27 | audit: use CIP trees for graph-feature stereocenters |
| `06f520e` | 2026-11-27 | audit: classify MP2 input errors as ValueError |
| `72a271e` | 2026-11-27 | audit: route GETAWAY through checked validation |
| `f55a6bb` | 2026-11-27 | audit: populate ML descriptor charges and aromaticity |
| `6c17a78` | 2026-11-27 | audit: validate PBE0 iterations and document basis |
| `0674204` | 2026-11-27 | audit: correct EEQ energy conversion and refresh docs |
| `0202e8b` | 2026-11-27 | audit: validate D4 parameters and refresh dispersion docs |
| `b66ccf8` | 2026-11-27 | audit: fix ROHF frontier, high-spin guard and error taxonomy |
| `67d5a05` | 2026-11-27 | audit: document and test EHT gradient parity |
| `d046c10` | 2026-11-27 | audit: fix odd-electron population frontier and stale diagrams |
| `e1ae83e` | 2026-11-27 | audit: validate CISD state counts across bindings |
| `65a3797` | 2026-11-27 | audit: validate MMFF94 geometries and breakdown |
| `481d68a` | 2026-11-27 | audit: validate UFF geometries and aromatic heuristic |
| `810db0e` | 2026-11-27 | audit: fix empirical pKa site classification |
| `9c6f669` | 2026-11-27 | audit: validate pKa and redox references before solving |
| `81ef190` | 2026-11-27 | audit: validate periodic RandNLA meshes and operator pairing |
| `c397339` | 2026-11-27 | audit: validate multi-method DOS geometry across methods |
| `fc980a9` | 2026-11-27 | audit: validate ALPB elements, surface tension and Born radii |
| `04cf65c` | 2026-11-27 | audit: reject dummy atomic numbers in SASA and non-polar solvation |
| `667b07d` | 2026-11-27 | audit: require forest feature dimension in active learning |
| `66d4308` | 2026-11-27 | audit: classify all-nuclide NMR input errors |
| `a951976` | 2026-11-27 | audit: validate periodic phases, BZ integration and k-mesh weights |
| `4c3dc86` | 2026-11-27 | audit: cover DOS chart values and limits |
| `e20a83b` | 2026-11-27 | audit: classify EDL chart input failures as ValueError |
| `80894aa` | 2026-11-27 | audit: validate band-structure chart atoms and lattice |
| `b325087` | 2026-11-27 | audit: validate periodic operator blocks for charts and DOS |
| `47cbf69` | 2026-11-27 | audit: require rectangular chart series for record-batch packing |
| `746bb38` | 2026-11-27 | audit: validate trajectory and reaction-coordinate chart endpoints |
| `2281eee` | 2026-11-27 | audit: reject duplicate species in phase-portrait networks |
| `5c3891f` | 2026-11-27 | audit: reject non-finite ln(K) in thermal-property charts |
| `58936d7` | 2026-11-27 | audit: validate GSM+MBH+HTST adapter and measure ethane torsion |
| `9283b22` | 2026-11-27 | audit: validate ensemble J-coupling conformer geometry |
| `795f56f` | 2026-11-27 | audit: measure xTB, GFN and HF-3c GSM backends |
| `a5e0e19` | 2026-11-27 | audit: reject invalid EDL dielectrics and profile extents |
| `f14f7cd` | 2026-11-27 | audit: validate periodic KPM DOS parameters |
| `78996bb` | 2026-11-27 | audit: bound k-mesh sizes and validate grid dimensions |
| `e9d61ac` | 2026-11-27 | audit: validate Raman/VCD/ROA steps and SMILES errors |
| `a4c3557` | 2026-11-27 | audit: canonicalize reaction-network rules before discovery |
| `b46074b` | 2026-11-27 | audit: classify free-energy validation failures as input errors |
| `e1a9bc9` | 2026-11-27 | audit: classify 3D-RISM validation failures as input errors |
| `70ac3d7` | 2026-11-27 | audit: classify conformal calibration errors as ValueError |
| `2fcf0bb` | 2026-11-27 | audit: classify enhanced-sampling input errors as ValueError |
| `4565834` | 2026-11-27 | audit: classify GCMC validation failures as input errors |
| `dbd7581` | 2026-11-27 | audit: classify kMC configuration errors as ValueError |
| `dd326fb` | 2026-11-27 | audit: validate microkinetic frames and steady-state tolerance |
| `75c225c` | 2026-11-27 | audit: reject open-shell multiplicities in xTB QM/MM |
| `86d421d` | 2026-11-27 | audit: validate HTST prefactor, pressure and empty sweeps |
| `c4d58bf` | 2026-11-27 | audit: keep full DOS precision and validate before EHT |
| `956c22e` | 2026-11-27 | audit: classify XPS input errors and validate filters |
| `02ba591` | 2026-11-27 | audit: validate EPR nucleus range and error taxonomy |
| `594173b` | 2026-11-27 | audit: validate CPM surface and GIAO NMR, fix CPM WASM gate |
| `3bb6192` | 2026-11-27 | audit: prevent NMR triplet panics and validate spectra |
| `e93ac99` | 2026-11-27 | audit: classify Gasteiger input errors and correct iteration docs |
| `325f966` | 2026-11-27 | audit: validate EHT Wolfsberg-Helmholtz constant across surfaces |
| `87727f7` | 2026-11-27 | audit: validate reactivity and ML descriptor coordinate contracts |
| `82d768d` | 2026-11-27 | audit: validate dipole coordinate lengths in Python |
| `3232948` | 2026-11-27 | audit: validate RMSD matrix, Butina clustering and diverse ensembles |
| `431b808` | 2026-11-27 | audit: share validated ESP grid metadata across surfaces |
| `a965b4d` | 2026-11-27 | audit: validate assign_peaks and PM3 GSM backend |
| `941a339` | 2026-11-27 | audit: validate vibrational analysis and IR spectrum wrappers |
| `5ba6c45` | 2026-11-27 | audit: validate MMFF94 GSM path and fluorescence config |
| `cf69179` | 2026-11-27 | audit: validate sTDA UV-Vis parameters and docs |
| `6194afa` | 2026-11-27 | audit: validate periodic EHT band structure inputs |
| `17a703a` | 2026-11-27 | audit: validate PSD geometry bindings and metadata |
| `9ca8c3d` | 2026-11-27 | audit: validate module metadata and UV-Vis parameters |
| `be7b2ca` | 2026-11-27 | audit: validate GSM strings and SDR embedding inputs |
| `8fdc8f0` | 2026-11-27 | audit: fix CGA torsion direction and rotation guards |
| `f62c92c` | 2026-11-27 | audit: validate Obara-Saika Boys, ERI and Schwarz guards |
| `ce41858` | 2026-11-27 | audit: validate MLFF descriptors and network shapes |
| `66f5a22` | 2026-11-27 | audit: validate EEM charge bindings and geometry |
| `c85197b` | 2026-11-27 | audit: reconcile ReaxFF energy components with analytic gradient |
| `f0c7508` | 2026-11-27 | audit: validate ReaxFF gradient and energy breakdown |
| `947a742` | 2026-11-27 | audit: validate alpha DFT bindings and geometry |
| `1b8e670` | 2026-11-27 | audit: validate beta CPM charges and bindings |
| `9a1e20a` | 2026-11-27 | audit: validate RandNLA bindings and config |
| `2d230f0` | 2026-11-27 | audit: validate MBH frequencies and fused rigid blocks |
| `90eca84` | 2026-11-26 | audit: fix KPM Mulliken atom aggregation and valence charges |
| `166dac1` | 2026-11-26 | audit: validate beta KPM DOS bindings and docs |
| `d3e4d66` | 2026-11-26 | audit: bound reaction dynamics scope and validate its inputs |
| `f975fdd` | 2026-11-26 | audit: validate orbital mesh and multi-backend MD controls |
| `5399d47` | 2026-11-26 | audit: validate ECFP batch width, order and parity |
| `801c382` | 2026-11-26 | audit: validate bond-order and coordination-topology entry points |
| `8444e30` | 2026-11-26 | audit: validate library-only MD, MLIP and ANI entry points |
| `47fb6ab` | 2026-11-26 | audit: complete CLI catalogue and harden v2 command surfaces |
| `4fce571` | 2026-11-26 | audit: validate chart inputs and use exact EDL surface charge |
| `06c32dd` | 2026-11-26 | audit: make EDL commands potential-based across models |
| `9fb1fd8` | 2026-11-26 | audit: harden periodic Bloch assembly and electron validation |
| `53cd0a3` | 2026-11-26 | audit: validate periodic RandNLA sketch size and example mesh |
| `ffc3082` | 2026-11-26 | audit: validate periodic KPM DOS windows and bounds |
| `7fae6a7` | 2026-11-26 | audit: expose full k-mesh points and centering |
| `785a80e` | 2026-11-26 | audit: record write-cif validation |
| `6cb3ab7` | 2026-11-26 | audit: align periodic-molecule catalogue example |
| `d6dc6a8` | 2026-11-26 | audit: validate CIF input and output structures |
| `4e49128` | 2026-11-26 | audit: validate hapticity geometry and bonds |
| `80e2a64` | 2026-11-26 | audit: validate periodic-molecule inputs |
| `b8ef56f` | 2026-11-26 | audit: make space-group selectors mutually exclusive |
| `fa73fda` | 2026-11-26 | audit: validate framework assembly inputs |
| `cce9969` | 2026-11-26 | audit: reject degenerate unit cells |
| `51f5f1a` | 2026-11-26 | audit: validate IR peak-assignment inputs |
| `9557254` | 2026-11-26 | audit: validate tree-model training inputs |
| `7376e3e` | 2026-11-26 | audit: validate ANI-TM AEV elements and geometry |
| `9e3a3e9` | 2026-11-26 | audit: fix GETAWAY leverages for planar molecules |
| `4490973` | 2026-11-26 | audit: validate RDF sampling and charge inputs |
| `4891667` | 2026-11-26 | audit: validate WHIM geometries and document the descriptors |
| `9a5d826` | 2026-11-26 | audit: keep the canonical method-error wording for line shapes |
| `372e106` | 2026-11-26 | audit: stabilize GSM path growth and reject degenerate saddles |
| `e1adc77` | 2026-11-26 | audit: honor microkinetic frame counts and tolerance |
| `75d632e` | 2026-11-26 | audit: accept signed HTST inputs and document transition-state theory |
| `c85d95b` | 2026-11-26 | audit: reject empty GSM molecules and document backend comparisons |
| `f47098d` | 2026-11-26 | audit: validate NEB single-point coordinates and document paths |
| `ee1dd87` | 2026-11-26 | audit: validate simplified NEB path parameters |
| `eed76a3` | 2026-11-26 | audit: validate CPM inputs and correct its documentation |
| `6a8e6f5` | 2026-11-26 | audit: validate D4 geometries and correct dispersion docs |
| `5adcadf` | 2026-11-26 | audit: fix ALPB dielectric parsing and documentation |
| `5dad8e6` | 2026-11-26 | audit: use validated OBC Born radii in GB solvation |
| `58da490` | 2026-11-26 | audit: validate SASA probe radii and document the surface |
| `de8a13d` | 2026-11-26 | audit: document force-field breakdown term omission |
| `cbb012e` | 2026-11-26 | audit: classify UFF coordinate errors correctly |
| `553d61a` | 2026-11-26 | audit: validate framework optimization settings and cells |
| `f26c1ac` | 2026-11-26 | audit: make EHT optimization settings effective and validated |
| `2ad2bdd` | 2026-11-26 | audit: document EHT gradients and correct EHT API examples |
| `f17c1ec` | 2026-11-26 | audit: correct semiempirical gradient documentation and tests |
| `7a080aa` | 2026-11-26 | audit: validate IR spectrum inputs and fix element-aware assignments |
| `d6e6939` | 2026-11-26 | audit: normalize DOS method names and validate multimethod input |
| `815276b` | 2026-11-26 | audit: reject degenerate DOS windows and correct DOS docs |
| `ef2dee7` | 2026-11-26 | audit: fix ESP option parsing and documentation |
| `e830d08` | 2026-11-26 | audit: correct dipole documentation and add CLI check |
| `c3b3410` | 2026-11-26 | audit: expose Mulliken AO populations and correct population docs |
| `bada7c1` | 2026-11-26 | audit: validate EEQ geometries and total charge across surfaces |
| `79eec3f` | 2026-11-26 | audit: support every documented ANI element in the CLI |
| `ff45051` | 2026-11-25 | audit: validate CISD inputs and fix transition ordering |
| `260f0d0` | 2026-11-25 | audit: fix HF-3c element validation and ROHF projected energy |
| `01c769a` | 2026-11-25 | audit: fix ensemble pKa/aromaticity and J-coupling validation |
| `12b892e` | 2026-11-25 | audit: fix embed-diverse and filter-diverse error handling |
| `90c054c` | 2026-11-25 | audit: fix charge convergence, document descriptors and extend inventory |
| `39df64b` | 2026-11-25 | audit: fix batch/parse/info, document canonical/rings/stereo, start inventory |
