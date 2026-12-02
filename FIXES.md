# FIXES — campaña de simulación experimental (2026-12-02)

Este archivo acumula **todos** los problemas, ajustes y decisiones encontrados
durante la campaña de 75 moléculas con el stack de simulación de `sci-form`.
Cada entrada incluye evidencia reproducible, causa raíz y la acción tomada o
recomendada. El informe de resultados está en
[`reports/validation/experimental-campaign-2026-12-02.md`](reports/validation/experimental-campaign-2026-12-02.md);
los datos crudos, en el `.json` hermano.

## 0. Entorno y alcance

- Fecha: 2026-12-02.
- GPU: NVIDIA GeForce RTX 5050 (8 GB), driver 595.99.02, Vulkan 1.4.341;
  `wgpu 29` reporta backend `Vulkan`.
- CPU: Linux x86-64; compilación `--release` (LTO).
- Corpus: 75 moléculas gas-phase (hidruros, alcanos, alquenos, aromáticos,
  heteroaromáticos, alcoholes, éteres, carbonilos, ácidos, ésteres, aminas,
  nitrilos, halocarbonos, azufre, diazo, cumulenos y heterociclos difíciles).
  Referencias: NIST Chemistry WebBook y NIST CCCBDB (2026); las 8 moléculas
  añadidas al final se copiaron de
  `tests/fixtures/benchmark_100_molecules.json`.
- Métodos: PM3, GFN1-xTB, GFN2-xTB, EHT y HF-3c (subconjunto de 65 moléculas,
  ≤7 átomos pesados).
- Protocolo: embedding ETKDGv2 (seed 42) → relajación PM3 → single point de
  todos los métodos sobre la geometría PM3-optimizada (si la relajación no
  converge se conserva ETKDG y se excluye PM3). Los IP son Koopmans
  (−HOMO); los dipolos PM3/GFN1/GFN2/HF-3c usan cargas Mulliken y el de EHT usa
  el dipolo orbital de EHT.
- Comandos:
  ```bash
  cargo build --release -p sci-form-cli
  python3 scripts/validation/experimental_molecule_campaign.py --hf3c
  cargo build --release -p sci-form-cli --features experimental-gpu
  python3 scripts/validation/gpu_cpu_campaign.py
  cargo test --release --features experimental-gpu --test gpu_parity -- --nocapture
  ```

## 1. Resumen de la campaña

| Observable | Método | n | MAE | Mediana | Sesgo | Máx. abs. | R² |
|---|---|---|---:|---:|---:|---:|---:|
| ΔHf (kcal/mol) | PM3 | 70 | 4.30 | 3.34 | +2.37 | 32.12 | 0.982 |
| IP vertical (eV) | PM3 | 70 | 0.65 | 0.59 | +0.32 | 1.79 | 0.826 |
| IP vertical (eV) | GFN2-xTB | 75 | 1.07 | 1.02 | +0.82 | 2.64 | 0.526 |
| IP vertical (eV) | HF-3c | 65 | 1.57 | 1.42 | −1.39 | 5.73 | −0.127 |
| IP vertical (eV) | GFN1-xTB | 75 | 1.94 | 2.04 | +1.85 | 3.15 | −0.368 |
| IP vertical (eV) | EHT | 75 | 2.77 | 2.74 | +2.77 | 5.56 | −1.808 |
| Dipolo (D) | GFN2-xTB | 75 | 0.40 | 0.20 | −0.08 | 2.29 | 0.719 |
| Dipolo (D) | GFN1-xTB | 75 | 0.41 | 0.29 | +0.01 | 2.07 | 0.736 |
| Dipolo (D) | HF-3c | 65 | 0.50 | 0.42 | −0.30 | 2.04 | 0.605 |
| Dipolo (D) | PM3 | 70 | 0.61 | 0.54 | −0.34 | 3.76 | 0.480 |
| Dipolo (D) | EHT | 75 | 4.80 | 2.30 | +4.78 | 62.14 | −64.4 |

Geometría del embedding ETKDGv2 frente a longitudes de enlace experimentales:
n = 20, MAE = 0.0252 Å, RMSE = 0.0360 Å, sesgo = +0.0150 Å, máx. = 0.1006 Å.

Los fallos de ejecución son CH3Br y CH3I en PM3 (FIX-01); diazometano,
aleno y ácido nítrico no alcanzan el mínimo PM3 (FIX-21) y sus valores PM3
se excluyen (70/75 usables). El resto de métodos converge en las 75
moléculas (HF-3c en 65 debido al límite de tamaño/base).

## 2. Problemas encontrados

### FIX-01 — CRÍTICO: PM3 legacy (Z > 17) devuelve calores de formación imposibles

- Evidencia: `sci-form pm3` sobre la geometría de embedding:
  - bromometano (CH3Br): ΔHf = **+4155.51 kcal/mol** (experimental −8.4).
  - yodometano (CH3I): ΔHf = **+3545.36 kcal/mol** (experimental +3.3).
  - bromobenceno: ΔHf ≈ **+9995 kcal/mol**, SCF **no converge** (500
    iteraciones); yodobenceno: ≈ **+5700 kcal/mol**, 500 iteraciones.
  - 1-bromopropano: ΔHf ≈ **+6496 kcal/mol**.
  - el SCF de CH3Br/CH3I converge (`converged=true`), pero la energía atómica
    de referencia usada por el camino legacy no es válida para Br/I.
  - el gradiente PM3 de CH3Br llega a |g| ≈ 3.3×10⁵ eV/Å, por lo que la
    relajación geométrica diverge.
- Causa raíz: `solve_pm3` (`src/pm3/solver.rs:772`) envía Z ≤ 17 al solver
  fiel MOPAC y hace *fallback* silencioso al NDDO legacy para Z > 17. La
  fórmula legacy de energía atómica aislada (`src/pm3/solver.rs:64`) y la
  conversión a ΔHf (`src/pm3/solver.rs:688`) solo están validadas para los
  elementos ligeros; para Br/I la suma de referencia se desvía cientos de eV.
- Acción en la campaña: los resultados PM3 de Br/I se marcan `trusted=false`
  y se excluyen de las métricas.
- Acción recomendada: extender el solver fiel a Br/I (y a PM3(tm)) o **rechazar**
  el fallback legacy con un error explícito. Mientras tanto, no usar PM3 para
  Br/I ni para metales de transición.

### FIX-02 — ALTO: el adaptador GPU de PM3 es inalcanzable para la química normal

- Evidencia: `solve_pm3` usa el solver fiel para todo Z ≤ 17 y ese solver
  **no tiene rama GPU**. La rama GPU (`src/pm3/solver.rs:486`, kernel en
  `src/pm3/gpu.rs`) solo vive en el camino legacy, que únicamente se ejecuta
  para Z > 17.
- Consecuencia: compilar `--features experimental-gpu` no acelera PM3 en
  moléculas orgánicas; el único PM3 que toca la GPU es el camino legacy de
  Br/I, cuyos números son inválidos (FIX-01). Medido en la campaña GPU:
  bromobenceno 0.759 s GPU vs 0.246 s CPU (0.32×), yodobenceno 0.788 vs
  0.258 (0.33×), 1-bromopropano 0.391 vs 0.034 (0.09×). El SCF legacy de
  bromobenceno/yodobenceno **no converge** (500 iteraciones, `converged=false`).
- La paridad numérica del kernel f32 sí es buena (Δ relativo ~10⁻⁶), pero
  acelera una ruta rota.
- Acción recomendada: portar el build de la matriz G al solver fiel, o
  retirar el kernel GPU de PM3 y documentar PM3 como CPU-only.

### FIX-03 — ALTO: GFN1/GFN2 no usan los kernels GPU que existen

- Evidencia: `build_gfn1_gamma_gpu` y `build_gfn2_gamma_gpu` están definidos en
  `src/xtb/gpu.rs`, pero no tienen llamadores. El único llamador de
  `build_xtb_gamma_gpu` es `src/xtb/solver.rs:321`, que pertenece al solver
  GFN0-ish legacy. La API pública `compute_xtb` (`src/lib.rs:2293`) llama a
  `solve_gfn2`, que es CPU puro.
- Consecuencia: `sci-form gfn2`/`xtb` no se acelera con GPU; el adaptador xTB
  GPU es, en la práctica, código muerto para la ruta pública.
- Acción recomendada: conectar `build_gfn2_gamma_gpu`/`build_gfn1_gamma_gpu`
  en los SCC correspondientes con fallback CPU y reporte de backend, o
  eliminarlos y declarar GFN1/GFN2 CPU-only.

### FIX-04 — ALTO: la ruta GPU de HF-3c duplica trabajo y crea el dispositivo por llamada

- Evidencia: `src/hf/api.rs:230` calcula **primero** los ERI en CPU
  (`compute_eris(&basis)`), y después, si hay GPU, vuelve a calcularlos en GPU
  y copia el tensor N⁴ completo. `src/hf/scf.rs:119` llama a
  `GpuContext::try_create()` en cada SCF (y `api.rs` ya creó otro contexto),
  en vez de usar `GpuContext::shared()`.
- Consecuencia: para moléculas pequeñas la GPU no puede ganar: se paga el
  cálculo CPU + la creación de adapter/device + la copia del tensor. Medido
  tras paralelizar el ERI CPU (FIX-16): benceno HF-3c CPU 2.01 s vs GPU
  4.60 s; piridina 1.99 vs 4.19 s; agua 0.020 s vs 0.552 s. La GPU es
  **más lenta** en todos los casos medidos.
- Acción recomendada: usar el contexto compartido, omitir el cálculo CPU de
  ERI cuando la GPU tenga éxito, y aplicar un umbral de tamaño para no
  despachar GPU en sistemas pequeños.

### FIX-05 — ALTO: HF-3c por CLI calculaba 5 estados CIS por defecto

- Evidencia: antes del cambio, `sci-form hf3c` con benceno no terminaba en
  >5 min; con `--cis-states 0` tarda **16.8 s** y devuelve el estado
  fundamental. Naftaleno seguía tardando >300 s y se abortó.
- Causa: `cmd_hf3c` fijaba `n_cis_states: 5` sin opción para desactivarlo.
- Acción tomada: se añadió `--cis-states <N>` (default 5 para no romper la
  salida histórica) y la campaña usa `--cis-states 0`.
- Acción recomendada: cambiar el default a 0 o calcular CIS solo si el
  usuario lo pide; documentar el coste.

### FIX-06 — MEDIO: el CLI no exponía `experimental-gpu`

- Evidencia: `cargo build --release -p sci-form-cli --features experimental-gpu`
  fallaba con “package `sci-form-cli` does not have feature `experimental-gpu`”.
- Causa: `crates/cli/Cargo.toml` no reenviaba la feature al crate core.
- Acción tomada: se añadió `experimental-gpu = ["sci-form/experimental-gpu"]`.
  Verificado con la compilación release y `gpu-status` (backend Vulkan).

### FIX-07 — MEDIO: no había forma de forzar CPU en un build GPU

- Evidencia: sin un interruptor, comparar CPU vs GPU requería dos binarios y
  no se podía aislar el efecto del adaptador.
- Acción tomada: `SCIFORM_DISABLE_GPU=1` hace que `GpuContext::try_create`
  devuelva el fallback CPU con razón explícita; `sci-form gpu-status` imprime
  backend, `gpu_available`, `state` y `reason`. Ver
  `src/gpu/context.rs` y `crates/cli/src/calc_cmds.rs`.

### FIX-08 — MEDIO: adaptadores GPU presentes pero solo usados por tests o muertos

Inventario verificado por búsqueda de llamadores:

| Módulo | Llamadores fuera de `src/gpu` | Estado |
|---|---|---|
| `density_grid_gpu`, `orbital_grid`, `esp_grid_gpu` | `src/lib.rs`, WASM | Conectado |
| `two_electron_gpu`, `fock_build_gpu` | `src/hf` | Conectado (con FIX-04) |
| `gamma_matrix_gpu` | tests / SCF experimental | Parcial |
| `eeq_gpu`, `cpm_gpu` | tests de paridad | Solo test |
| `d4_dispersion_gpu`, `alpb_born_gpu` | tests de benchmark | Solo test |
| `stda_gpu`, `hessian_gpu` | tests de sesión | Solo test |
| `mmff94_gpu` | **ninguno** | Muerto |
| `ani_aev_gpu` | **ninguno** | Muerto |
| `hct_born_gpu` | **ninguno** | Muerto |

- Acción recomendada: decidir por módulo entre “conectar a la API pública”,
  “mover a tests/benchmarks” o “eliminar”. Mantener kernels sin llamadores
  aumenta el coste de compilación y da una falsa impresión de cobertura GPU.

### FIX-09 — MEDIO: ANI no es simulable contra experimento

- Evidencia: `crates/cli/src/calc_cmds.rs:193` construye redes
  `make_test_model` con pesos aleatorios y avisa por stderr de que las
  energías no son físicas. No hay pesos ANI-2x/ANI-TM entrenados en el repo.
- Consecuencia: ANI no entra en la comparación experimental; no se puede
  afirmar precisión de ANI-2x con este binario.
- Acción recomendada: empaquetar pesos entrenados (o descarga verificada) y
  un test de referencia; mientras tanto, marcar el comando como
  “experimental, sin pesos”.

### FIX-10 — MEDIO: el dipolo EHT no es cuantitativo (y falla de forma extrema en nitro)

- Evidencia: EHT MAE = 4.80 D, mediana 2.30 D, máximo **62.14 D**
  (nitrosobenceno: 66.36 D vs 4.22 D experimental). Agua: 3.24 D vs 1.85 D;
  acetona: 11.28 D vs 2.88 D; benzonitrilo: 15.67 D vs 4.18 D.
- Causa: `compute_dipole_from_eht` usa cargas Mulliken de EHT; EHT no codifica
  cargas formales ni la química donor-aceptor del grupo nitro, y produce
  distribuciones de carga no físicas (p. ej. −1.9 e sobre un O del NO2).
- Acción tomada: la campaña reporta EHT con mediana y máximo, y lo excluye de
  la conclusión de “mejor dipolo”.
- Acción recomendada: no usar EHT para dipolos cuantitativos; añadir un aviso
  o un guard cuando |μ| > 30 D en una molécula neutra.

### FIX-11 — MEDIO: longitudes de enlace del embedding desviadas en hidruros inorgánicos

- Evidencia (ETKDGv2, seed 42): HCl 1.3756 Å vs 1.2750 (+0.1006); HF 0.9855 Å
  vs 0.9170 (+0.0685); CO2 1.2343 Å vs 1.1600 (+0.0743); amoníaco 1.0415 vs
  1.0124 (+0.0291); agua 0.9860 vs 0.9572 (+0.0288).
- Causa probable: las cotas de distancia/el campo de fuerza interno del
  embedding no tienen parámetros específicos para estos enlaces; el resultado
  es una geometría más larga que la experimental.
- Impacto: afecta a los single points de métodos que no relajan la geometría
  (EHT/GFN1/GFN2/HF-3c) y a la comparación de geometría.
- Acción recomendada: ampliar la tabla de cotas UFF/ETKDG para H–F, H–Cl y
  CO2, o relajar con el método de destino antes de comparar.

### FIX-12 — MEDIO: el ΔHf PM3 es extremadamente sensible a la geometría

- Evidencia: naftaleno con geometría ETKDG: ΔHf = 127.42 kcal/mol
  (experimental 36.1); tras relajación PM3: 40.81 (error +4.7). Tolueno:
  35.81 → 14.58 (experimental 12.0). La campaña pasó de MAE 123.55 (sin relajar) a 4.30
  kcal/mol al relajar en PM3 (3.34 en el subconjunto de 67 originales); el
  máximo es 32.12 (isoxazol).
- Causa: PM3 no es variacional respecto a la geometría de entrada; un enlace
  C–C 0.03 Å fuera del mínimo produce decenas de kcal/mol.
- Acción tomada: la campaña relaja en PM3 antes de calcular ΔHf y reporta el
  efecto ETKDG→PM3 por molécula (sección 2.1 del informe).
- Acción recomendada: documentar en `compute_pm3` que el ΔHf solo es
  interpretable en un mínimo PM3 (o añadir un flag de optimización).

### FIX-13 — BAJO: sesgo sistemático de IP en GFN1 y EHT

- Evidencia: GFN1 +1.85 eV de sesgo (MAE 1.94); EHT +2.77 eV (MAE 2.77);
  GFN2 +0.82; PM3 +0.32; HF-3c −1.39.
- Causa: Koopmans sobre el HOMO no es el IP vertical; GFN1/EHT carecen de
  relajación orbital. No es un bug de implementación, pero invalida usar
  −HOMO como IP cuantitativo.
- Acción recomendada: documentar el sesgo por método y, si se necesita IP
  cuantitativo, implementar ΔSCF (catión) en PM3/GFN2.

### FIX-14 — BAJO: unidades inconsistentes entre resultados

- Evidencia: PM3/GFN1/GFN2/EHT devuelven `homo_energy` en eV; HF-3c lo
  devuelve en Hartree (`src/hf/api.rs:93`). El JSON del CLI no incluye un
  campo `unit`. La campaña convierte HF-3c con 27.211386.
- Acción recomendada: añadir `energy_unit` a los resultados o normalizar a eV
  en la capa pública.

### FIX-15 — BAJO: `Gfn2Result::atomic_dipoles` dice Debye pero contiene unidades internas

- Evidencia: el campo está documentado como “Atomic dipole moments (Debye,
  per atom)” (`src/xtb/gfn2.rs:147`), pero se construye con `dpat.clone()`
  (`src/xtb/gfn2.rs:1171`), que son unidades atómicas (e·bohr). El campo
  `atomic_dipoles_raw` recibe el mismo valor.
- Impacto: un consumidor que use `atomic_dipoles` como Debye se equivoca por
  un factor 2.5417.
- Acción recomendada: convertir a Debye al serializar o corregir la
  documentación y exponer un helper de dipolo total.

### FIX-16 — RESUELTO: HF-3c usaba el motor ERI serial aunque `parallel` estuviera activo

- Evidencia: `src/hf/integrals.rs:35` llamaba a
  `TwoElectronIntegrals::compute` (serial) en vez de `compute_parallel`, pese
  a que el crate se compila con `parallel` por defecto. Benceno HF-3c:
  **16.695 s → 2.068 s** (8.1×) tras el cambio; la energía coincide a
  2×10⁻⁹ Hartree con la ruta serial.
- Acción tomada: `compute_eris` usa `compute_parallel` bajo
  `#[cfg(feature = "parallel")]` y conserva la ruta serial sin la feature.
- Estado: arreglado. HF-3c sigue siendo el método más caro (O(N⁴)); con
  8 workers la campaña completa tarda ~99 s, pero ahora el coste es
  razonable para moléculas ≤7 átomos pesados.
- La ruta GPU de HF-3c sigue siendo más lenta que la CPU (FIX-04).

### FIX-17 — INFORMATIVO: el build debug es inutilizable para HF-3c

- Evidencia: naftaleno HF-3c en debug no terminó en >10 min; en release con
  `--cis-states 0` el benceno tarda 16.8 s.
- Acción: usar siempre `--release` para HF-3c y para la campaña.

### FIX-18 — INFORMATIVO: el catálogo del CLI ahora incluye `gpu-status`

- Se añadió el comando `sci-form gpu-status` y su entrada en
  `crates/cli/src/catalog.tsv`; `tests/guide.rs` exige que todo comando tenga
  entrada y que el ejemplo funcione. El comando no falla en CPU-only.

### FIX-19 — CRÍTICO (GPU): HF-3c en GPU reporta `converged=false` aunque la energía converge

- Evidencia: agua HF-3c CPU: `converged=true`, 10 iteraciones, E =
  −74.79140598550863 Ha. GPU: `converged=false`, **300 iteraciones**, E =
  −74.7914059855068 Ha (Δ = 1.8×10⁻¹² Ha). Benceno: CPU `true` 2.01 s vs
  GPU `false` 4.60 s, ΔE = 5.9×10⁻⁶ Ha; piridina: ΔE = 8.9×10⁻⁶ Ha.
- Causa: el SCF declara convergencia con el error de conmutación
  `||FPS − SPF||` y un umbral de densidad de 1e−6. El Fock de la GPU se
  calcula en f32 y se convierte a f64; el ruido de redondeo (~10⁻⁶–10⁻⁵)
  impide bajar del umbral, aunque la energía ya es estable. El resultado
  final se recalcula con el Fock CPU, por eso la energía es correcta.
- Impacto: cualquier consumidor que exija `converged=true` descarta un
  resultado de HF-3c GPU válido; la campaña GPU deja HF-3c fuera de las
  métricas por este motivo. En el corpus completo: CPU 65/65 HF-3c
  convergidos; GPU **2/65**. Las energías coinciden (mediana 3.9×10⁻¹⁰ Ha) y
  los IP a 3.2×10⁻⁴ eV, así que el problema es el criterio de convergencia, no la
  física.
- Acción recomendada: (a) acumular el Fock en f64 en la GPU, (b) usar el
  cambio de densidad (el criterio que documenta `ScfConfig`) en vez del
  conmutador, o (c) aplicar un umbral dependiente del backend y reportar
  `converged` + `energy_converged` por separado. No usar el resultado GPU
  como “no convergido” sin comprobar la energía.

### FIX-20 — INFORMATIVO: el benchmark interno de 120 moléculas ya existía

- `tests/regression/test_benchmark_100.rs` contiene un benchmark de 120
  moléculas × 5 métodos (PM3, GFN0, GFN1, GFN2, HF-3c) contra
  `tests/fixtures/benchmark_100_molecules.json`, con datos NIST/CCCBDB.
  Ejecutado en esta máquina: PM3 MAE = 13.51 kcal/mol, RMSE = 28.40,
  máx = 224.59 (diazometano), 120/120 convergido. Nuestra campaña añade
  relajación PM3 antes del ΔHf, métricas de IP/dipolo y comparación CPU/GPU;
  con relajación PM3 el MAE baja a 4.30 (mediana 3.34).
- Bug del test: calcula `n_occ` como ΣZ/2 (para agua, 5 en vez de 4), así que
  sus gaps HOMO-LUMO de HF-3c están indexados al orbital equivocado.
- Acción recomendada: unificar ambos esfuerzos; corregir `n_occ` usando
  electrones de valencia y hacer que el MAE de PM3 tenga un umbral
  físicamente razonable (el actual solo avisa si >50 kcal/mol).

### FIX-21 — MEDIO: la relajación PM3 del script se atasca en superficies difíciles

- Evidencia: diazometano se queda en |g| = 10.12 eV/Å tras 7 pasos (el
  intento baja ΔHf de 272.89 a 70.77, pero el mínimo no se alcanza), aleno
  en |g| = 0.59 tras 20 pasos (101.12 → 99.19) y ácido nítrico en |g| = 2.87
  tras 120 pasos (−1.75 → −36.78). Los tres se marcan `trusted=false`, se
  revierte a la geometría ETKDG y se excluyen de las métricas PM3.
- Causa: el script usa un descenso de gradiente con backtracking, no el
  `RustBfgsEngine` del crate; además la energía está en kcal/mol y el
  gradiente PM3 en eV/Å, por lo que la escala del paso no es consistente.
- Acción recomendada: exponer una optimización PM3 en el CLI que use
  `RustBfgsEngine` con energías/gradientes en la misma unidad (o convertir
  el gradiente), y usar un criterio de convergencia por componente
  (max|g|) en eV/Å. Mientras tanto, los ΔHf de moléculas no convergidas no
  deben compararse con experimento.

### FIX-23 — ALTO: HF-3c da un HOMO no físico para el aleno

- Evidencia: aleno (C₃H₄) con geometría ETKDG: HF-3c HOMO = **−4.47 eV**,
  es decir un IP estimado de **+4.47 eV** frente a 10.20 eV experimental
  (error 5.73 eV). El orbital ocupado anterior está en −12.28 eV, un hueco de
  7.8 eV entre orbitales ocupados; el gap (8.31 eV) es plausible pero el
  nivel absoluto no. Etileno (−8.85), acetileno (−9.32) y butadieno (−7.05)
  no muestran el problema; es específico del cumuleno.
- Causa probable: solución SCF/ordenación orbital incorrecta por una
  dependencia lineal o una degeneración π no resuelta en la base STO-3G.
- Impacto: HF-3c no es fiable para IP de cumulenos; el resto de la campaña
  no se ve afectado.
- Acción recomendada: investigar la orthogonalización/ocupación en HF-3c para
  sistemas con degeneración π (aleno, cumulenos) y añadir un test de
  regresión con el aleno.

### FIX-22 — MEDIO: HF-3c sufre oversubscription de rayon en lote

- Evidencia: el benchmark interno lanza 120 moléculas con `par_iter` y cada
  `compute_hf3c` usa a su vez `compute_parallel`; el resultado es una
  jerarquía de pools (16×16) con contención. Tiempo medio reportado:
  **24.74 s/molécula** para HF-3c, frente a 2.0 s de benceno en un proceso
  único con todos los hilos. La campaña evita el problema usando 8 procesos
  con `RAYON_NUM_THREADS=1`.
- Acción recomendada: un `ThreadPool` interno o un flag para desactivar la
  paralelización interna cuando HF-3c ya se llama desde un `par_iter`; o
  paralelizar solo el bucle externo y mantener el ERI serial en ese contexto.


## 3. Matriz de adaptadores CPU/GPU

| Ruta | ¿Usa GPU? | Backend reportado | Observación |
|---|---|---|---|
| Embedding ETKDGv2 | No | — | CPU; el embedding no está en la campaña GPU |
| EHT / población / dipolo | No | — | CPU |
| PM3 fiel (Z ≤ 17) | No | — | El kernel GPU está solo en legacy (FIX-02) |
| PM3 legacy (Z > 17) | Sí (n_basis ≥ 16) | Vulkan | Números no fiables (FIX-01) |
| GFN1-xTB | No | — | Kernel GPU definido, no conectado (FIX-03) |
| GFN2-xTB | No | — | Ídem |
| HF-3c | Sí (n_basis ≥ 4) | Vulkan | Duplica ERI CPU y crea contexto por llamada (FIX-04) |
| ESP grid / densidad / orbitales | Sí | Vulkan | Paridad verificada |
| ERI/Fock STO-3G | Sí | Vulkan | Paridad verificada, usado por HF-3c |
| EEQ / CPM | Solo tests | Vulkan | Sin ruta pública CLI |
| D4 / ALPB / sTDA / Hessian | Solo tests | Vulkan | Sin ruta pública CLI |
| MMFF94 / ANI-AEV / HCT-Born | No | — | Sin llamadores (FIX-08) |

## 4. Pruebas GPU ejecutadas

```bash
SCIFORM_REQUIRE_GPU=1 cargo test --release --features experimental-gpu \
  --test gpu_parity -- --nocapture
```

Resultado: **9/9 tests en verde** sobre Vulkan (RTX 5050). Paridades medidas:

- ERI H₂O: max |Δ| = 2.06e-6 u.a.
- Fock H₂O: max |Δ| = 4.87e-7.
- Gamma H₂O: max |Δ| = 2.07e-8.
- EEQ benceno: max |Δq| = 6.53e-4 e.
- ESP H₂O: max |Δ| = 1.62e-6 Ha/e.
- Grid orbital H₂O: max |Δ| = 9.50e-7.
- Grid densidad H₂O: max |Δ| = 6.05e-4.
- CPM: max |Δq| = 3.51e-7 e.
- EDL: max rel |Δ| = 3.09e-6.

La paridad CPU/GPU de los métodos de la campaña se mide en
`reports/validation/gpu-cpu-campaign-2026-12-02.md`; el resultado se resume
aquí tras la ejecución (ver sección 5).

## 5. Resultados CPU vs GPU de la campaña

El informe completo está en
[`reports/validation/gpu-cpu-campaign-2026-12-02.md`](reports/validation/gpu-cpu-campaign-2026-12-02.md)
(datos en el `.json`). `SCIFORM_DISABLE_GPU=1` fuerza la CPU; sin la variable
se usa el adaptador Vulkan. Misma compilación en ambos casos.

| Caso | Método | CPU (s) | GPU (s) | Speed-up | Δ máx. | Nota |
|---|---|---:|---:|---:|---:|---|
| agua | HF-3c | 0.020 | 0.552 | 0.04× | 1.8e-6 Ha | GPU no converge (FIX-19) |
| metano | HF-3c | 0.026 | 0.557 | 0.05× | 1.2e-6 Ha | GPU no converge |
| benceno | HF-3c | 2.010 | 4.602 | 0.44× | 5.9e-6 Ha | GPU duplica ERI (FIX-04) |
| piridina | HF-3c | 1.988 | 4.189 | 0.47× | 8.9e-6 Ha | GPU no converge |
| bromobenceno | PM3 (legacy) | 0.246 | 0.759 | 0.32× | 5.1e-3 kcal | SCF 500 iter, no converge |
| yodobenceno | PM3 (legacy) | 0.258 | 0.788 | 0.33× | 2.4e-3 kcal | SCF 500 iter, no converge |
| 1-bromopropano | PM3 (legacy) | 0.034 | 0.391 | 0.09× | 2.0e-3 kcal | GPU más lenta |
| benceno | GFN2-xTB | 0.008 | 0.008 | 1.02× | 0 | CPU-only, idéntico |
| benceno | EHT | 0.005 | 0.005 | 1.01× | 0 | CPU-only, idéntico |

Conclusión: en esta máquina (RTX 5050, Vulkan) **ningún método de la campaña
se acelera con la GPU**; los kernels f32 son numéricamente correctos
(Δ relativo ~10⁻⁶) pero el coste de contexto, la duplicación de ERI en HF-3c
y la falta de conexión en PM3 fiel/GFN1/GFN2 hacen que la GPU sea más lenta.
Los adaptadores que sí funcionan y están conectados (ESP, grids, ERI/Fock)
pasan las pruebas de paridad de la sección 4.

La campaña completa de 75 moléculas se ejecutó también con la GPU activada
(`experimental-campaign-gpu-2026-12-02.json`). PM3/GFN1/GFN2/EHT son
**bit a bit idénticos** a la CPU (no hay adaptador conectado en esas rutas).
HF-3c coincide en energía (mediana 3.9×10⁻¹⁰ Ha; máx. 1.9×10⁻⁷ Ha en el
aleno) e IP (máx. 3.2×10⁻⁴ eV), pero solo **2/65** resultados GPU se declaran
convergidos frente a **65/65** en CPU: es el bug de reporte de FIX-19, no una
diferencia física. La campaña completa tardó 98.6 s en CPU y 117.0 s en GPU
(+18.6%).


## 6. Riesgos abiertos y siguientes pasos

1. **PM3 Br/I/metales**: decidir entre extender el solver fiel o prohibir el
   fallback. Es el único error de corrección (no solo de precisión) de la
   campaña.
2. **Cobertura GPU real**: hoy solo ESP/grids/ERI-Fock/HF-3c tienen una ruta
   pública GPU; PM3/GFN1/GFN2 no. Si el objetivo es “correr en GPU”, el
   siguiente paso es conectar GFN2 (el método más útil de la campaña) y el
   solver fiel PM3.
3. **ANI**: sin pesos entrenados no se puede comparar con experimento.
4. **Dipolo EHT**: añadir guard/aviso o retirarlo de la documentación
   cuantitativa.
5. **HF-3c**: mover la decisión CIS fuera del default y usar el contexto GPU
   compartido; medir speed-up real en moléculas medianas.
6. **Unidades**: normalizar `homo_energy` y `atomic_dipoles` en la capa
   pública antes de que más consumidores dependan de ellos.
