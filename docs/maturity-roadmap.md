# Roadmap de Madurez para `sci-form`

## Diagnóstico de partida: ¿En qué escalón está hoy?

En una escala de madurez de 5 niveles para software científico *open source*, **`sci-form` (v2.3.x)** se ubica actualmente en el **Escalón 2 ("Suite técnica avanzada, ecosistema naciente")**:

* **Fortalezas ya logradas:** implementación en Rust puro sin dependencias C++, cuatro superficies sincronizadas (Rust, Python, WASM, CLI), errores tipados (`SciFormError`), determinismo en campos de fuerza, ejemplos interactivos en WASM y una campaña de validación automatizada contra oráculos externos (`122/129` en PASS).
* **Cuello de botella principal:** la librería creció muy rápido en **amplitud funcional** (ETKDG, MMFF94, EHT, PM3, xTB, HF-3c, CISD, RMN, periodicidad, OPES, ANI), pero todavía arrastra deuda de **enfoque, modularidad, ergonomía de API y credibilidad/adopción externa**.

El principio rector de este roadmap es claro: **dejar de agregar métodos nuevos temporalmente** y concentrar el esfuerzo en consolidar, modularizar, validar y hacer adoptables los que ya existen. En química computacional, 3 módulos impecables generan mucha más adopción que 15 módulos desiguales.

---

## Escalón 2 -> 3 (Siguiente escalón inmediato): Consolidación, Enfoque y Ergonomía
**Horizonte sugerido:** 1 a 3 meses | **Objetivo:** Que un usuario externo pueda instalar `sci-form`, confiar en sus resultados y usarlo sin sorpresas ni fricción.

### 1. Frontera estricta entre `stable` y `experimental`
* **Aislar módulos incompletos:** mover detrás de *feature flags* opt-in (p. ej., `experimental-ml`, `experimental-reaxff`) todo aquello que no tenga nivel de producción: el módulo `ani` con pesos de prueba, ReaxFF sin parser `ffield` completo ni gradientes analíticos, y las partes pendientes de RMN/UV-Vis.
* **Matriz de estabilidad pública:** publicar en el `README` y en `docs.rs` una tabla explícita por módulo con tres estados (`Stable`, `Beta`, `Experimental`), indicando exactitud esperada y casos de uso válidos.

### 2. Cierre y transparencia del suite de validación
* **Resolver las 7 filas no-PASS (`122/129` -> `129/129`):** corregir las discrepancias reales frente a oráculos (RDKit, `tblite`, PySCF, MOPAC, LAMMPS) o documentar con rigor físico por qué una tolerancia difiere.
* **Reporte público de errores:** generar automáticamente en cada release una página en la documentación con métricas cuantitativas ($\text{MAE}$, $\text{RMSE}$, error máximo y tasa de convergencia) desglosadas por método y familia química.

### 3. Unificación de ergonomía en la API de Rust
* **Eliminar la ambigüedad de coordenadas:** hoy coexisten arreglos planos `[x0, y0, z0, ...]` y matrices `[[x, y, z]; N]`. Introducir un tipo ligero *zero-cost* (p. ej., `CoordsRef<'a>` / `Geometry`) con conversiones `From` para que cualquier función acepte ambos formatos de forma homogénea.
* **Consistencia de unidades:** eliminar la advertencia de "unidades no uniformes". Estandarizar una convención interna única (por ejemplo, $\mathrm{\AA}$ y $\text{eV}$ o unidades atómicas) o devolver estructuras tipadas con métodos de conversión explícitos (`energy.as_ev()`, `energy.as_hartree()`, `energy.as_kcal_mol()`).

### 4. Interoperabilidad real en Python y resolución de marca
* **Resolver la colisión de nombre `sciforma`:** el paquete en PyPI colisiona directamente en buscadores con Microsoft `SciForma`. Evaluar migrar a un nombre inequívoco y alineado con el crate (por ejemplo, `sci-form` o `sciform-rs`), dejando `sciforma` como paquete de transición con aviso de deprecación.
* **Publicación sincronizada de *wheels*:** asegurar en CI (`maturin`) la publicación automática en PyPI de *wheels* precompilados para Linux (`manylinux`), macOS (`arm64` / `x86_64`) y Windows en cada tag de versión.
* **Puentes nativos con el ecosistema científico Python:**
  * Intercambio *zero-copy* directo con arrays de **NumPy** (`numpy.ndarray`).
  * Conversores bidireccionales con **RDKit** (`from_rdkit_mol` / `to_rdkit_mol`).
  * Integración directa con **ASE** (`from_ase_atoms` / `to_ase_atoms`) y una clase `SciFormCalculator(ase.calculators.calculator.Calculator)` para usar `sci-form` dentro de flujos ya existentes de optimización y dinámica.

**Criterio de salida del Escalón 3:** Un investigador o desarrollador puede instalar el paquete en Rust, Python o JS en la última versión sin compilar desde fuente, entender en 2 minutos qué módulos son confiables y conectarlo con RDKit/ASE/NumPy en menos de 10 líneas de código.

---

## Escalón 3 -> 4: Arquitectura Modular y Precisión Competitiva (`v3.0`)
**Horizonte sugerido:** 3 a 6 meses | **Objetivo:** Escalar la arquitectura para mantener bajos tiempos de compilación, bundles WASM livianos y un rendimiento físico competitivo en optimización y dinámica.

### 1. Descomposición del monolito en un Cargo Workspace
Dividir el crate único en sub-crates cohesivos detrás de un crate fachada `sci-form`:

| Sub-crate | Responsabilidad | Beneficio principal |
| :--- | :--- | :--- |
| `sci-form-core` | Grafos moleculares, SMILES/SMARTS/SMIRKS, estereoquímica, tipos base e IO | Compilación ultrarrápida para herramientas ligeras |
| `sci-form-conformer` | ETKDG, geometría de distancias, alineamiento Kabsch, $\text{RMSD}$ | Núcleo estable y enfocado para quimioinformática |
| `sci-form-ff` | UFF, MMFF94, cargas clásicas (Gasteiger, EEQ), optimizadores L-BFGS/FIRE | Binario WASM compacto sin código cuántico |
| `sci-form-qm` | EHT, PM3, xTB (GFN0/1/2), UHF/ROHF, DFT-D4, ESP/DOS/PDOS | Auditoría numérica y pruebas aisladas |
| `sci-form-spectroscopy` | IR/Hessiano, RMN, UV-Vis, termoquímica RRHO | Evolución independiente de propiedades |
| `sci-form-dynamics` | MD, NEB, GSM, metadynamics, OPES | Desacoplamiento entre motores de energía y *samplers* |

* **Deduplicación con `xtalforge`:** dado que la parte cristalográfica ya evolucionó hacia `xtalforge`, definir una frontera clara (o consumir `xtalforge-core` como dependencia opcional) para no duplicar mantenimiento en sistemas periódicos y *frameworks*.

### 2. Mejoras científicas y numéricas de alto impacto
* **Gradientes analíticos para xTB (GFN1/GFN2):** reemplazar las diferencias finitas centrales (*warm-started*) por gradientes analíticos. Esto reduce el costo computacional de $O(6N)$ evaluaciones a $O(1)$ por paso, habilitando optimizaciones de geometría y dinámica molecular verdaderamente útiles frente a `tblite`/`xtb`.
* **IO químico estándar completo:** lectura y escritura robusta y tolerante de formatos estándar de la industria: SDF/MOL (V2000 y V3000), PDB, mmCIF, XYZ extendido y compatibilidad con **QCSchema (JSON)** para interoperar con el ecosistema QCElemental/QCEngine.
* **Potenciales ML listos para producción:** eliminar por completo pesos de juguete del repositorio principal y soportar inferencia mediante carga externa de modelos entrenados (`.safetensors` o ONNX vía `ort`/`tract`), separando arquitectura de pesos.

### 3. WASM de nivel profesional
* **Cero serialización JSON en rutas calientes:** migrar toda la superficie WASM remanente de strings JSON hacia `Float64Array` / `Uint8Array` y vistas directas a la memoria lineal de WebAssembly.
* **Bundles modulares y ligeros:** ofrecer perfiles de compilación WASM separados (por ejemplo, `@sci-form/conformer` por debajo de $300\text{--}500\text{ KB}$ comprimido con Brotli, frente a un bundle completo con QM).
* **Paralelismo en navegador:** soporte opcional de `wasm-bindgen-rayon` (Web Workers + `SharedArrayBuffer`) con degradación elegante automática a un solo hilo cuando los encabezados COOP/COEP no estén disponibles.

**Criterio de salida del Escalón 4:** `sci-form` compila por módulos según necesidad, ejecuta optimizaciones xTB con gradientes analíticos a velocidad competitiva, lee/escribe SDF/PDB/QCSchema y ofrece un paquete WASM liviano sin cuello de botella de JSON.

---

## Escalón 4 -> 5: Credibilidad Científica, Difusión y Comunidad
**Horizonte sugerido:** 6 a 12 meses | **Objetivo:** Pasar de un proyecto de autor a una herramienta verificada, citada y usada por terceros independientes.

### 1. Benchmarks públicos y reproducibles
Crear un repositorio dedicado (`sci-form-benchmarks`) con scripts Docker/CI reproducibles que comparen `sci-form` de forma transparente frente a referentes consolidados:
* **Generación 3D y campos de fuerza:** `sci-form` vs. RDKit y OpenBabel sobre **GDB-20** y **GEOM-Drugs** (velocidad en moléculas/s, memoria pico, tasa de fallo, distribución de $\text{RMSD}$ y energías relativas).
* **Métodos semiempíricos / tight-binding:** `sci-form` vs. `xtb`/`tblite` y MOPAC sobre subconjuntos estándar (**S66**, **GMTKN55**, complejos orgánicos y organometálicos).
* **Web / WASM:** tiempo de *cold-start*, tamaño del bundle y latencia en navegador frente a alternativas JS/WASM (como `RDKit.js` / `OpenChemLib`).

### 2. Validación revisada por pares y citabilidad
* Agregar archivo `CITATION.cff` en la raíz del repositorio e integrar entregas automáticas con **Zenodo** para emitir un DOI citable en cada release mayor.
* Preparar y enviar un manuscrito al **Journal of Open Source Software (JOSS)** (que evalúa específicamente calidad de código, documentación, pruebas y reproducibilidad) y, en una fase posterior con benchmarks completos, al *Journal of Cheminformatics*.

### 3. Posicionamiento alrededor de la ventaja diferencial única
El mayor diferencial competitivo de `sci-form` frente a gigantes como RDKit, PySCF u ORCA es **ejecutar química 3D y estructura electrónica 100% del lado del cliente en el navegador y en un solo binario Rust sin C++**.
* **Showcase interactivo insignia:** evolucionar los *live examples* actuales hacia un "Playground Molecular 3D" memorable: pegar un SMILES o dibujar una molécula -> generar confórmeros -> optimizar con MMFF94/xTB -> renderizar superficie ESP/orbitales HOMO-LUMO en tiempo real sin servidor.
* **Lanzamiento dirigido:** presentar ese playground junto a los benchmarks en *Show HN* (Hacker News), `r/rust`, `r/comp_chem`, MatterModeling StackExchange y foros de quimioinformática, pidiendo explícitamente *issues* de moléculas difíciles o casos límite reales.

### 4. Infraestructura para contribuidores externos
* Redactar `CONTRIBUTING.md`, guía de arquitectura interna (`ARCHITECTURE.md`), `SECURITY.md` y política explícita de SemVer y MSRV (*Minimum Supported Rust Version*).
* Mantener un backlog curado de tareas etiquetadas como `good first issue` (parsers, tests de regresión en moléculas complejas, ejemplos en Python/TS) para reducir la barrera de entrada de los primeros contribuidores.

**Criterio de salida del Escalón 5:** Al menos una publicación revisada por pares (JOSS), benchmarks reproducibles públicos, usuarios externos abriendo *issues*/PRs reales y proyectos independientes (ajenos al autor) dependiendo de `sci-form`.

---

## Escalón 5 (Sistema Maduro y Usable en Producción)
**Horizonte sugerido:** 12+ meses | **Objetivo:** Confiabilidad de grado industrial y académico a largo plazo.

### 1. Robustez ante entradas hostiles y casos límite (*Fuzzing*)
* Integrar fuzzing continuo (`cargo-fuzz` / OSS-Fuzz) sobre todos los parsers (SMILES, SMARTS, SMIRKS, SDF, CIF) y sobre entradas geométricas patológicas (átomos superpuestos a distancia $0$, cadenas de miles de átomos, valencias inusuales, cargas extremas) garantizando cero *panics* y consumo acotado de memoria.

### 2. Rendimiento a gran escala y aceleración de hardware
* Soporte opcional de álgebra lineal acelerada (`faer` en Rust puro, o backends BLAS/LAPACK como OpenBLAS/Accelerate mediante *feature flags*) para que las diagonalizaciones en SCF/xTB escalen bien en sistemas con $N > 500$ funciones de base.
* Pruebas continuas de regresión de rendimiento (benchmarks en CI con alertas ante degradaciones $> 5\%$) y pruebas de estabilidad numérica entre arquitecturas (`x86_64` y `aarch64`).

### 3. Gobernanza, seguridad y ciclo de vida (LTS)
* Auditoría automatizada de dependencias y licencias (`cargo-audit`, `cargo-deny`), artefactos firmados y procedencia verificable (SLSA) en GitHub Releases.
* Política de ramas estables / LTS (parches de seguridad y correcciones críticas retroportados sin romper la API pública).
* **Bus Factor $> 1$:** consolidar al menos 2 o 3 mantenedores activos con permisos de revisión y publicación en áreas complementarias (núcleo químico, métodos cuánticos y bindings Python/WASM).

---

## Resumen Ejecutivo: Escalera de KPIs

| Escalón | Foco Principal | Hitos Clave | KPIs de Éxito (Criterio de Paso) |
| :--- | :--- | :--- | :--- |
| **2 -> 3** *(Inmediato)* | Confianza y ergonomía | Separar `stable`/`experimental`, cerrar `129/129` tests, API homogénea, puente NumPy/RDKit/ASE, marca Python | 0 módulos con pesos de prueba en el build por defecto; wheels en PyPI sincronizados; matriz MAE/RMSE publicada |
| **3 -> 4** *(Arquitectura)* | Modularidad y física competitiva | Workspace de sub-crates, gradientes analíticos en xTB, IO SDF/PDB/QCSchema, WASM sin JSON | Bundle WASM conformer $< 500\text{ KB}$; optimización xTB competitiva con `tblite`; tiempos de compilación reducidos $> 40\%$ |
| **4 -> 5** *(Adopción)* | Credibilidad y comunidad | Benchmarks reproducibles, paper JOSS + DOI, Playground WASM insignia, guía de contribuidores | Paper aceptado; $\ge 5$ proyectos externos dependientes; primeros PRs y *issues* de terceros |
| **5** *(Madurez)* | Grado producción | Fuzzing continuo, BLAS/faer opcional, política LTS, SLSA, múltiples mantenedores | 0 *panics* en fuzzing continuo; SemVer estricto sin roturas silenciosas; Bus Factor $\ge 2$ |

---

## Qué evitar durante el recorrido (Antipatrones)

1. **No expandir la matriz de métodos cuánticos todavía:** agregar DFT completo, métodos post-HF adicionales o nuevos campos de fuerza antes de tener gradientes analíticos en xTB y el workspace modular solo multiplicará la superficie de mantenimiento.
2. **No forzar paridad 1:1 de funciones experimentales en los 4 targets:** exigir que cada función experimental exista al instante en Rust, Python, WASM y CLI frena la iteración. Conviene mantener paridad estricta en los 4 targets **solo para la API estable**.
3. **No competir frontalmente donde ya existen estándares inamovibles:** intentar desplazar a ORCA o PySCF en cálculos ab initio de publicación es una batalla innecesaria; el terreno donde `sci-form` puede liderar es **screening rápido en Rust/Python + química computacional client-side en WASM sin C++**.
