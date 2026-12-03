# Campaña experimental de simulación molecular

- Fecha: 2026-12-02T09:16:31
- Binario: `/home/alukard/github/sci-form/target/release/sci-form`
- Seed de embedding: 42
- Moléculas del corpus: 75
- Métodos: PM3, GFN1-xTB, GFN2-xTB, EHT, HF-3c
- Geometría de los métodos: 2 etkdg, 3 etkdg (pm3-opt failed), 70 pm3-optimized
- Cobertura: PM3 70/75 usables (Br/I y optimizaciones no convergidas excluidas); HF-3c 2/65 usables de 75 (≤7 átomos pesados y base STO-3G; ver tabla 1.4 y FIX-19)
- Embedding inicial: ETKDGv2 (sci-form, cotas derivadas de UFF)
- Referencias: NIST Chemistry WebBook y NIST CCCBDB (2026)

## 0. Stack de simulación inventariado

El paquete contiene, además de los métodos comparados aquí: EHT; PM3 y PM3(tm); GFN0/GFN1/GFN2-xTB; HF-3c, UHF/ROHF y CISD; PBE0/MP2 (alpha); UFF y MMFF94; ReaxFF y MLFF (alpha); dinámica molecular, GCMC, kMC, NEB, metadinámica/OPES y FEP; IR, NMR, UV-Vis y Raman/VCD/ROA (alpha); y adaptadores GPU wgpu para ERI/Fock, grids de orbitales/densidad/ESP, PM3 legacy, gamma xTB legacy y HF-3c.

Esta campaña compara contra experimento los métodos con un observable directo y común: PM3 (ΔHf, IP, dipolo), GFN1/GFN2-xTB (IP, dipolo), EHT (IP, dipolo) y HF-3c (IP, dipolo). ANI no se incluye porque el binario no trae pesos entrenados; UFF/MMFF94 no tienen un observable experimental absoluto comparable.

## 1. Resumen de precisión

### 1.1 Calor de formación (PM3, kcal/mol, geometría PM3-optimizada)

| n | MAE | Mediana | RMSE | Sesgo | Máx. abs. | R² |
|---|---|---|---|---|---|---|
| 70 | 4.30 | 3.34 | 6.44 | +2.37 | 32.12 | 0.982 |

### 1.2 Potencial de ionización vertical (eV, Koopmans)

| Método | n | MAE | Mediana | RMSE | Sesgo | Máx. abs. | R² | Pearson |
|---|---|---|---|---|---|---|---|---|
| PM3 | 70 | 0.65 | 0.59 | 0.75 | +0.32 | 1.79 | 0.826 | 0.926 |
| GFN1-xTB | 75 | 1.94 | 2.04 | 2.06 | +1.85 | 3.15 | -0.368 | 0.867 |
| GFN2-xTB | 75 | 1.07 | 1.02 | 1.21 | +0.82 | 2.64 | 0.526 | 0.882 |
| EHT | 75 | 2.77 | 2.74 | 2.95 | +2.77 | 5.56 | -1.808 | 0.812 |
| HF-3c | 2 | 2.33 | 2.33 | 2.57 | -2.33 | 3.42 | -1.446 | 1.000 |

### 1.3 Momento dipolar (Debye)

| Método | n | MAE | Mediana | RMSE | Sesgo | Máx. abs. | R² |
|---|---|---|---|---|---|---|---|
| PM3 (cargas Mulliken) | 70 | 0.61 | 0.54 | 0.87 | -0.34 | 3.76 | 0.480 |
| GFN1-xTB (cargas Mulliken) | 75 | 0.41 | 0.29 | 0.61 | +0.01 | 2.07 | 0.736 |
| GFN2-xTB (cargas Mulliken) | 75 | 0.40 | 0.20 | 0.63 | -0.08 | 2.29 | 0.719 |
| EHT (EHT orbital) | 75 | 4.80 | 2.30 | 9.56 | +4.78 | 62.14 | -64.387 |
| HF-3c (cargas Mulliken) | 2 | 0.49 | 0.49 | 0.66 | -0.49 | 0.92 | -2.311 |

**Lectura rápida.** Mejor IP: PM3 (MAE 0.65 eV); mejor dipolo: GFN2-xTB (MAE 0.40 D); ΔHf PM3: 4.30 kcal/mol.
El peor IP es EHT (MAE 2.77 eV); el peor dipolo es EHT (MAE 4.80 D).

### 1.4 Cobertura efectiva (resultados usados / ejecutados)

| Método | Ejecutados | Usados | Descartados por convergencia |
|---|---|---|---|
| PM3 | 75 | 70 | 0 |
| GFN1-xTB | 75 | 75 | 0 |
| GFN2-xTB | 75 | 75 | 0 |
| EHT | 75 | 75 | 0 |
| HF-3c | 65 | 2 | 63 |

### 1.5 Geometría del embedding ETKDGv2 vs. longitudes de enlace experimentales (Å)

| n | MAE | RMSE | Sesgo | Máx. abs. |
|---|---|---|---|---|
| 20 | 0.0252 | 0.0360 | +0.0150 | 0.1006 |

## 2. IP vertical por molécula (eV)

| Molécula | Exp. | PM3 | GFN1-xTB | GFN2-xTB | EHT | HF-3c |
|---|---|---|---|---|---|---|
| methane | 12.61 | 13.58 | 13.92 | 12.68 | 14.42 | no fiable |
| ethane | 11.52 | 11.96 | 13.02 | 11.80 | 13.51 | no fiable |
| propane | 10.94 | 11.49 | 12.73 | 11.47 | 13.25 | no fiable |
| n-butane | 10.63 | 11.41 | 12.62 | 11.37 | 13.14 | no fiable |
| isobutane | 10.57 | 11.53 | 12.62 | 11.41 | 13.18 | no fiable |
| cyclopropane | 10.06 | 11.76 | 12.40 | 11.46 | 12.56 | no fiable |
| cyclohexane | 9.88 | 10.77 | 12.15 | 10.89 | 13.02 | no fiable |
| ethylene | 10.51 | 10.66 | 12.24 | 11.30 | 12.06 | no fiable |
| propene | 9.73 | 10.10 | 11.76 | 10.75 | 12.01 | no fiable |
| 1,3-butadiene | 9.07 | 9.48 | 11.48 | 10.52 | 11.86 | no fiable |
| acetylene | 11.40 | 11.59 | 12.70 | 11.51 | 12.32 | no fiable |
| benzene | 9.24 | 9.75 | 11.86 | 10.93 | 11.93 | no fiable |
| toluene | 8.82 | 9.44 | 11.56 | 10.56 | 11.90 | no fiable |
| naphthalene | 8.12 | 8.84 | 11.23 | 10.28 | 11.77 | — |
| styrene | 8.47 | 9.14 | 11.38 | 10.41 | 11.81 | — |
| phenol | 8.50 | 9.18 | 11.39 | 10.42 | 11.90 | no fiable |
| aniline | 7.72 | 8.07 | 10.49 | 9.53 | 11.87 | no fiable |
| benzaldehyde | 9.53 | 10.04 | 12.10 | 10.92 | 11.93 | — |
| benzoic_acid | 9.73 | 10.13 | 12.40 | 11.37 | 11.93 | — |
| nitrobenzene | 9.92 | 10.61 | 13.01 | 12.01 | 12.13 | — |
| benzonitrile | 9.71 | 10.10 | 12.21 | 11.49 | 11.93 | — |
| pyridine | 9.26 | 10.11 | 11.30 | 10.01 | 11.92 | no fiable |
| pyrrole | 8.21 | 8.93 | 10.74 | 9.85 | 11.72 | no fiable |
| furan | 8.88 | 9.37 | 11.39 | 10.68 | 11.75 | no fiable |
| thiophene | 8.87 | 9.55 | 11.30 | 10.67 | 11.40 | no fiable |
| imidazole | 8.80 | 9.47 | 11.11 | 10.09 | 11.86 | no fiable |
| water | 12.62 | 12.31 | 13.61 | 12.15 | 14.80 | no fiable |
| methanol | 10.84 | 11.14 | 12.50 | 11.32 | 14.33 | no fiable |
| ethanol | 10.48 | 11.16 | 12.43 | 11.23 | 13.48 | no fiable |
| 1-propanol | 10.22 | 11.13 | 12.33 | 11.15 | 13.22 | no fiable |
| 2-propanol | 10.16 | 11.34 | 12.38 | 11.13 | 13.18 | no fiable |
| oxirane | 10.56 | 11.34 | 12.58 | 11.49 | 13.30 | no fiable |
| thf | 9.40 | 10.31 | 11.71 | 10.51 | 13.02 | no fiable |
| 1,4-dioxane | 9.13 | 10.43 | 11.57 | 10.67 | 13.49 | no fiable |
| formaldehyde | 10.88 | 10.64 | 12.74 | 11.56 | 14.30 | no fiable |
| acetaldehyde | 10.23 | 10.71 | 12.39 | 11.17 | 13.60 | no fiable |
| acetone | 9.69 | 10.77 | 12.17 | 10.87 | 13.22 | no fiable |
| formic_acid | 11.33 | 11.56 | 13.36 | 12.12 | 14.75 | no fiable |
| acetic_acid | 10.65 | 11.44 | 12.97 | 11.65 | 14.41 | no fiable |
| methyl_formate | 10.82 | 11.38 | 13.11 | 11.91 | 14.34 | no fiable |
| ammonia | 10.07 | 9.69 | 11.21 | 10.47 | 13.72 | no fiable |
| methylamine | 8.97 | 9.41 | 10.89 | 9.97 | 13.57 | no fiable |
| ethylamine | 8.86 | 9.44 | 10.91 | 9.90 | 13.34 | no fiable |
| dimethylamine | 8.24 | 9.11 | 10.53 | 9.51 | 13.45 | no fiable |
| trimethylamine | 7.82 | 8.91 | 10.23 | 9.23 | 13.38 | no fiable |
| acetonitrile | 12.20 | 12.31 | 13.18 | 11.65 | 13.64 | no fiable |
| nitromethane | 11.08 | 12.18 | 13.78 | 12.44 | 14.38 | no fiable |
| carbon_monoxide | 14.01 | 13.03 | 12.87 | 12.94 | 14.56 | no fiable |
| carbon_dioxide | 13.78 | 12.74 | 16.37 | 14.52 | 14.80 | no fiable |
| hydrogen_cyanide | 13.60 | 12.60 | 13.81 | 12.27 | 13.66 | no fiable |
| hydrogen_fluoride | 16.04 | 16.15 | 14.60 | 13.40 | 18.10 | 12.62 |
| hydrogen_chloride | 12.75 | 11.06 | 13.07 | 12.01 | 14.20 | 11.52 |
| phosphine | 9.87 | 8.60 | 11.15 | 11.08 | 14.55 | no fiable |
| silane | 11.00 | 11.72 | 13.02 | 11.55 | 14.51 | — |
| chloromethane | 11.29 | 10.48 | 12.33 | 11.29 | 13.68 | no fiable |
| dichloromethane | 11.33 | 10.58 | 12.45 | 11.71 | 13.45 | no fiable |
| chloroform | 11.42 | 10.84 | 12.67 | 12.25 | 13.57 | no fiable |
| carbon_tetrachloride | 11.47 | 10.98 | 12.85 | 12.62 | 13.63 | no fiable |
| fluoromethane | 12.55 | 12.90 | 13.43 | 12.47 | 14.42 | no fiable |
| difluoromethane | 12.79 | 12.83 | 13.78 | 13.06 | 14.43 | no fiable |
| trifluoromethane | 13.86 | 14.34 | 15.01 | 14.40 | 17.34 | no fiable |
| tetrafluoromethane | 16.20 | 16.77 | 16.56 | 16.02 | 18.10 | no fiable |
| bromomethane | 10.54 | no fiable | 11.60 | 11.15 | 12.88 | — |
| iodomethane | 9.54 | no fiable | 11.05 | 11.11 | 12.53 | — |
| methanethiol | 9.44 | 9.20 | 10.67 | 10.11 | 10.93 | no fiable |
| dimethyl_sulfide | 8.69 | 8.79 | 10.42 | 9.55 | 10.85 | no fiable |
| dmso | 9.10 | 9.28 | 11.87 | 10.21 | 11.99 | no fiable |
| diazomethane | 9.00 | no fiable | 11.01 | 10.12 | 12.99 | no fiable |
| sulfur_dioxide | 12.35 | 10.56 | 15.50 | 12.21 | 13.93 | no fiable |
| allene | 10.20 | no fiable | 9.54 | 8.16 | 11.39 | no fiable |
| indole | 7.76 | 8.35 | 10.78 | 9.87 | 11.74 | — |
| isoxazole | 9.96 | 10.32 | 12.10 | 11.28 | 12.69 | no fiable |
| nitric_acid | 11.95 | no fiable | 14.36 | 12.90 | 14.80 | no fiable |
| thiazole | 9.50 | 10.02 | 11.61 | 10.83 | 11.55 | no fiable |
| cyanamide | 10.40 | 10.38 | 12.13 | 11.53 | 13.58 | no fiable |

## 2.1 Efecto de relajar la geometría en PM3 (kcal/mol)

| Molécula | ΔHf ETKDG | ΔHf PM3-opt | Δ | Iteraciones | norma g final |
|---|---|---|---|---|---|
| methane | -11.96 | -12.98 | -1.02 | 5 | 0.274 |
| ethane | -15.06 | -18.04 | -2.98 | 15 | 0.206 |
| propane | -21.23 | -23.48 | -2.25 | 14 | 0.249 |
| n-butane | -22.18 | -26.57 | -4.39 | 19 | 0.250 |
| isobutane | -26.73 | -29.23 | -2.50 | 13 | 0.290 |
| cyclopropane | 18.96 | 16.44 | -2.52 | 12 | 0.276 |
| cyclohexane | -22.67 | -26.35 | -3.67 | 16 | 0.274 |
| ethylene | 17.62 | 16.68 | -0.94 | 14 | 0.257 |
| propene | 9.17 | 6.53 | -2.64 | 26 | 0.247 |
| 1,3-butadiene | 33.78 | 31.15 | -2.63 | 24 | 0.271 |
| acetylene | 51.74 | 50.71 | -1.03 | 7 | 0.206 |
| benzene | 25.63 | 23.48 | -2.15 | 10 | 0.279 |
| toluene | 35.81 | 14.50 | -21.32 | 19 | 0.286 |
| naphthalene | 127.42 | 40.68 | -86.75 | 27 | 0.254 |
| styrene | 41.82 | 39.25 | -2.57 | 19 | 0.236 |
| phenol | -13.74 | -21.68 | -7.93 | 18 | 0.227 |
| aniline | 33.54 | 25.77 | -7.78 | 13 | 0.265 |
| benzaldehyde | -4.93 | -10.51 | -5.58 | 30 | 0.287 |
| benzoic_acid | -48.45 | -65.91 | -17.47 | 70 | 0.287 |
| nitrobenzene | 37.53 | 14.48 | -23.05 | 19 | 0.263 |
| benzonitrile | 60.00 | 58.49 | -1.51 | 17 | 0.261 |
| pyridine | 35.41 | 30.42 | -4.99 | 16 | 0.297 |
| pyrrole | 35.24 | 27.13 | -8.12 | 11 | 0.224 |
| furan | 8.42 | -3.92 | -12.34 | 16 | 0.297 |
| thiophene | 47.98 | 30.76 | -17.23 | 18 | 0.224 |
| imidazole | 35.93 | 31.33 | -4.60 | 11 | 0.225 |
| water | -51.84 | -53.43 | -1.58 | 6 | 0.116 |
| methanol | -49.86 | -51.75 | -1.89 | 9 | 0.245 |
| ethanol | -54.00 | -58.61 | -4.61 | 13 | 0.266 |
| 1-propanol | -52.63 | -62.71 | -10.08 | 25 | 0.291 |
| 2-propanol | -58.37 | -65.62 | -7.24 | 19 | 0.216 |
| oxirane | -1.05 | -8.06 | -7.00 | 12 | 0.191 |
| thf | -39.40 | -49.33 | -9.93 | 46 | 0.274 |
| 1,4-dioxane | -72.95 | -82.49 | -9.54 | 27 | 0.277 |
| formaldehyde | -32.53 | -34.09 | -1.57 | 31 | 0.290 |
| acetaldehyde | -41.06 | -43.72 | -2.66 | 33 | 0.279 |
| acetone | -50.50 | -53.11 | -2.61 | 24 | 0.265 |
| formic_acid | -83.74 | -94.34 | -10.60 | 33 | 0.299 |
| acetic_acid | -88.54 | -101.95 | -13.41 | 33 | 0.266 |
| methyl_formate | -77.55 | -86.17 | -8.62 | 29 | 0.295 |
| ammonia | 1.01 | -3.06 | -4.08 | 9 | 0.252 |
| methylamine | -0.86 | -5.09 | -4.23 | 13 | 0.294 |
| ethylamine | -4.54 | -12.08 | -7.54 | 22 | 0.223 |
| dimethylamine | 0.03 | -7.12 | -7.14 | 24 | 0.296 |
| trimethylamine | -1.81 | -9.95 | -8.15 | 26 | 0.299 |
| acetonitrile | 23.85 | 23.31 | -0.54 | 10 | 0.226 |
| nitromethane | 3.88 | -15.91 | -19.79 | 14 | 0.276 |
| carbon_monoxide | -19.69 | -19.76 | -0.07 | 3 | 0.088 |
| carbon_dioxide | -78.01 | -85.06 | -7.05 | 5 | 0.139 |
| hydrogen_cyanide | 33.65 | 32.95 | -0.71 | 6 | 0.236 |
| hydrogen_fluoride | -61.15 | -62.75 | -1.59 | 4 | 0.159 |
| hydrogen_chloride | -17.62 | -20.46 | -2.85 | 3 | 0.129 |
| phosphine | 10.63 | 0.30 | -10.33 | 3 | 0.251 |
| silane | 13.34 | 12.53 | -0.81 | 3 | 0.156 |
| chloromethane | -13.97 | -14.66 | -0.69 | 6 | 0.183 |
| dichloromethane | -16.60 | -17.12 | -0.52 | 5 | 0.202 |
| chloroform | -19.62 | -20.87 | -1.25 | 5 | 0.132 |
| carbon_tetrachloride | -24.82 | -25.96 | -1.14 | 3 | 0.178 |
| fluoromethane | -52.46 | -53.76 | -1.30 | 6 | 0.250 |
| difluoromethane | -101.30 | -103.71 | -2.41 | 6 | 0.269 |
| trifluoromethane | -154.51 | -161.97 | -7.46 | 10 | 0.207 |
| tetrafluoromethane | -218.41 | -225.08 | -6.67 | 6 | 0.235 |
| methanethiol | -2.49 | -5.16 | -2.67 | 8 | 0.244 |
| dimethyl_sulfide | -6.20 | -9.35 | -3.14 | 16 | 0.298 |
| dmso | -20.33 | -38.38 | -18.05 | 27 | 0.295 |
| diazomethane | 272.89 | 70.77 | -202.12 | 7 | 10.120 |
| sulfur_dioxide | 59.41 | -50.78 | -110.18 | 17 | 0.066 |
| allene | 101.12 | 99.19 | -1.93 | 20 | 0.593 |
| indole | 86.18 | 42.53 | -43.65 | 50 | 0.137 |
| isoxazole | 43.55 | 35.12 | -8.43 | 12 | 0.273 |
| nitric_acid | -1.75 | -36.78 | -35.03 | 120 | 2.870 |
| thiazole | 59.78 | 40.28 | -19.50 | 13 | 0.296 |
| cyanamide | 39.66 | 36.22 | -3.44 | 13 | 0.194 |

## 3. Calor de formación PM3 (kcal/mol)

| Molécula | Exp. | PM3 | Error |
|---|---|---|---|
| methane | -17.80 | -12.98 | +4.82 |
| ethane | -20.00 | -18.04 | +1.96 |
| propane | -25.00 | -23.48 | +1.52 |
| n-butane | -30.00 | -26.57 | +3.43 |
| isobutane | -32.10 | -29.23 | +2.87 |
| cyclopropane | 12.70 | 16.44 | +3.74 |
| cyclohexane | -29.50 | -26.35 | +3.15 |
| ethylene | 12.50 | 16.68 | +4.18 |
| propene | 4.90 | 6.53 | +1.63 |
| 1,3-butadiene | 26.00 | 31.15 | +5.15 |
| acetylene | 54.20 | 50.71 | -3.49 |
| benzene | 19.80 | 23.48 | +3.68 |
| toluene | 12.00 | 14.50 | +2.50 |
| naphthalene | 36.10 | 40.68 | +4.58 |
| styrene | 35.20 | 39.25 | +4.05 |
| phenol | -23.00 | -21.68 | +1.32 |
| aniline | 20.00 | 25.77 | +5.77 |
| benzaldehyde | -8.00 | -10.51 | -2.51 |
| benzoic_acid | -70.40 | -65.91 | +4.49 |
| nitrobenzene | 16.10 | 14.48 | -1.62 |
| benzonitrile | 51.50 | 58.49 | +6.99 |
| pyridine | 33.40 | 30.42 | -2.98 |
| pyrrole | 25.00 | 27.13 | +2.13 |
| furan | -8.30 | -3.92 | +4.38 |
| thiophene | 27.50 | 30.76 | +3.26 |
| imidazole | 31.00 | 31.33 | +0.33 |
| water | -57.80 | -53.43 | +4.37 |
| methanol | -48.00 | -51.75 | -3.75 |
| ethanol | -56.20 | -58.61 | -2.41 |
| 1-propanol | -61.20 | -62.71 | -1.51 |
| 2-propanol | -65.20 | -65.62 | -0.42 |
| oxirane | -12.60 | -8.06 | +4.54 |
| thf | -44.00 | -49.33 | -5.33 |
| 1,4-dioxane | -75.50 | -82.49 | -6.99 |
| formaldehyde | -26.00 | -34.09 | -8.09 |
| acetaldehyde | -39.70 | -43.72 | -4.02 |
| acetone | -52.00 | -53.11 | -1.11 |
| formic_acid | -90.50 | -94.34 | -3.84 |
| acetic_acid | -103.70 | -101.95 | +1.75 |
| methyl_formate | -83.70 | -86.17 | -2.47 |
| ammonia | -11.00 | -3.06 | +7.94 |
| methylamine | -5.50 | -5.09 | +0.41 |
| ethylamine | -11.30 | -12.08 | -0.78 |
| dimethylamine | -4.40 | -7.12 | -2.72 |
| trimethylamine | -5.70 | -9.95 | -4.25 |
| acetonitrile | 20.90 | 23.31 | +2.41 |
| nitromethane | -17.80 | -15.91 | +1.89 |
| carbon_monoxide | -26.40 | -19.76 | +6.64 |
| carbon_dioxide | -94.05 | -85.06 | +8.99 |
| hydrogen_cyanide | 32.30 | 32.95 | +0.65 |
| hydrogen_fluoride | -65.30 | -62.75 | +2.55 |
| hydrogen_chloride | -22.10 | -20.46 | +1.64 |
| phosphine | 1.30 | 0.30 | -1.00 |
| silane | 8.20 | 12.53 | +4.33 |
| chloromethane | -19.60 | -14.66 | +4.94 |
| dichloromethane | -22.80 | -17.12 | +5.68 |
| chloroform | -24.80 | -20.87 | +3.93 |
| carbon_tetrachloride | -22.90 | -25.96 | -3.06 |
| fluoromethane | -56.00 | -53.76 | +2.24 |
| difluoromethane | -108.10 | -103.71 | +4.39 |
| trifluoromethane | -166.20 | -161.97 | +4.23 |
| tetrafluoromethane | -223.00 | -225.08 | -2.08 |
| bromomethane | -8.40 | no fiable | — |
| iodomethane | 3.30 | no fiable | — |
| methanethiol | -5.50 | -5.16 | +0.34 |
| dimethyl_sulfide | -8.90 | -9.35 | -0.45 |
| dmso | -35.80 | -38.38 | -2.58 |
| diazomethane | 48.30 | no fiable | — |
| sulfur_dioxide | -70.93 | -50.78 | +20.15 |
| allene | 45.55 | no fiable | — |
| indole | 39.50 | 42.53 | +3.03 |
| isoxazole | 3.00 | 35.12 | +32.12 |
| nitric_acid | -32.10 | no fiable | — |
| thiazole | 32.20 | 40.28 | +8.08 |
| cyanamide | 16.00 | 36.22 | +20.22 |

### 3.1 PM3 no fiable (excluido de las métricas)

| Molécula | Exp. | PM3 ETKDG | PM3 intento opt | Motivo |
|---|---|---|---|---|
| bromomethane | -8.40 | 4155.51 | — | legacy Z>17 |
| iodomethane | 3.30 | 3545.36 | — | legacy Z>17 |
| diazomethane | 48.30 | 272.89 | 70.77 | optimización no convergida |
| allene | 45.55 | 101.12 | 99.19 | optimización no convergida |
| nitric_acid | -32.10 | -1.75 | -36.78 | optimización no convergida |

## 4. Momento dipolar por molécula (Debye)

| Molécula | Exp. | EHT | PM3 | GFN1 | GFN2 | HF-3c |
|---|---|---|---|---|---|---|
| methane | 0.00 | 0.01 | 0.01 | 0.00 | 0.00 | no fiable |
| ethane | 0.00 | 0.00 | 0.01 | 0.01 | 0.01 | no fiable |
| propane | 0.08 | 0.04 | 0.03 | 0.01 | 0.03 | no fiable |
| n-butane | 0.05 | 0.06 | 0.04 | 0.02 | 0.07 | no fiable |
| isobutane | 0.13 | 0.04 | 0.04 | 0.02 | 0.02 | no fiable |
| cyclopropane | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | no fiable |
| cyclohexane | 0.00 | 0.02 | 0.03 | 0.03 | 0.05 | no fiable |
| ethylene | 0.00 | 0.01 | 0.01 | 0.00 | 0.00 | no fiable |
| propene | 0.37 | 0.44 | 0.23 | 0.37 | 0.41 | no fiable |
| 1,3-butadiene | 0.00 | 0.02 | 0.01 | 0.01 | 0.01 | no fiable |
| acetylene | 0.00 | 0.02 | 0.02 | 0.01 | 0.01 | no fiable |
| benzene | 0.00 | 0.02 | 0.01 | 0.00 | 0.01 | no fiable |
| toluene | 0.36 | 0.50 | 0.27 | 0.41 | 0.53 | no fiable |
| naphthalene | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | — |
| styrene | 0.13 | 0.04 | 0.01 | 0.03 | 0.03 | — |
| phenol | 1.22 | 6.86 | 0.53 | 1.24 | 0.93 | no fiable |
| aniline | 1.53 | 2.23 | 1.39 | 1.65 | 1.65 | no fiable |
| benzaldehyde | 2.98 | 12.51 | 2.24 | 3.66 | 3.13 | — |
| benzoic_acid | 1.70 | 14.07 | 2.61 | 2.76 | 2.61 | — |
| nitrobenzene | 4.22 | 66.36 | 4.76 | 6.00 | 5.40 | — |
| benzonitrile | 4.18 | 15.67 | 2.77 | 3.13 | 3.05 | — |
| pyridine | 2.22 | 8.65 | 0.61 | 1.36 | 1.08 | no fiable |
| pyrrole | 1.77 | 1.64 | 1.90 | 1.54 | 1.38 | no fiable |
| furan | 0.66 | 7.22 | 0.07 | 0.95 | 0.65 | no fiable |
| thiophene | 0.52 | 10.67 | 1.01 | 0.02 | 0.15 | no fiable |
| imidazole | 3.61 | 6.38 | 2.42 | 2.75 | 2.26 | no fiable |
| water | 1.85 | 3.13 | 0.97 | 1.81 | 1.52 | no fiable |
| methanol | 1.70 | 5.27 | 0.95 | 1.78 | 1.37 | no fiable |
| ethanol | 1.69 | 5.65 | 0.98 | 1.75 | 1.41 | no fiable |
| 1-propanol | 1.68 | 5.74 | 0.92 | 1.66 | 1.26 | no fiable |
| 2-propanol | 1.66 | 6.09 | 0.98 | 1.75 | 1.50 | no fiable |
| oxirane | 1.89 | 10.10 | 1.87 | 2.80 | 2.12 | no fiable |
| thf | 1.75 | 7.47 | 1.35 | 2.01 | 1.72 | no fiable |
| 1,4-dioxane | 0.45 | 1.05 | 0.20 | 0.30 | 0.23 | no fiable |
| formaldehyde | 2.33 | 9.34 | 1.84 | 2.69 | 1.86 | no fiable |
| acetaldehyde | 2.75 | 10.13 | 2.12 | 3.13 | 2.55 | no fiable |
| acetone | 2.88 | 11.12 | 2.32 | 3.39 | 2.90 | no fiable |
| formic_acid | 1.41 | 6.37 | 1.74 | 1.76 | 1.59 | no fiable |
| acetic_acid | 1.74 | 9.43 | 2.14 | 2.16 | 2.02 | no fiable |
| methyl_formate | 1.77 | 4.47 | 1.51 | 2.06 | 2.04 | no fiable |
| ammonia | 1.47 | 1.83 | 0.01 | 0.98 | 0.74 | no fiable |
| methylamine | 1.31 | 3.02 | 0.09 | 0.85 | 0.52 | no fiable |
| ethylamine | 1.22 | 3.33 | 0.16 | 0.79 | 0.55 | no fiable |
| dimethylamine | 1.03 | 3.25 | 0.15 | 0.68 | 0.27 | no fiable |
| trimethylamine | 0.61 | 2.91 | 0.07 | 0.54 | 0.10 | no fiable |
| acetonitrile | 3.92 | 12.76 | 2.29 | 2.74 | 2.60 | no fiable |
| nitromethane | 3.46 | 12.91 | 3.38 | 4.47 | 3.85 | no fiable |
| carbon_monoxide | 0.11 | 7.72 | 0.89 | 1.56 | 0.27 | no fiable |
| carbon_dioxide | 0.00 | 0.05 | 0.02 | 0.02 | 0.01 | no fiable |
| hydrogen_cyanide | 2.98 | 10.68 | 1.53 | 1.72 | 1.31 | no fiable |
| hydrogen_fluoride | 1.83 | 3.56 | 0.74 | 1.78 | 1.75 | 0.91 |
| hydrogen_chloride | 1.11 | 1.69 | 0.59 | 1.36 | 2.03 | 1.05 |
| phosphine | 0.58 | 1.31 | 1.47 | 0.30 | 0.69 | no fiable |
| silane | 0.00 | 0.12 | 0.07 | 0.04 | 0.05 | — |
| chloromethane | 1.90 | 3.41 | 0.81 | 1.47 | 2.03 | no fiable |
| dichloromethane | 1.60 | 3.92 | 0.67 | 1.48 | 2.01 | no fiable |
| chloroform | 1.04 | 3.41 | 0.41 | 1.16 | 1.50 | no fiable |
| carbon_tetrachloride | 0.00 | 0.06 | 0.02 | 0.02 | 0.02 | no fiable |
| fluoromethane | 1.86 | 6.22 | 1.13 | 1.94 | 1.87 | no fiable |
| difluoromethane | 1.97 | 8.02 | 1.44 | 2.32 | 2.14 | no fiable |
| trifluoromethane | 1.65 | 9.12 | 1.52 | 2.18 | 1.88 | no fiable |
| tetrafluoromethane | 0.00 | 0.03 | 0.01 | 0.01 | 0.01 | no fiable |
| bromomethane | 1.82 | 2.09 | no fiable | 0.97 | 2.00 | — |
| iodomethane | 1.62 | 1.20 | no fiable | 0.45 | 1.68 | — |
| methanethiol | 1.52 | 1.51 | 0.56 | 0.95 | 1.48 | no fiable |
| dimethyl_sulfide | 1.50 | 1.56 | 0.52 | 0.87 | 1.33 | no fiable |
| dmso | 3.96 | 12.94 | 4.87 | 4.53 | 4.45 | no fiable |
| diazomethane | 1.50 | 14.53 | no fiable | 2.23 | 2.19 | no fiable |
| sulfur_dioxide | 1.63 | 14.22 | 5.39 | 2.24 | 3.93 | no fiable |
| allene | 0.00 | 0.25 | no fiable | 0.16 | 0.11 | no fiable |
| indole | 2.11 | 2.35 | 1.69 | 1.70 | 1.42 | — |
| isoxazole | 2.95 | 30.16 | 1.34 | 2.45 | 1.87 | no fiable |
| nitric_acid | 2.17 | 7.84 | no fiable | 4.24 | 3.80 | no fiable |
| thiazole | 1.61 | 19.28 | 1.47 | 1.25 | 0.85 | no fiable |
| cyanamide | 4.28 | 9.82 | 2.42 | 3.07 | 2.89 | no fiable |

## 5. Longitudes de enlace del embedding (Å)

| Molécula | Enlace | Exp. | Calculado | Δ |
|---|---|---|---|---|
| methane | 1-6 single | 1.0870 | 1.1052 | 0.0182 |
| ethane | 6-6 single | 1.5340 | 1.5059 | -0.0281 |
| ethylene | 6-6 double | 1.3390 | 1.3350 | -0.0040 |
| acetylene | 6-6 triple | 1.2030 | 1.2180 | 0.0150 |
| benzene | 6-6 aromatic | 1.3970 | 1.3816 | -0.0154 |
| pyridine | 6-7 aromatic | 1.3400 | 1.3383 | -0.0017 |
| water | 1-8 single | 0.9572 | 0.9860 | 0.0288 |
| methanol | 6-8 single | 1.4270 | 1.4068 | -0.0202 |
| formaldehyde | 6-8 double | 1.2030 | 1.2300 | 0.0270 |
| acetaldehyde | 6-8 double | 1.2160 | 1.2328 | 0.0168 |
| acetone | 6-8 double | 1.2220 | 1.2202 | -0.0018 |
| ammonia | 1-7 single | 1.0124 | 1.0415 | 0.0291 |
| acetonitrile | 6-7 triple | 1.1570 | 1.1590 | 0.0020 |
| carbon_dioxide | 6-8 double | 1.1600 | 1.2343 | 0.0743 |
| hydrogen_cyanide | 6-7 triple | 1.1560 | 1.1372 | -0.0188 |
| hydrogen_fluoride | 1-9 single | 0.9170 | 0.9855 | 0.0685 |
| hydrogen_chloride | 1-17 single | 1.2750 | 1.3756 | 0.1006 |
| chloromethane | 6-17 single | 1.7810 | 1.7692 | -0.0118 |
| dichloromethane | 6-17 single | 1.7720 | 1.7750 | 0.0030 |
| chloroform | 6-17 single | 1.7580 | 1.7770 | 0.0190 |

## 6. Tiempos de cálculo

| Etapa | n | Mediana (s) | Máx. (s) | Suma (s) |
|---|---|---|---|---|
| PM3 | 75 | 0.007 | 0.024 | 0.6 |
| GFN1-xTB | 75 | 0.006 | 0.015 | 0.5 |
| GFN2-xTB | 75 | 0.006 | 0.016 | 0.5 |
| EHT | 75 | 0.004 | 0.009 | 0.3 |
| HF-3c | 65 | 3.370 | 42.799 | 540.0 |
| PM3 optimización | 73 | 1.616 | 43.415 | 266.5 |

## 7. Fallos y observaciones

| Molécula | Etapa | Mensaje |
|---|---|---|
| bromomethane | pm3 | PM3 legacy path (Z > 17) is unvalidated; the heat of formation and gradient are not physically meaningful, so no PM3 optimization or PM3 observable is trusted for this molecule. |
| iodomethane | pm3 | PM3 legacy path (Z > 17) is unvalidated; the heat of formation and gradient are not physically meaningful, so no PM3 optimization or PM3 observable is trusted for this molecule. |
| diazomethane | pm3-opt | PM3 optimization stopped at \|g\|=10.120 eV/A |
| allene | pm3-opt | PM3 optimization stopped at \|g\|=0.593 eV/A |
| nitric_acid | pm3-opt | PM3 optimization stopped at \|g\|=2.870 eV/A |

Limitaciones metodológicas: (i) los IP son Koopmans (‑HOMO), no ΔSCF; (ii) los dipolos PM3/GFN1/GFN2 usan cargas Mulliken, no la densidad completa; (iii) la geometría se relaja en la superficie PM3 y todos los métodos se evalúan en ese mínimo común, que no es el mínimo de GFN1/GFN2/HF-3c/EHT; (iv) PM3 no se evalúa para Br/I porque el camino legacy Z>17 es físicamente inconsistente (ver `FIXES.md`); (v) HF-3c se ejecuta sin CIS y se limita a ≤7 átomos pesados por coste. Estas limitaciones se aplican por igual a los métodos comparados y están documentadas en `FIXES.md`.
