# Campaña experimental de simulación molecular

- Fecha: 2026-12-02T20:20:33
- Binario: `/home/alukard/github/sci-form/target/release/sci-form`
- Seed de embedding: 42
- Moléculas del corpus: 75
- Métodos: PM3, GFN1-xTB, GFN2-xTB, EHT, HF-3c
- Geometría de los métodos: 75 pm3-optimized
- Cobertura: PM3 75/75 usables (Br/I y optimizaciones no convergidas excluidas); HF-3c 65/65 usables de 75 (≤7 átomos pesados y base STO-3G; ver tabla 1.4 y FIX-19)
- Embedding inicial: ETKDGv2 (sci-form, cotas derivadas de UFF)
- Referencias: NIST Chemistry WebBook y NIST CCCBDB (2026)

## 0. Stack de simulación inventariado

El paquete contiene, además de los métodos comparados aquí: EHT; PM3 y PM3(tm); GFN0/GFN1/GFN2-xTB; HF-3c, UHF/ROHF y CISD; PBE0/MP2 (alpha); UFF y MMFF94; ReaxFF y MLFF (alpha); dinámica molecular, GCMC, kMC, NEB, metadinámica/OPES y FEP; IR, NMR, UV-Vis y Raman/VCD/ROA (alpha); y adaptadores GPU wgpu para ERI/Fock, grids de orbitales/densidad/ESP, PM3 legacy, gamma xTB legacy y HF-3c.

Esta campaña compara contra experimento los métodos con un observable directo y común: PM3 (ΔHf, IP, dipolo), GFN1/GFN2-xTB (IP, dipolo), EHT (IP, dipolo) y HF-3c (IP, dipolo). ANI no se incluye porque el binario no trae pesos entrenados; UFF/MMFF94 no tienen un observable experimental absoluto comparable.

## 1. Resumen de precisión

### 1.1 Calor de formación (PM3, kcal/mol, geometría PM3-optimizada)

| n | MAE | Mediana | RMSE | Sesgo | Máx. abs. | R² |
|---|---|---|---|---|---|---|
| 75 | 4.43 | 3.48 | 6.51 | +2.26 | 32.05 | 0.982 |

### 1.2 Potencial de ionización vertical (eV, Koopmans)

| Método | n | MAE | Mediana | RMSE | Sesgo | Máx. abs. | R² | Pearson |
|---|---|---|---|---|---|---|---|---|
| PM3 | 75 | 0.64 | 0.59 | 0.75 | +0.33 | 1.80 | 0.820 | 0.925 |
| GFN1-xTB | 75 | 1.97 | 2.05 | 2.09 | +1.90 | 3.25 | -0.411 | 0.881 |
| GFN2-xTB | 75 | 1.07 | 1.03 | 1.22 | +0.88 | 2.64 | 0.523 | 0.910 |
| EHT | 75 | 2.78 | 2.74 | 2.96 | +2.78 | 5.59 | -1.815 | 0.817 |
| HF-3c | 65 | 1.48 | 1.40 | 1.74 | -1.30 | 4.96 | 0.065 | 0.806 |

### 1.3 Momento dipolar (Debye)

| Método | n | MAE | Mediana | RMSE | Sesgo | Máx. abs. | R² |
|---|---|---|---|---|---|---|---|
| PM3 (cargas Mulliken) | 75 | 0.60 | 0.51 | 0.86 | -0.35 | 3.76 | 0.477 |
| GFN1-xTB (cargas Mulliken) | 75 | 0.38 | 0.27 | 0.56 | -0.03 | 1.80 | 0.778 |
| GFN2-xTB (cargas Mulliken) | 75 | 0.38 | 0.21 | 0.59 | -0.12 | 2.29 | 0.748 |
| EHT (EHT orbital) | 75 | 4.77 | 2.32 | 9.54 | +4.72 | 62.17 | -64.115 |
| HF-3c (cargas Mulliken) | 65 | 0.51 | 0.44 | 0.70 | -0.32 | 2.05 | 0.599 |

**Lectura rápida.** Mejor IP: PM3 (MAE 0.64 eV); mejor dipolo: GFN2-xTB (MAE 0.38 D); ΔHf PM3: 4.43 kcal/mol.
El peor IP es EHT (MAE 2.78 eV); el peor dipolo es EHT (MAE 4.77 D).

### 1.4 Cobertura efectiva (resultados usados / ejecutados)

| Método | Ejecutados | Usados | Descartados por convergencia |
|---|---|---|---|
| PM3 | 75 | 75 | 0 |
| GFN1-xTB | 75 | 75 | 0 |
| GFN2-xTB | 75 | 75 | 0 |
| EHT | 75 | 75 | 0 |
| HF-3c | 65 | 65 | 0 |

### 1.5 Geometría del embedding ETKDGv2 vs. longitudes de enlace experimentales (Å)

| n | MAE | RMSE | Sesgo | Máx. abs. |
|---|---|---|---|---|
| 20 | 0.0131 | 0.0167 | +0.0029 | 0.0291 |

## 2. IP vertical por molécula (eV)

| Molécula | Exp. | PM3 | GFN1-xTB | GFN2-xTB | EHT | HF-3c |
|---|---|---|---|---|---|---|
| methane | 12.61 | 13.62 | 13.94 | 12.70 | 14.44 | 14.09 |
| ethane | 11.52 | 11.97 | 13.02 | 11.80 | 13.50 | 12.28 |
| propane | 10.94 | 11.49 | 12.72 | 11.47 | 13.25 | 11.67 |
| n-butane | 10.63 | 11.51 | 12.65 | 11.42 | 13.13 | 11.38 |
| isobutane | 10.57 | 11.58 | 12.65 | 11.44 | 13.20 | 11.46 |
| cyclopropane | 10.06 | 11.77 | 12.41 | 11.47 | 12.56 | 10.56 |
| cyclohexane | 9.88 | 10.80 | 12.18 | 10.92 | 13.01 | 10.36 |
| ethylene | 10.51 | 10.64 | 12.23 | 11.29 | 12.06 | 8.97 |
| propene | 9.73 | 10.11 | 11.78 | 10.76 | 12.01 | 8.37 |
| 1,3-butadiene | 9.07 | 9.47 | 11.48 | 10.52 | 11.86 | 7.21 |
| acetylene | 11.40 | 11.61 | 12.71 | 11.52 | 12.33 | 9.64 |
| benzene | 9.24 | 9.75 | 11.87 | 10.93 | 11.93 | 7.64 |
| toluene | 8.82 | 9.44 | 11.57 | 10.58 | 11.90 | 7.27 |
| naphthalene | 8.12 | 8.83 | 11.23 | 10.28 | 11.77 | — |
| styrene | 8.47 | 9.13 | 11.37 | 10.40 | 11.81 | — |
| phenol | 8.50 | 9.17 | 11.39 | 10.41 | 11.90 | 6.67 |
| aniline | 7.72 | 8.61 | 10.81 | 9.87 | 11.89 | 6.39 |
| benzaldehyde | 9.53 | 10.05 | 12.10 | 10.92 | 11.93 | — |
| benzoic_acid | 9.73 | 10.13 | 12.40 | 11.38 | 11.93 | — |
| nitrobenzene | 9.92 | 10.60 | 13.00 | 12.02 | 12.13 | — |
| benzonitrile | 9.71 | 10.09 | 12.21 | 11.50 | 11.93 | — |
| pyridine | 9.26 | 10.10 | 11.31 | 10.02 | 11.92 | 8.13 |
| pyrrole | 8.21 | 8.92 | 10.73 | 9.85 | 11.72 | 6.25 |
| furan | 8.88 | 9.38 | 11.39 | 10.68 | 11.75 | 7.09 |
| thiophene | 8.87 | 9.54 | 11.30 | 10.67 | 11.40 | 6.93 |
| imidazole | 8.80 | 9.47 | 11.11 | 10.09 | 11.86 | 7.07 |
| water | 12.62 | 12.32 | 13.61 | 12.15 | 14.80 | 10.59 |
| methanol | 10.84 | 11.14 | 12.50 | 11.32 | 14.31 | 9.67 |
| ethanol | 10.48 | 11.12 | 12.41 | 11.21 | 13.48 | 9.48 |
| 1-propanol | 10.22 | 11.04 | 12.29 | 11.10 | 13.25 | 9.37 |
| 2-propanol | 10.16 | 11.37 | 12.41 | 11.15 | 13.19 | 9.35 |
| oxirane | 10.56 | 11.34 | 12.58 | 11.49 | 13.30 | 9.89 |
| thf | 9.40 | 10.24 | 11.66 | 10.46 | 13.05 | 8.51 |
| 1,4-dioxane | 9.13 | 10.44 | 11.56 | 10.67 | 13.49 | 8.26 |
| formaldehyde | 10.88 | 10.63 | 12.74 | 11.55 | 14.29 | 9.65 |
| acetaldehyde | 10.23 | 10.71 | 12.40 | 11.18 | 13.60 | 9.21 |
| acetone | 9.69 | 10.77 | 12.19 | 10.87 | 13.24 | 8.86 |
| formic_acid | 11.33 | 11.57 | 13.37 | 12.14 | 14.75 | 9.64 |
| acetic_acid | 10.65 | 11.44 | 12.98 | 11.66 | 14.41 | 9.25 |
| methyl_formate | 10.82 | 11.35 | 13.08 | 11.89 | 14.34 | 9.20 |
| ammonia | 10.07 | 9.70 | 11.22 | 10.48 | 13.72 | 9.53 |
| methylamine | 8.97 | 9.40 | 10.88 | 9.96 | 13.57 | 8.74 |
| ethylamine | 8.86 | 9.50 | 10.95 | 9.95 | 13.34 | 8.62 |
| dimethylamine | 8.24 | 9.21 | 10.61 | 9.62 | 13.48 | 8.15 |
| trimethylamine | 7.82 | 9.04 | 10.34 | 9.34 | 13.41 | 7.62 |
| acetonitrile | 12.20 | 12.33 | 13.18 | 11.64 | 13.64 | 10.96 |
| nitromethane | 11.08 | 12.18 | 13.79 | 12.45 | 14.40 | 7.74 |
| carbon_monoxide | 14.01 | 13.03 | 12.87 | 12.94 | 14.57 | 12.14 |
| carbon_dioxide | 13.78 | 12.74 | 16.37 | 14.52 | 14.80 | 10.60 |
| hydrogen_cyanide | 13.60 | 12.60 | 13.81 | 12.27 | 13.66 | 11.98 |
| hydrogen_fluoride | 16.04 | 16.15 | 14.60 | 13.40 | 18.10 | 12.61 |
| hydrogen_chloride | 12.75 | 11.06 | 13.06 | 12.00 | 14.20 | 11.51 |
| phosphine | 9.87 | 8.71 | 11.32 | 11.30 | 14.62 | 7.96 |
| silane | 11.00 | 11.72 | 13.02 | 11.55 | 14.52 | — |
| chloromethane | 11.29 | 10.48 | 12.33 | 11.29 | 13.68 | 10.41 |
| dichloromethane | 11.33 | 10.59 | 12.46 | 11.71 | 13.47 | 10.71 |
| chloroform | 11.42 | 10.83 | 12.64 | 12.24 | 13.60 | 11.25 |
| carbon_tetrachloride | 11.47 | 10.98 | 12.84 | 12.62 | 13.62 | 11.81 |
| fluoromethane | 12.55 | 12.92 | 13.43 | 12.47 | 14.44 | 11.25 |
| difluoromethane | 12.79 | 12.85 | 13.79 | 13.06 | 14.45 | 11.09 |
| trifluoromethane | 13.86 | 14.36 | 15.02 | 14.40 | 17.35 | 11.97 |
| tetrafluoromethane | 16.20 | 16.77 | 16.56 | 16.02 | 18.10 | 13.21 |
| bromomethane | 10.54 | 11.01 | 11.58 | 11.15 | 12.89 | — |
| iodomethane | 9.54 | 9.47 | 10.96 | 11.14 | 12.45 | — |
| methanethiol | 9.44 | 9.21 | 10.69 | 10.12 | 10.93 | 7.08 |
| dimethyl_sulfide | 8.69 | 8.81 | 10.46 | 9.58 | 10.86 | 6.58 |
| dmso | 9.10 | 9.36 | 11.92 | 10.24 | 12.03 | 5.47 |
| diazomethane | 9.00 | 9.22 | 10.85 | 9.97 | 12.72 | 6.81 |
| sulfur_dioxide | 12.35 | 10.55 | 15.49 | 12.21 | 13.93 | 7.39 |
| allene | 10.20 | 10.17 | 11.81 | 10.71 | 12.04 | 8.71 |
| indole | 7.76 | 8.35 | 10.78 | 9.87 | 11.74 | — |
| isoxazole | 9.96 | 10.33 | 12.10 | 11.27 | 12.66 | 8.22 |
| nitric_acid | 11.95 | 12.95 | 15.20 | 13.70 | 14.79 | 9.10 |
| thiazole | 9.50 | 10.01 | 11.60 | 10.83 | 11.55 | 7.54 |
| cyanamide | 10.40 | 10.36 | 12.12 | 11.53 | 13.57 | 9.52 |

## 2.1 Efecto de relajar la geometría en PM3 (kcal/mol)

| Molécula | ΔHf ETKDG | ΔHf PM3-opt | Δ | Iteraciones | norma g final |
|---|---|---|---|---|---|
| methane | -11.96 | -13.01 | -1.05 | 29 | 0.111 |
| ethane | -15.06 | -18.10 | -3.04 | 54 | 0.086 |
| propane | -21.23 | -23.61 | -2.38 | 72 | 0.080 |
| n-butane | -22.18 | -28.38 | -6.20 | 108 | 0.114 |
| isobutane | -26.73 | -29.54 | -2.81 | 57 | 0.118 |
| cyclopropane | 18.96 | 16.29 | -2.67 | 55 | 0.151 |
| cyclohexane | -22.67 | -26.64 | -3.97 | 86 | 0.149 |
| ethylene | 17.62 | 16.62 | -1.00 | 37 | 0.040 |
| propene | 9.17 | 6.40 | -2.77 | 54 | 0.085 |
| 1,3-butadiene | 33.78 | 31.03 | -2.75 | 62 | 0.060 |
| acetylene | 51.74 | 50.71 | -1.03 | 19 | 0.069 |
| benzene | 25.63 | 23.43 | -2.20 | 81 | 0.086 |
| toluene | 35.81 | 14.09 | -21.73 | 87 | 0.128 |
| naphthalene | 127.42 | 40.59 | -86.84 | 98 | 0.083 |
| styrene | 41.82 | 39.14 | -2.68 | 86 | 0.127 |
| phenol | -13.74 | -21.73 | -7.99 | 86 | 0.104 |
| aniline | 33.54 | 21.32 | -12.22 | 107 | 0.130 |
| benzaldehyde | -4.93 | -10.72 | -5.79 | 87 | 0.054 |
| benzoic_acid | -48.45 | -66.18 | -17.73 | 114 | 0.126 |
| nitrobenzene | 37.53 | 14.44 | -23.09 | 102 | 0.032 |
| benzonitrile | 60.00 | 58.41 | -1.59 | 98 | 0.094 |
| pyridine | 35.41 | 30.34 | -5.07 | 74 | 0.117 |
| pyrrole | 35.24 | 27.10 | -8.15 | 62 | 0.118 |
| furan | 8.42 | -4.05 | -12.47 | 53 | 0.160 |
| thiophene | 47.98 | 30.71 | -17.27 | 45 | 0.123 |
| imidazole | 35.93 | 31.26 | -4.66 | 67 | 0.053 |
| water | -51.84 | -53.43 | -1.59 | 16 | 0.069 |
| methanol | -49.86 | -51.88 | -2.02 | 40 | 0.118 |
| ethanol | -54.00 | -58.70 | -4.70 | 48 | 0.105 |
| 1-propanol | -52.63 | -63.49 | -10.85 | 72 | 0.089 |
| 2-propanol | -58.37 | -65.74 | -7.37 | 71 | 0.119 |
| oxirane | -1.05 | -8.13 | -7.08 | 45 | 0.121 |
| thf | -39.40 | -51.04 | -11.64 | 83 | 0.105 |
| 1,4-dioxane | -72.95 | -83.09 | -10.14 | 77 | 0.138 |
| formaldehyde | -32.53 | -34.10 | -1.57 | 24 | 0.015 |
| acetaldehyde | -41.06 | -43.90 | -2.84 | 48 | 0.160 |
| acetone | -50.50 | -53.19 | -2.69 | 55 | 0.107 |
| formic_acid | -83.74 | -94.43 | -10.70 | 25 | 0.111 |
| acetic_acid | -88.54 | -102.03 | -13.49 | 50 | 0.069 |
| methyl_formate | -77.55 | -87.03 | -9.47 | 68 | 0.076 |
| ammonia | 1.01 | -3.07 | -4.08 | 25 | 0.041 |
| methylamine | -0.86 | -5.16 | -4.30 | 43 | 0.081 |
| ethylamine | -4.54 | -12.42 | -7.89 | 62 | 0.085 |
| dimethylamine | 0.03 | -7.88 | -7.91 | 75 | 0.144 |
| trimethylamine | -1.81 | -10.85 | -9.04 | 89 | 0.124 |
| acetonitrile | 23.85 | 23.32 | -0.53 | 28 | 0.204 |
| nitromethane | 3.88 | -15.96 | -19.83 | 51 | 0.086 |
| carbon_monoxide | -19.69 | -19.76 | -0.07 | 8 | 0.039 |
| carbon_dioxide | -84.01 | -85.06 | -1.05 | 20 | 0.073 |
| hydrogen_cyanide | 33.65 | 32.94 | -0.71 | 17 | 0.110 |
| hydrogen_fluoride | -62.41 | -62.75 | -0.34 | 7 | 0.095 |
| hydrogen_chloride | -20.45 | -20.45 | 0.00 | 1 | 0.191 |
| phosphine | 10.63 | 0.32 | -10.32 | 11 | 0.169 |
| silane | 13.34 | 12.54 | -0.80 | 9 | 0.121 |
| chloromethane | -13.97 | -14.69 | -0.72 | 30 | 0.074 |
| dichloromethane | -16.60 | -17.11 | -0.50 | 27 | 0.115 |
| chloroform | -19.62 | -20.84 | -1.21 | 16 | 0.188 |
| carbon_tetrachloride | -24.82 | -25.94 | -1.13 | 14 | 0.069 |
| fluoromethane | -52.46 | -53.82 | -1.36 | 32 | 0.025 |
| difluoromethane | -101.30 | -103.78 | -2.48 | 37 | 0.121 |
| trifluoromethane | -154.51 | -161.99 | -7.48 | 30 | 0.036 |
| tetrafluoromethane | -218.41 | -225.10 | -6.68 | 36 | 0.160 |
| bromomethane | -0.98 | -1.96 | -0.98 | 29 | 0.212 |
| iodomethane | 13.52 | 9.46 | -4.06 | 31 | 0.203 |
| methanethiol | -2.49 | -5.35 | -2.86 | 34 | 0.128 |
| dimethyl_sulfide | -6.20 | -9.92 | -3.71 | 54 | 0.088 |
| dmso | -20.33 | -38.78 | -18.45 | 49 | 0.097 |
| diazomethane | 74.62 | 61.02 | -13.60 | 49 | 0.174 |
| sulfur_dioxide | 59.41 | -50.78 | -110.18 | 9 | 0.024 |
| allene | 48.52 | 47.07 | -1.45 | 46 | 0.188 |
| indole | 86.18 | 42.53 | -43.65 | 81 | 0.079 |
| isoxazole | 43.55 | 35.05 | -8.50 | 50 | 0.068 |
| nitric_acid | -1.75 | -38.05 | -36.30 | 42 | 0.102 |
| thiazole | 59.78 | 40.24 | -19.54 | 46 | 0.039 |
| cyanamide | 39.66 | 36.19 | -3.47 | 37 | 0.069 |

## 3. Calor de formación PM3 (kcal/mol)

| Molécula | Exp. | PM3 | Error |
|---|---|---|---|
| methane | -17.80 | -13.01 | +4.79 |
| ethane | -20.00 | -18.10 | +1.90 |
| propane | -25.00 | -23.61 | +1.39 |
| n-butane | -30.00 | -28.38 | +1.62 |
| isobutane | -32.10 | -29.54 | +2.56 |
| cyclopropane | 12.70 | 16.29 | +3.59 |
| cyclohexane | -29.50 | -26.64 | +2.86 |
| ethylene | 12.50 | 16.62 | +4.12 |
| propene | 4.90 | 6.40 | +1.50 |
| 1,3-butadiene | 26.00 | 31.03 | +5.03 |
| acetylene | 54.20 | 50.71 | -3.49 |
| benzene | 19.80 | 23.43 | +3.63 |
| toluene | 12.00 | 14.09 | +2.09 |
| naphthalene | 36.10 | 40.59 | +4.49 |
| styrene | 35.20 | 39.14 | +3.94 |
| phenol | -23.00 | -21.73 | +1.27 |
| aniline | 20.00 | 21.32 | +1.32 |
| benzaldehyde | -8.00 | -10.72 | -2.72 |
| benzoic_acid | -70.40 | -66.18 | +4.22 |
| nitrobenzene | 16.10 | 14.44 | -1.66 |
| benzonitrile | 51.50 | 58.41 | +6.91 |
| pyridine | 33.40 | 30.34 | -3.06 |
| pyrrole | 25.00 | 27.10 | +2.10 |
| furan | -8.30 | -4.05 | +4.25 |
| thiophene | 27.50 | 30.71 | +3.21 |
| imidazole | 31.00 | 31.26 | +0.26 |
| water | -57.80 | -53.43 | +4.37 |
| methanol | -48.00 | -51.88 | -3.88 |
| ethanol | -56.20 | -58.70 | -2.50 |
| 1-propanol | -61.20 | -63.49 | -2.29 |
| 2-propanol | -65.20 | -65.74 | -0.54 |
| oxirane | -12.60 | -8.13 | +4.47 |
| thf | -44.00 | -51.04 | -7.04 |
| 1,4-dioxane | -75.50 | -83.09 | -7.59 |
| formaldehyde | -26.00 | -34.10 | -8.10 |
| acetaldehyde | -39.70 | -43.90 | -4.20 |
| acetone | -52.00 | -53.19 | -1.19 |
| formic_acid | -90.50 | -94.43 | -3.93 |
| acetic_acid | -103.70 | -102.03 | +1.67 |
| methyl_formate | -83.70 | -87.03 | -3.33 |
| ammonia | -11.00 | -3.07 | +7.93 |
| methylamine | -5.50 | -5.16 | +0.34 |
| ethylamine | -11.30 | -12.42 | -1.12 |
| dimethylamine | -4.40 | -7.88 | -3.48 |
| trimethylamine | -5.70 | -10.85 | -5.15 |
| acetonitrile | 20.90 | 23.32 | +2.42 |
| nitromethane | -17.80 | -15.96 | +1.84 |
| carbon_monoxide | -26.40 | -19.76 | +6.64 |
| carbon_dioxide | -94.05 | -85.06 | +8.99 |
| hydrogen_cyanide | 32.30 | 32.94 | +0.64 |
| hydrogen_fluoride | -65.30 | -62.75 | +2.55 |
| hydrogen_chloride | -22.10 | -20.45 | +1.65 |
| phosphine | 1.30 | 0.32 | -0.98 |
| silane | 8.20 | 12.54 | +4.34 |
| chloromethane | -19.60 | -14.69 | +4.91 |
| dichloromethane | -22.80 | -17.11 | +5.69 |
| chloroform | -24.80 | -20.84 | +3.96 |
| carbon_tetrachloride | -22.90 | -25.94 | -3.04 |
| fluoromethane | -56.00 | -53.82 | +2.18 |
| difluoromethane | -108.10 | -103.78 | +4.32 |
| trifluoromethane | -166.20 | -161.99 | +4.21 |
| tetrafluoromethane | -223.00 | -225.10 | -2.10 |
| bromomethane | -8.40 | -1.96 | +6.44 |
| iodomethane | 3.30 | 9.46 | +6.16 |
| methanethiol | -5.50 | -5.35 | +0.15 |
| dimethyl_sulfide | -8.90 | -9.92 | -1.02 |
| dmso | -35.80 | -38.78 | -2.98 |
| diazomethane | 48.30 | 61.02 | +12.72 |
| sulfur_dioxide | -70.93 | -50.78 | +20.15 |
| allene | 45.55 | 47.07 | +1.52 |
| indole | 39.50 | 42.53 | +3.03 |
| isoxazole | 3.00 | 35.05 | +32.05 |
| nitric_acid | -32.10 | -38.05 | -5.95 |
| thiazole | 32.20 | 40.24 | +8.04 |
| cyanamide | 16.00 | 36.19 | +20.19 |

## 4. Momento dipolar por molécula (Debye)

| Molécula | Exp. | EHT | PM3 | GFN1 | GFN2 | HF-3c |
|---|---|---|---|---|---|---|
| methane | 0.00 | 0.01 | 0.01 | 0.00 | 0.00 | 0.00 |
| ethane | 0.00 | 0.01 | 0.00 | 0.00 | 0.00 | 0.00 |
| propane | 0.08 | 0.03 | 0.03 | 0.00 | 0.02 | 0.04 |
| n-butane | 0.05 | 0.05 | 0.02 | 0.00 | 0.04 | 0.06 |
| isobutane | 0.13 | 0.05 | 0.05 | 0.01 | 0.03 | 0.05 |
| cyclopropane | 0.00 | 0.02 | 0.01 | 0.01 | 0.01 | 0.00 |
| cyclohexane | 0.00 | 0.04 | 0.04 | 0.01 | 0.02 | 0.01 |
| ethylene | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| propene | 0.37 | 0.42 | 0.23 | 0.37 | 0.40 | 0.24 |
| 1,3-butadiene | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |
| acetylene | 0.00 | 0.03 | 0.03 | 0.01 | 0.01 | 0.01 |
| benzene | 0.00 | 0.03 | 0.02 | 0.00 | 0.01 | 0.00 |
| toluene | 0.36 | 0.47 | 0.25 | 0.40 | 0.52 | 0.27 |
| naphthalene | 0.00 | 0.01 | 0.01 | 0.00 | 0.00 | — |
| styrene | 0.13 | 0.03 | 0.02 | 0.03 | 0.05 | — |
| phenol | 1.22 | 6.90 | 0.53 | 1.25 | 0.93 | 0.75 |
| aniline | 1.53 | 3.20 | 0.61 | 1.31 | 1.18 | 0.77 |
| benzaldehyde | 2.98 | 12.62 | 2.27 | 3.73 | 3.19 | — |
| benzoic_acid | 1.70 | 14.06 | 2.61 | 2.74 | 2.58 | — |
| nitrobenzene | 4.22 | 66.39 | 4.77 | 6.02 | 5.41 | — |
| benzonitrile | 4.18 | 15.70 | 2.75 | 3.14 | 3.05 | — |
| pyridine | 2.22 | 8.66 | 0.63 | 1.35 | 1.08 | 1.34 |
| pyrrole | 1.77 | 1.66 | 1.89 | 1.54 | 1.37 | 1.04 |
| furan | 0.66 | 7.19 | 0.08 | 0.94 | 0.66 | 0.64 |
| thiophene | 0.52 | 10.66 | 1.00 | 0.03 | 0.16 | 1.45 |
| imidazole | 3.61 | 6.36 | 2.41 | 2.74 | 2.25 | 2.13 |
| water | 1.85 | 3.15 | 0.97 | 1.81 | 1.53 | 1.02 |
| methanol | 1.70 | 5.19 | 0.93 | 1.73 | 1.31 | 1.10 |
| ethanol | 1.69 | 5.67 | 0.99 | 1.76 | 1.43 | 1.14 |
| 1-propanol | 1.68 | 5.76 | 0.95 | 1.72 | 1.37 | 1.15 |
| 2-propanol | 1.66 | 6.08 | 0.98 | 1.74 | 1.47 | 1.13 |
| oxirane | 1.89 | 10.13 | 1.88 | 2.81 | 2.12 | 1.55 |
| thf | 1.75 | 7.33 | 1.33 | 1.98 | 1.72 | 1.50 |
| 1,4-dioxane | 0.45 | 0.12 | 0.03 | 0.04 | 0.03 | 0.03 |
| formaldehyde | 2.33 | 9.32 | 1.83 | 2.68 | 1.85 | 1.42 |
| acetaldehyde | 2.75 | 10.15 | 2.10 | 3.16 | 2.58 | 1.66 |
| acetone | 2.88 | 11.16 | 2.33 | 3.41 | 2.91 | 1.78 |
| formic_acid | 1.41 | 6.41 | 1.74 | 1.68 | 1.50 | 0.86 |
| acetic_acid | 1.74 | 9.52 | 2.16 | 2.15 | 2.00 | 1.30 |
| methyl_formate | 1.77 | 4.40 | 1.58 | 2.03 | 2.00 | 0.96 |
| ammonia | 1.47 | 1.85 | 0.01 | 0.99 | 0.75 | 0.84 |
| methylamine | 1.31 | 3.03 | 0.09 | 0.84 | 0.51 | 0.75 |
| ethylamine | 1.22 | 3.40 | 0.17 | 0.82 | 0.58 | 0.77 |
| dimethylamine | 1.03 | 3.35 | 0.10 | 0.72 | 0.30 | 0.63 |
| trimethylamine | 0.61 | 3.21 | 0.05 | 0.60 | 0.13 | 0.49 |
| acetonitrile | 3.92 | 12.74 | 2.29 | 2.74 | 2.60 | 2.43 |
| nitromethane | 3.46 | 12.95 | 3.39 | 4.48 | 3.85 | 3.31 |
| carbon_monoxide | 0.11 | 7.73 | 0.89 | 1.56 | 0.27 | 1.09 |
| carbon_dioxide | 0.00 | 0.01 | 0.00 | 0.00 | 0.00 | 0.00 |
| hydrogen_cyanide | 2.98 | 10.68 | 1.54 | 1.72 | 1.32 | 1.66 |
| hydrogen_fluoride | 1.83 | 3.57 | 0.75 | 1.78 | 1.75 | 0.91 |
| hydrogen_chloride | 1.11 | 1.69 | 0.60 | 1.36 | 2.03 | 1.05 |
| phosphine | 0.58 | 1.41 | 1.64 | 0.31 | 0.74 | 1.12 |
| silane | 0.00 | 0.08 | 0.06 | 0.03 | 0.04 | — |
| chloromethane | 1.90 | 3.41 | 0.81 | 1.47 | 2.03 | 1.86 |
| dichloromethane | 1.60 | 3.99 | 0.69 | 1.50 | 2.02 | 1.88 |
| chloroform | 1.04 | 3.48 | 0.42 | 1.19 | 1.53 | 1.41 |
| carbon_tetrachloride | 0.00 | 0.10 | 0.02 | 0.03 | 0.03 | 0.03 |
| fluoromethane | 1.86 | 6.21 | 1.14 | 1.95 | 1.88 | 1.34 |
| difluoromethane | 1.97 | 8.02 | 1.45 | 2.33 | 2.14 | 1.63 |
| trifluoromethane | 1.65 | 9.21 | 1.55 | 2.20 | 1.90 | 1.57 |
| tetrafluoromethane | 0.00 | 0.04 | 0.02 | 0.02 | 0.01 | 0.02 |
| bromomethane | 1.82 | 2.29 | 1.36 | 0.99 | 2.03 | — |
| iodomethane | 1.62 | 0.58 | 1.29 | 0.40 | 1.44 | — |
| methanethiol | 1.52 | 1.53 | 0.55 | 0.93 | 1.47 | 0.37 |
| dimethyl_sulfide | 1.50 | 1.67 | 0.51 | 0.91 | 1.39 | 0.39 |
| dmso | 3.96 | 12.98 | 4.89 | 4.55 | 4.46 | 3.83 |
| diazomethane | 1.50 | 14.02 | 1.07 | 1.46 | 1.40 | 0.94 |
| sulfur_dioxide | 1.63 | 14.19 | 5.39 | 2.23 | 3.92 | 3.68 |
| allene | 0.00 | 0.03 | 0.02 | 0.00 | 0.01 | 0.01 |
| indole | 2.11 | 2.35 | 1.68 | 1.70 | 1.42 | — |
| isoxazole | 2.95 | 30.20 | 1.34 | 2.43 | 1.87 | 2.03 |
| nitric_acid | 2.17 | 3.63 | 1.80 | 2.55 | 2.24 | 1.74 |
| thiazole | 1.61 | 19.22 | 1.47 | 1.26 | 0.85 | 2.53 |
| cyanamide | 4.28 | 9.87 | 2.43 | 3.09 | 2.91 | 2.39 |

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
| carbon_dioxide | 6-8 double | 1.1600 | 1.1612 | 0.0012 |
| hydrogen_cyanide | 6-7 triple | 1.1560 | 1.1372 | -0.0188 |
| hydrogen_fluoride | 1-9 single | 0.9170 | 0.9170 | -0.0000 |
| hydrogen_chloride | 1-17 single | 1.2750 | 1.2750 | -0.0000 |
| chloromethane | 6-17 single | 1.7810 | 1.7692 | -0.0118 |
| dichloromethane | 6-17 single | 1.7720 | 1.7750 | 0.0030 |
| chloroform | 6-17 single | 1.7580 | 1.7770 | 0.0190 |

## 6. Tiempos de cálculo

| Etapa | n | Mediana (s) | Máx. (s) | Suma (s) |
|---|---|---|---|---|
| PM3 | 75 | 0.007 | 0.026 | 0.6 |
| GFN1-xTB | 75 | 0.006 | 0.018 | 0.5 |
| GFN2-xTB | 75 | 0.006 | 0.016 | 0.5 |
| EHT | 75 | 0.004 | 0.008 | 0.3 |
| HF-3c | 65 | 2.483 | 37.857 | 426.9 |
| PM3 optimización | 75 | 1.258 | 15.889 | 191.2 |

## 7. Fallos y observaciones

Sin fallos de ejecución en este corpus.

Limitaciones metodológicas: (i) los IP son Koopmans (‑HOMO), no ΔSCF; (ii) los dipolos PM3/GFN1/GFN2 usan cargas Mulliken, no la densidad completa; (iii) la geometría se relaja en la superficie PM3 y todos los métodos se evalúan en ese mínimo común, que no es el mínimo de GFN1/GFN2/HF-3c/EHT; (iv) PM3 no se evalúa para Br/I porque el camino legacy Z>17 es físicamente inconsistente (ver `FIXES.md`); (v) HF-3c se ejecuta sin CIS y se limita a ≤7 átomos pesados por coste. Estas limitaciones se aplican por igual a los métodos comparados y están documentadas en `FIXES.md`.
