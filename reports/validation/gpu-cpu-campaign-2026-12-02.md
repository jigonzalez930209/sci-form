# CPU vs GPU — campaña de paridad y tiempos

- Backend GPU: Vulkan (state=Ready, available=True)
- Razón del fallback CPU: GPU disabled by SCIFORM_DISABLE_GPU
- Repeticiones por medida: 2

| Molécula | Método | CPU (s) | GPU (s) | Speed-up | max abs Δ | max rel Δ | conv CPU/GPU |
|---|---|---|---|---|---|---|---|
| water | pm3 | 0.003 | 0.003 | 1.04x | 0.000e+00 | 0.000e+00 | True/True |
| water | gfn2 | 0.004 | 0.003 | 1.09x | 0.000e+00 | 0.000e+00 | True/True |
| water | hf3c | 0.020 | 0.552 | 0.04x | 1.814e-06 | 1.897e-06 | True/False |
| water | eht | 0.004 | 0.003 | 1.20x | 0.000e+00 | 0.000e+00 | — |
| methane | pm3 | 0.003 | 0.003 | 1.00x | 0.000e+00 | 0.000e+00 | True/True |
| methane | gfn2 | 0.004 | 0.004 | 1.04x | 0.000e+00 | 0.000e+00 | True/True |
| methane | hf3c | 0.026 | 0.557 | 0.05x | 1.220e-06 | 1.035e-06 | True/False |
| methane | eht | 0.003 | 0.003 | 0.97x | 0.000e+00 | 0.000e+00 | — |
| benzene | pm3 | 0.010 | 0.010 | 0.99x | 0.000e+00 | 0.000e+00 | True/True |
| benzene | gfn2 | 0.008 | 0.008 | 1.02x | 0.000e+00 | 0.000e+00 | True/True |
| benzene | hf3c | 2.010 | 4.602 | 0.44x | 5.936e-06 | 2.097e-05 | True/False |
| benzene | eht | 0.005 | 0.005 | 1.01x | 0.000e+00 | 0.000e+00 | — |
| pyridine | pm3 | 0.010 | 0.011 | 0.96x | 0.000e+00 | 0.000e+00 | True/True |
| pyridine | gfn2 | 0.008 | 0.008 | 1.01x | 0.000e+00 | 0.000e+00 | True/True |
| pyridine | hf3c | 1.988 | 4.189 | 0.47x | 8.941e-06 | 2.241e-05 | True/False |
| pyridine | eht | 0.004 | 0.004 | 1.02x | 0.000e+00 | 0.000e+00 | — |
| bromomethane | pm3 | 0.007 | 0.007 | 1.03x | 0.000e+00 | 0.000e+00 | True/True |
| bromomethane | gfn2 | 0.004 | 0.004 | 1.01x | 0.000e+00 | 0.000e+00 | True/True |
| bromomethane | eht | 0.003 | 0.003 | 0.99x | 0.000e+00 | 0.000e+00 | — |
| iodomethane | pm3 | 0.007 | 0.006 | 1.11x | 0.000e+00 | 0.000e+00 | True/True |
| iodomethane | gfn2 | 0.004 | 0.004 | 0.99x | 0.000e+00 | 0.000e+00 | True/True |
| iodomethane | eht | 0.002 | 0.002 | 1.03x | 0.000e+00 | 0.000e+00 | — |
| bromobenzene | pm3 | 0.246 | 0.759 | 0.32x | 5.112e-03 | 6.035e-07 | False/False |
| bromobenzene | gfn2 | 0.014 | 0.012 | 1.17x | 0.000e+00 | 0.000e+00 | True/True |
| bromobenzene | eht | 0.005 | 0.005 | 0.98x | 0.000e+00 | 0.000e+00 | — |
| iodobenzene | pm3 | 0.258 | 0.788 | 0.33x | 2.354e-03 | 3.654e-06 | False/False |
| iodobenzene | gfn2 | 0.013 | 0.012 | 1.07x | 0.000e+00 | 0.000e+00 | True/True |
| iodobenzene | eht | 0.005 | 0.005 | 0.93x | 0.000e+00 | 0.000e+00 | — |
| 1-bromopropane | pm3 | 0.034 | 0.391 | 0.09x | 1.979e-03 | 1.549e-04 | True/True |
| 1-bromopropane | gfn2 | 0.009 | 0.008 | 1.18x | 0.000e+00 | 0.000e+00 | True/True |
| 1-bromopropane | eht | 0.004 | 0.005 | 0.87x | 0.000e+00 | 0.000e+00 | — |
| naphthalene | pm3 | 0.024 | 0.024 | 1.01x | 0.000e+00 | 0.000e+00 | True/True |
| naphthalene | gfn2 | 0.017 | 0.016 | 1.04x | 0.000e+00 | 0.000e+00 | True/True |
| naphthalene | eht | 0.007 | 0.007 | 1.00x | 0.000e+00 | 0.000e+00 | — |

## Detalle por campo

| Molécula | Método | Campo | CPU | GPU | abs Δ | rel Δ |
|---|---|---|---|---|---|---|
| water | pm3 | heat_of_formation | -51.843155 | -51.843155 | 0.000e+00 | 0.000e+00 |
| water | pm3 | total_energy | -324.83842 | -324.83842 | 0.000e+00 | 0.000e+00 |
| water | pm3 | homo_energy | -12.28289 | -12.28289 | 0.000e+00 | 0.000e+00 |
| water | pm3 | gap | 16.016577 | 16.016577 | 0.000e+00 | 0.000e+00 |
| water | gfn2 | total_energy | -137.94199 | -137.94199 | 0.000e+00 | 0.000e+00 |
| water | gfn2 | electronic_energy | -138.66941 | -138.66941 | 0.000e+00 | 0.000e+00 |
| water | gfn2 | homo_energy | -12.096119 | -12.096119 | 0.000e+00 | 0.000e+00 |
| water | gfn2 | gap | 13.171449 | 13.171449 | 0.000e+00 | 0.000e+00 |
| water | hf3c | energy | -74.791406 | -74.791406 | 1.833e-12 | 2.451e-14 |
| water | hf3c | hf_energy | -74.962932 | -74.962932 | 1.833e-12 | 2.445e-14 |
| water | hf3c | homo_energy | -0.38653742 | -0.38653708 | 3.481e-07 | 9.007e-07 |
| water | hf3c | gap | 0.95632092 | 0.95632273 | 1.814e-06 | 1.897e-06 |
| water | eht | homo_energy | -14.8 | -14.8 | 0.000e+00 | 0.000e+00 |
| water | eht | gap | 5.8389141 | 5.8389141 | 0.000e+00 | 0.000e+00 |
| methane | pm3 | heat_of_formation | -11.961016 | -11.961016 | 0.000e+00 | 0.000e+00 |
| methane | pm3 | total_energy | -180.4898 | -180.4898 | 0.000e+00 | 0.000e+00 |
| methane | pm3 | homo_energy | -13.347178 | -13.347178 | 0.000e+00 | 0.000e+00 |
| methane | pm3 | gap | 17.467737 | 17.467737 | 0.000e+00 | 0.000e+00 |
| methane | gfn2 | total_energy | -113.55572 | -113.55572 | 0.000e+00 | 0.000e+00 |
| methane | gfn2 | electronic_energy | -115.20428 | -115.20428 | 0.000e+00 | 0.000e+00 |
| methane | gfn2 | homo_energy | -12.562951 | -12.562951 | 0.000e+00 | 0.000e+00 |
| methane | gfn2 | gap | 16.056181 | 16.056181 | 0.000e+00 | 0.000e+00 |
| methane | hf3c | energy | -39.430258 | -39.430258 | 6.160e-12 | 1.562e-13 |
| methane | hf3c | hf_energy | -39.724021 | -39.724021 | 6.160e-12 | 1.551e-13 |
| methane | hf3c | homo_energy | -0.50123048 | -0.50123039 | 9.595e-08 | 1.914e-07 |
| methane | hf3c | gap | 1.1784897 | 1.1784909 | 1.220e-06 | 1.035e-06 |
| methane | eht | homo_energy | -14.317256 | -14.317256 | 0.000e+00 | 0.000e+00 |
| methane | eht | gap | 8.6171635 | 8.6171635 | 0.000e+00 | 0.000e+00 |
| benzene | pm3 | heat_of_formation | 25.632744 | 25.632744 | 0.000e+00 | 0.000e+00 |
| benzene | pm3 | total_energy | -802.72698 | -802.72698 | 0.000e+00 | 0.000e+00 |
| benzene | pm3 | homo_energy | -9.8123345 | -9.8123345 | 0.000e+00 | 0.000e+00 |
| benzene | pm3 | gap | 10.22185 | 10.22185 | 0.000e+00 | 0.000e+00 |
| benzene | gfn2 | total_energy | -432.04773 | -432.04773 | 0.000e+00 | 0.000e+00 |
| benzene | gfn2 | electronic_energy | -440.74119 | -440.74119 | 0.000e+00 | 0.000e+00 |
| benzene | gfn2 | homo_energy | -10.951949 | -10.951949 | 0.000e+00 | 0.000e+00 |
| benzene | gfn2 | gap | 4.93375 | 4.93375 | 0.000e+00 | 0.000e+00 |
| benzene | hf3c | energy | -226.22902 | -226.22902 | 1.963e-09 | 8.675e-12 |
| benzene | hf3c | hf_energy | -227.88822 | -227.88822 | 1.963e-09 | 8.612e-12 |
| benzene | hf3c | homo_energy | -0.28301385 | -0.28300791 | 5.936e-06 | 2.097e-05 |
| benzene | hf3c | gap | 0.55380644 | 0.55380316 | 3.286e-06 | 5.934e-06 |
| benzene | eht | homo_energy | -11.938192 | -11.938192 | 0.000e+00 | 0.000e+00 |
| benzene | eht | gap | 1.1936118 | 1.1936118 | 0.000e+00 | 0.000e+00 |
| pyridine | pm3 | heat_of_formation | 35.405031 | 35.405031 | 0.000e+00 | 0.000e+00 |
| pyridine | pm3 | total_energy | -830.84404 | -830.84404 | 0.000e+00 | 0.000e+00 |
| pyridine | pm3 | homo_energy | -9.958024 | -9.958024 | 0.000e+00 | 0.000e+00 |
| pyridine | pm3 | gap | 9.9792803 | 9.9792803 | 0.000e+00 | 0.000e+00 |
| pyridine | gfn2 | total_energy | -439.22965 | -439.22965 | 0.000e+00 | 0.000e+00 |
| pyridine | gfn2 | electronic_energy | -447.08104 | -447.08104 | 0.000e+00 | 0.000e+00 |
| pyridine | gfn2 | homo_energy | -9.7277642 | -9.7277642 | 0.000e+00 | 0.000e+00 |
| pyridine | gfn2 | gap | 2.8986908 | 2.8986908 | 0.000e+00 | 0.000e+00 |
| pyridine | hf3c | energy | -242.00226 | -242.00226 | 2.958e-09 | 1.222e-11 |
| pyridine | hf3c | hf_energy | -243.62558 | -243.62558 | 2.958e-09 | 1.214e-11 |
| pyridine | hf3c | homo_energy | -0.30457341 | -0.30458024 | 6.826e-06 | 2.241e-05 |
| pyridine | hf3c | gap | 0.55209239 | 0.55210133 | 8.941e-06 | 1.619e-05 |
| pyridine | eht | homo_energy | -11.940696 | -11.940696 | 0.000e+00 | 0.000e+00 |
| pyridine | eht | gap | 0.73825439 | 0.73825439 | 0.000e+00 | 0.000e+00 |
| bromomethane | pm3 | heat_of_formation | 4155.5096 | 4155.5096 | 0.000e+00 | 0.000e+00 |
| bromomethane | pm3 | total_energy | -491.7892 | -491.7892 | 0.000e+00 | 0.000e+00 |
| bromomethane | pm3 | homo_energy | -10.257195 | -10.257195 | 0.000e+00 | 0.000e+00 |
| bromomethane | pm3 | gap | 10.257195 | 10.257195 | 0.000e+00 | 0.000e+00 |
| bromomethane | gfn2 | total_energy | -210.70251 | -210.70251 | 0.000e+00 | 0.000e+00 |
| bromomethane | gfn2 | electronic_energy | -212.01042 | -212.01042 | 0.000e+00 | 0.000e+00 |
| bromomethane | gfn2 | homo_energy | -11.148241 | -11.148241 | 0.000e+00 | 0.000e+00 |
| bromomethane | gfn2 | gap | 5.140407 | 5.140407 | 0.000e+00 | 0.000e+00 |
| bromomethane | eht | homo_energy | -12.883583 | -12.883583 | 0.000e+00 | 0.000e+00 |
| bromomethane | eht | gap | 3.5088085 | 3.5088085 | 0.000e+00 | 0.000e+00 |
| iodomethane | pm3 | heat_of_formation | 3545.3648 | 3545.3648 | 0.000e+00 | 0.000e+00 |
| iodomethane | pm3 | total_energy | -430.19911 | -430.19911 | 0.000e+00 | 0.000e+00 |
| iodomethane | pm3 | homo_energy | -5.7698309 | -5.7698309 | 0.000e+00 | 0.000e+00 |
| iodomethane | pm3 | gap | 5.7698309 | 5.7698309 | 0.000e+00 | 0.000e+00 |
| iodomethane | gfn2 | total_energy | -203.29821 | -203.29821 | 0.000e+00 | 0.000e+00 |
| iodomethane | gfn2 | electronic_energy | -204.68027 | -204.68027 | 0.000e+00 | 0.000e+00 |
| iodomethane | gfn2 | homo_energy | -11.105861 | -11.105861 | 0.000e+00 | 0.000e+00 |
| iodomethane | gfn2 | gap | 4.8287499 | 4.8287499 | 0.000e+00 | 0.000e+00 |
| iodomethane | eht | homo_energy | -12.529167 | -12.529167 | 0.000e+00 | 0.000e+00 |
| iodomethane | eht | gap | 3.0332163 | 3.0332163 | 0.000e+00 | 0.000e+00 |
| bromobenzene | pm3 | heat_of_formation | 9995.3276 | 9995.3327 | 5.112e-03 | 5.114e-07 |
| bromobenzene | pm3 | total_energy | -978.39634 | -978.39612 | 2.217e-04 | 2.266e-07 |
| bromobenzene | pm3 | homo_energy | -4.800715 | -4.8007121 | 2.897e-06 | 6.035e-07 |
| bromobenzene | pm3 | gap | 2.3286838 | 2.3286839 | 4.028e-08 | 1.730e-08 |
| bromobenzene | gfn2 | total_energy | -529.50065 | -529.50065 | 0.000e+00 | 0.000e+00 |
| bromobenzene | gfn2 | electronic_energy | -537.84815 | -537.84815 | 0.000e+00 | 0.000e+00 |
| bromobenzene | gfn2 | homo_energy | -10.893473 | -10.893473 | 0.000e+00 | 0.000e+00 |
| bromobenzene | gfn2 | gap | 4.0160756 | 4.0160756 | 0.000e+00 | 0.000e+00 |
| bromobenzene | eht | homo_energy | -11.857232 | -11.857232 | 0.000e+00 | 0.000e+00 |
| bromobenzene | eht | gap | 1.1061621 | 1.1061621 | 0.000e+00 | 0.000e+00 |
| iodobenzene | pm3 | heat_of_formation | 5699.7384 | 5699.7408 | 2.354e-03 | 4.130e-07 |
| iodobenzene | pm3 | total_energy | -1076.6226 | -1076.6225 | 1.021e-04 | 9.481e-08 |
| iodobenzene | pm3 | homo_energy | -2.9939899 | -2.9940008 | 1.094e-05 | 3.654e-06 |
| iodobenzene | pm3 | gap | 2.9939899 | 2.9940008 | 1.094e-05 | 3.654e-06 |
| iodobenzene | gfn2 | total_energy | -522.07762 | -522.07762 | 0.000e+00 | 0.000e+00 |
| iodobenzene | gfn2 | electronic_energy | -530.46889 | -530.46889 | 0.000e+00 | 0.000e+00 |
| iodobenzene | gfn2 | homo_energy | -10.858878 | -10.858878 | 0.000e+00 | 0.000e+00 |
| iodobenzene | gfn2 | gap | 4.0983172 | 4.0983172 | 0.000e+00 | 0.000e+00 |
| iodobenzene | eht | homo_energy | -11.842171 | -11.842171 | 0.000e+00 | 0.000e+00 |
| iodobenzene | eht | gap | 1.0929782 | 1.0929782 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | pm3 | heat_of_formation | 6495.9831 | 6495.9811 | 1.979e-03 | 3.046e-07 |
| 1-bromopropane | pm3 | total_energy | -735.29949 | -735.29958 | 8.580e-05 | 1.167e-07 |
| 1-bromopropane | pm3 | homo_energy | -0.77734884 | -0.77746928 | 1.204e-04 | 1.549e-04 |
| 1-bromopropane | pm3 | gap | 0.77734884 | 0.77746928 | 1.204e-04 | 1.549e-04 |
| 1-bromopropane | gfn2 | total_energy | -382.80085 | -382.80085 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | gfn2 | electronic_energy | -386.54128 | -386.54128 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | gfn2 | homo_energy | -10.99116 | -10.99116 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | gfn2 | gap | 5.2335613 | 5.2335613 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | eht | homo_energy | -12.793552 | -12.793552 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | eht | gap | 3.5064614 | 3.5064614 | 0.000e+00 | 0.000e+00 |
| naphthalene | pm3 | heat_of_formation | 127.42331 | 127.42331 | 0.000e+00 | 0.000e+00 |
| naphthalene | pm3 | total_energy | -1303.5399 | -1303.5399 | 0.000e+00 | 0.000e+00 |
| naphthalene | pm3 | homo_energy | -8.8634752 | -8.8634752 | 0.000e+00 | 0.000e+00 |
| naphthalene | pm3 | gap | 8.4186303 | 8.4186303 | 0.000e+00 | 0.000e+00 |
| naphthalene | gfn2 | total_energy | -690.09335 | -690.09335 | 0.000e+00 | 0.000e+00 |
| naphthalene | gfn2 | electronic_energy | -708.51545 | -708.51545 | 0.000e+00 | 0.000e+00 |
| naphthalene | gfn2 | homo_energy | -10.137937 | -10.137937 | 0.000e+00 | 0.000e+00 |
| naphthalene | gfn2 | gap | 3.0173335 | 3.0173335 | 0.000e+00 | 0.000e+00 |
| naphthalene | eht | homo_energy | -11.728255 | -11.728255 | 0.000e+00 | 0.000e+00 |
| naphthalene | eht | gap | 0.74098699 | 0.74098699 | 0.000e+00 | 0.000e+00 |

Interpretación: un `max abs Δ` distinto de cero en PM3/HF-3c es la diferencia numérica entre el kernel f32 de la GPU y el camino f64 de la CPU. En GFN2-xTB y EHT el resultado debe ser idéntico (no hay adaptador GPU conectado en esas rutas); una diferencia indicaría una regresión.