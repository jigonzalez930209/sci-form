# CPU vs GPU — campaña de paridad y tiempos

- Backend GPU: Vulkan (state=Ready, available=True)
- Razón del fallback CPU: GPU disabled by SCIFORM_DISABLE_GPU
- Repeticiones por medida: 2

| Molécula | Método | CPU (s) | GPU (s) | Speed-up | max abs Δ | max rel Δ | conv CPU/GPU |
|---|---|---|---|---|---|---|---|
| water | pm3 | 0.003 | 0.004 | 0.92x | 0.000e+00 | 0.000e+00 | True/True |
| water | gfn2 | 0.004 | 0.004 | 0.95x | 0.000e+00 | 0.000e+00 | True/True |
| water | hf3c | 0.033 | 0.032 | 1.01x | 0.000e+00 | 0.000e+00 | True/True |
| water | eht | 0.003 | 0.003 | 1.01x | 0.000e+00 | 0.000e+00 | — |
| methane | pm3 | 0.003 | 0.003 | 0.99x | 0.000e+00 | 0.000e+00 | True/True |
| methane | gfn2 | 0.004 | 0.004 | 1.01x | 0.000e+00 | 0.000e+00 | True/True |
| methane | hf3c | 0.059 | 0.057 | 1.04x | 0.000e+00 | 0.000e+00 | True/True |
| methane | eht | 0.003 | 0.003 | 1.03x | 0.000e+00 | 0.000e+00 | — |
| benzene | pm3 | 0.011 | 0.010 | 1.10x | 0.000e+00 | 0.000e+00 | True/True |
| benzene | gfn2 | 0.008 | 0.008 | 0.97x | 0.000e+00 | 0.000e+00 | True/True |
| benzene | hf3c | 2.092 | 2.379 | 0.88x | 1.021e-07 | 1.843e-07 | True/True |
| benzene | eht | 0.004 | 0.004 | 1.05x | 0.000e+00 | 0.000e+00 | — |
| pyridine | pm3 | 0.009 | 0.010 | 0.89x | 0.000e+00 | 0.000e+00 | True/True |
| pyridine | gfn2 | 0.008 | 0.007 | 1.01x | 0.000e+00 | 0.000e+00 | True/True |
| pyridine | hf3c | 1.972 | 2.404 | 0.82x | 6.406e-10 | 2.055e-09 | True/True |
| pyridine | eht | 0.004 | 0.003 | 1.03x | 0.000e+00 | 0.000e+00 | — |
| bromomethane | pm3 | 0.003 | 0.003 | 1.02x | 0.000e+00 | 0.000e+00 | True/True |
| bromomethane | gfn2 | 0.005 | 0.005 | 1.00x | 0.000e+00 | 0.000e+00 | True/True |
| bromomethane | eht | 0.003 | 0.003 | 0.98x | 0.000e+00 | 0.000e+00 | — |
| iodomethane | pm3 | 0.004 | 0.004 | 1.00x | 0.000e+00 | 0.000e+00 | True/True |
| iodomethane | gfn2 | 0.005 | 0.005 | 1.07x | 0.000e+00 | 0.000e+00 | True/True |
| iodomethane | eht | 0.003 | 0.003 | 0.99x | 0.000e+00 | 0.000e+00 | — |
| bromobenzene | pm3 | 0.014 | 0.013 | 1.11x | 0.000e+00 | 0.000e+00 | True/True |
| bromobenzene | gfn2 | 0.011 | 0.012 | 0.92x | 0.000e+00 | 0.000e+00 | True/True |
| bromobenzene | eht | 0.005 | 0.005 | 1.07x | 0.000e+00 | 0.000e+00 | — |
| iodobenzene | pm3 | 0.013 | 0.013 | 1.01x | 0.000e+00 | 0.000e+00 | True/True |
| iodobenzene | gfn2 | 0.012 | 0.012 | 1.00x | 0.000e+00 | 0.000e+00 | True/True |
| iodobenzene | eht | 0.005 | 0.005 | 1.01x | 0.000e+00 | 0.000e+00 | — |
| 1-bromopropane | pm3 | 0.008 | 0.007 | 1.04x | 0.000e+00 | 0.000e+00 | True/True |
| 1-bromopropane | gfn2 | 0.008 | 0.008 | 1.01x | 0.000e+00 | 0.000e+00 | True/True |
| 1-bromopropane | eht | 0.004 | 0.004 | 1.00x | 0.000e+00 | 0.000e+00 | — |
| naphthalene | pm3 | 0.023 | 0.023 | 0.98x | 0.000e+00 | 0.000e+00 | True/True |
| naphthalene | gfn2 | 0.017 | 0.015 | 1.10x | 0.000e+00 | 0.000e+00 | True/True |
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
| water | hf3c | energy | -74.791406 | -74.791406 | 0.000e+00 | 0.000e+00 |
| water | hf3c | hf_energy | -74.962932 | -74.962932 | 0.000e+00 | 0.000e+00 |
| water | hf3c | homo_energy | -0.38653742 | -0.38653742 | 0.000e+00 | 0.000e+00 |
| water | hf3c | gap | 0.95632092 | 0.95632092 | 0.000e+00 | 0.000e+00 |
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
| methane | hf3c | energy | -39.430258 | -39.430258 | 0.000e+00 | 0.000e+00 |
| methane | hf3c | hf_energy | -39.724021 | -39.724021 | 0.000e+00 | 0.000e+00 |
| methane | hf3c | homo_energy | -0.50123048 | -0.50123048 | 0.000e+00 | 0.000e+00 |
| methane | hf3c | gap | 1.1784897 | 1.1784897 | 0.000e+00 | 0.000e+00 |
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
| benzene | hf3c | energy | -226.22902 | -226.22902 | 4.889e-12 | 2.161e-14 |
| benzene | hf3c | hf_energy | -227.88822 | -227.88822 | 4.889e-12 | 2.145e-14 |
| benzene | hf3c | homo_energy | -0.28301385 | -0.2830139 | 5.183e-08 | 1.832e-07 |
| benzene | hf3c | gap | 0.55380644 | 0.55380655 | 1.021e-07 | 1.843e-07 |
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
| pyridine | hf3c | energy | -242.00226 | -242.00226 | 7.958e-13 | 3.288e-15 |
| pyridine | hf3c | hf_energy | -243.62558 | -243.62558 | 7.958e-13 | 3.267e-15 |
| pyridine | hf3c | homo_energy | -0.30457341 | -0.30457341 | 6.259e-10 | 2.055e-09 |
| pyridine | hf3c | gap | 0.55209239 | 0.55209239 | 6.406e-10 | 1.160e-09 |
| pyridine | eht | homo_energy | -11.940696 | -11.940696 | 0.000e+00 | 0.000e+00 |
| pyridine | eht | gap | 0.73825439 | 0.73825439 | 0.000e+00 | 0.000e+00 |
| bromomethane | pm3 | heat_of_formation | -0.98274975 | -0.98274975 | 0.000e+00 | 0.000e+00 |
| bromomethane | pm3 | total_energy | -518.38051 | -518.38051 | 0.000e+00 | 0.000e+00 |
| bromomethane | pm3 | homo_energy | -10.984395 | -10.984395 | 0.000e+00 | 0.000e+00 |
| bromomethane | pm3 | gap | 10.845272 | 10.845272 | 0.000e+00 | 0.000e+00 |
| bromomethane | gfn2 | total_energy | -210.70251 | -210.70251 | 0.000e+00 | 0.000e+00 |
| bromomethane | gfn2 | electronic_energy | -212.01042 | -212.01042 | 0.000e+00 | 0.000e+00 |
| bromomethane | gfn2 | homo_energy | -11.148241 | -11.148241 | 0.000e+00 | 0.000e+00 |
| bromomethane | gfn2 | gap | 5.140407 | 5.140407 | 0.000e+00 | 0.000e+00 |
| bromomethane | eht | homo_energy | -12.883583 | -12.883583 | 0.000e+00 | 0.000e+00 |
| bromomethane | eht | gap | 3.5088085 | 3.5088085 | 0.000e+00 | 0.000e+00 |
| iodomethane | pm3 | heat_of_formation | 13.519989 | 13.519989 | 0.000e+00 | 0.000e+00 |
| iodomethane | pm3 | total_energy | -453.47477 | -453.47477 | 0.000e+00 | 0.000e+00 |
| iodomethane | pm3 | homo_energy | -9.4562581 | -9.4562581 | 0.000e+00 | 0.000e+00 |
| iodomethane | pm3 | gap | 8.7030684 | 8.7030684 | 0.000e+00 | 0.000e+00 |
| iodomethane | gfn2 | total_energy | -203.29821 | -203.29821 | 0.000e+00 | 0.000e+00 |
| iodomethane | gfn2 | electronic_energy | -204.68027 | -204.68027 | 0.000e+00 | 0.000e+00 |
| iodomethane | gfn2 | homo_energy | -11.105861 | -11.105861 | 0.000e+00 | 0.000e+00 |
| iodomethane | gfn2 | gap | 4.8287499 | 4.8287499 | 0.000e+00 | 0.000e+00 |
| iodomethane | eht | homo_energy | -12.529167 | -12.529167 | 0.000e+00 | 0.000e+00 |
| iodomethane | eht | gap | 3.0332163 | 3.0332163 | 0.000e+00 | 0.000e+00 |
| bromobenzene | pm3 | heat_of_formation | 35.741772 | 35.741772 | 0.000e+00 | 0.000e+00 |
| bromobenzene | pm3 | total_energy | -1140.6554 | -1140.6554 | 0.000e+00 | 0.000e+00 |
| bromobenzene | pm3 | homo_energy | -9.8229113 | -9.8229113 | 0.000e+00 | 0.000e+00 |
| bromobenzene | pm3 | gap | 9.4600396 | 9.4600396 | 0.000e+00 | 0.000e+00 |
| bromobenzene | gfn2 | total_energy | -529.50065 | -529.50065 | 0.000e+00 | 0.000e+00 |
| bromobenzene | gfn2 | electronic_energy | -537.84815 | -537.84815 | 0.000e+00 | 0.000e+00 |
| bromobenzene | gfn2 | homo_energy | -10.893473 | -10.893473 | 0.000e+00 | 0.000e+00 |
| bromobenzene | gfn2 | gap | 4.0160756 | 4.0160756 | 0.000e+00 | 0.000e+00 |
| bromobenzene | eht | homo_energy | -11.857232 | -11.857232 | 0.000e+00 | 0.000e+00 |
| bromobenzene | eht | gap | 1.1061621 | 1.1061621 | 0.000e+00 | 0.000e+00 |
| iodobenzene | pm3 | heat_of_formation | 52.982228 | 52.982228 | 0.000e+00 | 0.000e+00 |
| iodobenzene | pm3 | total_energy | -1075.6309 | -1075.6309 | 0.000e+00 | 0.000e+00 |
| iodobenzene | pm3 | homo_energy | -9.1464875 | -9.1464875 | 0.000e+00 | 0.000e+00 |
| iodobenzene | pm3 | gap | 8.2960964 | 8.2960964 | 0.000e+00 | 0.000e+00 |
| iodobenzene | gfn2 | total_energy | -522.07762 | -522.07762 | 0.000e+00 | 0.000e+00 |
| iodobenzene | gfn2 | electronic_energy | -530.46889 | -530.46889 | 0.000e+00 | 0.000e+00 |
| iodobenzene | gfn2 | homo_energy | -10.858878 | -10.858878 | 0.000e+00 | 0.000e+00 |
| iodobenzene | gfn2 | gap | 4.0983172 | 4.0983172 | 0.000e+00 | 0.000e+00 |
| iodobenzene | eht | homo_energy | -11.842171 | -11.842171 | 0.000e+00 | 0.000e+00 |
| iodobenzene | eht | gap | 1.0929782 | 1.0929782 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | pm3 | heat_of_formation | -11.806124 | -11.806124 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | pm3 | total_energy | -817.46138 | -817.46138 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | pm3 | homo_energy | -10.854464 | -10.854464 | 0.000e+00 | 0.000e+00 |
| 1-bromopropane | pm3 | gap | 10.782534 | 10.782534 | 0.000e+00 | 0.000e+00 |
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