# ArN2/v1 — modelo cinético Ar/N₂

Ecuaciones de `ar_n2.py`, `ar_n2_ir.py` y `ar_second_continuum.py` de ScintillationModel_RareGasMixtures.

- **N₂(C→B) segundo positivo** (336,5/359,6/379/404/431 nm, σ 3,75 nm):
  `Y = Nnorm P_rad [P_N2 N_N2* + N_meta P_m→C + N_res P_r→C + N_Ar** P_Ar** (frac P_m→C + (1-frac) P_r→C)]`,
  con `P_rad = (1/τ_N2)/(1/τ_N2 + n f K_N2Q(N2) + n (1-f) K_N2Q(Ar))` y las transferencias
  `P_m→C = K_ArMetaQ(N2c) f n / [(K_b + K_c) f n + K_ArMetaQ(2Ar) (1-f)² n²]` (ídem resonante).
  Canales `N2_2PS_direct` (N₂(C) por impacto) y `N2_2PS_from_Ar`.
- **Líneas IR** 696/727/750/763/772 nm con quenching por Ar y N₂ (`ArN2_IR_primary.csv`, factor 1).
- **Ar₂\* segundo continuo + línea directa**: como en ArCF4/v1, con los coeficientes del N₂.

Poblaciones (reglas ArN2 de la referencia): Ar_meta (`EXC` 0–11,6 eV), Ar_res (11,6–11,7), Ar(1s4),
Ar(1s5), Ar\*\* (`EXC` ≥ 11,7 eV, incluye 1s2/1s3), N₂\* (`C 3PI` 11–15,5 eV) y proxies IR.

**Normalización**: la referencia compara todas las mezclas con la normalización de ArCF4_primary
(`config/mixtures.csv`: default_normalization = ArCF4); por eso `nnorm_reference` apunta a
`parameters/ArCF4_primary.csv`. Con la del propio ajuste de Ar/N₂ los rendimientos N₂ e IR se
multiplicarían por 0,00522/0,01274 = 0,41. La referencia marca la receta secundaria de Ar/N₂ como
*planned*: no hay OCW ni validación secundaria propia, así que estos valores son una extrapolación
de los ajustes primarios. Verificado numéricamente contra las funciones de la referencia.
