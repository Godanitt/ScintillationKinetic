# ArCO2/v1 — modelo cinético Ar/CO₂ (incompleto)

En ScintillationModel_RareGasMixtures Ar/CO₂ está *planned*: no hay ajuste (ni UV/VIS, ni IR, ni
emisión del CO₂/CO₂⁺) y el segundo continuo necesita tres coeficientes de quenching por CO₂. Este
modelo contiene solo el **segundo continuo del Ar₂\* y la línea directa Ar(11,624 eV)**, con las
mismas ecuaciones que ArCF4/v1 y ArN2/v1.

Coeficientes de CO₂ en `parameters/Ar2nd_continuum.csv`:

| Parámetro | Valor | Fuente |
|---|---|---|
| `k_Ar_dbleStar_Q_m3_s` (Ar\*\* + CO₂) | 6,33·10⁻¹⁶ m³/s | mismo valor que el quenching Ar\*\* + CO₂ de ScintillationCascade (tabla junto a CF₄ 1,80·10⁻¹⁶, N₂ 1,58·10⁻¹⁶, CH₄ 6,53·10⁻¹⁶) |
| `k_Ar_4s_Q_m3_s` (Ar(4s) + CO₂) | **falta** | p. ej. Velazco, Kolts y Setser, J. Chem. Phys. 69, 4357 (1978), Ar(³P₂) + CO₂ |
| `k_Ar2star_Q_m3_s` (Ar₂\* + CO₂) | **falta** | sin valor adoptado |

Mientras falten, `predict` se detiene con un error que lo indica (no se usa ningún valor supuesto).
Para activarlo, rellena `value` en esas dos filas (la columna `enabled` es informativa).

Datos: Micromegas de Florian (2.ª producción), gap 0,15 mm, 1 bar, Ar/CO₂ 95/5 a 60/40, seis campos
(una serie por campo en `data/ArCO2/secondary/micromegas_<campo>/`).
