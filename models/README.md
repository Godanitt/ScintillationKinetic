# Modelos cinéticos

Cada modelo es una carpeta `models/<mezcla>/<versión>/` que se selecciona con `--model <mezcla>/<versión>`:

```
models/ArN2/v1/
  model.toml          poblaciones, componentes, canales, ventanas, figuras
  parameters/*.csv    parámetros ajustados / de literatura (copiados de ScintillationModel_RareGasMixtures)
  README.md           física, fuentes y limitaciones
```

## Nueva versión

`cp -r models/ArCF4/v1 models/ArCF4/v2`, cambia `name = "ArCF4/v2"` y edita los CSV de
`parameters/` (p. ej. un nuevo ajuste) o el `model.toml` (recetas OCW, factores, reglas de
población). Las salidas van a `output/predictions/ArCF4/v2/` sin tocar las de v1.

## `model.toml`

```toml
name = "ArN2/v1"
description = "..."

[mixture]
base = "Ar"                       # gas base y aditivo (eje x de las figuras: % de aditivo)
additive = "N2"

[[populations]]                   # hLevels -> población (las reglas son independientes)
name = "N2_star"
gas = "N2"
contains = "C 3PI"                # texto del nivel, sin importar espacios ni mayúsculas
min_eV = 11.0                     # intervalo [min_eV, max_eV)
max_eV = 15.5

[components.n2]                   # bloque físico de kinetic/components.py
type = "n2_second_positive"
parameters = "parameters/ArN2_primary.csv"
nnorm_reference = { file = "parameters/ArCF4_primary.csv", name = "Nnorm" }   # o un número

[channels.N2_2PS_direct]          # cada canal que da un componente debe declararse
label = "N2(C->B) second positive, direct N2(C)"
peaks = [[336.5, 3.75, 0.42], [359.6, 3.75, 0.30]]   # [centro nm, sigma nm, peso]
clip_nm = [200.0, 400.0]          # opcional: recorta y renormaliza la forma

[windows."UV_200-400nm"]          # integral de las formas en [min, max] ...
min_nm = 200.0
max_nm = 400.0

[windows.IR_lines]                # ... o suma de canales
channels = ["IR_696", "IR_727"]

[figures]
panels = ["UV_200-400nm", "IR_lines"]
spectra_nm = [[300, 800]]
```

## Componentes disponibles

| `type` | Poblaciones | Canales | Parámetros |
|---|---|---|---|
| `arcf4_visible_uv` | CF4, CF3, Ar_dbleStar, Ar_3rd | VIS_direct, VIS_ar, CF3_UV, CF4_plus, Ar_3rd, CF4_D_to_X (si `d_to_x_branching`) | ArCF4_primary + `ocw_visible`/`ocw_uv` |
| `ar_ir_lines` | Ar_<línea> de `lines` | IR_<línea> | `PAr_star_k`, `tau_<aditivo>_k`, `K_Ar_Q_Ar_k`, `K_Ar_Q_<aditivo>_k`; `factor` |
| `n2_second_positive` | N2_star, Ar_meta, Ar_res, Ar_dbleStar | N2_2PS_direct, N2_2PS_from_Ar | ArN2_primary |
| `ar_second_continuum` | Ar_dbleStar, Ar_1s4, Ar_1s5 (+ Ar_1s2_1s3) | Ar2_singlet, Ar2_triplet, Ar_1s5_direct | Ar2nd_continuum.csv (común + k por aditivo, m³/s) |

Un componente nuevo es una función registrada con `@component(...)` en `kinetic/components.py` más
su cargador de parámetros en `LOADERS`.

Las ventanas `UV_200-400nm`, `VIS_400-800nm` e `IR_lines` son las que compara ScintillationCascade.
