# ScintillationKinetic

Modelo **cinético (ajustado, efectivo)** del centelleo secundario de Ar/CF₄, evaluado sobre los
mismos ficheros de Garfield++ (`hLevels`) que [ScintillationCascade](https://github.com/Godanitt/ScintillationCascade).
Reproduce `ar_cf4.py` y `ar_cf4_ir.py` de `ScintillationModel_RareGasMixtures` con sus parámetros
ajustados ([data/parameters/ArCF4/](data/parameters/ArCF4/)) y las recetas `ocw_optimum`
(visible, UV) e IR ×2.

## Uso

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt

.venv/bin/python run.py predict mi_fichero.root   # un ROOT de salida por fichero
.venv/bin/python run.py predict                   # todas las series de data/ArCF4/secondary/
.venv/bin/python run.py figures                   # rendimiento 400–800 nm vs % CF4 y espectros
.venv/bin/python run.py all
```

Salidas:

- `output/predictions/ArCF4/secondary/<serie>/<fichero>.root` (+ `summary.csv`): mismo formato
  que ScintillationCascade (`hSpectrum`, `hChannels`, `channels`, `windows`, `lines`,
  `populations`, `meta`), en fotones por electrón de avalancha. Ventanas `UV_200-400nm`,
  `VIS_400-800nm` (CF₃\* + líneas IR del Ar) e `IR_lines` (696/727/750/763/772 nm).
  ScintillationCascade las lee con `python run.py compare kinetic`.
- `output/figures/ArCF4/{gem,thgem}/`: rendimiento 400–800 nm vs % CF₄ (3 presiones) y mosaico de
  espectros 200–800 nm.

## Modelo

Poblaciones (reglas `ArCF4` de `config/population_groups.csv`): CF₃ (`NEUTRAL DISS` ≥ 12,9 eV),
CF₄⁺ (`ION CF3 +` ≥ 15 eV), Ar\*\* (`EXC` ≥ 12 eV), Ar³ʳᵈ (`CHARGE STATE =` ≥ 40 eV) y las
poblaciones de las líneas IR. Normalización `pre_ne`: poblaciones / n_e por primario, PCHIP en la
fracción de CF₄ entre ficheros de una serie, y Y = crudo · 15 / (N_norm · n_pe), es decir, fotones
por electrón de avalancha. En una concentración simulada la interpolación devuelve el propio
fichero, así que cada fichero se predice por sí solo.

Componentes: CF₃\* visible (directo y por transferencia desde Ar\*\*), CF₃\* UV, CF₄⁺\*, tercer
continuo del Ar y cinco líneas IR del Ar con su quenching por Ar y CF₄. Formas: CF₃\* G(630, 40),
CF₃\* UV G(260, 25), CF₄⁺\* 235/290/364 nm, tercer continuo 176–245 nm, líneas IR G(σ = 2,5 nm),
recortadas a sus ventanas (UV en [200, 400), visible e IR en [400, 800]).

## Estructura

```
run.py                 interfaz de línea de comandos
kinetic/
  model.py             KineticModel, poblaciones, interpolación, espectro
  garfield.py          lector de hLevels (catálogos de data/levels/)
  rootio.py            formato ROOT común con ScintillationCascade
  figures.py           figuras
data/
  parameters/ArCF4/    parámetros ajustados
  levels/              catálogos de niveles de Garfield
  ArCF4/secondary/     ficheros de Garfield por detector y presión
tests/
```

```bash
.venv/bin/python -m unittest discover -s tests
```

Los tests comprueban los rendimientos frente a la caché de referencia (GEM 1 bar) y el formato
ROOT; si `../ScintillationModel_RareGasMixtures` existe, también las poblaciones.
