# ScintillationKinetic

Modelos **cinéticos (ajustados, efectivos)** del centelleo secundario de mezclas de gases nobles,
evaluados sobre ficheros de Garfield++ (`hLevels`). Son las ecuaciones y parámetros de
`ScintillationModel_RareGasMixtures` (comprobados numéricamente contra ese código), organizados igual
que [ScintillationCascade](https://github.com/Godanitt/ScintillationCascade): un modelo por carpeta
`models/<mezcla>/<versión>/` y un ROOT de salida por fichero de entrada, con el mismo formato.

| Modelo | Componentes | Estado |
|---|---|---|
| `ArCF4/v1` | CF₃\* visible (directo y por Ar\*\*), CF₃\* UV, CF₄⁺\* UV, 3er continuo Ar, CF₄⁺ D→X, líneas IR Ar (×2), Ar₂\* 2º continuo + línea directa Ar(11,624 eV) | ajustes primarios + recetas secundarias `ocw_optimum` |
| `ArN2/v1` | N₂(C→B) 2º positivo (directo y por Ar\*), líneas IR Ar, Ar₂\* 2º continuo + línea directa | ajustes primarios; en la referencia la receta secundaria está "planned" |
| `HeCF4/v1` | las ecuaciones UV+VIS de Ar/CF₄ sin Ar: CF₃\* directo, CF₄⁺\* (+ D→X) | como en la referencia (sin transferencia desde He) |
| `ArCO2/v1` | solo Ar₂\* 2º continuo + línea directa con quenching por CO₂ | **faltan 2 coeficientes**: no predice hasta rellenarlos |

## Uso

```bash
python3 -m venv .venv                                    # Python >= 3.11
.venv/bin/python -m pip install -r requirements.txt

.venv/bin/python run.py predict mi_fichero.root               # ArCF4/v1 por defecto
.venv/bin/python run.py predict mi_fichero.root --model ArN2/v1
.venv/bin/python run.py predict --model HeCF4/v1              # todo data/HeCF4/secondary/
.venv/bin/python run.py figures --model ArN2/v1
.venv/bin/python run.py all --model all                       # todos los modelos
.venv/bin/python run.py models
```

Cualquier Garfield con `hLevels`, `dataOfGas`/`gasData` y `dataPerPrimaryElectron` entra tal cual:
composición, presión (bar, o Torr) y electrones de avalancha se leen del fichero. Si está en
`data/<mezcla>/` la salida reproduce su ruta en `output/predictions/<modelo>/`; si no, va a `custom/`.
Para que entre en las figuras, ponlo en una serie `data/<mezcla>/secondary/<detector>_<algo>/`
(una concentración por fichero; las curvas suaves necesitan ≥ 2 concentraciones distintas).

## Salida

`output/predictions/<mezcla>/<versión>/secondary/<serie>/<fichero>.root` (+ `summary.csv` por carpeta),
en fotones por electrón de avalancha:

| Objeto | Contenido |
|---|---|
| `hSpectrum` (TH1D) | fotones por bin de 1 nm, 100–1200 nm (integral exacta de las formas) |
| `hChannels` (TH1D) | un bin con etiqueta por canal |
| `channels` (TTree) | `name`, `label`, `yield` |
| `windows` (TTree) | `VUV_100-200nm`, `UV_200-400nm`, `VIS_400-800nm`, `IR_lines`, … |
| `lines` (TTree) | forma de cada canal: centros, σ, pesos, recorte |
| `populations` (TTree) | poblaciones de las reglas: cuentas de `hLevels` y por electrón |
| `meta` (TTree) | modelo, fichero, gases, presión, T, gap, primarios, electrones |

`figures/<detector>/`: rendimiento por ventana frente a la concentración (puntos = ficheros; líneas =
poblaciones/n_e interpoladas con PCHIP en la fracción + modelo) y mosaicos de espectros.

ScintillationCascade lee estos ROOT con `python run.py compare kinetic` (`--kinetic-model ArCF4/v1`).

## Normalización

Como en la referencia (receta secundaria "pre_ne"): poblaciones / n_e por primario, interpoladas en
la fracción de aditivo, y `Y = raw · E_X / (N_norm,ref · n_pe)`. Los factores `E_X` (15 keV en Ar/CF₄,
12 keV en Ar/N₂) se cancelan con los del propio ajuste, así que

- los bloques ajustados dan `Y = (ecuación con P) / N_norm,ref`, con P = cuentas / electrones de
  avalancha y `N_norm,ref` = `nnorm_reference` del `model.toml` (la de ArCF4_primary, convención común
  de la referencia; en ArN2 puede cambiarse por la del propio ajuste);
- el segundo continuo es absoluto (no lleva normalización ajustada).

## Estructura

```
run.py                     interfaz de línea de comandos
kinetic/
  model.py                 Model (model.toml), reglas de población, predict, interpolate, espectro
  components.py            bloques físicos: arcf4_visible_uv, ar_ir_lines, n2_second_positive,
                           ar_second_continuum
  garfield.py              lector de hLevels (catálogos de data/levels/)
  rootio.py, figures.py    formato ROOT común y figuras
models/<mezcla>/v1/        model.toml, parameters/*.csv, README.md   (ver models/README.md)
data/levels/               catálogos de niveles de Garfield
data/<mezcla>/secondary/   Garfield por serie (detector y presión, o campo)
tests/
```

Datos: Ar/CF₄ (GEM/THGEM, 3 presiones), Ar/N₂ (campo uniforme 60–90 kV/cm, 1 bar; el fichero
`ar_0.0_n2_100.0_60.0kVcm…` original está vacío y no se incluye), He/CF₄ (GEM 1 bar, THGEM 1 bar y
0,3 bar) y Ar/CO₂ (Micromegas de Florian, 2.ª producción, 6 campos, 1 bar).

```bash
.venv/bin/python -m unittest discover -s tests
```
