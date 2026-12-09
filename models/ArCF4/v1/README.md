# ArCF4/v1 — modelo cinético Ar/CF₄

Ecuaciones de `ar_cf4.py`, `ar_cf4_ir.py` y `ar_second_continuum.py` de
ScintillationModel_RareGasMixtures, sin isobutano (supervivencia del CF₃\* = 1).

- **CF₃\* visible (630 nm)**: `Y = Nnorm [P_CF3_vis_dir N_CF3 + P_Ar** · P(Ar**→CF4) · N_Ar**]`, con
  `P(Ar**→CF4) = n f K_Q(CF4) / (n f K_Q(CF4) + n (1-f) K_Q(Ar) + 1/30)`. Receta `ocw_optimum` del
  visible (P_CF3_vis_dir ×0,8, P_Ar\*\* ×1,5, P_CF4_dir ×0,5, P_CF3_uv_dir +0,25).
- **UV**: CF₃\* 260 nm, CF₄⁺\* (formación, supervivencia, transferencia desde Ar³ʳᵈ) y tercer continuo
  del Ar (τ = 5,02 ns, 0,4866), con la receta OCW del UV (P_CF4_dir ×0,11).
- **CF₄⁺(D→X) 155 nm**: 10 % adicional del CF₄⁺\* UV (`Br_CF4_D_to_X`).
- **Líneas IR** 696/727/750/763/772 nm: `P*_λ (1/τ)/(1/τ + n f K_CF4 + n (1-f) K_Ar)`, ×2 (OCW secundario).
- **Ar₂\* segundo continuo + línea directa Ar(11,624 eV)**: cascada Ar\*\* → Ar(4s) (50/50 a 11,548 y
  11,624 eV), formación ternaria del excímero, escape resonante con r = 150, singlete (τ 4,5 ns) y
  triplete (τ 3140 ns) con quenching por CF₄ (`Ar2nd_continuum.csv`). Absoluto.

Poblaciones (`config/population_groups.csv`, ArCF4): CF4 (`ION CF3 +` ≥ 15 eV), CF3 (`NEUTRAL DISS`
≥ 12,9 eV), Ar\*\* (`EXC` ≥ 12 eV), Ar³ʳᵈ (`CHARGE STATE =` ≥ 40 eV), Ar(1s4) 11,5–11,586, Ar(1s5)
11,586–11,7, Ar(1s2,1s3) 11,7–12 eV y los proxies de las líneas IR.

Parámetros: `ArCF4_primary.csv`, `ArCF4_IR_primary.csv` (data/cache/fits/parameters de la referencia)
y `Ar2nd_continuum.csv` (data/reference/parameters). Los rendimientos UV/VIS/IR coinciden con la
versión anterior de este repositorio y con la caché de referencia (tests).

Limitación conocida (spec de la referencia): el Ar\*\* alimenta tanto la transferencia a CF₃\* como el
segundo continuo; las dos ramas se calculan por separado, sin una ramificación conjunta.
