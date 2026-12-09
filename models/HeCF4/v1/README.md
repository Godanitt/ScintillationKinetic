# HeCF4/v1 — modelo cinético He/CF₄

La referencia predice He/CF₄ con el mismo adaptador que Ar/CF₄ (ecuaciones UV+VIS de `ar_cf4.py`,
parámetros ArCF4_primary, receta `ocw_optimum`) aplicado a las poblaciones de He/CF₄. Sin Ar, solo
emiten el CF₃\* producido por disociación del CF₄ por impacto electrónico (`VIS_direct`, `CF3_UV`) y
el CF₄⁺\* (`CF4_plus`, más la rama D→X a 155 nm); `VIS_ar` y `Ar_3rd` son siempre cero.

No hay transferencia desde estados excitados del He ni líneas o continuos del He: el modelo no tiene
parámetros para ellos. En CF₄ puro coincide exactamente con ArCF4/v1 (test).
