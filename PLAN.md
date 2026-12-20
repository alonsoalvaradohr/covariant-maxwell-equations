# PLAN.md — Proyecto 06: Ecuaciones Covariantes de Maxwell (Reducción en Dos Ecuaciones)

**Document ID:** PLAN-TATTO-06-REV2  
**Dominio:** Física Matemática / Electrodinámica Relativista  
**Estado:** REMEDIATED / READY_FOR_REAUDIT_R2_AND_HITL

---

## 1. Compuertas de Fase (Phase Gates)

| Compuerta | Fase | Entregables Clave | Estado |
| :--- | :--- | :--- | :--- |
| **Gate 0** | Especificación e I+D | `GOAL.md`, `PLAN.md`, `KnowledgeBase/` (catálogo, teoría, estudio gráfico) | [DONE] |
| **Gate 1** | Preámbulos y Teoría | `preamble/*.tex`, `chapters/01..03` (`wrapper` + `body`) con pruebas completas | [DONE] |
| **Gate 2** | Síntesis Vectorial | `figures/tikz/master_covariant_maxwell.tex` -> `.pdf` (inspección PNG con zoom) | [DONE] |
| **Gate 3** | Validación Computacional | `simulations/python/` y `simulations/matlab/` + JSON reales + FFT + figura 300 dpi | [DONE] |
| **Gate 4** | Integración y Empaquetado | `main.tex` -> `main.pdf`, `appendices/A_digital_twins.tex` (ISO 32000-1), higiene | [DONE] |
| **Gate 5** | Remediación Auditoría R1 | Cierre de `C1–C2`, `M1–M5` y `m1–m2`, purga total de temporales | [DONE] |

## 2. Resumen de Verificación Externa
- **Re-auditoría independiente Ronda 2 / HITL:** pendiente de ejecución tras cierre completo de los 2 hallazgos críticos (`C1–C2`), 5 medios (`M1–M5`) y 2 menores (`m1–m2`) sobre teoremas, lámina maestra, scripts Python/MATLAB, JSON, figura de validación y `main.pdf`.
