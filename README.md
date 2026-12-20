# Proyecto 06: Ecuaciones Covariantes de Maxwell (Dos Ecuaciones Tensoriales)

**Dominio:** Física Matemática / Electrodinámica Clásica y Relativista  
**Estado:** REMEDIADO TRAS AUDITORÍA R1 / LISTO PARA RE-AUDITORÍA RONDA 2 Y HITL  
**Gobernanza Raíz:** [../README.md](../README.md) | [../GOAL.md](../GOAL.md) | [../AGENTS.md](../AGENTS.md) | [../PLAN.md](../PLAN.md)

---

## 1. Alcance y Ecuaciones Objetivo

Formalización rigurosa, demostración paso a paso, representación gráfica vectorial universal y validación computacional cruzada (Python + MATLAB R2026b) de las dos ecuaciones covariantes de Maxwell en espacio-tiempo de Minkowski ($\eta_{\mu\nu}=\operatorname{diag}(+1,-1,-1,-1)$, $\epsilon^{0123}=+1$, $\epsilon_{0123}=-1$, SI):

$$\partial_\alpha F^{\alpha\beta} = \mu_0 J^\beta \qquad\text{y}\qquad \partial_\alpha \left(\frac{1}{2}\epsilon^{\alpha\beta\gamma\delta} F_{\gamma\delta}\right) = \partial_\alpha \tilde{F}^{\alpha\beta} = 0.$$

Se documenta explícitamente la corrección del índice libre contravariante $J^\beta$ respecto a la notación $J_\beta$ de `KnowledgeBase/maxwell_target_equations_reference.png`.

## 2. Estructura del Proyecto

```text
06_ecuaciones_maxwell_diferencial/
├── README.md                          # Esta ficha del proyecto
├── GOAL.md                            # Meta y criterios de éxito
├── PLAN.md                            # Plan de compuertas ejecutadas
├── main.tex                           # Documento maestro LuaLaTeX
├── main.pdf                           # Dossier final con adjuntos ISO 32000-1
├── KnowledgeBase/
│   ├── maxwell_target_equations_reference.png
│   ├── CATALOG_PRIMARY_SOURCES.md     # 8 fuentes primarias verificadas (ISBN/DOI)
│   ├── 01_covariant_maxwell_theory.md # Síntesis analítica y convenciones
│   └── 02_graphic_representation_research.md
├── preamble/                          # packages.tex, tikz_styles.tex, macros.tex
├── chapters/                          # 4 capítulos (wrapper + body)
├── appendices/A_digital_twins.tex     # Embebido ISO 32000-1 (embedfile)
├── figures/
│   ├── tikz/master_covariant_maxwell.{tex,pdf}
│   └── validation_covariant_maxwell.png
└── simulations/
    ├── python/{verify_covariant_maxwell.py,results_metrics.json}
    └── matlab/{verify_covariant_maxwell.m,results_metrics_matlab.json}
```

## 3. Reproducción Rápida

```powershell
C:\Python314\python.exe -W error simulations\python\verify_covariant_maxwell.py
matlab -batch "addpath('simulations/matlab'); verify_covariant_maxwell"
lualatex -output-directory=figures/tikz figures/tikz/master_covariant_maxwell.tex
lualatex main.tex; lualatex main.tex
pdfdetach -list main.pdf
```
