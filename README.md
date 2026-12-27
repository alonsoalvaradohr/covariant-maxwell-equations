# Covariant Maxwell Equations

**Electrodinámica clásica y relativista · formulación tensorial**

**Estado:** Dossier publicado; segunda ronda de auditoría y aprobación humana pendientes. · `TATTO-06`

[Atlas de ingeniería visual](https://github.com/alonsoalvaradohr/engineering-visual-atlas) · [Objetivo](GOAL.md) · [Plan](PLAN.md)

![Verificación de las ecuaciones covariantes de Maxwell](figures/validation_covariant_maxwell.png)

[Dossier PDF](main.pdf) · [Lámina vectorial](figures/tikz/master_covariant_maxwell.pdf) · [Fuente del dossier](main.tex)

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
python -W error simulations/python/verify_covariant_maxwell.py
matlab -batch "addpath('simulations/matlab'); verify_covariant_maxwell"
lualatex -output-directory=figures/tikz figures/tikz/master_covariant_maxwell.tex
lualatex main.tex; lualatex main.tex
pdfdetach -list main.pdf
```

---

**Licencia:** [licencia publicada del Atlas (CERN-OHL-S-2.0)](https://github.com/alonsoalvaradohr/engineering-visual-atlas/blob/main/LICENSE). Este repositorio independiente no incorpora actualmente un archivo `LICENSE` propio; el enlace no amplía por sí mismo los permisos de reutilización.
