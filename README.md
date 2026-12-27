<div align="center">

# Covariant Maxwell Equations
### Formulación tensorial y geometría unificada del electromagnetismo

[![LaTeX](https://img.shields.io/badge/LaTeX-TikZ-479A5F?style=for-the-badge&logo=latex)](figures/tikz/master_covariant_maxwell.tex)
[![Dossier](https://img.shields.io/badge/Dossier-22_paginas-005596?style=for-the-badge)](main.pdf)
[![Estado](https://img.shields.io/badge/Estado-Auditoria_pendiente-64748B?style=for-the-badge)](PLAN.md)

[Atlas de ingeniería](https://github.com/alonsoalvaradohr/engineering-visual-atlas) · [Objetivo](GOAL.md) · [Plan](PLAN.md) · [Dossier completo](main.pdf)

</div>

---

## Vista previa del esquema maestro

<div align="center">

[![Covariant Maxwell Equations: figura original](docs/visual/main-p17-figure-3-1.png)](main.pdf#page=17)

*Figura 3.1, página 17 de 22 del dossier original.*

[PDF vectorial](figures/tikz/master_covariant_maxwell.pdf) · [Fuente](figures/tikz/master_covariant_maxwell.tex)

</div>

Las ecuaciones covariantes, su bifurcación en leyes clásicas, la geometría de Minkowski, el tensor de Faraday, su dual de Hodge y los invariantes se reúnen en una figura técnica original.

---

## Arquitectura conceptual

Navegación conceptual de los bloques; la representación técnica exacta está en la figura original.

~~~mermaid
flowchart LR
    A["Tensor de Faraday y dual de Hodge"] --> B
    B["Sectores homogéneo e inhomogéneo"] --> C
    C["Reducción a leyes clásicas"] --> D
    D["Verificación computacional"]
    classDef a fill:#1e293b,stroke:#3b82f6,color:#f8fafc
    classDef b fill:#0f172a,stroke:#10b981,color:#f8fafc
    class A,B a
    class C,D b
~~~

---

## Validación computacional documentada

<div align="center">

[![Figura de validación original](figures/validation_covariant_maxwell.png)](main.pdf#page=20)

*Figura 4.1, página 20 de 22; evidencia publicada del dossier.*

</div>

| Motor | Fuente | Resultados publicados |
| :--- | :--- | :--- |
| Python | [Modelo](simulations/python/verify_covariant_maxwell.py) | [Métricas](simulations/python/results_metrics.json) |
| MATLAB | [Modelo](simulations/matlab/verify_covariant_maxwell.m) | [Métricas](simulations/matlab/results_metrics_matlab.json) |

No se ejecutaron nuevas simulaciones para esta actualización de portada.

## 1. Alcance y Ecuaciones Objetivo

Formalización rigurosa, demostración paso a paso, representación gráfica vectorial universal y validación computacional cruzada (Python + MATLAB R2026b) de las dos ecuaciones covariantes de Maxwell en espacio-tiempo de Minkowski ($\eta_{\mu\nu}=\operatorname{diag}(+1,-1,-1,-1)$, $\epsilon^{0123}=+1$, $\epsilon_{0123}=-1$, SI):

$$\partial_\alpha F^{\alpha\beta} = \mu_0 J^\beta \qquad\text{y}\qquad \partial_\alpha \left(\frac{1}{2}\epsilon^{\alpha\beta\gamma\delta} F_{\gamma\delta}\right) = \partial_\alpha \tilde{F}^{\alpha\beta} = 0.$$

Se documenta explícitamente la corrección del índice libre contravariante $J^\beta$ respecto a la notación $J_\beta$ de `KnowledgeBase/maxwell_target_equations_reference.png`.

## 2. Estructura del Proyecto

```text
covariant-maxwell-equations/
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


## Estado y continuidad

- [x] Dossier existente publicado y portada con figura original.
- [ ] Dossier publicado; segunda ronda de auditoría y aprobación humana pendientes. No se presenta como aceptado.

<details>
<summary>Procedencia verificable de la vista previa</summary>

Rasterización fiel de la página física 17 de main.pdf a 180 dpi. SHA-256 del PDF original: ab7408dea62159e9a070ab0cde977582460879b60214bbec6968a1a178ef11a2. Se conserva el PNG original de validación. No se modificaron fuentes, ecuaciones, simulaciones ni PDF.

</details>

---

## Contribuciones y comunidad

[Guía de contribución](CONTRIBUTING.md) · [Código de conducta](CODE_OF_CONDUCT.md) · [Citación del repositorio](CITATION.cff)

Las sugerencias y revisiones documentadas son bienvenidas mediante issues y pull requests. No se considera aceptado un cambio hasta satisfacer los criterios del proyecto.


**Referencias técnicas:** [catálogo de fuentes primarias](KnowledgeBase/CATALOG_PRIMARY_SOURCES.md) y [plan de validación](PLAN.md). Los estándares descritos son los documentados en el proyecto, no una certificación independiente.


## Licencia y citación

[Licencia CERN-OHL-S-2.0 del proyecto de referencia original](https://github.com/alonsoalvaradohr/linear-regulated-power-supply/blob/v1.0.0/LICENSE). Este repositorio independiente no incorpora actualmente un archivo LICENSE propio; el enlace no amplía por sí mismo los permisos de reutilización.

<div align="center">
<sub>Alonso Alvarado Hernández · Ingeniería, documentación y reproducibilidad.</sub>
</div>
