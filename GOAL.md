# GOAL.md — Proyecto 06: Ecuaciones de Maxwell en Formulación Covariante (Dos Ecuaciones Tensoriales)

## 1. Meta Principal
Formalizar, demostrar la equivalencia exacta con las cuatro ecuaciones vectoriales clásicas de Maxwell, diseñar la representación gráfica vectorial agnóstica más fiel y completa posible, y validar con precisión de máquina en Python y MATLAB las **dos ecuaciones covariantes de Maxwell del electromagnetismo**:

1. **Ecuación Inhomogénea (Gauss eléctrica + Ampère-Maxwell):**
   $$\partial_\alpha F^{\alpha\beta} = \mu_0 J^\beta$$
   *(Se documenta con rigor tensorial por qué la imagen de referencia `KnowledgeBase/maxwell_target_equations_reference.png`, que muestra $J_\beta$ covariante, incurre en un desbalance de índices bajo $\eta_{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$.)*
2. **Ecuación Homogénea / Identidad de Bianchi (Faraday-Lenz + Gauss magnética):**
   $$\partial_\alpha \left(\frac{1}{2}\epsilon^{\alpha\beta\gamma\delta} F_{\gamma\delta}\right) = \partial_\alpha \tilde{F}^{\alpha\beta} = 0$$

## 2. Criterios de Éxito (Remediados — Listos para Re-Auditoría Ronda 2 / HITL)
- **Métrica 1 (Base de Conocimiento):** `KnowledgeBase/` completo con `CATALOG_PRIMARY_SOURCES.md` (8 fuentes primarias verificadas con ISBN/DOI y atribución $\mathcal{F}^{\alpha\beta}$ en Jackson vs. $G^{\mu\nu}$ en Griffiths), `01_covariant_maxwell_theory.md` y `02_graphic_representation_research.md`.
- **Métrica 2 (Lámina Maestra Agnóstica):** `figures/tikz/master_covariant_maxwell.tex` compilado en modo `standalone` bajo LuaLaTeX (0 warnings/errores), monocromático editorial, 4 capas PGF, 100% simbólico e inspeccionado visualmente (tríada dextrógira $\mathbf{E}\times\mathbf{B}\parallel\mathbf{k}$, flecha tangente sobre curva Bézier, $x^2$ alineado con $\Sigma_t$ y red dual ortogonal $\star F$).
- **Métrica 3 (Agnosticismo Paramétrico):** Formulación 100% simbólica en SI con puente explícito a unidades naturales ($c=\mu_0=\varepsilon_0=1$), signatura $(-,+,+,+)$ y densidad tensorial covariante $\varepsilon_{\alpha\beta\gamma\delta} = -(-g)^{1/2}[\alpha\beta\gamma\delta]_{\mathrm{up}}$.
- **Métrica 4 (Validación Cruzada):** Scripts `simulations/python/verify_covariant_maxwell.py` (Jet2 + complex-step + Yee 1D FDTD + medición FFT modo 4) y `simulations/matlab/verify_covariant_maxwell.m` (MATLAB R2026b núcleo) verificando residuos $\le 1.89\times 10^{-15}$, dispersión medida FFT modo 4 ($1.234\times 10^{-4}$ en $S=0.5$, $6.290\times 10^{-10}$ en $S=1.0$) y discrepancia cruzada Python vs. MATLAB de $1.11\times 10^{-16}$ (tensor/Lorentz) y $8.60\times 10^{-15}$ (FDTD).
- **Métrica 5 (Dossier LuaLaTeX):** `main.tex` -> `main.pdf` compilado limpiamente (2 pasadas, 0 errores, 0 `Overfull`, 0 `??`, 0 destinos duplicados) con 4 artefactos embebidos ISO 32000-1 vía `embedfile` y 0 temporales residuales.
