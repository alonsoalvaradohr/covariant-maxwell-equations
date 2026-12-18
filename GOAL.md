# GOAL.md — Proyecto 06: Ecuaciones de Maxwell en Formulación Covariante (Dos Ecuaciones Tensoriales)

## 1. Meta Principal
Formalizar, demostrar la equivalencia exacta con las cuatro ecuaciones vectoriales clásicas de Maxwell, diseñar la representación gráfica vectorial agnóstica más fiel y completa posible, y validar simbólica y numéricamente las **dos ecuaciones covariantes de Maxwell del electromagnetismo**:

1. **Ecuación Inhomogénea (Gauss eléctrica + Ampère-Maxwell):**
   $$\partial_\alpha F^{\alpha\beta} = \mu_0 J^\beta$$
   *(Nota de rigor tensorial: la imagen de referencia `KnowledgeBase/maxwell_target_equations_reference.png` muestra el índice bajado $J_\beta$; el dossier debe documentar explícitamente la consistencia de índices contravariantes $\partial_\alpha F^{\alpha\beta} = \mu_0 J^\beta$ bajo la métrica de Minkowski $\eta_{\mu\nu}$).*
2. **Ecuación Homogénea / Identidad de Bianchi (Faraday + Gauss magnética):**
   $$\partial_\alpha \left(\frac{1}{2}\epsilon^{\alpha\beta\gamma\delta} F_{\gamma\delta}\right) = \partial_\alpha \tilde{F}^{\alpha\beta} = 0$$

## 2. Criterios de Éxito
- **Métrica 1 (Base de Conocimiento):** `KnowledgeBase/` poblado con fuentes primarias (Jackson, Griffiths, Landau-Lifshitz Vol. 2, Misner-Thorne-Wheeler) e investigación documentada sobre la mejor representación gráfica/pictórica unificada para ambas ecuaciones tensoriales.
- **Métrica 2 (Diagrama Maestro Agnóstico):** Figura maestra `standalone` en `figures/tikz/` que ilustre en una sola composición geométrica/vectorial agnóstica el tensor $F^{\alpha\beta}$, su dual de Hodge $\tilde{F}^{\alpha\beta}$, el cuadrivector $J^\beta$, las 4 leyes clásicas emergentes y la estructura espacio-temporal (cono de luz / acoplamiento $\mathbf{E},\mathbf{B}$).
- **Métrica 3 (Agnosticismo Paramétrico):** Formulación 100% simbólica en SI (con puente explícito a unidades naturales $c=\mu_0=\varepsilon_0=1$ y signaturas $(+,-,-,-)$ vs $(-,+,+,+)$).
- **Métrica 4 (Validación Simbólica y Numérica):** Scripts ejecutables en `simulations/python/` (SymPy tensorial + NumPy) y `simulations/matlab/` demostrando la expansión exacta de las 2 ecuaciones en las 4 leyes de Maxwell, conservación de carga $\partial_\beta J^\beta = 0$ e invariancia de Lorentz.
- **Métrica 5 (Dossier LuaLaTeX):** `main.tex` -> `main.pdf` compilado limpiamente con artefactos embebidos ISO 32000-1.