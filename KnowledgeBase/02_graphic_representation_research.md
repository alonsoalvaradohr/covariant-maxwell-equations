# Investigación de Diseño Gráfico: Representación Visual Universal de las Dos Ecuaciones Covariantes de Maxwell

**Referencia interna:** `KB-TATTO-06-002`  
**Objetivo:** Determinar y justificar científicamente la mejor representación pictórica/vectorial **unificada, agnóstica y 100% monocromática** para encapsular en **una sola lámina `standalone`** el significado geométrico, algebraico, topológico y físico de:
$$\partial_\alpha F^{\alpha\beta} = \mu_0 J^\beta \qquad \text{y} \qquad \partial_\alpha \left(\frac{1}{2}\epsilon^{\alpha\beta\gamma\delta}F_{\gamma\delta}\right) = \partial_\alpha\tilde{F}^{\alpha\beta} = 0.$$

---

## 1. Análisis Comparativo de Paradigmas Visuales en Literatura Primaria

Se evaluaron cinco paradigmas establecidos en la literatura de electrodinámica relativista y geometría diferencial:

| Paradigma | Fuente Primaria | Qué captura brillantemente | Limitación si se usa aislado |
| :--- | :--- | :--- | :--- |
| **A. Panal / Huevera de tubos de flujo (*Honeycomb / Egg-crate*)** | Misner, Thorne & Wheeler (1973), Cap. 4; Burke | Visualiza $\mathbf{F}$ como una 2-forma (tubos orientados en 4D cuya densidad mide flujo) y $\mathrm{d}\mathbf{F}=0$ como tubos sin extremos libres; $\star\mathbf{F}$ como red dual ortogonal. | Oculta el mapeo explícito hacia las 4 ecuaciones vectoriales clásicas ($\nabla\cdot\mathbf{E}$, $\nabla\times\mathbf{B}$, $\nabla\times\mathbf{E}$, $\nabla\cdot\mathbf{B}$), la estructura matricial de $F^{\alpha\beta}$ y el cono de luz causal. |
| **B. Diagrama de Tonti / Deschamps (Co-cadena de formas)** | Deschamps (1981); Warnick et al. (1997); Hehl & Obukhov (2003) | Separa limpiamente estructura topológica ($\mathrm{d}$, libre de métrica) de la métrica ($\star$, ley constitutiva); ilustra $0,1,2,3$-formas (*untwisted* vs. *twisted*). | Es principalmente combinatorio/algebraico; por sí solo no muestra la geometría causal de Minkowski ni la propagación de la tríada $\mathbf{E}\perp\mathbf{B}\perp\mathbf{k}$. |
| **C. Diagrama de Minkowski con Cono de Luz y Foliación $\Sigma_t$** | Jackson (1999); Penrose (2004) | Hace explícita la estructura causal ($c^2 t^2 - \|\mathbf{x}\|^2 = 0$), la línea de mundo temporal de la cuadrifuente $J^\beta=(c\rho,\mathbf{J})$ y el corte espacial $3+1$ ($\Sigma_t$) que separa $\mathbf{E}$ y $\mathbf{B}$ según un observador. | No muestra la dualidad $\tilde{F}^{\alpha\beta}=\frac{1}{2}\epsilon^{\alpha\beta\gamma\delta}F_{\gamma\delta}$ ni la emergencia algebraica exacta por componente ($\beta=0$, $\beta=i$). |
| **D. Mapa de Bloques / Ramificación Tensor $\to$ 4 Leyes** | Textos didácticos de relatividad y Griffiths (2013) | Mapea biunívocamente $\beta=0$ y $\beta=i$ hacia Gauss, Ampère-Maxwell, Gauss magnética y Faraday, más $\partial_\beta J^\beta=0$ y $F_{\mu\nu}=\partial_\mu A_\nu - \partial_\nu A_\mu$. | Carece de intuición geométrica 4D y de la representación pictórica de 2-formas de Faraday/Hodge. |
| **E. Síntesis Arquitectónica Unificada (A + B + C + D)** | **Propuesta TATTO-06** | Integra en una sola lámina de grado publicación: núcleo geométrico de Minkowski + foliación $\Sigma_t$ + tubos de flujo de la 2-forma $F$ y su dual $\star F$ + tríada de onda $\mathbf{E}\perp\mathbf{B}\perp\mathbf{k}$ + doble rama superior (inhomogénea vs. homogénea/Bianchi) + paneles inferiores con matrices $4\times 4$, invariantes $(I_1,I_2)$ y diagrama de formas exteriores. | Exige control estricto de capas PGF, retícula paramétrica determinista, jerarquía tipográfica monocromática y auditoría visual con zoom para garantizar cero colisiones. |

---

## 2. Arquitectura Seleccionada para `master_covariant_maxwell.tex`

Inspirada en el estándar monocromático editorial del Proyecto 01 (`01_circuito_transformador_regulador_lineal`), se diseña una lámina panorámica **A4/A3 apaisada de 3 franjas horizontales y 3 columnas verticales** con cuatro capas PGF estrictas (`chassis`, `background`, `main`, `foreground`):

1. **Encabezado (Franja Superior):** Título canónico, convención explícita ($\eta_{\mu\nu}=\operatorname{diag}(+,-,-,-)$, $\epsilon^{0123}=+1$, $\epsilon_{0123}=-1$, unidades SI, $c^2=(\varepsilon_0\mu_0)^{-1}$) y nota de corrección de índice ($J^\beta$ contravariante vs. $J_\beta$).
2. **Núcleo Central (Columna Media, Franja Central):**
   - Diagrama de espacio-tiempo de Minkowski en proyección axonométrica limpia: eje temporal $x^0=ct$, ejes espaciales $(x^1,x^2)$, **cono de luz futuro y pasado** ($c^2 t^2 - \|\mathbf{x}\|^2 = 0$), **hipersuperficie espacial de foliación** $\Sigma_t$ ($x^0=\mathrm{cte}$).
   - **Línea de mundo** de la cuadrifuente $J^\beta=(c\rho,\mathbf{J})$ dentro del cono de luz (vector tangente temporal) atravesando $\Sigma_t$.
   - **Miniatura geométrica de la 2-forma de Faraday $F$** (panal/tubos de flujo tipo MTW con circulación orientada) junto al **dual ortogonal $\tilde{F}=\star F$** (celda dual punteada), mostrando cómo la métrica $\eta_{\mu\nu}$ enlaza ambos.
   - **Tríada electromagnética en $\Sigma_t$:** vectores ortogonales $\mathbf{E}\perp\mathbf{B}\perp\mathbf{k}$ indicando el modo nulo ($\omega=ck$, tangente al cono de luz).
3. **Ramas Laterales de Bifurcación Exacta (Columnas Izquierda y Derecha):**
   - **Rama Izquierda — Sector Inhomogéneo (Fuentes):** Caja maestra $\partial_\alpha F^{\alpha\beta} = \mu_0 J^\beta$ $\longrightarrow$ bifurcación ortogonal Manhattan hacia $\beta=0$ (Ley de Gauss eléctrica: $\nabla\cdot\mathbf{E}=\rho/\varepsilon_0$) y $\beta=i$ (Ley de Ampère-Maxwell: $\nabla\times\mathbf{B}-\mu_0\varepsilon_0\partial_t\mathbf{E}=\mu_0\mathbf{J}$) + bloque corolario de conservación de carga ($\partial_\beta J^\beta = 0$) y ecuación de onda en calibre de Lorenz ($\Box A^\beta = \mu_0 J^\beta$).
   - **Rama Derecha — Sector Homogéneo (Bianchi / Topología):** Caja maestra $\partial_\alpha\left(\frac{1}{2}\epsilon^{\alpha\beta\gamma\delta}F_{\gamma\delta}\right)=\partial_\alpha\tilde{F}^{\alpha\beta}=0$ $\longrightarrow$ bifurcación ortogonal Manhattan hacia $\beta=0$ (Ley de Gauss magnética: $\nabla\cdot\mathbf{B}=0$) y $\beta=i$ (Ley de Faraday-Lenz: $\nabla\times\mathbf{E}+\partial_t\mathbf{B}=\mathbf{0}$) + bloque corolario de existencia local del cuadripotencial ($F_{\mu\nu}=\partial_\mu A_\nu - \partial_\nu A_\mu$, Lema de Poincaré) e invariancia de calibre ($A_\mu\mapsto A_\mu+\partial_\mu\chi$).
4. **Franja Inferior Analítica (3 Paneles Limpios):**
   - **Panel I:** Matriz $4\times 4$ explícita de $F^{\alpha\beta}$ (con indicación de bloques polar/axial).
   - **Panel II:** Matriz $4\times 4$ explícita de $\tilde{F}^{\alpha\beta}$ (indicando la dualidad $\mathbf{E}/c\to\mathbf{B}$, $\mathbf{B}\to-\mathbf{E}/c$).
   - **Panel III:** Invariantes de Lorentz ($I_1 = -\frac{1}{2}F_{\alpha\beta}F^{\alpha\beta} = E^2/c^2 - B^2$, $I_2 = -\frac{1}{4}F_{\alpha\beta}\tilde{F}^{\alpha\beta} = \mathbf{E}\cdot\mathbf{B}/c$) + diagrama conmutativo compacto del cálculo exterior ($A \xrightarrow{\mathrm{d}} F \xrightarrow{\mathrm{d}} 0$, $F \xrightarrow{\star} \star F \xrightarrow{\mathrm{d}} \mu_0\mathcal{J} = -\mu_0\star J^\flat$).

---

## 3. Criterios de Calidad Estética y Verificación Visual
- **100% monocromática editorial:** únicamente negro, blanco y escala de grises neutra (`black`, `black!75`, `black!50`, `black!20`, `black!8`, `black!3`, `white`). Diferenciación semántica exclusivamente mediante grosor de línea, patrón de trazo (sólido vs. discontinuo vs. punteado), relleno tonal y forma de nodo.
- **100% simbólica/agnóstica:** cero valores numéricos particulares en la lámina (salvo coeficientes estructurales exactos como $0$, $\pm 1$, $\frac{1}{2}$, $\frac{1}{4}$, $4\times 4$, $\beta=0,1,2,3$).
- **Ruteo determinista ortogonal (Manhattan):** flechas estrictamente alineadas a rejilla, sin cruces de texto sobre líneas ni sobre bordes.
- **Inspección obligatoria:** render `lualatex` $\to$ PDF $\to$ `pdftoppm -png -r 200` + recortes con zoom de las 4 zonas más densas $\to$ inspección visual con `read_file`.
