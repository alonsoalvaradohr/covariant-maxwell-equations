# Notas Técnicas de Síntesis: Formulación Covariante de las Ecuaciones de Maxwell

**Referencia interna:** `KB-TATTO-06-001`  
**Convención canónica:** SI, espacio-tiempo plano de Minkowski $\mathcal{M}=(\mathbb{R}^{1,3},\eta)$, signatura $\eta_{\mu\nu}=\operatorname{diag}(+1,-1,-1,-1)$, Levi-Civita $\epsilon^{0123}=+1 \Rightarrow \epsilon_{0123}=-1$.

---

## 1. Las Dos Ecuaciones Objetivo y Corrección Rigurosa del Índice en $J^\beta$

La imagen de referencia del usuario (`KnowledgeBase/maxwell_target_equations_reference.png`) muestra:
1. $\partial_\alpha F^{\alpha\beta} = \mu_0 J_\beta$ (errata notacional en el índice de la fuente).
2. $\partial_\alpha \frac{1}{2}\epsilon^{\alpha\beta\gamma\delta}F_{\gamma\delta} = 0$.

### Diagnóstico Tensorial Estricto de la Errata $J_\beta \to J^\beta$
En el convenio de suma de Einstein sobre $\mathcal{M}=(\mathbb{R}^{1,3},\eta)$:
- El operador derivada parcial $\partial_\alpha \equiv \frac{\partial}{\partial x^\alpha}$ es un **covector** (índice covariante inferior $\alpha$).
- El tensor de campo $F^{\alpha\beta}$ es un **tensor contravariante de rango $(2,0)$** (índices superiores $\alpha,\beta$).
- La contracción $\partial_\alpha F^{\alpha\beta}$ satura el índice $\alpha$ y deja **un único índice libre $\beta$ en posición contravariante (superior)**; por tanto, $\partial_\alpha F^{\alpha\beta}$ es un **cuadrivector contravariante**.
- Igualarlo a $\mu_0 J_\beta$ (cuadrivector covariante, donde $J_\beta = \eta_{\beta\nu}J^\nu = (c\rho, -\mathbf{J})$) viola la ley de covarianza de índices y produciría un **error de signo en las tres componentes espaciales**:
  - Para $\beta=0$: $J_0 = +J^0 = c\rho$ (coincide accidentalmente porque $\eta_{00}=+1$).
  - Para $\beta=i\in\{1,2,3\}$: $J_i = -J^i = -(\mathbf{J})_i$ (invierte la dirección física de la corriente en la ley de Ampère-Maxwell porque $\eta_{ii}=-1$).
- En consecuencia, la forma covariante exacta y única compatible con $\eta_{\mu\nu}=\operatorname{diag}(+,-,-,-)$ es:
  $$\partial_\alpha F^{\alpha\beta} = \mu_0 J^\beta, \qquad \text{o equivalentemente (bajando }\beta\text{):} \qquad \partial_\alpha F^{\alpha}{}_{\beta} = \mu_0 J_\beta.$$

---

## 2. Definiciones Canónicas y Estructura Matricial

- **Coordenadas y operadores:** $x^\mu = (ct, x, y, z)$, $\partial_\mu = (\frac{1}{c}\partial_t, \nabla)$, $\partial^\mu = (\frac{1}{c}\partial_t, -\nabla)$, $\Box = \partial_\mu\partial^\mu = \frac{1}{c^2}\partial_t^2 - \nabla^2$.
- **Cuadripotencial y cuadrifuente (SI):** $A^\mu = (\phi/c, \mathbf{A})$, $A_\mu = (\phi/c, -\mathbf{A})$, $J^\beta = (c\rho, \mathbf{J})$, $J_\beta = (c\rho, -\mathbf{J})$.
- **Relaciones de vacío:** $\varepsilon_0 \mu_0 = c^{-2}$, $Z_0 = \sqrt{\mu_0/\varepsilon_0} = \mu_0 c$.
- **Tensor de Faraday:** $F_{\mu\nu} = \partial_\mu A_\nu - \partial_\nu A_\mu$, que produce:
  $$F_{0i} = \frac{E_i}{c}, \quad F_{ij} = -\varepsilon_{ijk}B_k, \qquad F^{0i} = -\frac{E_i}{c}, \quad F^{ij} = -\varepsilon_{ijk}B_k.$$
- **Tensor dual de Hodge** ($\epsilon^{0123}=+1$, $\epsilon_{0123}=-1$, $\sqrt{-\det\eta}=1$ en Minkowski cartesiano):
  $$\tilde{F}^{\alpha\beta} = \frac{1}{2}\epsilon^{\alpha\beta\gamma\delta}F_{\gamma\delta} \implies \tilde{F}^{0i} = -B_i, \quad \tilde{F}^{ij} = +\frac{1}{c}\varepsilon_{ijk}E_k.$$
  Verificación directa de la transformación de dualidad electromagnética: $(\mathbf{E}/c, \mathbf{B}) \mapsto (\mathbf{B}, -\mathbf{E}/c)$ transforma $F^{\alpha\beta} \mapsto \tilde{F}^{\alpha\beta}$, y su iteración da $\tilde{\tilde{F}}^{\alpha\beta} = -F^{\alpha\beta}$.
- **Sutileza de densidad tensorial en espacio-tiempo curvo:** en una variedad lorentziana general $(M,g)$ ($g=\det g_{\mu\nu}<0$), el símbolo de Levi-Civita contravariante $[\alpha\beta\gamma\delta]_{\mathrm{up}}$ ($[0123]_{\mathrm{up}}=+1$) es una densidad tensorial de peso $+1$; el pseudotensor contravariante genuino es $\varepsilon^{\alpha\beta\gamma\delta} = (-g)^{-1/2}[\alpha\beta\gamma\delta]_{\mathrm{up}}$, y al bajar los cuatro índices se obtiene $\varepsilon_{\alpha\beta\gamma\delta} = g\,\varepsilon^{\alpha\beta\gamma\delta} = -(-g)^{+1/2}[\alpha\beta\gamma\delta]_{\mathrm{up}} = (-g)^{+1/2}[\alpha\beta\gamma\delta]_{\mathrm{down}}$ (con $[0123]_{\mathrm{down}}=-1$ de peso $-1$). La ecuación inhomogénea adopta la forma $\nabla_\alpha F^{\alpha\beta} = \frac{1}{\sqrt{-g}}\partial_\alpha(\sqrt{-g}F^{\alpha\beta}) = \mu_0 J^\beta$. En Minkowski cartesiano $g=-1$, $(-g)^{1/2}=1$ y $\epsilon_{0123}=-1$.

---

## 3. Verificación Rápida de Identidades Clave

1. **Contracción de Levi-Civita (signatura $-2$):**
   $$\epsilon^{\alpha\beta\gamma\delta}\epsilon_{\alpha\beta\mu\nu} = -2\left(\delta^\gamma_\mu\delta^\delta_\nu - \delta^\gamma_\nu\delta^\delta_\mu\right).$$
2. **Doble dual:** $\tilde{\tilde{F}}^{\alpha\beta} = -F^{\alpha\beta}$.
3. **Conservación de carga:** $\partial_\beta J^\beta = \frac{1}{\mu_0}\partial_\beta\partial_\alpha F^{\alpha\beta} = 0$ (simetría de $\partial_\beta\partial_\alpha$ contraída con antisimetría de $F^{\alpha\beta}$).
4. **Calibre e invariancia:** $A_\mu \mapsto A'_\mu = A_\mu + \partial_\mu\chi \implies F'_{\mu\nu} = F_{\mu\nu}$. En calibre de Lorenz ($\partial_\alpha A^\alpha = 0$): $\Box A^\beta = \mu_0 J^\beta$.
5. **Invariantes de Lorentz:**
   $$I_1 = -\frac{1}{2}F_{\alpha\beta}F^{\alpha\beta} = \frac{E^2}{c^2} - B^2, \qquad I_2 = -\frac{1}{4}F_{\alpha\beta}\tilde{F}^{\alpha\beta} = \frac{\mathbf{E}\cdot\mathbf{B}}{c}.$$
6. **Puente a formas exteriores** (con $F=\frac{1}{2}F_{\mu\nu}\,dx^\mu\wedge dx^\nu$, $J^\flat = J_\mu\,dx^\mu$, $(\star\omega)_{\nu_1\dots\nu_{4-p}} = \frac{1}{p!}\omega^{\mu_1\dots\mu_p}\epsilon_{\mu_1\dots\mu_p\nu_1\dots\nu_{4-p}} \Leftrightarrow \alpha\wedge\star\beta = \langle\alpha,\beta\rangle\,\mathrm{vol}$ y $\epsilon_{0123}=-1$):
   $$\mathrm{d}F = 0, \qquad \mathrm{d}(\star F) = -\mu_0 \star J^\flat \equiv \mu_0 \mathcal{J},$$
   donde $\star F = \frac{1}{2}\tilde{F}_{\mu\nu}\,dx^\mu\wedge dx^\nu$ y $\mathcal{J} = -\star J^\flat = c\rho\,dx^1\wedge dx^2\wedge dx^3 - J_x\,dx^0\wedge dx^2\wedge dx^3 + J_y\,dx^0\wedge dx^1\wedge dx^3 - J_z\,dx^0\wedge dx^1\wedge dx^2$ (con $(\star J^\flat)_{abc}=\epsilon_{mabc}J^m$). Invertir únicamente la orientación ($\epsilon_{0123}=+1$) **no** altera el signo relativo de $\mathrm{d}(\star F) = -\mu_0\star J^\flat$, porque tanto $\star F$ como $\star J^\flat$ cambian de signo simultáneamente y el signo se cancela. La forma $\mathrm{d}(\star F) = +\mu_0\star J^\flat$ surge de: (a) adoptar la signatura $(-,+,+,+)$ (MTW/Wald/Carroll) con $F=\mathrm{d}A$ y $J^\mu=(c\rho,\mathbf{J})$ (donde $\star J^\flat$ cambia de signo respecto a $\star F$), o (b) emplear la convención alternativa de orden de índices $(\star\omega)_{\nu_1\dots\nu_{4-p}} = \frac{1}{p!}\epsilon_{\nu_1\dots\nu_{4-p}\mu_1\dots\mu_p}\omega^{\mu_1\dots\mu_p}$.
7. **Puente a unidades naturales** ($c = \mu_0 = \varepsilon_0 = 1$): $\partial_\alpha F^{\alpha\beta} = J^\beta$, $\partial_\alpha \tilde{F}^{\alpha\beta} = 0$, $I_1 = E^2 - B^2$, $I_2 = \mathbf{E}\cdot\mathbf{B}$.
8. **Puente a signatura $(-,+,+,+)$:** Al invertir $\eta \mapsto -\eta$, si se conserva $A^\mu=(\phi/c,\mathbf{A})$ y $F_{\mu\nu}=\partial_\mu A_\nu - \partial_\nu A_\mu$, entonces $A_\mu=(-\phi/c,\mathbf{A})$, $F_{0i}=-E_i/c$, $F_{ij}=+\varepsilon_{ijk}B_k$, $F^{0i}=+E_i/c$, $F^{ij}=+\varepsilon_{ijk}B_k$, y la ec. inhomogénea pasa a $\partial_\alpha F^{\alpha\beta} = -\mu_0 J^\beta$ (mientras que si se define $F_{\mu\nu} = \partial_\nu A_\mu - \partial_\mu A_\nu$, se conserva $+\mu_0 J^\beta$).
