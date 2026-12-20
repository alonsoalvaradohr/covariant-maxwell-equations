# Catálogo de Fuentes Primarias Verificadas — TATTO-06

**Proyecto:** `06_ecuaciones_maxwell_diferencial`  
**Dominio:** Electrodinámica Clásica y Relativista, Cálculo Tensorial en Espacio-Tiempo de Minkowski y Geometría Diferencial de Formas  
**Estado:** Fase de investigación completada y verificada bibliográficamente (ISBN/DOI comprobados).

---

## 1. Referencia Visual del Usuario

| ID | Archivo | Descripción | Hallazgo Crítico |
| :--- | :--- | :--- | :--- |
| `[REF-IMG]` | `KnowledgeBase/maxwell_target_equations_reference.png` | Imagen objetivo en pizarra oscura con las dos ecuaciones covariantes de Maxwell: (1) $\partial_\alpha F^{\alpha\beta} = \mu_0 J_\beta$ y (2) $\partial_\alpha \frac{1}{2}\epsilon^{\alpha\beta\gamma\delta}F_{\gamma\delta} = 0$. | La ec. (1) exhibe $J_\beta$ con índice covariante inferior pese a que $F^{\alpha\beta}$ deja el índice libre $\beta$ en posición contravariante superior. El dossier corrige y documenta rigurosamente $\partial_\alpha F^{\alpha\beta} = \mu_0 J^\beta$. |

---

## 2. Tratados Fundamentales de Electrodinámica y Relatividad

| Clave Bib | Autores | Título y Edición | Editorial / Año / Identificador | Secciones Relevantes y Convenciones |
| :--- | :--- | :--- | :--- | :--- |
| `jackson1999` | John David Jackson | *Classical Electrodynamics*, 3.ª ed. | John Wiley & Sons, 1999. ISBN-13: `978-0471309321` | Cap. 11 (esp. §11.9–§11.10): signatura $\eta_{\mu\nu}=\mathrm{diag}(+,-,-,-)$, $\epsilon^{0123}=+1$, $\epsilon_{0123}=-1$, tensor dual $\mathcal{F}^{\alpha\beta}=\frac{1}{2}\epsilon^{\alpha\beta\gamma\delta}F_{\gamma\delta}$, ec. covariantes $\partial_\alpha F^{\alpha\beta}=\frac{4\pi}{c}J^\beta$ (Gaussiano) y apéndice SI ($\mu_0 J^\beta$). |
| `landau1975` | Lev D. Landau & Evgeny M. Lifshitz | *The Classical Theory of Fields*, Vol. 2 (*Course of Theoretical Physics*), 4.ª ed. inglesa revisada | Pergamon Press, 1975. ISBN-13: `978-0080181769` (reimp. `978-0080250724`) | Cap. 3–4 (§23–§30): signatura $\eta_{ik}=\mathrm{diag}(+,-,-,-)$, índices latinos $i,k=0,1,2,3$, tensor $F_{ik}=\partial_i A_k - \partial_k A_i$, invariantes $F_{ik}F^{ik}=2(B^2-E^2)$ y $e^{iklm}F_{ik}F_{lm}=-8\mathbf{E}\cdot\mathbf{B}$ (unidades Gaussianas), dual $\tilde{F}^{ik}=\frac{1}{2}e^{iklm}F_{lm}$. |
| `griffiths2013` | David J. Griffiths | *Introduction to Electrodynamics*, 4.ª ed. (ref. cruzada 5.ª ed. CUP 2023, `978-1009397759`) | Pearson, 2013. ISBN-13: `978-0321856562` | Cap. 12 (§12.3.5): unidades SI, signatura $(+,-,-,-)$ en $F^{\mu\nu}$ con $F^{0i}=-E_i/c$, $A^\mu=(V/c,\mathbf{A})$, $J^\mu=(c\rho,\mathbf{J})$, $\partial_\mu F^{\mu\nu}=\mu_0 J^\nu$, dual $G^{\mu\nu}$ y conservación $\partial_\mu J^\mu=0$. |

---

## 3. Geometría Diferencial, Formas Exteriores y Visualización Pictórica

| Clave Bib | Autores | Título y Edición | Editorial / Revista / Año / Identificador | Aporte Directo al Dossier y a la Lámina Maestra |
| :--- | :--- | :--- | :--- | :--- |
| `mtw1973` | Charles W. Misner, Kip S. Thorne & John A. Wheeler | *Gravitation* | W. H. Freeman, 1973. ISBN-13: `978-0716703440` | Cap. 3–4 (§3.4, §4.1–§4.7): representación pictórica de la 2-forma de Faraday $\mathbf{F}$ como «panal/huevera de tubos de flujo» (*honeycomb / egg-crate*), dual de Hodge $\star\mathbf{F}$ como red ortogonal, $\mathrm{d}\mathbf{F}=0$ («el borde de un borde es cero») y $\mathrm{d}\star\mathbf{F}=4\pi\star\mathbf{J}$. Signatura $(-,+,+,+)$. |
| `hehl2003` | Friedrich W. Hehl & Yuri N. Obukhov | *Foundations of Classical Electrodynamics: Charge, Flux, and Metric* (Progress in Mathematical Physics, Vol. 33) | Birkhäuser, 2003. ISBN-13: `978-0817642228` | Formulación axiomática libre de métrica mediante formas ordinarias (*untwisted*: $F$, $A$) vs. retorcidas (*twisted*: $H$, $J$). Distinción visual entre planos paralelos (1-formas), tubos (2-formas) y celdas de volumen (3-formas); papel exacto de la métrica en la ley constitutiva $H=\star F/Z_0$. |
| `penrose2004` | Roger Penrose | *The Road to Reality: A Complete Guide to the Laws of the Universe* | Jonathan Cape, 2004. ISBN-13: `978-0224044479` | Cap. 19 (*The classical fields of Maxwell and Einstein*): $F$ como 2-forma y curvatura de una conexión de calibre $U(1)$, $\mathrm{d}F=0$, $\mathrm{d}\star F=J$, separación entre estructura topológica ($\mathrm{d}$) y métrica ($\star$), puente a relatividad general. |
| `deschamps1981` | Georges A. Deschamps | *Electromagnetics and differential forms* | *Proceedings of the IEEE*, Vol. 69, No. 6, pp. 676–696, junio 1981. DOI: `10.1109/PROC.1981.12048` | Artículo seminal invitado para ingeniería electromagnética: diagramas tipo Tonti/Deschamps que mapean $0,1,2,3$-formas, derivada exterior $\mathrm{d}$ y operador de Hodge $\star$ directamente sobre $\mathbf{E},\mathbf{B},\mathbf{D},\mathbf{H},\rho,\mathbf{J}$. |
| `warnick1997` | Karl F. Warnick, Richard H. Selfridge & David V. Arnold | *Teaching electromagnetic field theory using differential forms* | *IEEE Transactions on Education*, Vol. 40, No. 1, pp. 53–68, febrero 1997. | Sistematización pedagógica de la visualización gráfica de 1-formas (superficies de nivel/pilas de planos), 2-formas (tubos de flujo orientados) y 3-formas (cajas volumétricas), junto con el teorema generalizado de Stokes $\int_{\partial\Omega}\omega=\int_\Omega\mathrm{d}\omega$. |

---

## 4. Verificación Cruzada de Convenciones de Signo entre Fuentes

| Parámetro | TATTO-06 (Canónico SI) | Jackson (3.ª ed., SI) | Landau–Lifshitz (Vol. 2) | Griffiths (4.ª ed.) | MTW (*Gravitation*) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Signatura $\eta_{\mu\nu}$ | $(+,-,-,-)$ | $(+,-,-,-)$ | $(+,-,-,-)$ | $(+,-,-,-)$ | $(-,+,+,+)$ |
| Unidades | SI | Gauss (ap. SI) | Gauss | SI | Geometrizadas / Gauss |
| Índices | Griegos $\alpha,\beta,\gamma,\delta$ | Griegos $\alpha,\beta,\gamma,\delta$ | Latinos $i,k,l,m$ | Griegos $\mu,\nu,\lambda$ | Griegos $\alpha,\beta,\gamma,\delta$ |
| $\epsilon^{0123}$ | $+1$ | $+1$ | $+1$ | $+1$ | $-1$ |
| $\epsilon_{0123}$ | $-1$ | $-1$ | $-1$ | $-1$ | $+1$ |
| $F^{0i}$ | $-E_i/c$ | $-E_i/c$ | $-E_i$ | $-E_i/c$ | $+E_i$ |
| $F^{ij}$ | $-\varepsilon_{ijk}B_k$ | $-\varepsilon_{ijk}B_k$ | $-\varepsilon_{ijk}B_k$ | $-\varepsilon_{ijk}B_k$ | $+\varepsilon_{ijk}B_k$ |
| Ec. inhomogénea | $\partial_\alpha F^{\alpha\beta}=\mu_0 J^\beta$ | $\partial_\alpha F^{\alpha\beta}=\mu_0 J^\beta$ | $\partial_k F^{ik}=-\frac{4\pi}{c}J^i$* | $\partial_\mu F^{\mu\nu}=\mu_0 J^\nu$ | $\nabla_\beta F^{\alpha\beta}=4\pi J^\alpha$ |
| Ec. homogénea | $\partial_\alpha\tilde{F}^{\alpha\beta}=0$ | $\partial_\alpha \mathcal{F}^{\alpha\beta}=0$ | $\partial_k \tilde{F}^{ik}=0$ | $\partial_\mu G^{\mu\nu}=0$ | $\nabla_{[\alpha}F_{\beta\gamma]}=0$ |

*\*Nota de orden de índices:* en Landau–Lifshitz se contrae el **segundo** índice $\partial_k F^{ik} = -\frac{4\pi}{c}J^i$; por antisimetría $F^{ki}=-F^{ik}$, equivale exactamente a $\partial_k F^{ki} = +\frac{4\pi}{c}J^i$. Análogamente, en MTW la convención $(-,+,+,+)$ invierte el signo de $F^{0i}$ y $F^{ij}$, preservando el signo físico de $\nabla\cdot\mathbf{E}=\rho/\varepsilon_0$.
