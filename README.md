# Proyecto 06: Ecuaciones de James Clerk Maxwell en Forma Diferencial (Reducción en Dos Ecuaciones)

**Dominio:** Física Matemática / Electromagnetismo  
**Estado:** FASE 1: ESTRUCTURA MINIMA CREADA / PENDIENTE DE ESPECIFICACION DETALLADA  
**Gobernanza Raíz:** [../README.md](../README.md) | [../GOAL.md](../GOAL.md) | [../AGENTS.md](../AGENTS.md) | [../PLAN.md](../PLAN.md)

---

## 1. Alcance Preliminar

Formalización de las ecuaciones de Maxwell en forma diferencial y su reducción unificada en dos ecuaciones fundamentales del electromagnetismo (formulación covariante/tensorial o de campos complejos/potenciales, según especificación detallada).

## 2. Estándares Previstos

- **Motor documental:** LuaLaTeX modular (main.tex -> main.pdf) con patrón wrapper + body y embebido ISO 32000-1 (embedfile).
- **Síntesis gráfica:** TikZ / PGFPlots (diagramas de campos vectoriales, operadores diferenciales y estructura tensorial).
- **Validación computacional:** Verificación simbólica y numérica en Python (SymPy/NumPy) y MATLAB (.m).
- **Rigor paramétrico:** Formulación 100% simbólica/agnóstica en teoría y figuras canónicas; valores concretos confinados a simulations/.

## 3. Estructura del Proyecto

```text
06_ecuaciones_maxwell_diferencial/
├── README.md          # Esta ficha del proyecto
├── GOAL.md            # Meta, criterios verificables y restricciones (pendiente de detalle)
├── PLAN.md            # Plan táctico de capítulos y Phase Gates (pendiente de detalle)
├── KnowledgeBase/     # Fuentes primarias y catálogo de referencias
├── preamble/          # Preámbulos modulares LaTeX
├── chapters/          # Capítulos del dossier
├── appendices/        # Anexos y modelos embebidos ISO 32000-1
├── figures/tikz/      # Figuras vectoriales standalone
├── simulations/       # Modelos verificables (python, matlab)
└── attachments/       # Entregables consolidados
```