#!/usr/bin/env python3
"""
TATTO-06 — Verificacion Tensorial, de Gauge, de Lorentz y FDTD (Python)
Convenciones canonicas SI:
  - Espacio-tiempo plano de Minkowski, x^mu = (c*t, x, y, z)
  - Metrica eta_{mu nu} = diag(+1, -1, -1, -1)
  - Levi-Civita epsilon^{0123} = +1 => epsilon_{0123} = -1
  - Tensor de Faraday: F_{mu nu} = d_mu A_nu - d_nu A_mu
  - Dual de Hodge:     F~^{alpha beta} = (1/2) epsilon^{alpha beta gamma delta} F_{gamma delta}
  - Ec. inhomogenea:   d_alpha F^{alpha beta} = mu0 * J^{beta}
  - Ec. homogenea:     d_alpha F~^{alpha beta} = 0
  - Formas exteriores: dF = 0,  d(*F) = -mu0 * (*J^flat)

Usa algebra de jets de orden 2 (Jet2) en 4D para derivadas parciales
primeras y segundas con precision de maquina (sin error de truncamiento).
Dependencias: stdlib, numpy, matplotlib.
"""

from __future__ import annotations

import cmath
import itertools
import json
import math
from pathlib import Path
from typing import Callable, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# -----------------------------------------------------------------------------
# 1. Constantes SI y estructuras tensoriales fundamentales
# -----------------------------------------------------------------------------
C_LIGHT = 299792458.0
MU0 = 4.0e-7 * math.pi
EPS0 = 1.0 / (MU0 * C_LIGHT * C_LIGHT)
Z0 = MU0 * C_LIGHT

ETA = np.diag([1.0, -1.0, -1.0, -1.0])


def build_levi_civita_4d() -> Tuple[np.ndarray, np.ndarray]:
    """Construye epsilon^{abcd} con eps^{0123}=+1 y epsilon_{abcd} via eta."""
    eps_up = np.zeros((4, 4, 4, 4), dtype=np.float64)
    for p in itertools.permutations(range(4)):
        inv = 0
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] > p[j]:
                    inv += 1
        eps_up[p] = 1.0 if (inv % 2 == 0) else -1.0
    eps_low = np.einsum("ai,bj,ck,dl,ijkl->abcd", ETA, ETA, ETA, ETA, eps_up)
    return eps_up, eps_low


def build_levi_civita_3d() -> np.ndarray:
    eps3 = np.zeros((3, 3, 3), dtype=np.float64)
    eps3[0, 1, 2] = eps3[1, 2, 0] = eps3[2, 0, 1] = 1.0
    eps3[0, 2, 1] = eps3[2, 1, 0] = eps3[1, 0, 2] = -1.0
    return eps3


EPS_UP, EPS_LOW = build_levi_civita_4d()
EPS3 = build_levi_civita_3d()


# -----------------------------------------------------------------------------
# 2. Algebra de jets de segundo orden en 4D (derivadas exactas de maquina)
# -----------------------------------------------------------------------------
class Jet2:
    """Representa (f, grad f [4], Hess f [4,4]) en x = (x^0, x^1, x^2, x^3),
    compatible con numeros reales y complejos (complex-step para derivadas de orden 3)."""

    def __init__(self, v, g: np.ndarray, h: np.ndarray) -> None:
        self.v = v
        self.g = np.asarray(g)
        self.h = np.asarray(h)

    @staticmethod
    def const(c) -> "Jet2":
        dt = np.complex128 if isinstance(c, complex) else np.float64
        return Jet2(c, np.zeros(4, dtype=dt), np.zeros((4, 4), dtype=dt))

    @staticmethod
    def var(idx: int, val) -> "Jet2":
        dt = np.complex128 if isinstance(val, complex) else np.float64
        g = np.zeros(4, dtype=dt)
        g[idx] = 1.0
        return Jet2(val, g, np.zeros((4, 4), dtype=dt))

    def __add__(self, other: "Jet2 | float") -> "Jet2":
        o = other if isinstance(other, Jet2) else Jet2.const(other)
        return Jet2(self.v + o.v, self.g + o.g, self.h + o.h)

    def __radd__(self, other: float) -> "Jet2":
        return self.__add__(other)

    def __neg__(self) -> "Jet2":
        return Jet2(-self.v, -self.g, -self.h)

    def __sub__(self, other: "Jet2 | float") -> "Jet2":
        o = other if isinstance(other, Jet2) else Jet2.const(other)
        return Jet2(self.v - o.v, self.g - o.g, self.h - o.h)

    def __rsub__(self, other: float) -> "Jet2":
        return (-self).__add__(other)

    def __mul__(self, other: "Jet2 | float") -> "Jet2":
        if not isinstance(other, Jet2):
            return Jet2(self.v * other, self.g * other, self.h * other)
        v = self.v * other.v
        g = self.v * other.g + other.v * self.g
        h = (
            self.v * other.h
            + other.v * self.h
            + np.outer(self.g, other.g)
            + np.outer(other.g, self.g)
        )
        return Jet2(v, g, h)

    def __rmul__(self, other: float) -> "Jet2":
        return self.__mul__(other)


def j_sin(u: Jet2) -> Jet2:
    if isinstance(u.v, complex):
        s, c = cmath.sin(u.v), cmath.cos(u.v)
    else:
        s, c = math.sin(u.v), math.cos(u.v)
    return Jet2(s, c * u.g, c * u.h - s * np.outer(u.g, u.g))


def j_cos(u: Jet2) -> Jet2:
    if isinstance(u.v, complex):
        c, s = cmath.cos(u.v), cmath.sin(u.v)
    else:
        c, s = math.cos(u.v), math.sin(u.v)
    return Jet2(c, -s * u.g, -s * u.h - c * np.outer(u.g, u.g))


def j_exp(u: Jet2) -> Jet2:
    e = cmath.exp(u.v) if isinstance(u.v, complex) else math.exp(u.v)
    return Jet2(e, e * u.g, e * (u.h + np.outer(u.g, u.g)))


def eval_A_jet(fn: Callable[[list[Jet2]], list[Jet2]], x: np.ndarray):
    """Devuelve A^mu [4], d_a A^mu [4,4] y d_a d_b A^mu [4,4,4]."""
    xv = [Jet2.var(i, complex(x[i]) if np.iscomplexobj(x) else float(x[i])) for i in range(4)]
    Aj = fn(xv)
    A_up = np.array([a.v for a in Aj])
    dA_up = np.array([a.g for a in Aj])         # [mu, a] = d_a A^mu
    ddA_up = np.array([a.h for a in Aj])        # [mu, a, b] = d_a d_b A^mu
    # Bajamos el indice de potencial: A_nu = eta_{nu mu} A^mu
    dA_low = np.einsum("nm,ma->an", ETA, dA_up)     # [a, n] = d_a A_n
    ddA_low = np.einsum("nm,mab->abn", ETA, ddA_up) # [a, b, n] = d_a d_b A_n
    return A_up, dA_up, ddA_up, dA_low, ddA_low


def fields_from_A(fn: Callable[[list[Jet2]], list[Jet2]], x: np.ndarray):
    """Calcula F_{mu nu}, F^{alpha beta}, F~^{alpha beta}, derivadas, E, B y J^beta."""
    A_up, dA_up, ddA_up, dA_low, ddA_low = eval_A_jet(fn, x)
    # F_{mu nu} = d_mu A_nu - d_nu A_mu
    F_low = dA_low - dA_low.T
    # d_a F_{mu nu} = d_a d_mu A_nu - d_a d_nu A_mu
    dF_low = ddA_low - np.transpose(ddA_low, (0, 2, 1))
    # Subir indices
    F_up = ETA @ F_low @ ETA
    dF_up = np.einsum("am,bn,rmn->rab", ETA, ETA, dF_low)
    # Dual de Hodge F~^{ab} = (1/2) eps^{abcd} F_{cd}
    Ft_up = 0.5 * np.einsum("abcd,cd->ab", EPS_UP, F_low)
    dFt_up = 0.5 * np.einsum("abcd,rcd->rab", EPS_UP, dF_low)
    # Doble dual F~~^{ab}
    Ft_low = ETA @ Ft_up @ ETA
    Ftt_up = 0.5 * np.einsum("abcd,cd->ab", EPS_UP, Ft_low)

    # Extraer E y B de F^{alpha beta}
    E = -C_LIGHT * F_up[0, 1:4]
    B = np.array([-F_up[2, 3], F_up[1, 3], -F_up[1, 2]])
    # Derivadas temporales y espaciales de E y B: d_0 = (1/c) d_t, d_i = grad_i
    dE = -C_LIGHT * dF_up[:, 0, 1:4]          # [r, i] = d_r E_i
    dB = np.column_stack([-dF_up[:, 2, 3], dF_up[:, 1, 3], -dF_up[:, 1, 2]])
    dtE = C_LIGHT * dE[0]
    dtB = C_LIGHT * dB[0]
    divE = np.trace(dE[1:4, :])
    divB = np.trace(dB[1:4, :])
    curlE = np.array([
        dE[2, 2] - dE[3, 1],
        dE[3, 0] - dE[1, 2],
        dE[1, 1] - dE[2, 0],
    ])
    curlB = np.array([
        dB[2, 2] - dB[3, 1],
        dB[3, 0] - dB[1, 2],
        dB[1, 1] - dB[2, 0],
    ])

    # Divergencia covariante d_alpha F^{alpha beta} define mu0 * J^beta
    divF_up = np.einsum("aab->b", dF_up)
    J_up = divF_up / MU0
    rho = J_up[0] / C_LIGHT
    J_vec = J_up[1:4]
    divFt_up = np.einsum("aab->b", dFt_up)

    # Forma matricial de F y F~ desde (E/c, B) para verificar biyeccion 1:1
    F_up_expected = build_F_up_from_EB(E, B)
    Ft_up_expected = build_F_dual_from_EB(E, B)

    return {
        "A_up": A_up,
        "dA_up": dA_up,
        "ddA_up": ddA_up,
        "F_low": F_low,
        "F_up": F_up,
        "Ft_up": Ft_up,
        "Ft_low": Ft_low,
        "Ftt_up": Ftt_up,
        "dF_low": dF_low,
        "dF_up": dF_up,
        "dFt_up": dFt_up,
        "divF_up": divF_up,
        "divFt_up": divFt_up,
        "J_up": J_up,
        "rho": rho,
        "J_vec": J_vec,
        "E": E,
        "B": B,
        "divE": divE,
        "divB": divB,
        "curlE": curlE,
        "curlB": curlB,
        "dtE": dtE,
        "dtB": dtB,
        "F_up_expected": F_up_expected,
        "Ft_up_expected": Ft_up_expected,
    }


def build_F_up_from_EB(E: np.ndarray, B: np.ndarray) -> np.ndarray:
    ec = E / C_LIGHT
    return np.array([
        [0.0,   -ec[0], -ec[1], -ec[2]],
        [ec[0],  0.0,   -B[2],   B[1]],
        [ec[1],  B[2],   0.0,   -B[0]],
        [ec[2], -B[1],   B[0],   0.0],
    ], dtype=np.float64)


def build_F_dual_from_EB(E: np.ndarray, B: np.ndarray) -> np.ndarray:
    ec = E / C_LIGHT
    return np.array([
        [0.0,  -B[0],  -B[1],  -B[2]],
        [B[0],  0.0,    ec[2], -ec[1]],
        [B[1], -ec[2],  0.0,    ec[0]],
        [B[2],  ec[1], -ec[0],  0.0],
    ], dtype=np.float64)


def lorentz_invariants(F_low: np.ndarray, F_up: np.ndarray, Ft_up: np.ndarray) -> Tuple[float, float]:
    I1 = -0.5 * float(np.einsum("ab,ab->", F_low, F_up))
    I2 = -0.25 * float(np.einsum("ab,ab->", F_low, Ft_up))
    return I1, I2


def lorentz_boost_matrix(beta_vec: np.ndarray) -> np.ndarray:
    """Matriz de boost de Lorentz Lambda^{mu}_{nu} (activo/pasivo estandar)."""
    b = np.asarray(beta_vec, dtype=np.float64)
    b2 = float(np.dot(b, b))
    if b2 == 0.0:
        return np.eye(4)
    gamma = 1.0 / math.sqrt(1.0 - b2)
    L = np.eye(4, dtype=np.float64)
    L[0, 0] = gamma
    L[0, 1:4] = -gamma * b
    L[1:4, 0] = -gamma * b
    L[1:4, 1:4] = np.eye(3) + ((gamma - 1.0) / b2) * np.outer(b, b)
    return L


# -----------------------------------------------------------------------------
# 3. Familias de cuadripotenciales suaves parametricos (3 familias distintas)
# -----------------------------------------------------------------------------
def make_plane_wave_A(B0: float, kvec: np.ndarray, pol_dir: np.ndarray) -> Callable:
    """Onda plana monocromatica en calibre de Lorenz/radiacion (A^0 = 0, div A = 0)."""
    k = np.asarray(kvec, dtype=np.float64)
    k0 = float(np.linalg.norm(k))
    pol = np.asarray(pol_dir, dtype=np.float64)
    # Proyeccion estricta transversal a k
    pol = pol - (np.dot(pol, k) / np.dot(k, k)) * k
    pol = pol / np.linalg.norm(pol)
    amp = B0 / k0

    def A_fn(xv: list[Jet2]) -> list[Jet2]:
        phase = k0 * xv[0] - k[0] * xv[1] - k[1] * xv[2] - k[2] * xv[3]
        s = amp * j_sin(phase)
        return [Jet2.const(0.0), pol[0] * s, pol[1] * s, pol[2] * s]

    return A_fn


def make_sourced_gaussian_A(B0: float, L: float) -> Callable:
    """Cuadripotencial con fuentes dependientes de (t, x) en calibre de Lorenz."""
    # Elegimos A^mu no nulo arbitrario con d_mu A^mu != 0 primero, luego
    # verificamos tanto Maxwell con fuentes como la ecuacion de onda con d_a A^a.
    def A_fn(xv: list[Jet2]) -> list[Jet2]:
        invL = 1.0 / L
        u0, u1, u2, u3 = invL * xv[0], invL * xv[1], invL * xv[2], invL * xv[3]
        env = j_exp(-0.35 * (u0 * u0 + u1 * u1 + u2 * u2 + u3 * u3))
        scale = B0 * L
        A0 = scale * (0.85 * env * j_cos(1.1 * u0 + 0.7 * u1 - 0.5 * u2))
        A1 = scale * (0.60 * env * j_sin(0.9 * u0 + 0.4 * u2 + 0.8 * u3))
        A2 = scale * (-0.75 * env * j_cos(0.5 * u0 - 1.2 * u1 + 0.3 * u3))
        A3 = scale * (0.45 * env * j_sin(1.3 * u0 + 0.6 * u1 + 0.9 * u2))
        return [A0, A1, A2, A3]

    return A_fn


def make_lorenz_gauge_sourced_A(B0: float, L: float) -> Callable:
    """Cuadripotencial con fuentes que satisface exactamente d_mu A^mu = 0."""
    # Construccion antisimetrica: A^mu = d_nu Lambda^{mu nu} => d_mu A^mu == 0 identicamente.
    # Aqui usamos una solucion analitica de onda modulada transversal + componente estatica
    # con d_0 A^0 + div A = 0 exacto.
    def A_fn(xv: list[Jet2]) -> list[Jet2]:
        invL = 1.0 / L
        u0, u1, u2, u3 = invL * xv[0], invL * xv[1], invL * xv[2], invL * xv[3]
        # A^0 = sin(w*u0) cos(a*u1) sin(b*u2)
        # d_0 A^0 = (w/L) cos(w*u0) cos(a*u1) sin(b*u2)
        # Elegimos A^1 = -(w/a) cos(w*u0) sin(a*u1) sin(b*u2) + curl_part
        # Asi d_0 A^0 + d_1 A^1 = 0 identicamente!
        w, a, b, g = 1.15, 0.80, 1.35, 0.95
        s = B0 * L
        cw = j_cos(w * u0)
        sw = j_sin(w * u0)
        ca = j_cos(a * u1)
        sa = j_sin(a * u1)
        cb = j_cos(b * u2)
        sb = j_sin(b * u2)
        cg = j_cos(g * u3)
        sg = j_sin(g * u3)
        A0 = s * (sw * ca * sb)
        A1 = s * (-(w / a) * cw * sa * sb + 0.5 * cb * sg)
        A2 = s * (0.6 * cw * cg * sa)
        A3 = s * (0.4 * sw * ca * sb)
        # Corregir d_3 A^3: A3 depende de u3? No, d_3 A^3 = 0, d_2 A^2 = 0,
        # asi que d_mu A^mu = d_0 A^0 + d_1 A^1 = 0 exactamente.
        return [A0, A1, A2, A3]

    return A_fn


def make_oblique_superposition_A(B0: float, L: float) -> Callable:
    """Superposicion oblicua de dos ondas planas no colineales + modo estatico."""
    k1 = np.array([1.2, -0.7, 0.9]) / L
    k2 = np.array([-0.5, 1.4, 0.6]) / L
    f1 = make_plane_wave_A(0.7 * B0, k1, np.array([0.3, 1.0, -0.2]))
    f2 = make_plane_wave_A(0.9 * B0, k2, np.array([1.0, 0.1, 0.5]))

    def A_fn(xv: list[Jet2]) -> list[Jet2]:
        a1 = f1(xv)
        a2 = f2(xv)
        # Modo magnetostatico/cuasiestatico de campo cruzado con fuente no nula
        u1, u2, u3 = xv[1] * (1.0 / L), xv[2] * (1.0 / L), xv[3] * (1.0 / L)
        s = 0.5 * B0 * L
        extra = [
            s * 0.4 * (u1 * u1 - 0.5 * u2 * u2 + 0.3 * u3 * u3),
            s * 0.3 * j_sin(0.8 * u2) * j_cos(0.6 * u3),
            s * (-0.25) * j_cos(0.7 * u1) * j_sin(0.5 * u3),
            s * 0.35 * u1 * u2,
        ]
        return [a1[i] + a2[i] + extra[i] for i in range(4)]

    return A_fn


# -----------------------------------------------------------------------------
# 4. Verificacion de formas exteriores: dF = 0 y d(*F) = -mu0 * (*J^flat)
# -----------------------------------------------------------------------------
def exterior_derivative_2form_residual(dF_low: np.ndarray) -> float:
    """Max |d_lambda F_{mu nu} + d_mu F_{nu lambda} + d_nu F_{lambda mu}|."""
    mx = 0.0
    for lam, mu, nu in itertools.combinations(range(4), 3):
        val = abs(dF_low[lam, mu, nu] + dF_low[mu, nu, lam] + dF_low[nu, lam, mu])
        if val > mx:
            mx = val
    return mx


def hodge_dual_inhomogeneous_residual(dF_low: np.ndarray, J_up: np.ndarray) -> float:
    """
    Con (*F)_{mu nu} = (1/2) eps_{mu nu rho sigma} F^{rho sigma} y eps_{0123} = -1,
    d(*F) = -mu0 * (*J^flat), donde (*J^flat)_{a b c} = eps_{m a b c} J^m.
    Equivalente componente a componente sobre las 4 tripletas (a,b,c).
    """
    # d_a (*F)_{bc} = (1/2) eps_{bcrs} d_a F^{rs}
    dF_up = np.einsum("rm,sn,amn->ars", ETA, ETA, dF_low)
    dstarF = 0.5 * np.einsum("bcrs,ars->abc", EPS_LOW, dF_up)
    # Coeficiente de dx^a ^ dx^b ^ dx^c en d(*F) es antisimetrizacion 3-ciclica:
    # d(*F)_{abc} = d_a (*F)_{bc} + d_b (*F)_{ca} + d_c (*F)_{ab}
    # Para (*J^flat): con vol = eps_{0123} dx^0^dx^1^dx^2^dx^3,
    # *(J_m dx^m) tiene componente (a,b,c) = eps_{mabc} J^m = -eps_{abcm} J^m.
    # Verificamos explicitamente con signo:
    #   (1,2,3): d(*F)_{123} = (1/c) div E = +mu0 * c * rho = +mu0 * J^0
    #   eps_{0123} = -1 => -mu0 * eps_{0123} J^0 = +mu0 * J^0 !
    #   (0,2,3): d(*F)_{023} = (1/c^2) d_t E_x - (curl B)_x = -mu0 * J^1
    #   eps_{1023} = +1 => -mu0 * eps_{1023} J^1 = -mu0 * J^1 !
    mx = 0.0
    for a, b, c in itertools.combinations(range(4), 3):
        lhs = dstarF[a, b, c] + dstarF[b, c, a] + dstarF[c, a, b]
        # (*J^flat)_{abc} = sum_m eps_{mabc} J^m
        starJ_abc = float(np.dot(EPS_LOW[:, a, b, c], J_up))
        rhs = -MU0 * starJ_abc
        err = abs(lhs - rhs)
        if err > mx:
            mx = err
    return mx


# -----------------------------------------------------------------------------
# 5. Simulacion numerica 1D FDTD (red escalonada de Yee) en vacio
# -----------------------------------------------------------------------------
def run_fdtd_yee(courant: float, n_cells: int = 400, n_periods: float = 1.0) -> dict:
    """
    Propagacion de pulso gaussiano plano (Ey, Bx) en +z con fronteras periodicas.
    Ecuaciones exactas (derivadas de Maxwell covariantes en vacio):
      d_t Bx = + d_z Ey      (Faraday, beta=1 de d_a F~^{ab} = 0)
      d_t Ey = + c^2 d_z Bx  (Ampere-Maxwell, beta=2 de d_a F^{ab} = 0)
    Malla de Yee: Ey[i] en (z=i*dz, t=n*dt), Bx[i] en (z=(i+0.5)*dz, t=(n+0.5)*dt).
    """
    L_dom = 10.0  # metros
    dz = L_dom / n_cells
    dt = courant * dz / C_LIGHT
    n_steps = int(round((n_periods * L_dom) / (C_LIGHT * dt)))

    B0 = 1.0e-6   # 1 uT (escala arbitraria; resultados se normalizan!)
    E0 = C_LIGHT * B0
    z0 = 0.25 * L_dom
    sigma = 0.045 * L_dom

    zE = np.arange(n_cells) * dz
    zB = (np.arange(n_cells) + 0.5) * dz

    # Condicion inicial exacta para onda viajera hacia +z: Bx = -Ey / c
    Ey = E0 * np.exp(-0.5 * ((zE - z0) / sigma) ** 2)
    Bx = -(E0 / C_LIGHT) * np.exp(-0.5 * ((zB - z0 - 0.5 * C_LIGHT * dt) / sigma) ** 2)

    Ey_init = Ey.copy()
    Bx_init = Bx.copy()

    # Energia discreta exacta escalonada de Yee en t^n:
    # U_yee^n = 0.5*dz*sum(eps0 * (Ey^n)^2 + (1/mu0) * Bx^{n-1/2} * Bx^{n+1/2})
    # Para n=0 estimamos Bx^{-1/2} con la misma ola hacia +z (exacta en S=1.0).
    Bx_minus_half = -(E0 / C_LIGHT) * np.exp(-0.5 * ((zB - z0 + 0.5 * C_LIGHT * dt) / sigma) ** 2)
    U0 = float(0.5 * dz * np.sum(EPS0 * Ey_init ** 2 + (Bx_minus_half * Bx_init) / MU0))
    energy_rel_hist = np.zeros(n_steps + 1)
    inv1_rms_hist = np.zeros(n_steps + 1)
    t_norm_hist = np.zeros(n_steps + 1)
    snapshots = {}
    snap_steps = {0, int(round(0.35 * n_steps)), int(round(0.70 * n_steps))}

    # Registro del coeficiente espacial de Fourier (modo m=4) para medir omega/k via FFT
    mode_idx = 4
    mode4_t = np.zeros(n_steps + 1, dtype=np.complex128)
    Bx_prev = Bx_minus_half.copy()

    for n in range(n_steps + 1):
        mode4_t[n] = np.fft.fft(Ey)[mode_idx]
        # Energia discreta exacta de Yee (invariante del esquema leapfrog)
        U_now = float(0.5 * dz * np.sum(EPS0 * Ey ** 2 + (Bx_prev * Bx) / MU0))
        energy_rel_hist[n] = (U_now - U0) / U0
        # Reconstruccion espaciotemporal consistente de Bx en (zE, t^n) para invariante I1
        Bx_sync = 0.5 * (Bx_prev + Bx)
        Bx_at_E = 0.5 * (Bx_sync + np.roll(Bx_sync, 1))
        I1_field = (Ey / C_LIGHT) ** 2 - Bx_at_E ** 2
        inv1_rms_hist[n] = float(np.sqrt(np.mean((I1_field / (B0 ** 2)) ** 2)))
        t_norm_hist[n] = (n * C_LIGHT * dt) / L_dom

        if n in snap_steps:
            snapshots[str(n)] = {
                "ct_over_L": float(t_norm_hist[n]),
                "Ey_over_E0": (Ey / E0).tolist(),
                "minus_cBx_over_E0": ((-C_LIGHT * Bx_at_E) / E0).tolist(),
            }

        if n == n_steps:
            break

        Bx_prev = Bx.copy()

        # Paso 1: actualizar Ey(t^{n+1}) usando Bx(t^{n+1/2})
        Ey = Ey + (C_LIGHT * C_LIGHT * dt / dz) * (Bx - np.roll(Bx, 1))
        # Paso 2: actualizar Bx(t^{n+3/2}) usando Ey(t^{n+1})
        Bx = Bx + (dt / dz) * (np.roll(Ey, -1) - Ey)

    # Error de forma contra solucion analitica exacta tras 1 periodo (frontera periodica)
    # Desplazamiento exacto = c * n_steps * dt mod L_dom
    shift = (C_LIGHT * n_steps * dt) % L_dom
    z_eff = ((zE - z0 - shift + 0.5 * L_dom) % L_dom) - 0.5 * L_dom
    Ey_exact = E0 * np.exp(-0.5 * (z_eff / sigma) ** 2)
    l2_rel_err = float(np.linalg.norm(Ey - Ey_exact) / np.linalg.norm(Ey_exact))

    # Impedancia del vacio medida en el pico del pulso
    idx_pk = int(np.argmax(np.abs(Ey)))
    Bx_sync_final = 0.5 * (Bx_prev + Bx)
    Bx_at_E_final = 0.5 * (Bx_sync_final + np.roll(Bx_sync_final, 1))
    Z_meas = abs(Ey[idx_pk]) / (abs(Bx_at_E_final[idx_pk]) / MU0)
    Z_rel_err = float(abs(Z_meas - Z0) / Z0)

    # Relacion de dispersion w/k del modo 4: teorica de Yee y medida via FFT espaciotemporal
    k_ref = 2.0 * math.pi * mode_idx / L_dom
    # 1) Formula exacta de dispersion de Yee: sin(w*dt/2) = S * sin(k*dz/2)
    w_yee = (2.0 / dt) * math.asin(courant * math.sin(0.5 * k_ref * dz))
    v_phase_rel_err = float(abs((w_yee / k_ref) - C_LIGHT) / C_LIGHT)
    # 2) Medicion directa sobre el campo simulado: FFT temporal (ventana Hann, zero-padding)
    #    del coeficiente espacial de Fourier Ey_hat(k_4, t^n) con refinamiento log-parabolico
    n_fft = 65536
    m_len = len(mode4_t)
    win = 0.5 * (1.0 - np.cos(2.0 * math.pi * np.arange(m_len) / (m_len - 1)))
    spec = np.abs(np.fft.fft(mode4_t * win, n=n_fft))
    freqs = np.fft.fftfreq(n_fft, d=dt)
    idx_f = int(np.argmax(spec))
    if 0 < idx_f < n_fft - 1:
        y1, y2, y3 = math.log(spec[idx_f - 1]), math.log(spec[idx_f]), math.log(spec[idx_f + 1])
        delta_f = 0.5 * (y1 - y3) / (y1 - 2.0 * y2 + y3)
        f_peak = freqs[idx_f] + delta_f / (n_fft * dt)
    else:
        f_peak = freqs[idx_f]
    w_fft = abs(2.0 * math.pi * f_peak)
    fft_v_phase_rel_err = float(abs((w_fft / k_ref) - C_LIGHT) / C_LIGHT)

    return {
        "courant": float(courant),
        "n_cells": int(n_cells),
        "n_steps": int(n_steps),
        "L_domain_m": float(L_dom),
        "dz_m": float(dz),
        "dt_s": float(dt),
        "B0_T": float(B0),
        "E0_V_per_m": float(E0),
        "max_abs_energy_rel_drift": float(np.max(np.abs(energy_rel_hist))),
        "final_l2_rel_err": l2_rel_err,
        "measured_impedance_ohm": float(Z_meas),
        "theoretical_Z0_ohm": float(Z0),
        "impedance_rel_err": Z_rel_err,
        "max_I1_rms_norm": float(np.max(inv1_rms_hist)),
        "I2_exact_zero": 0.0,
        "yee_dispersion_vphase_rel_err": v_phase_rel_err,
        "fft_mode4_vphase_rel_err": fft_v_phase_rel_err,
        "t_norm_hist": t_norm_hist,
        "energy_rel_hist": energy_rel_hist,
        "inv1_rms_hist": inv1_rms_hist,
        "z_over_L": (zE / L_dom).tolist(),
        "snapshots": snapshots,
    }


# -----------------------------------------------------------------------------
# 6. Bateria principal de pruebas
# -----------------------------------------------------------------------------
def main() -> None:
    root = Path(__file__).resolve().parents[2]
    out_json = Path(__file__).resolve().parent / "results_metrics.json"
    out_fig = root / "figures" / "validation_covariant_maxwell.png"
    out_fig.parent.mkdir(parents=True, exist_ok=True)

    # Identidades de Levi-Civita
    lc_contract = np.einsum("abgd,abmn->gdmn", EPS_UP, EPS_LOW)
    delta = np.eye(4)
    lc_expected = -2.0 * (
        np.einsum("gm,dn->gdmn", delta, delta) - np.einsum("gn,dm->gdmn", delta, delta)
    )
    lc_err = float(np.max(np.abs(lc_contract - lc_expected)))

    # Puntos espacio-temporales de prueba (adimensionalizados con L = 1.3 m)
    L_ref = 1.3
    B0_ref = 1.45
    test_points = [
        np.array([0.42, -0.31, 0.58, 0.27]) * L_ref,
        np.array([-0.63, 0.74, -0.22, 0.49]) * L_ref,
        np.array([0.81, 0.19, 0.44, -0.66]) * L_ref,
    ]

    families = {
        "plane_wave": make_plane_wave_A(B0_ref, np.array([0.8, -0.5, 1.1]) / L_ref, np.array([0.4, 1.0, -0.3])),
        "sourced_gaussian": make_sourced_gaussian_A(B0_ref, L_ref),
        "oblique_superposition": make_oblique_superposition_A(B0_ref, L_ref),
    }

    # --- Prueba 1: Expansion exacta 2 -> 4 ecuaciones + formas exteriores ---
    test1_results = {}
    max_t1_global = 0.0
    max_double_dual = 0.0
    max_matrix_match = 0.0
    max_ext_hom = 0.0
    max_ext_inhom = 0.0
    max_charge_cons = 0.0

    for name, A_fn in families.items():
        scale = B0_ref / L_ref
        err_gauss_e = 0.0
        err_ampere = 0.0
        err_gauss_b = 0.0
        err_faraday = 0.0
        err_double_dual = 0.0
        err_matrix = 0.0
        err_ext_h = 0.0
        err_ext_i = 0.0
        err_divJ = 0.0
        max_J_norm = 0.0

        for x in test_points:
            st = fields_from_A(A_fn, x)
            # Inhomogenea: beta = 0 vs Gauss E, beta = i vs Ampere-Maxwell
            r_b0 = abs((st["divE"] / C_LIGHT - st["rho"] / (EPS0 * C_LIGHT)) - (st["divF_up"][0] - MU0 * st["J_up"][0])) / scale
            amp_vec = st["curlB"] - (1.0 / (C_LIGHT * C_LIGHT)) * st["dtE"] - MU0 * st["J_vec"]
            r_bi = float(np.max(np.abs(amp_vec - (st["divF_up"][1:4] - MU0 * st["J_up"][1:4])))) / scale
            # Ademas verificamos directamente que ambos lados se anulan:
            r_gauss_e_zero = abs(st["divE"] - st["rho"] / EPS0) / (C_LIGHT * scale)
            r_ampere_zero = float(np.max(np.abs(amp_vec))) / scale

            # Homogenea: beta = 0 vs Gauss B, beta = i vs Faraday
            r_gauss_b_zero = abs(st["divB"]) / scale
            r_faraday_zero = float(np.max(np.abs(st["curlE"] + st["dtB"]))) / (C_LIGHT * scale)
            r_bianchi_b0 = abs(st["divFt_up"][0] - st["divB"]) / scale
            r_bianchi_bi = float(np.max(np.abs(st["divFt_up"][1:4] + (st["curlE"] + st["dtB"]) / C_LIGHT))) / scale

            err_gauss_e = max(err_gauss_e, r_b0, r_gauss_e_zero)
            err_ampere = max(err_ampere, r_bi, r_ampere_zero)
            err_gauss_b = max(err_gauss_b, r_gauss_b_zero, r_bianchi_b0)
            err_faraday = max(err_faraday, r_faraday_zero, r_bianchi_bi)

            err_double_dual = max(
                err_double_dual,
                float(np.max(np.abs(st["Ftt_up"] + st["F_up"]))) / B0_ref,
            )
            err_matrix = max(
                err_matrix,
                float(np.max(np.abs(st["F_up"] - st["F_up_expected"]))) / B0_ref,
                float(np.max(np.abs(st["Ft_up"] - st["Ft_up_expected"]))) / B0_ref,
            )
            err_ext_h = max(err_ext_h, exterior_derivative_2form_residual(st["dF_low"]) / scale)
            err_ext_i = max(err_ext_i, hodge_dual_inhomogeneous_residual(st["dF_low"], st["J_up"]) / scale)

            # Conservacion de carga exacta via complex-step sobre Jet2 (precision de maquina):
            # d_beta (d_alpha F^{alpha beta}) = Im[divF(x + i*h*e_beta)] / h == 0
            h_cs = 1.0e-30 * L_ref
            div_divF = 0.0
            for beta in range(4):
                x_cs = x.astype(np.complex128)
                x_cs[beta] += 1j * h_cs
                A_up_c, _, _, dA_low_c, ddA_low_c = eval_A_jet(A_fn, x_cs)
                dF_low_c = ddA_low_c - np.transpose(ddA_low_c, (0, 2, 1))
                dF_up_c = np.einsum("am,bn,rmn->rab", ETA, ETA, dF_low_c)
                divF_c = np.einsum("aab->b", dF_up_c)
                div_divF += divF_c[beta].imag / h_cs
            err_divJ = max(err_divJ, abs(div_divF) / (scale / L_ref))
            max_J_norm = max(max_J_norm, float(np.linalg.norm(st["J_up"])) * MU0 / scale)

        test1_results[name] = {
            "gauss_electric_rel_err": err_gauss_e,
            "ampere_maxwell_rel_err": err_ampere,
            "gauss_magnetic_rel_err": err_gauss_b,
            "faraday_rel_err": err_faraday,
            "double_dual_rel_err": err_double_dual,
            "matrix_bijection_rel_err": err_matrix,
            "exterior_dF_rel_err": err_ext_h,
            "exterior_dstarF_rel_err": err_ext_i,
            "charge_conservation_rel_err": err_divJ,
            "mu0_J_norm_over_scale": max_J_norm,
        }
        max_t1_global = max(max_t1_global, err_gauss_e, err_ampere, err_gauss_b, err_faraday)
        max_double_dual = max(max_double_dual, err_double_dual)
        max_matrix_match = max(max_matrix_match, err_matrix)
        max_ext_hom = max(max_ext_hom, err_ext_h)
        max_ext_inhom = max(max_ext_inhom, err_ext_i)
        max_charge_cons = max(max_charge_cons, err_divJ)

    # --- Prueba 2: Calibre de Lorenz (Box A^beta = mu0 J^beta) e Invariancia de Calibre ---
    A_lor = make_lorenz_gauge_sourced_A(B0_ref, L_ref)

    # Gradiente analitico en Jet2 de la funcion suave de calibre:
    # chi(x) = 0.7 B0 L^2 sin(0.6 u0 - 0.8 u1 + 0.5 u2 + 0.9 u3) exp(-0.1 (u1^2 + u2^2))
    def dchi_jet(xv: list[Jet2]) -> list[Jet2]:
        invL = 1.0 / L_ref
        u0, u1, u2, u3 = invL * xv[0], invL * xv[1], invL * xv[2], invL * xv[3]
        s = B0_ref * L_ref * L_ref * 0.7
        arg = 0.6 * u0 - 0.8 * u1 + 0.5 * u2 + 0.9 * u3
        env = j_exp(-0.1 * (u1 * u1 + u2 * u2))
        sin_a = j_sin(arg)
        cos_a = j_cos(arg)
        g0 = s * env * (0.6 * invL * cos_a)
        g1 = s * env * (-0.8 * invL * cos_a - 0.2 * invL * u1 * sin_a)
        g2 = s * env * (0.5 * invL * cos_a - 0.2 * invL * u2 * sin_a)
        g3 = s * env * (0.9 * invL * cos_a)
        return [g0, g1, g2, g3]

    def A_gauge_shifted(xv: list[Jet2]) -> list[Jet2]:
        a0 = A_lor(xv)
        gc = dchi_jet(xv)
        # A'_mu = A_mu + d_mu chi  =>  A'^mu = A^mu + eta^{mu nu} d_nu chi
        return [a0[0] + gc[0], a0[1] - gc[1], a0[2] - gc[2], a0[3] - gc[3]]

    err_lorenz_cond = 0.0
    err_wave_eq = 0.0
    err_gauge_inv = 0.0
    scale_lor = B0_ref / L_ref

    for x in test_points:
        st = fields_from_A(A_lor, x)
        st_g = fields_from_A(A_gauge_shifted, x)
        # d_alpha A^alpha
        divA = float(np.trace(st["dA_up"]))
        err_lorenz_cond = max(err_lorenz_cond, abs(divA) / B0_ref)
        # Box A^beta = eta^{mu nu} d_mu d_nu A^beta
        boxA = np.einsum("mn,bmn->b", ETA, st["ddA_up"])
        err_wave_eq = max(err_wave_eq, float(np.max(np.abs(boxA - MU0 * st["J_up"]))) / scale_lor)
        # Invariancia de F_{mu nu} bajo A_mu -> A_mu + d_mu chi
        err_gauge_inv = max(err_gauge_inv, float(np.max(np.abs(st_g["F_low"] - st["F_low"]))) / B0_ref)

    test2_results = {
        "lorenz_condition_rel_err": err_lorenz_cond,
        "wave_equation_rel_err": err_wave_eq,
        "gauge_invariance_F_rel_err": err_gauge_inv,
    }

    # --- Prueba 3: Covarianza e invariantes de Lorentz bajo boosts 3D arbitrarios ---
    n_hat = np.array([0.48, -0.64, 0.60])
    n_hat = n_hat / np.linalg.norm(n_hat)
    beta_list = [0.3, 0.7, 0.95]

    A_src = families["sourced_gaussian"]
    x0 = test_points[0]
    st0 = fields_from_A(A_src, x0)
    I1_0, I2_0 = lorentz_invariants(st0["F_low"], st0["F_up"], st0["Ft_up"])
    I1_vec_0 = float(np.dot(st0["E"], st0["E"]) / (C_LIGHT * C_LIGHT) - np.dot(st0["B"], st0["B"]))
    I2_vec_0 = float(np.dot(st0["E"], st0["B"]) / C_LIGHT)

    boost_results = []
    max_boost_I1_err = 0.0
    max_boost_I2_err = 0.0
    max_boost_eq_err = 0.0
    max_boost_metric_err = 0.0

    for beta_mag in beta_list:
        bvec = beta_mag * n_hat
        L = lorentz_boost_matrix(bvec)
        L_inv = lorentz_boost_matrix(-bvec)
        # Verificar L^T eta L = eta
        metric_err = float(np.max(np.abs(L.T @ ETA @ L - ETA)))
        # Transformacion de tensores y vectores
        F_up_p = L @ st0["F_up"] @ L.T
        F_low_p = ETA @ F_up_p @ ETA
        Ft_up_p = 0.5 * np.einsum("abcd,cd->ab", EPS_UP, F_low_p)
        J_up_p = L @ st0["J_up"]
        # Transformacion de derivada: d'_a = (L^{-1})^r_a d_r
        dF_up_p = np.einsum("ra,mb,nc,rmn->abc", L_inv, L, L, st0["dF_up"])
        divF_p = np.einsum("aab->b", dF_up_p)
        dFt_up_p = np.einsum("ra,mb,nc,rmn->abc", L_inv, L, L, st0["dFt_up"])
        divFt_p = np.einsum("aab->b", dFt_up_p)

        I1_p, I2_p = lorentz_invariants(F_low_p, F_up_p, Ft_up_p)
        E_p = -C_LIGHT * F_up_p[0, 1:4]
        B_p = np.array([-F_up_p[2, 3], F_up_p[1, 3], -F_up_p[1, 2]])
        I1_vec_p = float(np.dot(E_p, E_p) / (C_LIGHT * C_LIGHT) - np.dot(B_p, B_p))
        I2_vec_p = float(np.dot(E_p, B_p) / C_LIGHT)

        err_I1 = max(abs(I1_p - I1_0), abs(I1_vec_p - I1_vec_0)) / (B0_ref ** 2)
        err_I2 = max(abs(I2_p - I2_0), abs(I2_vec_p - I2_vec_0)) / (B0_ref ** 2)
        scale_p = float(np.max(np.abs(divF_p))) + 1e-30
        err_eq_inhom = float(np.max(np.abs(divF_p - MU0 * J_up_p))) / scale_p
        err_eq_hom = float(np.max(np.abs(divFt_p))) / scale_p

        max_boost_I1_err = max(max_boost_I1_err, err_I1)
        max_boost_I2_err = max(max_boost_I2_err, err_I2)
        max_boost_eq_err = max(max_boost_eq_err, err_eq_inhom, err_eq_hom)
        max_boost_metric_err = max(max_boost_metric_err, metric_err)

        boost_results.append({
            "beta": float(beta_mag),
            "gamma": float(1.0 / math.sqrt(1.0 - beta_mag ** 2)),
            "metric_orthogonality_err": metric_err,
            "I1_rel_err": err_I1,
            "I2_rel_err": err_I2,
            "covariant_inhom_rel_err": err_eq_inhom,
            "covariant_hom_rel_err": err_eq_hom,
            "E_prime_over_cB0": float(np.linalg.norm(E_p) / (C_LIGHT * B0_ref)),
            "B_prime_over_B0": float(np.linalg.norm(B_p) / B0_ref),
        })

    # Barrido fino para grafica (b)
    betas_sweep = np.linspace(0.0, 0.95, 120)
    Ep_sweep = []
    Bp_sweep = []
    I1_sweep = []
    I2_sweep = []
    for bm in betas_sweep:
        L = lorentz_boost_matrix(bm * n_hat)
        Fp = L @ st0["F_up"] @ L.T
        Flp = ETA @ Fp @ ETA
        Ftp = 0.5 * np.einsum("abcd,cd->ab", EPS_UP, Flp)
        i1, i2 = lorentz_invariants(Flp, Fp, Ftp)
        Ep = -C_LIGHT * Fp[0, 1:4]
        Bp = np.array([-Fp[2, 3], Fp[1, 3], -Fp[1, 2]])
        Ep_sweep.append(np.linalg.norm(Ep) / (C_LIGHT * B0_ref))
        Bp_sweep.append(np.linalg.norm(Bp) / B0_ref)
        I1_sweep.append(i1 / (B0_ref ** 2))
        I2_sweep.append(i2 / (B0_ref ** 2))

    # --- Prueba 4: FDTD 1D Yee (Courant S = 0.5 y S = 1.0) ---
    fdtd_s05 = run_fdtd_yee(courant=0.5, n_cells=400, n_periods=1.0)
    fdtd_s10 = run_fdtd_yee(courant=1.0, n_cells=400, n_periods=1.0)

    # Verificar onda plana pura: I1 = I2 = 0
    st_pw = fields_from_A(families["plane_wave"], test_points[0])
    pw_I1, pw_I2 = lorentz_invariants(st_pw["F_low"], st_pw["F_up"], st_pw["Ft_up"])
    pw_I1_norm = abs(pw_I1) / (B0_ref ** 2)
    pw_I2_norm = abs(pw_I2) / (B0_ref ** 2)

    # --- Generacion de figura editorial monocromatica (300 dpi) ---
    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 8.5,
        "axes.edgecolor": "black",
        "axes.linewidth": 0.75,
        "xtick.color": "black",
        "ytick.color": "black",
        "text.color": "black",
    })
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.2), dpi=300)
    fig.patch.set_facecolor("white")

    # Panel (a): Residuos logaritmicos de pruebas tensoriales, calibre, formas y Lorentz
    ax = axes[0, 0]
    labels = [
        "Levi-Civita",
        "Gauss E\n(2→4)",
        "Amp.-Max.\n(2→4)",
        "Gauss B\n(2→4)",
        "Faraday\n(2→4)",
        "Doble dual",
        r"$\mathrm{d}F=0$",
        r"$\mathrm{d}\!\star\!F$",
        r"$\partial_\beta J^\beta$",
        "Lorenz",
        r"Onda $A^\beta$",
        "Calibre",
        r"Boost $I_1,I_2$",
        "Boost ec.",
    ]
    vals = [
        max(lc_err, 1e-16),
        max(max(v["gauss_electric_rel_err"] for v in test1_results.values()), 1e-16),
        max(max(v["ampere_maxwell_rel_err"] for v in test1_results.values()), 1e-16),
        max(max(v["gauss_magnetic_rel_err"] for v in test1_results.values()), 1e-16),
        max(max(v["faraday_rel_err"] for v in test1_results.values()), 1e-16),
        max(max_double_dual, 1e-16),
        max(max_ext_hom, 1e-16),
        max(max_ext_inhom, 1e-16),
        max(max_charge_cons, 1e-16),
        max(err_lorenz_cond, 1e-16),
        max(err_wave_eq, 1e-16),
        max(err_gauge_inv, 1e-16),
        max(max(max_boost_I1_err, max_boost_I2_err), 1e-16),
        max(max_boost_eq_err, 1e-16),
    ]
    xpos = np.arange(len(labels))
    logv = np.log10(vals)
    # Barras desde piso -17 hacia arriba para legibilidad en log (piso 1e-16 para ceros exactos)
    ax.bar(xpos, logv - (-17.0), bottom=-17.0, width=0.68, color="0.32", edgecolor="black", linewidth=0.6)
    ax.axhline(-13.0, color="black", linestyle="--", linewidth=0.8, label="Umbral $10^{-13}$")
    ax.axhline(-16.0, color="0.45", linestyle=":", linewidth=0.7, label="Piso $10^{-16}$ (ceros exactos)")
    raw_vals = [
        lc_err,
        max(v["gauss_electric_rel_err"] for v in test1_results.values()),
        max(v["ampere_maxwell_rel_err"] for v in test1_results.values()),
        max(v["gauss_magnetic_rel_err"] for v in test1_results.values()),
        max(v["faraday_rel_err"] for v in test1_results.values()),
        max_double_dual,
        max_ext_hom,
        max_ext_inhom,
        max_charge_cons,
        err_lorenz_cond,
        err_wave_eq,
        err_gauge_inv,
        max(max_boost_I1_err, max_boost_I2_err),
        max_boost_eq_err,
    ]
    for xi, rv in zip(xpos, raw_vals):
        if rv == 0.0:
            ax.text(xi, -15.88, "0", ha="center", va="bottom", fontsize=5.8, color="black", fontweight="bold")
    ax.set_ylim(-17.0, -9.5)
    ax.set_xticks(xpos)
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=6.5)
    ax.set_ylabel(r"$\log_{10}(\mathrm{residuo\ rel.})$")
    ax.set_title("(a) Residuos exactos: Pruebas 1\u20133", fontsize=9, fontweight="bold")
    ax.grid(axis="y", color="0.82", linewidth=0.5, linestyle=":")
    ax.legend(loc="upper right", fontsize=6.5, frameon=True, edgecolor="0.5", facecolor="white")

    # Panel (b): Transformacion de E, B e invariancia de I1, I2 bajo boost 3D
    ax = axes[0, 1]
    ax.plot(betas_sweep, Ep_sweep, color="black", linestyle="-", linewidth=1.35, label=r"$\|\mathbf{E}'\|/(cB_0)$")
    ax.plot(betas_sweep, Bp_sweep, color="black", linestyle="--", linewidth=1.25, label=r"$\|\mathbf{B}'\|/B_0$")
    ax.plot(betas_sweep, I1_sweep, color="0.35", linestyle="-.", linewidth=1.2, label=r"$I_1'/B_0^2$ (inv.)")
    ax.plot(betas_sweep, I2_sweep, color="0.55", linestyle=":", linewidth=1.3, label=r"$I_2'/B_0^2$ (inv.)")
    # Marcadores en los 3 boosts auditados
    b_pts = [r["beta"] for r in boost_results]
    ax.scatter(b_pts, [r["E_prime_over_cB0"] for r in boost_results], s=26, color="black", zorder=5)
    ax.scatter(b_pts, [r["B_prime_over_B0"] for r in boost_results], s=26, facecolors="white", edgecolors="black", linewidths=0.9, zorder=5)
    ax.set_xlabel(r"Rapidez adimensional $\beta = \|\boldsymbol{\beta}\|$")
    ax.set_ylabel("Magnitud normalizada")
    ax.set_ylim(-0.22, 0.72)
    ax.set_title(r"(b) Boost 3D $\Lambda^\mu{}_\nu(\beta\hat{\mathbf{n}})$ e invariantes $I_1, I_2$", fontsize=9, fontweight="bold")
    ax.grid(color="0.84", linewidth=0.5, linestyle=":")
    ax.legend(loc="upper center", ncol=2, fontsize=6.8, frameon=True, edgecolor="0.5", facecolor="white")

    # Panel (c): Propagacion FDTD Yee (S = 1.0)
    ax = axes[1, 0]
    zL = np.array(fdtd_s10["z_over_L"])
    snap_items = sorted(fdtd_s10["snapshots"].items(), key=lambda kv: int(kv[0]))
    styles_c = [("-", "0.0", 1.25), ("--", "0.35", 1.15), (":", "0.1", 1.35)]
    for idx_s, (_, sdata) in enumerate(snap_items):
        ls, col, lw = styles_c[idx_s]
        lbl = rf"$E_y/E_0$ ($ct/L_{{\mathrm{{dom}}}}={sdata['ct_over_L']:.2f}$)"
        ax.plot(zL, sdata["Ey_over_E0"], linestyle=ls, color=col, linewidth=lw, label=lbl)
    # Superponer -c*Bx/E0 en instante final con marcadores ralos
    last_s = snap_items[-1][1]
    stride = 12
    ax.plot(
        zL[::stride],
        np.array(last_s["minus_cBx_over_E0"])[::stride],
        linestyle="none",
        marker="o",
        markersize=2.8,
        markerfacecolor="white",
        markeredgecolor="black",
        markeredgewidth=0.65,
        label=r"$-cB_x/E_0$ (final)",
    )
    ax.set_xlabel(r"Posición normalizada $z/L_{\mathrm{dom}}$")
    ax.set_ylabel("Campo normalizado")
    ax.set_title("(c) Propagación FDTD (Yee 1D, $S = 1.0$)", fontsize=9, fontweight="bold")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-0.08, 1.38)
    ax.grid(color="0.84", linewidth=0.5, linestyle=":")
    ax.legend(loc="upper center", ncol=2, fontsize=6.2, frameon=True, edgecolor="0.5", facecolor="white")

    # Panel (d): Deriva energetica (escala log) e error de interpolacion escalonada I1 en FDTD
    ax = axes[1, 1]
    e05_log = np.maximum(np.abs(fdtd_s05["energy_rel_hist"]), 1e-17)
    e10_log = np.maximum(np.abs(fdtd_s10["energy_rel_hist"]), 1e-17)
    ax.semilogy(fdtd_s05["t_norm_hist"], e05_log, color="0.35", linestyle="--", linewidth=1.15, label=r"$|\Delta U_{\mathrm{Yee}}|/U_0$, $S=0.5$")
    ax.semilogy(fdtd_s10["t_norm_hist"], e10_log, color="black", linestyle="-", linewidth=1.05, label=r"$|\Delta U_{\mathrm{Yee}}|/U_0$, $S=1.0$")
    ax.semilogy(fdtd_s05["t_norm_hist"], fdtd_s05["inv1_rms_hist"], color="0.5", linestyle=":", linewidth=1.35, label=r"$\mathrm{RMS}(I_1/B_0^2)$ (interp. Yee), $S=0.5$")
    ax.semilogy(fdtd_s10["t_norm_hist"], fdtd_s10["inv1_rms_hist"], color="black", linestyle="-.", linewidth=1.05, label=r"$\mathrm{RMS}(I_1/B_0^2)$ (interp. Yee), $S=1.0$")
    ax.set_xlabel(r"Tiempo adimensional $ct/L_{\mathrm{dom}}$")
    ax.set_ylabel("Magnitud normalizada (log)")
    ax.set_ylim(5e-18, 2e-2)
    ax.set_title("(d) Deriva de Yee e interp. escalonada de $I_1$", fontsize=9, fontweight="bold")
    ax.grid(True, which="major", color="0.84", linewidth=0.5, linestyle=":")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.34), fontsize=6.0, frameon=True, edgecolor="0.5", facecolor="white")

    fig.tight_layout(pad=1.5)
    fig.savefig(out_fig, dpi=300, facecolor="white")
    plt.close(fig)

    # Compactar JSON (sin arreglos pesados de historico para embebido limpio en PDF)
    def compact_fdtd(d: dict) -> dict:
        keep_keys = [
            "courant", "n_cells", "n_steps", "L_domain_m", "dz_m", "dt_s",
            "B0_T", "E0_V_per_m", "max_abs_energy_rel_drift", "final_l2_rel_err",
            "measured_impedance_ohm", "theoretical_Z0_ohm", "impedance_rel_err",
            "max_I1_rms_norm", "I2_exact_zero", "yee_dispersion_vphase_rel_err",
            "fft_mode4_vphase_rel_err",
        ]
        return {k: d[k] for k in keep_keys}

    payload = {
        "metadata": {
            "project": "TATTO-06",
            "engine": "Python (NumPy/Jet2 + Yee 1D FDTD)",
            "signature": "(+1, -1, -1, -1)",
            "epsilon_0123_up": 1,
            "epsilon_0123_low": -1,
            "c_m_per_s": C_LIGHT,
            "mu0_H_per_m": MU0,
            "eps0_F_per_m": EPS0,
            "Z0_ohm": Z0,
            "B0_ref_T": B0_ref,
            "L_ref_m": L_ref,
            "boost_axis_unit": n_hat.tolist(),
        },
        "levi_civita_contraction_err": lc_err,
        "test1_expansion_2_to_4": test1_results,
        "test2_gauge_and_lorenz": test2_results,
        "test3_lorentz_boosts": {
            "reference_point_m": x0.tolist(),
            "I1_ref_T2": I1_0,
            "I2_ref_T2": I2_0,
            "plane_wave_I1_norm": pw_I1_norm,
            "plane_wave_I2_norm": pw_I2_norm,
            "boosts": boost_results,
            "max_metric_err": max_boost_metric_err,
            "max_I1_rel_err": max_boost_I1_err,
            "max_I2_rel_err": max_boost_I2_err,
            "max_covariant_eq_err": max_boost_eq_err,
        },
        "test4_fdtd_yee": {
            "courant_0p5": compact_fdtd(fdtd_s05),
            "courant_1p0": compact_fdtd(fdtd_s10),
        },
        "summary_max_residuals": {
            "max_test1_2_to_4": max_t1_global,
            "max_double_dual": max_double_dual,
            "max_matrix_bijection": max_matrix_match,
            "max_exterior_dF": max_ext_hom,
            "max_exterior_dstarF": max_ext_inhom,
            "max_charge_conservation": max_charge_cons,
            "max_test2_gauge": max(err_lorenz_cond, err_wave_eq, err_gauge_inv),
            "max_test3_lorentz": max(max_boost_I1_err, max_boost_I2_err, max_boost_eq_err),
        },
    }

    with out_json.open("w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print("=== TATTO-06 PYTHON VERIFICATION COMPLETE ===")
    print(json.dumps(payload["summary_max_residuals"], indent=2))
    print(f"FDTD S=0.5: L2={fdtd_s05['final_l2_rel_err']:.3e}, dU/U={fdtd_s05['max_abs_energy_rel_drift']:.3e}, Z_err={fdtd_s05['impedance_rel_err']:.3e}")
    print(f"FDTD S=1.0: L2={fdtd_s10['final_l2_rel_err']:.3e}, dU/U={fdtd_s10['max_abs_energy_rel_drift']:.3e}, Z_err={fdtd_s10['impedance_rel_err']:.3e}")
    print(f"JSON: {out_json}")
    print(f"FIG:  {out_fig}")


if __name__ == "__main__":
    main()
