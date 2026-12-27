# Copyright (c) 2026 D. Nguyen Kien. Part of AdaptOSOP, released under the MIT License (see LICENSE).
"""Topology optimization coupled with heat conduction, thermal stress and geometrically
nonlinear (hyperelastic) analysis.

A ``CoupledPhysics`` attached to a TopologyProblem replaces the linear static analysis of the
gradient-based optimizer (adaptosop.opt.gradient) by one of:

``heat``            steady conduction K_T(x) T = q with the conductivity
                    k(x) = k (kmin + (1 - kmin) x^p). Response ``thermal_compliance``
                    C = q^T T (the heat-sink problem: minimum mean temperature).
``thermal_stress``  static analysis with the mechanical loads plus the thermal strain
                    alpha (T - T_ref): K(x) u = F + F_th(x, T). The temperature is uniform
                    (``temperature``) or solved by conduction on the same design, so the
                    design changes both the stiffness, the thermal load and the temperature.
                    Response ``compliance`` c = (F + F_th)^T u; ``thermal_compliance`` as for
                    ``heat`` when the temperature is solved.
``hyperelastic``    large-deformation (total Lagrangian, neo-Hookean) analysis; response
                    ``compliance`` is the end compliance c = F^T u at the full load.

Interpolations (x: physical density):

* stiffness E(x) = E (Emin + (1 - Emin) x^p), conductivity k(x) = k (kmin + (1 - kmin) x^p);
* thermal stress coefficient E alpha (Emin + (1 - Emin) x^p_th), p_th = ``penal_th``
  (default p): the thermal load of an element scales with its stiffness;
* hyperelastic: the energy interpolation of Wang, Lazarov, Sigmund & Jensen (2014): an
  element with density x stores E(x) [W_NL(g u) - W_L(g u) + W_L(u)], where W_L is the linear
  strain energy and g(x) a smoothed step (g = 1 for solid, 0 for void, threshold x0 = 0.1;
  Wang et al. use 0.01, but filtered designs keep many soft elements just above it, which then
  distort until Newton fails).
  Void elements are therefore linear elastic and cannot invert, which keeps Newton's method
  converging when the soft regions deform a lot.

Sensitivities (adjoint, exact for the discretized problem; checked against finite
differences in the tests):

* heat: dC/dx_e = -lambda_e^T dK_T,e T_e, with K_T lambda = q (lambda = T when the fixed
  temperatures are zero);
* thermal stress: dc/dx_e = 2 u_e^T dF_e - u_e^T dK_e u_e - mu_e^T dK_T,e T_e, with
  K_T mu = 2 (dF_th/dT)^T u (the last term only when the temperature is solved);
* hyperelastic: dc/dx_e = -lambda_e^T df_int,e/dx_e with K_tangent lambda = F.

J2 plasticity (path-dependent) and transient analyses are not coupled with the optimization.

References: T. Gao, W. Zhang, Struct. Multidisc. Optim. 42 (2010) 725–738 (thermoelastic
compliance); A. Gersborg-Hansen, M.P. Bendsøe, O. Sigmund, Struct. Multidisc. Optim. 31 (2006)
251–259 (heat conduction); T. Buhl, C.B.W. Pedersen, O. Sigmund, Struct. Multidisc. Optim. 19
(2000) 93–104; F. Wang, B.S. Lazarov, O. Sigmund, J.S. Jensen, Comput. Methods Appl. Mech.
Engrg. 276 (2014) 453–472 (geometrically nonlinear topology optimization).
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

from ..fem.elements import _B_from_grads, element_dofs, quadrature, reference_shape, shape_gradients
from ..fem.linsolve import LinearSolver
from ..fem.nonlinear import NonlinearOptions, _assemble, _Hyperelastic
from ..fem.solver import Assembler
from ..fem.thermal import Convection, ThermalCase, _fixed, conductivity_matrices, thermal_boundary
from .topology import LoadStates

KINDS = ("heat", "thermal_stress", "hyperelastic")
# responses each kind provides (volume is always available)
RESPONSES = {"heat": {"thermal_compliance"}, "thermal_stress": {"compliance", "thermal_compliance"},
             "hyperelastic": {"compliance"}}


@dataclass
class CoupledPhysics:
    """Analysis that replaces linear statics in a topology optimization (see module doc)."""

    kind: str
    thermal: ThermalCase | None = None      # heat; thermal_stress without a uniform temperature
    temperature: float | None = None        # thermal_stress: uniform temperature (no conduction)
    T_ref: float = 0.0                      # thermal_stress: stress-free temperature
    nonlinear: NonlinearOptions | None = None   # hyperelastic: load steps and Newton controls
    x0: float = 0.1                         # hyperelastic: density threshold of the interpolation
    beta0: float = 500.0                    # hyperelastic: sharpness of the threshold

    def __post_init__(self):
        if self.kind not in KINDS:
            raise ValueError(f"coupled physics must be one of {KINDS}")
        if self.kind == "heat" and self.thermal is None:
            raise ValueError("heat conduction needs a ThermalCase")
        if self.kind == "thermal_stress" and (self.thermal is None) == (self.temperature is None):
            raise ValueError("thermal_stress needs either a ThermalCase (conduction) or a uniform temperature")

    @property
    def responses(self) -> set:
        r = set(RESPONSES[self.kind])
        if self.kind == "thermal_stress" and self.thermal is None:
            r.discard("thermal_compliance")
        return r


def _quad(a, K, b):
    return np.einsum("ei,eij,ej->e", a, K, b, optimize=True)


class HeatModel:
    """Design-dependent steady conduction: thermal compliance and adjoint terms."""

    def __init__(self, problem, case: ThermalCase, penal: float, kmin: float):
        mesh, mat = problem.mesh, problem.material
        self.mesh, self.p, self.kmin = mesh, penal, kmin
        self.Ke0 = conductivity_matrices(mesh, mat)
        self.H, self.q = thermal_boundary(mesh, mat, case)
        self.fixed, self.vals = _fixed(mesh, case)
        if len(self.fixed) == 0 and not any(isinstance(ld, Convection) for ld in case.loads):
            raise ValueError("steady conduction needs a fixed temperature or a convection boundary")
        el = mesh.elements
        n = el.shape[1]
        self.rows = np.repeat(el, n, axis=1).ravel()
        self.cols = np.tile(el, (1, n)).ravel()
        self.solver = LinearSolver()

    def interp(self, xp):
        return self.kmin + (1 - self.kmin) * xp ** self.p, self.p * (1 - self.kmin) * xp ** (self.p - 1)

    def K(self, xp):
        k, _ = self.interp(xp)
        nn = self.mesh.n_nodes
        Kc = sp.coo_matrix(((k[:, None, None] * self.Ke0).ravel(), (self.rows, self.cols)), shape=(nn, nn)).tocsr()
        return (Kc + self.H).tocsr()

    def solve(self, xp):
        K = self.K(xp)
        T = self.solver.solve(K, self.q, self.fixed, self.vals, slot="T")
        return K, T

    def adjoint_term(self, K, xp, T, g):
        """-mu_e^T dK_T,e/dx_e T_e with K_T mu = g on the free nodes (mu = 0 at fixed ones)."""
        mu = self.solver.solve(K, g, self.fixed, np.zeros(len(self.fixed)), slot="adj")
        el = self.mesh.elements
        return -self.interp(xp)[1] * _quad(mu[el], self.Ke0, T[el])

    def evaluate(self, xp) -> dict:
        K, T = self.solve(xp)
        C = float(self.q @ T)
        el = self.mesh.elements
        if np.any(self.vals != 0):
            dC = self.adjoint_term(K, xp, T, self.q)
        else:                                   # self-adjoint: lambda = T
            dC = -self.interp(xp)[1] * _quad(T[el], self.Ke0, T[el])
        return {"thermal_compliance": C, "dthermal_compliance": dC, "T": T, "_K_T": K}


class ThermoelasticModel:
    """Compliance under mechanical and design-dependent thermal loads."""

    def __init__(self, problem, physics: CoupledPhysics, penal: float, Emin: float, penal_th: float,
                 kmin: float):
        mesh, mat = problem.mesh, problem.material
        if mesh.etype == "bar2":
            raise ValueError("thermal stress optimization needs continuum elements")
        self.mesh, self.phys = mesh, physics
        self.p, self.pth, self.Emin = penal, penal_th, Emin
        self.asm = Assembler(mesh, mat)
        self.loads = LoadStates(problem)
        self.heat = HeatModel(problem, physics.thermal, penal, kmin) if physics.thermal is not None else None
        # G_e (nedof, nen): thermal nodal forces of a unit temperature rise at each node
        pts, wts = quadrature(mesh.etype, "stiffness")
        dN, w = shape_gradients(mesh, points=(pts, wts))
        B = _B_from_grads(dN)
        N, _ = reference_shape(mesh.etype, pts)
        sig = mat.D(mesh.dim) @ mat.thermal_strain(mesh.dim)
        t = mat.thickness if mesh.dim == 2 else 1.0
        self.G = t * np.einsum("eg,egsi,s,gn->ein", w, B, sig, N, optimize=True)
        self.edofs = element_dofs(mesh)
        if not np.any(sig):
            raise ValueError("material.alpha is 0: there is no thermal load")

    def evaluate(self, xp) -> dict:
        o = self
        s = o.Emin + (1 - o.Emin) * xp ** o.p
        ds = o.p * (1 - o.Emin) * xp ** (o.p - 1)
        sth = o.Emin + (1 - o.Emin) * xp ** o.pth
        dsth = o.pth * (1 - o.Emin) * xp ** (o.pth - 1)
        out = {}
        el = o.mesh.elements
        if o.heat is not None:
            r = o.heat.evaluate(xp)
            T, KT = r["T"], r["_K_T"]
            out.update(thermal_compliance=r["thermal_compliance"], dthermal_compliance=r["dthermal_compliance"],
                       T=T)
        else:
            T = np.full(o.mesh.n_nodes, float(o.phys.temperature))
        fth0 = np.einsum("ein,en->ei", o.G, T[el] - o.phys.T_ref)          # unit-interpolation forces
        Fth = np.zeros(o.mesh.n_dofs)
        np.add.at(Fth, o.edofs, sth[:, None] * fth0)
        K = o.asm.K(s)
        c, dc, gT, us = 0.0, np.zeros(len(xp)), np.zeros(o.mesh.n_nodes), []
        for k, (w, F, fixed, vals) in enumerate(o.loads.cases):
            Ft = F + Fth
            u = o.loads.solver.solve(K, Ft, fixed, vals, slot=k)
            ue = u[o.edofs]
            c += w * float(Ft @ u)
            dc += w * (2.0 * dsth * np.einsum("ei,ei->e", ue, fth0) - ds * _quad(ue, o.asm.Ke0, ue))
            if o.heat is not None:
                np.add.at(gT, el, 2.0 * w * sth[:, None] * np.einsum("ein,ei->en", o.G, ue))
            us.append(u)
        if o.heat is not None:
            dc += o.heat.adjoint_term(KT, xp, T, gT)
        out.update(compliance=c, dcompliance=dc, u=us)
        return out


class TangentSolver:
    """Solves with the tangent matrix of the nonlinear analysis, which is symmetric but can be
    indefinite (compressed members near a limit point) and very ill-conditioned (void elements):
    MKL PARDISO with the general LU factorization (mtype 11; the ordering is computed once for
    the sparsity pattern) when pypardiso is installed, otherwise SuperLU. Cholesky-type solvers
    and CG fail on such matrices, and PARDISO's symmetric indefinite mode (mtype -2, perturbed
    pivots) returned corrections with 35% error on a design with void regions. The factor of
    the latest matrix is reused (adjoint solve)."""

    def __init__(self):
        from ..fem.solver import _pardiso
        self.pardiso = None
        if _pardiso():
            from ..fem.linsolve import _Pardiso
            self.pardiso = _Pardiso(mtype=11)
        self._key = None
        self._lu = None

    def solve(self, K, F, fixed, vals):
        n = K.shape[0]
        mask = np.ones(n, bool)
        mask[fixed] = False
        free = np.flatnonzero(mask)
        u = np.zeros(n)
        u[fixed] = vals
        key = (id(K), len(fixed))
        if key != self._key:
            Kf = K.tocsr()[free]
            Kff = Kf[:, free].tocsr()
            Kff.sort_indices()
            self._Kfx = Kf[:, fixed]
            if self.pardiso is not None:
                self.pardiso.factor(Kff)
            else:
                import scipy.sparse.linalg as spla
                self._lu = spla.splu(Kff.tocsc())
            self._key, self._K = key, K
        rhs = F[free] - self._Kfx @ np.asarray(vals, float)
        u[free] = self.pardiso.solve(rhs) if self.pardiso is not None else self._lu.solve(rhs)
        return u


class HyperelasticModel:
    """End compliance of a geometrically nonlinear (neo-Hookean) structure."""

    def __init__(self, problem, physics: CoupledPhysics, penal: float, Emin: float):
        mesh = problem.mesh
        self.mesh, self.phys = mesh, physics
        self.p, self.Emin = penal, Emin
        self.opts = physics.nonlinear or NonlinearOptions(n_steps=5)
        self.h = _Hyperelastic(mesh, problem.material)
        self.edofs = self.h.edofs
        nd = self.edofs.shape[1]
        _, self.KL = self.h.element_terms(np.zeros((mesh.n_elements, nd)))   # linear (small-strain) stiffness
        self.loads = LoadStates(problem)
        self.tangent = TangentSolver()
        self._u = [None] * len(self.loads.cases)
        self.newton_iterations = []
        self.scale = 1.0                 # load factor of the analysis (continuation, see `continuation`)
        self.reduced = False             # set when an evaluation had to lower the load factor
        self.strict = False              # set by the optimizer: fail instead of lowering the load factor

    def max_load_factor(self, xp, n: int = 20) -> float:
        """Largest load factor (<= 1, relative to the full load) reached by load stepping from
        zero on the design xp."""
        errors = (FloatingPointError, np.linalg.LinAlgError, RuntimeError)
        best = 1.0
        for w, F, fixed, vals in self.loads.cases:
            u, lam, cuts = np.zeros(self.mesh.n_dofs), 0.0, 0
            queue = list(np.linspace(0, 1, n + 1)[1:])
            while queue:
                try:
                    u, _ = self._newton(xp, F, fixed, vals, u, queue[0])
                    lam = queue.pop(0)
                except errors:
                    cuts += 1
                    if cuts > 3:
                        break
                    queue.insert(0, 0.5 * (lam + queue[0]))
            best = min(best, lam if queue else 1.0)
        return best

    def continuation(self, xp) -> bool:
        """Load continuation between the outer loops of the optimizer: a gray initial design is
        much softer than the final one and may not carry the full load. The load factor is set
        to 0.8 of the largest load factor the current design carries, at most twice the previous
        one, and becomes 1 as soon as the design carries the full load. It then stays 1: the
        optimizer steps back from trial designs without an equilibrium at the full load (an
        evaluation lowers it only when the accepted design itself has none). Returns True when it changed."""
        old = self.scale
        if old >= 1.0:
            return False
        lam = self.max_load_factor(xp)
        new = 1.0 if lam >= 1.0 else max(min(0.8 * lam, 2.0 * old if old < 1.0 else 1.0), 1e-3)
        self.scale = new
        if new != old:
            self._u = [None] * len(self.loads.cases)
        return new != old

    def gamma(self, xp):
        b, x0 = self.phys.beta0, self.phys.x0
        den = np.tanh(b * x0) + np.tanh(b * (1 - x0))
        g = (np.tanh(b * x0) + np.tanh(b * (xp - x0))) / den
        dg = b * (1 - np.tanh(b * (xp - x0)) ** 2) / den
        return g, dg

    def element_terms(self, u, xp):
        ue = u[self.edofs]
        s = self.Emin + (1 - self.Emin) * xp ** self.p
        g, _ = self.gamma(xp)
        fN, KN = self.h.element_terms(g[:, None] * ue)
        KLu = np.einsum("eij,ej->ei", self.KL, ue)
        g2 = (g * g)[:, None]
        fe = s[:, None] * (g[:, None] * fN + (1 - g2) * KLu)
        Ke = s[:, None, None] * (g2[..., None] * KN + (1 - g2)[..., None] * self.KL)
        return fe, Ke, (ue, fN, KN, KLu)

    def _newton(self, xp, F, fixed, vals, u, lam):
        mesh, o = self.mesh, self.opts
        u = u.copy()
        u[fixed] = lam * vals
        free = np.setdiff1d(np.arange(mesh.n_dofs), fixed)
        ref = max(np.linalg.norm(lam * F[free]), 1e-30)
        for it in range(o.max_iter):
            fe, Ke, _ = self.element_terms(u, xp)
            fint, K = _assemble(mesh, self.edofs, fe, Ke)
            res = fint - lam * F
            if np.linalg.norm(res[free]) <= o.tol * max(ref, np.linalg.norm(fint[free])) and it > 0:
                return u, it
            du = self.tangent.solve(K, -res, fixed, np.zeros(len(fixed)))
            if not np.all(np.isfinite(du)):
                raise FloatingPointError("non-finite Newton correction")
            u = u + du
            # round-off floor of the residual (tiny loads, very soft void): converged when the
            # correction no longer changes the solution
            if it > 0 and np.linalg.norm(du) <= 1e-12 * max(np.linalg.norm(u), 1e-300):
                return u, it + 1
        raise RuntimeError("Newton iterations did not converge")

    def _equilibrium(self, k, xp, F, fixed, vals):
        """Full-load equilibrium: Newton from the previous design's solution, else load stepping
        from zero with step halving."""
        errors = (FloatingPointError, np.linalg.LinAlgError, RuntimeError)
        if self._u[k] is not None:
            try:
                u, it = self._newton(xp, F, fixed, vals, self._u[k], 1.0)
                self.newton_iterations.append(it)
                return u
            except errors:
                if self.strict:     # a trial step of the optimizer: it steps back instead
                    raise RuntimeError("no equilibrium at the full load near the previous design")
        u, lam, total = np.zeros(self.mesh.n_dofs), 0.0, 0
        queue = list(np.linspace(0, 1, self.opts.n_steps + 1)[1:])
        cuts = 0
        while queue:
            try:
                u, it = self._newton(xp, F, fixed, vals, u, queue[0])
                lam = queue.pop(0)
                total += it
            except errors:
                cuts += 1
                if cuts > self.opts.max_cuts:
                    raise RuntimeError(f"nonlinear analysis did not converge (load factor {queue[0]:.4g} "
                                       f"after {self.opts.max_cuts} step cuts)")
                queue.insert(0, 0.5 * (lam + queue[0]))
        self.newton_iterations.append(total)
        return u

    def evaluate(self, xp) -> dict:
        s = self.Emin + (1 - self.Emin) * xp ** self.p
        ds = self.p * (1 - self.Emin) * xp ** (self.p - 1)
        g, dg = self.gamma(xp)
        c, dc, us = 0.0, np.zeros(len(xp)), []
        try:
            u_all = [self._equilibrium(k, xp, self.scale * F, fixed, self.scale * vals)
                     for k, (w, F, fixed, vals) in enumerate(self.loads.cases)]
        except RuntimeError:
            if self.strict:
                raise
            # a trial design of the optimizer cannot carry the current load: lower the load
            # factor (the optimizer rescales its functions after this outer loop)
            lam = min(self.max_load_factor(xp), self.scale)
            if lam <= 1e-3:
                raise
            self.scale = 0.8 * lam
            self.reduced = True
            self._u = [None] * len(self.loads.cases)
            return self.evaluate(xp)
        for k, (w, F, fixed, vals) in enumerate(self.loads.cases):
            F = self.scale * F
            u = u_all[k]
            self._u[k] = u
            fe, Ke, (ue, fN, KN, KLu) = self.element_terms(u, xp)
            _, K = _assemble(self.mesh, self.edofs, fe, Ke)
            lam = self.tangent.solve(K, F, fixed, np.zeros(len(fixed)))
            # d f_int,e / d x_e
            g_ = g[:, None]
            dfe = (ds[:, None] * (g_ * fN + (1 - g_ ** 2) * KLu)
                   + (s * dg)[:, None] * (fN + g_ * np.einsum("eij,ej->ei", KN, ue) - 2 * g_ * KLu))
            c += w * float(F @ u)
            dc += -w * np.einsum("ei,ei->e", lam[self.edofs], dfe)
            us.append(u)
        return {"compliance": c, "dcompliance": dc, "u": us, "load_factor": self.scale}


def make_model(problem, opts):
    """The coupled model of a TopologyProblem with ``physics`` for NLPOptions ``opts``."""
    ph = problem.physics
    pth = opts.penal if opts.penal_th is None else opts.penal_th
    if ph.kind == "heat":
        return HeatModel(problem, ph.thermal, opts.penal, opts.kmin)
    if ph.kind == "thermal_stress":
        return ThermoelasticModel(problem, ph, opts.penal, opts.Emin, pth, opts.kmin)
    return HyperelasticModel(problem, ph, opts.penal, opts.Emin)
