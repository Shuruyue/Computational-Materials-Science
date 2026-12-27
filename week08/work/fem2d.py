"""Week 8, Task 0 step 5 and Task 3: P1 triangles with scikit-fem (lecture notes §9.8).

-Laplace u = f on [0, 1]^2 with Dirichlet data on all four sides and the manufactured solution
u = cos(pi x) e^y, f = (pi^2 - 1) cos(pi x) e^y. scikit-fem builds the structured mesh (MeshTri.init_tensor),
assembles the weak forms and solves; errors are integrated with intorder = 4 (Functional). The same problem with
the five-point Laplacian of week 6 (right-hand side h^2 f_i) shows that the stiffness matrices are the same and
only the right-hand sides differ.
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from skfem import Basis, BilinearForm, ElementTriP1, Functional, LinearForm, MeshTri, asm, condense, solve
from skfem.helpers import dot, grad


def triangle_stiffness(p, kappa=1.0):
    """P1 element matrix kappa/(4A) (b_i b_j + c_i c_j), b_i = y_j - y_k, c_i = x_k - x_j (i, j, k cyclic)."""
    p = np.asarray(p, float)
    x, y = p[:, 0], p[:, 1]
    b = np.array([y[1] - y[2], y[2] - y[0], y[0] - y[1]])
    c = np.array([x[2] - x[1], x[0] - x[2], x[1] - x[0]])
    A = 0.5 * abs(b[0] * c[1] - b[1] * c[0])            # either vertex order
    return kappa / (4 * A) * (np.outer(b, b) + np.outer(c, c)), A


def u_exact(x, y):
    return np.cos(np.pi * x) * np.exp(y)


def grad_exact(x, y):
    return -np.pi * np.sin(np.pi * x) * np.exp(y), np.cos(np.pi * x) * np.exp(y)


def f_source(x, y):
    return (np.pi**2 - 1) * np.cos(np.pi * x) * np.exp(y)


@BilinearForm
def laplace(u, v, w):
    return dot(grad(u), grad(v))


@LinearForm
def load(v, w):
    x, y = w.x
    return f_source(x, y) * v


@Functional
def l2_error(w):
    x, y = w.x
    return (w.uh - u_exact(x, y)) ** 2


@Functional
def h1_error(w):
    x, y = w.x
    gx, gy = grad_exact(x, y)
    return (w.uh.grad[0] - gx) ** 2 + (w.uh.grad[1] - gy) ** 2


def mesh(N):
    s = np.linspace(0, 1, N + 1)
    return MeshTri.init_tensor(s, s)


def poisson(N):
    """Returns (mesh, basis, nodal solution, stiffness A, load b) for the manufactured problem."""
    m = mesh(N)
    basis = Basis(m, ElementTriP1(), intorder=4)
    A = asm(laplace, basis)
    b = asm(load, basis)
    D = basis.get_dofs().all()
    u = np.zeros(basis.N)
    u[D] = u_exact(m.p[0, D], m.p[1, D])
    u = solve(*condense(A, b, x=u, D=D))
    return m, basis, u, A, b


def errors(basis, u, m):
    uh = basis.interpolate(u)
    l2 = np.sqrt(l2_error.assemble(basis, uh=uh))
    h1 = np.sqrt(h1_error.assemble(basis, uh=uh))
    nodal = np.abs(u - u_exact(m.p[0], m.p[1])).max()
    return l2, h1, nodal


def row_of_node(A, m, point):
    """The non-zero entries of the stiffness row of the node at `point`, with the coordinates of their nodes."""
    i = int(np.argmin(np.hypot(m.p[0] - point[0], m.p[1] - point[1])))
    row = A.tocsr()[i]
    return [(tuple(np.round(m.p[:, j], 12)), float(v)) for j, v in zip(row.indices, row.data) if abs(v) > 1e-14]


def five_point(N):
    """The five-point Laplacian on the interior nodes, right-hand side h^2 f_i, exact Dirichlet values on the boundary.
    Returns the (N + 1) x (N + 1) nodal array (index [i, j] = point (x_i, y_j))."""
    h = 1.0 / N
    s = np.linspace(0, 1, N + 1)
    X, Y = np.meshgrid(s, s, indexing="ij")
    U = u_exact(X, Y)                               # boundary values (interior overwritten)
    n = N - 1
    I = sp.identity(n, format="csr")
    T = sp.diags([-np.ones(n - 1), 4 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1], format="csr")
    S = sp.diags([-np.ones(n - 1), -np.ones(n - 1)], [-1, 1], format="csr")
    A = sp.kron(I, T) + sp.kron(S, I)                # index k = i * n + j (i along x, j along y)
    rhs = h * h * f_source(X[1:-1, 1:-1], Y[1:-1, 1:-1])
    rhs[0, :] += U[0, 1:-1]
    rhs[-1, :] += U[-1, 1:-1]
    rhs[:, 0] += U[1:-1, 0]
    rhs[:, -1] += U[1:-1, -1]
    U[1:-1, 1:-1] = spsolve(A.tocsc(), rhs.ravel()).reshape(n, n)
    return X, Y, U
