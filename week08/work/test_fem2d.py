"""Task 0 step 5 and Task 3 tests: P1 triangles with scikit-fem. Run: pytest -q"""
import numpy as np
import pytest

from fem2d import errors, f_source, five_point, poisson, row_of_node, triangle_stiffness, u_exact


def test_triangle_element_matrices():
    K, A = triangle_stiffness([(0, 0), (2, 0), (0, 1)])
    assert A == pytest.approx(1.0)
    assert K == pytest.approx(np.array([[1.25, -0.25, -1], [-0.25, 0.25, 0], [-1, 0, 1]]))
    K, A = triangle_stiffness([(0, 0), (1, 0), (0, 1)])
    assert K == pytest.approx(np.array([[1, -0.5, -0.5], [-0.5, 0.5, 0], [-0.5, 0, 0.5]]))
    rng = np.random.default_rng(5)
    p = rng.uniform(0, 1, (3, 2))
    K, A = triangle_stiffness(p)
    assert np.abs(K.sum(axis=1)).max() < 1e-12              # constants have no gradient
    assert np.allclose(K, K.T)
    lin = p @ np.array([0.3, -1.2]) + 0.7                    # a linear function: energy = A |grad|^2
    assert lin @ K @ lin == pytest.approx(abs(A) * (0.3**2 + 1.2**2), rel=1e-12)


def test_structured_mesh_gives_the_five_point_laplacian():
    m, basis, u, A, b = poisson(4)
    row = dict(row_of_node(A, m, (0.5, 0.5)))
    assert row[(0.5, 0.5)] == pytest.approx(4.0)
    for q in ((0.25, 0.5), (0.75, 0.5), (0.5, 0.25), (0.5, 0.75)):
        assert row[q] == pytest.approx(-1.0)
    assert len(row) == 5                                     # the diagonal neighbours are 0


def test_convergence_with_the_manufactured_solution():
    out = {}
    for N in (8, 16):
        m, basis, u, A, b = poisson(N)
        out[N] = errors(basis, u, m)
        assert m.t.shape[1] == 2 * N * N and basis.N == (N + 1) ** 2
    assert out[8][0] == pytest.approx(1.7836e-2, rel=5e-4)
    assert out[8][1] == pytest.approx(0.53361, rel=5e-4)
    assert out[8][2] == pytest.approx(3.9814e-3, rel=5e-4)
    assert np.log2(out[8][0] / out[16][0]) == pytest.approx(2.0, abs=0.01)
    assert np.log2(out[8][1] / out[16][1]) == pytest.approx(1.0, abs=0.01)


def test_p1_and_five_point_share_the_matrix_not_the_right_hand_side():
    N = 32
    h = 1 / N
    m, basis, u, A, b = poisson(N)
    X, Y, U = five_point(N)
    i = np.rint(m.p[0] * N).astype(int)
    j = np.rint(m.p[1] * N).astype(int)
    inner = (i > 0) & (i < N) & (j > 0) & (j < N)
    # applying the P1 matrix to the five-point solution leaves only the difference of the right-hand sides
    ufd = U[i, j]
    res = (A @ ufd - b)[inner]
    assert np.abs(res - (h * h * f_source(m.p[0], m.p[1]) - b)[inner]).max() < 1e-13
    assert np.abs(b - h * h * f_source(m.p[0], m.p[1]))[inner].max() / h**2 == pytest.approx(1.787e-2, rel=5e-4)
    assert np.abs(ufd - u)[inner].max() == pytest.approx(3.882e-4, rel=5e-4)
    assert np.abs(U - u_exact(X, Y)).max() == pytest.approx(2.802e-4, rel=5e-4)
