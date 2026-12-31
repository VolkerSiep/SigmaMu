import numpy as np
from numpy.testing import assert_allclose
from pytest import approx, mark, raises
from scipy.sparse import block_diag, csr_array, eye_array, vstack

from simu import NumericHandler, SimulationSolver, analyse_system
from simu.core.solver.analysis import _analyse_matrix
from simu.core.utilities.errors import NonSquareSystem
from simu.examples.material_factory import ch4_ideal_gas
from simu.examples.material_model import Source


class MissingFlow(Source):
    def define(self):
        src = self.materials.create_flow("source", ch4_ideal_gas)
        self.residuals.add("T", self.parameters["T"] - src["T"], "K")
        self.residuals.add("p", self.parameters["p"] - src["p"], "bar")


class DuplicateTemperature(Source):
    def define(self):
        super().define()
        self.residuals.add("copy", self.residuals["T"].value, "K")


class SingularSource(MissingFlow):
    def define(self):
        super().define()
        self.residuals.add("copy", self.residuals["T"].value, "K")


@mark.parametrize("sparse", [False, True])
@mark.parametrize("model, rank, free, dependent", [
    (Source, 3, 0, 0),
    (MissingFlow, 2, 1, 0),
    (DuplicateTemperature, 3, 0, 1),
    (SingularSource, 2, 1, 1)
])
def test_system(model, rank, free, dependent, sparse):
    numeric = NumericHandler(model.top())
    before = numeric.export_state()
    report = analyse_system(numeric, sparse=sparse)
    assert numeric.export_state() == before
    assert report.rank == rank
    assert report.state_nullity == free
    assert report.residual_nullity == dependent
    assert sum(report.state_weights.values()) == approx(free)
    assert sum(report.residual_weights.values()) == approx(dependent)
    if free:
        assert report.state_weights["source/x_002"] == approx(1)
    if dependent:
        assert report.residual_weights["T"] == approx(0.5)
        assert report.residual_weights["copy"] == approx(0.5)
        assert report.residual_weights["p"] == approx(0)
    if free != dependent:
        with raises(NonSquareSystem):
            SimulationSolver(numeric)


@mark.parametrize("sparse", [False, True])
@mark.parametrize("shape", [(0, 0), (0, 3), (4, 0), (2, 5)])
def test_zero_system(shape: tuple[int, int], sparse: bool):
    rank, left, right = _analyse_matrix(csr_array(shape), None, sparse)
    assert rank == 0
    assert_allclose(left, np.ones(shape[0]))
    assert_allclose(right, np.ones(shape[1]))


def test_unconstrained_flow():
    class UnconnectedSource(Source):
        def define(self):
            self.materials.create_flow("source", ch4_ideal_gas)

    report = analyse_system(NumericHandler(UnconnectedSource.top()))
    assert report.rank == 0
    assert report.state_nullity == 3
    assert set(report.state_weights.values()) == {1.}
    assert report.residual_weights == {}


@mark.parametrize("sparse", [False, True])
def test_multiple_dependencies(sparse: bool):
    matrix = csr_array(np.kron(np.eye(5), [[1., 2.], [1., 2.]]))
    rank, left, right = _analyse_matrix(matrix, None, sparse)
    assert rank == 5
    assert_allclose(left, np.full(10, 0.5))
    assert_allclose(right, np.tile([0.8, 0.2], 5))


def test_sparse_rectangular_system_with_multiple_dependencies():
    # Large enough to preclude a dense retry, with more than six null modes.
    block = csr_array([[1., 2.], [1., 2.]])
    matrix = block_diag([eye_array(1024)] + [block] * 5, format="csr")
    matrix = vstack([matrix, matrix[[0]]], format="csr")
    rank, left, right = _analyse_matrix(matrix, None, True)
    assert rank == 1029
    assert_allclose(left[[0, -1]], 0.5)
    assert_allclose(left[1024:-1], 0.5)
    assert_allclose(right[1024:], np.tile([0.8, 0.2], 5))
    assert_allclose(left[1:1024], 0, atol=1.e-12)
    assert_allclose(right[:1024], 0, atol=1.e-12)


def test_large_sparse_system_does_not_silently_switch_to_dense():
    matrix = eye_array(12000, 100, format="csr")
    with raises(np.linalg.LinAlgError, match="sparse=False"):
        _analyse_matrix(matrix, None, True)


@mark.parametrize("sparse", [False, True])
def test_single_equation(sparse):
    rank, left, right = _analyse_matrix(csr_array([[3., 4.]]), None, sparse)
    assert rank == 1
    assert_allclose(left, [0])
    assert_allclose(right, [0.64, 0.36])


@mark.parametrize("sparse", [False, True])
def test_relative_tolerance(sparse):
    matrix = csr_array(np.diag([1.e8, 1.e2, 1.]))
    assert _analyse_matrix(matrix, None, sparse)[0] == 3
    rank, left, right = _analyse_matrix(matrix, 1.e-7, sparse)
    assert rank == 2
    assert_allclose(left, [0, 0, 1], atol=1.e-12)
    assert_allclose(right, [0, 0, 1], atol=1.e-12)


def test_invalid_input():
    with raises(ValueError, match="finite"):
        _analyse_matrix(csr_array([[np.nan]]), None, False)
    with raises(ValueError, match="rel_tol"):
        analyse_system(NumericHandler(Source.top()), rel_tol=-1)
