"""Local degrees of freedom and dependencies of a process model."""
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import block_array, csr_array, eye_array
from scipy.sparse.linalg import ArpackError, LinearOperator, splu, svds

from ..numeric import NumericHandler
from ..numeric.keys import NHKeys
from ..utilities.qfunction import QFunction
from ..utilities.quantity import jacobian
from .linear import scale_system


MAX_DENSE_ANALYSIS = 1_000_000

@dataclass
class SystemAnalysis:
    """Local rank and participation in the two null spaces of the Jacobian."""
    rank: int
    """Numerical rank of the system matrix."""
    state_weights: Mapping[str, float]
    """Participation of each state in unconstrained directions."""
    residual_weights: Mapping[str, float]
    """Participation of each residual in linear dependencies."""

    @property
    def state_nullity(self) -> int:
        """Number of independent state directions left unconstrained."""
        return len(self.state_weights) - self.rank

    @property
    def residual_nullity(self) -> int:
        """Number of independent dependencies among the residuals."""
        return len(self.residual_weights) - self.rank

    def state_candidates(self, threshold=1e-7) -> Mapping[str, float]:
        return {n: v for n, v in self.state_weights.items() if v > threshold}

    def residual_candidates(self, threshold=1e-7) -> Mapping[str, float]:
        return {n: v for n, v in self.residual_weights.items() if v > threshold}



def analyse_system(
        model: NumericHandler, *,
        rel_tol: float | None = None,
        sparse: bool = False,
        scale: bool = True
) -> SystemAnalysis:
    """Analyze the normalized residual Jacobian at the model's initial state.

    This does not construct a solver or change the model. It can therefore
    also be used for non-square models.

    :param model: Numeric handler of the model to inspect.
    :param rel_tol: Singular values at or below this fraction of the largest
        singular value count as zero. Defaults to machine precision times
        the larger matrix dimension.
    :param sparse: Use a partial SVD with sparse factorization. Intended
        for large systems with few dependencies or free directions.
    :param scale: Scale the rows and columns of the system iteratively to
        normalize column and row norms, hereby compensating the effect of
        uneven variable and residual scaling.
    :return: Numerical rank and named weights in descending order. Weights
        are the diagonal entries of the orthogonal null space projectors.
        They lie between zero and one and sum to the respective nullity.
    """
    states = model.vector_arg_names(NHKeys.STATES)
    residuals = model.vector_res_names(NHKeys.RESIDUALS)
    if states and residuals:
        x = model.sym_args[NHKeys.VECTORS][NHKeys.STATES]
        r = model.sym_res[NHKeys.VECTORS][NHKeys.RESIDUALS]
        function = QFunction(model.sym_args, {"jac": jacobian(r, x)})
        matrix = csr_array(function(model.arguments)["jac"].m.sparse())
        if scale:
            matrix = scale_system(matrix)[0]
    else:
        matrix = csr_array((len(residuals), len(states)))
    rank, left, right = _analyse_matrix(matrix, rel_tol, sparse)

    def weights(names: Sequence[str], values: NDArray) -> dict[str, float]:
        pairs = zip(names, map(float, values), strict=True)
        return dict(sorted(pairs, key=lambda pair: -pair[1]))

    return SystemAnalysis(
        rank, weights(states, right), weights(residuals, left)
    )


def _analyse_matrix(
        matrix: csr_array, rel_tol: float | None, sparse: bool
) -> tuple[int, NDArray, NDArray]:
    m, n = matrix.shape
    if rel_tol is not None and not 0 < rel_tol < 1:
        raise ValueError("rel_tol must be between zero and one")
    if not np.isfinite(matrix.data).all():
        raise ValueError("The system matrix contains non-finite values")
    if not matrix.data.any():
        return 0, np.ones(m), np.ones(n)

    if rel_tol is None:
        rel_tol = max(m, n) * np.finfo(float).eps
    matrix = matrix.astype(float, copy=True)
    matrix.data /= np.max(np.abs(matrix.data))
    if sparse and min(m, n) > 1:
        try:
            return _sparse_analysis(matrix, rel_tol)
        except (ArpackError, np.linalg.LinAlgError):
            # A repeated singular value can exhaust the iterative search.
            # Limit automatic dense retries to 8 MB of matrix entries.
            if m * n > MAX_DENSE_ANALYSIS:
                raise

    u, s, vh = np.linalg.svd(matrix.toarray(), full_matrices=False)
    rank = int(np.count_nonzero(s > rel_tol * s[0]))

    def complement(basis: NDArray) -> NDArray:
        # The thin SVD omits the extra null vectors of a rectangular matrix.
        # Subtract the range projector from the identity instead.
        if len(basis) == rank:
            return np.zeros(rank)
        return np.clip(1 - np.sum(basis[:, :rank] ** 2, axis=1), 0, 1)

    return rank, complement(u), complement(vh.T)


def _sparse_analysis(
        matrix: csr_array, rtol: float
) -> tuple[int, NDArray, NDArray]:
    m, n = matrix.shape
    # Start with at least the structural nullity plus a nonzero mode.
    k = min(m + n - 1, max(6, abs(m - n) + 1))
    max_vectors = max(6, m * n // (m + n))
    if k > max_vectors:
        raise np.linalg.LinAlgError(
            "A thin SVD is cheaper for this shape. Use sparse=False."
        )
    # Only the scale of the rank threshold needs estimating here.
    largest, = svds(
        matrix, k=1, tol=1.e-3, return_singular_vectors=False, rng=0
    )
    tol = rtol * largest
    # The square of this symmetric block matrix has diagonal blocks
    # J J.T + tol**2 I and J.T J + tol**2 I. Its inverse has singular
    # values 1 / hypot(s, tol), including the extra rectangular null modes.
    # Work with the largest of these via sparse solves, without forming
    # either normal matrix or an explicit inverse.
    block = block_array([
        [tol * eye_array(m), matrix],
        [matrix.T, -tol * eye_array(n)]
    ], format="csc")
    lu = splu(block)
    inverse = LinearOperator(
        block.shape, matvec=lu.solve,
        rmatvec=lambda x: lu.solve(x, trans="T"), dtype=float
    )
    # Stop before the requested basis exceeds the full matrix in size.
    while k <= max_vectors:
        u, s, _ = svds(inverse, k=k, return_singular_vectors="u", rng=0)
        null = u[:, s * tol >= 1 / np.sqrt(2)]
        if null.shape[1] < k:
            break
        k *= 2
    else:
        raise np.linalg.LinAlgError(
            "Too many null vectors for a partial SVD. Use sparse=False."
        )

    rank, remainder = divmod(m + n - null.shape[1], 2)
    weights = np.sum(null ** 2, axis=1)
    if remainder or not np.isclose(weights[:m].sum(), m - rank):
        raise np.linalg.LinAlgError("Incomplete sparse null space")
    weights = np.clip(weights, 0, 1)
    return rank, weights[:m], weights[m:]
