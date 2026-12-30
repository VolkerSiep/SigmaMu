=========================
Process simulation solver
=========================
One of the most common tasks is to simply solve a process model for its independent variables at constant thermodynamic and process parameters. The model is solved, if all residuals evaluate to absolute values lower their tolerance.

The process model has the form

.. math:: r(x, p, \tau) = 0

Here, :math:`x` is the complete set of independent variables, :math:`p` and :math:`\tau` the process model and thermodynamic parameters respectively, and :math:`r` the set of residuals. For the model to be solvable, the system must be square (:math:`\mathrm{dim}\ r = \mathrm{dim}\ x`), and the system matrix :math:`J_{rx}` must not be singular.

Iteratively, we can determine a raw Newton-Raphson update via

.. math:: \Delta x^0\ \leftarrow\ J_{rx}\cdot \Delta x^0 = -r


Additionally, the model domain :math:`\mathbb D \ni x` is limited, and its bounds described by

.. math:: b(x, p, \tau) > 0

These are not to be confused with inequality constraints. In particular, the case :math:`b = 0` is generally not feasible, and, as we solve an equation system, defining such bounds as inequality constraints would make the system non-square and thus not solvable.

Instead, we use :math:`b` to limit the step size of the current iteration step, assuming and hoping that the solver will eventually find a solution within the domain. We define

.. math::

    A = \left \{-\frac{b_i}{\Delta b_i} \bigg | \Delta b_i < 0 \right \}\quad\text{with}\quad
    \Delta b = J_{bx}\cdot \Delta x^0

Based on a margin parameter :math:`\gamma \approx 0.9` that describes how much we allow to approach the bounds, we determine the relaxation factor :math:`\alpha` as

.. math:: \alpha = \min(\{1, \gamma\cdot \min(A)\})

The applied variable update is then

.. math:: \Delta x = x^\mathrm{(k+1)} - x^\mathrm{(k)} = \alpha\cdot \Delta x^0

**Example**: A pressure is 2 bar, and the raw update vector suggests a step of -3 bar. We receive an element in :math:`A` of value 2/3. If this is the most limiting variable, the allowed step-size considering :math:`\gamma` is 0.6. As this value is less than unity, it will be applied, and the pressure will be updated from 2 to 0.2 bar - we allow to approach the margin by 90 % of the possible step size.

.. note::

    If we would allow the pressure to become truly zero, we would face two issues: Firstly, the model might divide by pressure or utilise the logarithm of it, and zero is already outside the domain. Secondly, numerical noise could still create negative values and thus consequences, even if zero still was in the domain.


With above scheme, the model is solved iteratively until the residual values drop below their tolerance.

SimulationSolver
================
.. autoclass:: simu.SimulationSolver
   :members:

SimulationSolverConfig
----------------------
.. autoclass:: simu.core.solver.simulation.config.SimulationSolverConfig
  :exclude-members: __init__, model_config
  :members:


SimulationSolverIterationReport
-------------------------------
.. autoclass:: simu.core.solver.simulation.report.SimulationSolverIterationReport
  :exclude-members: __init__
  :members:

SimulationSolverReport
----------------------
.. autoclass:: simu.core.solver.simulation.report.SimulationSolverReport
  :exclude-members: __init__
  :members:

SimulationSolverCallback
------------------------
.. autotype:: simu.core.solver.simulation.config.SimulationSolverCallback

PropertyFunction
----------------
.. autotype:: simu.core.solver.simulation.report.PropertyFunction

System matrix analysis
======================

Introduction
------------

The singular value decomposition of the normalised Jacobian :math:`\vec J_{rx}`
identifies unconstrained state directions (its right null space) and
linearly dependent residuals (its left null space). The weight of a variable
or residual is the sum of the squared components of its coordinate across
an orthonormal basis of the corresponding null space. This is independent
of the choice of basis, even when several singular values vanish.

For large, nearly square systems with few missing or redundant constraints,
use ``sparse=True``. This uses a sparse LU factorisation and a partial SVD.
The number of singular vectors required grows with the sum of the two
nullities. The default dense SVD is preferable for small systems or many
dependencies. If the iterative search fails or its basis would exceed the
size of the matrix, the analysis retries with a dense SVD for matrices of up
to one million entries. For larger matrices it reports the failure instead
of allocating a dense copy.

Dense analysis
--------------
Here, the first step is to calculate the decomposition of :math:`\vec J_{rx} \in \mathbb R^{m\times n}`.

.. math:: \vec U\cdot \vec \Sigma \cdot \vec V^\T = \vec J_{rx}

Here, :math:`\vec U \in \mathbb R^{m\times m}` contains the left singular vectors (:math:`r`-related), :math:`\vec V \in \mathbb R^{n\times n}` the right singular vectors (:math:`x`-related), and :math:`\vec \Sigma \in \mathbb R^{m\times n}` holds the singular values :math:`\sigma_i` on its diagonal, by ``numpy.linalg.svd`` sorted descendingly (:math:`\sigma_i \ge \sigma_{i+1}`).

Now, all columns :math:`u_i` with :math:`\sigma_i < \varepsilon` represent the left nullspace of :math:`\vec J_{rx}`, and all columns :math:`v_i` with :math:`\sigma_i < \varepsilon` represent the right nullspace of :math:`\vec J_{rx}`.

Given the orthonormality of :math:`\vec U` and :math:`\vec V`, a meaningful measure in case of multiple singularities is to sum the squares over all of them. As a final trick, ``full_matrices=False`` is applied on ``np.linalg.svd`` to omit calculating the full matrices for non-square systems. Covering this generality, the coefficients :math:`\bar u_j` and :math:`\bar v_j` for residuals and variables :math:`j` are instead calculated as

.. math:: \bar u_j = 1 - \sum_i u_{ij}^2 \quad\text{and}\quad \bar v_j = 1 - \sum_i v_{ij}^2 \quad\text{for}\quad \sigma_i > \varepsilon

Sparse analysis
---------------
The implementation transforms the problem of calculating the smallest singular values (and their singular vectors) into an inverse formulation. This allows to compute the largest singular values instead, giving a huge numerical advantage. Of course, the system matrix is not invertible, as we already assume that it contains a singularity -- or it might not even be square.

.. note::

    While the following method leans on the formulation of the augmented *Jordan–Wielandt matrix* and known *shift-and-invert* methods to compute small singular values, the combination of these ideas seems novel and an output of the ``OpenAI Codex`` agent used by vibe-coder ``hanuriel`` (GitHub username), who submitted the pull request with the original code of this feature, motivated by a challenge posted on *X* (former - and for people like me, always - *Twitter*).

As a first step, based on a numerical threshold value :math:`\varepsilon` for the singular values to find, an augmented matrix is formed:

.. math::

    \vec B = \begin{pmatrix}\varepsilon\,\vec I & \vec J \\ \vec J\T & -\varepsilon\,\vec I\end{pmatrix}

As such :math:`\vec B` is square, of size :math:`m+n`, symmetric, and non-singular. The key property is that

.. math::

    \vec B^2 = \begin{pmatrix} \vec J\,\vec J\T + \varepsilon^2\,\vec I & 0\\ 0 & \vec J\T\,\vec J + \varepsilon^2\,\vec I\end{pmatrix}

Now, the eigenvalues are :math:`\lambda_i(\vec B^2) = \sigma_i^2 + \varepsilon^2`, and since :math:`\vec B` is quare and symmetric: :math:`\sigma_i(\vec B) = \sqrt{\sigma_i^2(\vec J) + \varepsilon^2}`. Further, since :math:`\vec B` is invertible, :math:`\sigma_i(\vec B^{-1}) = \left (\sigma_i^2(\vec J) + \varepsilon^2 \right )^{-\frac12}`.

Note that ``scipy.sparse.linalg.LinearOperator`` provides a way to represent :math:`\vec B^{-1}` for the *SVD* algorithm without an explicit computation of it.

The next step is to identify the singular vectors. By structure, for square systems, we will receive the same singular value for both the left and the right nullspace. The construction of the singular vectors is then arbitrary and mixed. However, the coefficients can still be separated by the augmented structure, as the upper part of the vector belongs to the left singular vector of :math:`\vec J` and the lower part belongs to the right singular vector.

This is exemplified by reverse-engineering a singular vector of :math:`\vec B` as

.. math::

    \vec q = \begin{pmatrix}\vec u\\\vec v\end{pmatrix}\quad\text{with}\quad
    \vec J\T\cdot \vec u = 0\quad\text{and}\quad\vec J\cdot \vec v = 0

Multiplication with :math:`\vec B` gives

.. math::

    \vec B\cdot \vec q = \begin{pmatrix}
      \varepsilon\,\vec u + \vec J\cdot v \\ \vec J\T\cdot u - \varepsilon\,\vec v
    \end{pmatrix}
    = \begin{pmatrix}\varepsilon\,\vec u\\ -\varepsilon\,\vec v \end{pmatrix}

As the sign of the eigenvalue does not enter the singular value, :math:`\vec u` and :math:`\vec v` are found for the same singular value, and each singular value is found twice. The sum of squares of the coefficients for all identified singular vectors are still invariant of the individual :math:`\vec q` that have been identified.

analyse_system
--------------
.. autofunction:: simu.analyse_system


SystemAnalysis
--------------
.. autoclass:: simu.core.solver.analysis.SystemAnalysis
   :members:
