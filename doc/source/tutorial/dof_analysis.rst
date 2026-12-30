==========================
Degree of freedom analysis
==========================

This example of the steam generation and downstream turbine demonstrated a decent amount of couplings that contradict the simple principle that each unit operation closes the degrees of freedom (DOF) in the model to calculate its output streams and process properties based on its inlet streams and process parameters. That principle often applies in *process flowsheet* modelling, while *custom* modelling, in particular beneath the level of unit operations, sometimes creates the challenge of keeping track of the degrees of freedom.

Moreover, it is crucial to pose the model well-defined. Even with equal number of variables and constraints, models can be singular, as linear dependent residuals have accidentally been included.

Simple DOF analysis
===================
The simple way of analysing the DOF-balance of smaller models (say <100 variables) is summarized as follows:

  - Use a spreadsheet program and list all independent variables in one column. These are typically temperature, pressure, and partial molar flows for each material.
  - Leave the neighbouring column free, but copy the names of all residuals into a third column.
  - Now assign the residuals to state variables by moving them into the corresponding line in the second column.
    The rule here is that the residual must be dependent on the chosen variable - ideally dominantly dependent.

If a redundant residual occurs, one will not find a state variable to assign this or a closely related residual to, and also a state variable remains unassigned. It is in close relation to this state variable that a residual is missing.

The best is to limit this method to smaller model parts in the hierarchical context. Once established, these model parts can then be cleared and included in a simplified form into the parent context.

Numerical analysis
==================

Use :func:`~simu.analyse_system` before constructing a solver to find which states and residuals to inspect. For example, suppose the source model specifies the same temperature twice.

>>> from simu import NumericHandler, analyse_system
>>> from simu.examples.material_model import Source
>>> class RedundantSource(Source):
...     def define(self):
...         super().define()
...         self.residuals.add("T_copy", self.residuals["T"].value, "K")
>>> model = NumericHandler(RedundantSource.top())
>>> report = analyse_system(model)
>>> report.rank, report.state_nullity, report.residual_nullity
(3, 0, 1)
>>> print_nested_mapping(report.residual_candidates(), fmt=".5g")
├── T: 0.5
└── T_copy: 0.5

The three states are constrained, but there is one dependency among the four residuals. Both temperature equations have weight 0.5. The analysis identifies the pair without deciding which equation to remove.

If a specification is missing, inspect ``report.state_weights`` in the same way. A square model can have both free directions and dependent residuals.
Since the analysis uses derivatives at the initial state, check the starting values and scaling before changing the model. A derivative can vanish at a
particular point even when the underlying equations are independent.

For a more realistic case, we revisit the steam system model of the previous section. As a first step, we analyze the original model:

.. testsetup::

    >>> from simu.examples.steam_system.jacobian_analysis import FaultySteamGeneration

>>> from simu import NumericHandler, analyse_system
>>> from simu.examples.steam_system.process import SteamGeneration
>>> numeric = NumericHandler(SteamGeneration.top())
>>> analysis = analyse_system(numeric)
>>> analysis.residual_nullity, analysis.state_nullity
(0, 0)

Next, we add another residual.

.. exampleinclude:: steam_system/jacobian_analysis.py
   :language: python
   :lines: 4-12
   :lineno-start: 1
   :linenos:

The temperature of stream ``S5`` is already determined by the drum pressure. Specifying it additionally causes the system to be rank-deficient.

>>> numeric = NumericHandler(FaultySteamGeneration.top())
>>> analysis = analyse_system(numeric)
>>> analysis.state_nullity, analysis.residual_nullity
(0, 1)
>>> list(analysis.residual_candidates().keys())  # dependent residuals
['drum/vle/mu_eq_H2O', 'drum/vle/T_eq', 'drum/p_steam', 'drum/vle/p_eq', 'T_s5']

In fact, the new residual creates a linear dependency with the equilibrium conditions of the steam drum and the specification of its pressure. Adding such a redundant residual can hereby also answer the question: "*By which residuals is the steam drum temperature dominantly determined?*".

.. note::

    In large models, the numerically identified dependencies might isolate the logical candidates less sharply. Such analysis therefore does not substitute the genuine understanding of what one is trying to achieve. The approach of *throwing all possible equations into a box, shaking, and then taking out what seems linear dependent* is not attractive -- but admittingly interesting.

Advanced DOF analysis
=====================
The graphical analysis is best performed graphically.

.. todo::

    Talk about materials being defined and connected in a context. Connections can take "ownership" or not.
    Based on this, the unit then has a net number of DOF (positive or negative). It should document these
    DOFs well.
