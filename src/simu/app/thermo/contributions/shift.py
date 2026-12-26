from collections.abc import Sequence

import casadi as ca

# internal modules
from simu.core.utilities.quantity import Quantity, jacobian
from simu.core.thermo.contribution import (
    ThermoContribution, registered_contribution
)


@registered_contribution
class StandardStateShift(ThermoContribution):
    r"""This contribution subtracts the excess chemical potential
    :math:`\Delta^\mathrm{ex}\mu_i(T, p, n_j^\standard)` at
    a new desired standard state :math:`n_j^\standard` from the total chemical
    potential for the selected set of chemical species :math:`i`:

    .. math::
        :nowrap:

        \begin{align*}
        \mu_i &\leftarrow \mu_i -
          \Delta^\mathrm{ex}\mu_i(T, p, n_j^\standard)\\
        S &\leftarrow S + \sum_i n_i\,\left .
            \frac{\partial}{\partial T}
            \Delta^\mathrm{ex}\mu_i(T, p, n_j^\standard)
          \right |_{n_j}
        \end{align*}

    Here,

    .. math::

        \Delta^\mathrm{ex}\mu_i(T, p, n_j)
          \equiv \mu_i(T, p, n_j) - \mu_i^\mathrm{ideal}(T, p, n_j)

    To evaluate, the :class:`~simu.app.thermo.contributions.basic.IdealState`
    contribution has to be applied after the ideal mix, so that ``mu_ideal`` is
    available.

    The contribution requires and ``option`` dictionary with the following
    entries:

    - ``std_species``: The species that have non-zero amount in the new
      standard state composition. Their quantity will then be specified via the
      ``n_std`` parameter (:math:`n_i^\standard`).
    - ``target`` (optional): The species for which the standard state is to be
      shifted. If not specified, all ions will be selected.

    A typical application is to move the standard state of ions into that of
    infinite dilution. Assuming the components ``H2O``, ``Na+`` and ``Cl-``,
    one might define the ``option`` parameter as

    .. code-block:: python

        options = {
            "std_species": "H2O",
            "target": ["Na+", "Cl-"]  # with no other ions, this is also default
        }

    This will define and require the parameter ``n_std`` for the component
    ``H2O``. In that case, its value shall be non-zero but otherwise arbitrary,
    as only the intensive compositional state impacts the chemical potential
    and hence the shift.
    """

    def define(self, res):
        # get hold of standard state and actual chemical potential, and n.
        names = "T n mu_ideal mu".split()
        temp, n, mu_ideal, mu = [res[name] for name in names]

        idx = self._obtain_target_idx()
        n_std = self._create_n_std()
        dmu_ex = mu - mu_ideal
        dmu_sx = ca.substitute(ca.simplify(dmu_ex.m), n.m, n_std)
        dmu_shift = Quantity(dmu_sx, dmu_ex.u)
        ds_n = -jacobian(dmu_shift, temp)

        # shift chemical potential
        for k in idx:
            mu[k] -= dmu_shift[k]

        # shift entropy
        res["S"] -= sum([ds_n[k] * n[k] for k in idx])

    def _obtain_target_idx(self) -> Sequence[int]:
        """Find out to which species indices this shift applies"""
        if "target" in self.options:
            all_species = self.species
            return [all_species.index(s) for s in self.options["target"]]

        return [
            k for k, s in enumerate(self.species_definitions.values())
            if s.charge != 0
        ]

    def _create_n_std(self) -> ca.SX:
        """define set of species to apply this shift to."""
        std_species = self.options["std_species"]
        n_std = self.par_vector("n_std", std_species, "mol")
        n_std_full = ca.SX.zeros(len(self.species))
        all_species = self.species
        for k, s in enumerate(std_species):
            n_std_full[all_species.index(s)] = n_std[k]
        return n_std_full
