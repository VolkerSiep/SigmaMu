# internal modules
from simu.core.thermo.contribution import (
    ThermoContribution, registered_contribution
)


@registered_contribution
class StandardStateShift(ThermoContribution):
    r"""This contribution subtracts the excess chemical potential
    :math:`\Delta^\mathrm{ex}\mu_i(T, p_\mathrm{ref}, n_j^\standard)` at a new
    desired standard state :math:`n_j^\standard` from the total chemical
    potential for the selected set of chemical species :math:`i`:

    .. math::
        :nowrap:

        \begin{align*}
        \mu_i &\leftarrow \mu_i -
          \Delta^\mathrm{ex}\mu_i(T, p_\mathrm{ref}, n_j^\standard)\\
        S &\leftarrow S - \sum_i \left .
            \frac{\partial}{\partial T}
            \Delta^\mathrm{ex}\mu_i(T, p_\mathrm{ref}, n_j^\standard)
          \right |_{n_j}
        \end{align*}



    """

    def define(self, res):
        pass