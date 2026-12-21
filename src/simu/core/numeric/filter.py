from abc import ABC, abstractmethod

from simu import Quantity, QuantityDict
from simu.core.utilities.types import Map


class PropertyFilter(ABC):
    def filter(
            self, properties: Map[Quantity | QuantityDict]
    ) -> Map[Quantity | QuantityDict]:
        """On filtering, this method receives the thermodynamic properties
        of a material as a mapping with keys as strings, representing the
        property name. The values are either scalar quantities or a
        quantity dictionary in case of non-scalar properties.
        """
        def filter_subkeys(
                key: str,
                sub_props: Quantity | QuantityDict
        ) -> Quantity | QuantityDict:
            if isinstance(sub_props, Quantity):
                return sub_props
            return QuantityDict({
                sub_key: value for sub_key, value in sub_props.items()
                if self.keep_property(key, sub_key)
            })

        return {
            key: filter_subkeys(key, value) for key, value in properties.items()
            if self.keep_property(key)
        }

    @abstractmethod
    def keep_property(self, name: str, sub_key: str | None = None) -> bool:
        """Abstract method to decide whether a material property shall be
        included in the results of the process model.

        In case of non-scalar properties, the method is first called for the
        property itself without providing any ``sub_key``. Only if this call
        is answered with ``True``, the method is called again for each
        existing ``sub_key``.

        :param name: The name of the property
        :param sub_key: If the property is a non-scalar entity, the ``subkey``
          contains the identifier of the element, for instance the species name
          in case of mole flows or chemical potentials.
        """
        ...
