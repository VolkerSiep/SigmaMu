"""This module handles functionality concerning model hierarchy."""
from typing import TYPE_CHECKING, Type, Any
from collections.abc import Mapping, Iterator

from ..utilities.structures import ReadOnlyMap
from ..utilities.types import Map, MutMap
from ..utilities.errors import DataFlowError

if TYPE_CHECKING:  # avoid circular dependencies just for typing
    from .base import Model, ModelProxy


class HierarchyProxy(ReadOnlyMap["ModelProxy"]):
    """A wrapper of the HierarchyHandler to grant access to the previously
    declared sub-models."""

    def __init__(self):
        super().__init__()
        self._declared: MutMap[Type[Model]] = {}

    def finalise(self):
        """Check that the child models declared in the interface are
        implemented"""
        if missing := {n for n in self._declared if n not in self._entries}:
            raise DataFlowError(
                "The following declared child models are not defined: " +
                ", ".join(missing)
            )


class HierarchyHandler(HierarchyProxy):
    """This class, being instantiated as the :attr:`simu.Model.hierarchy`
    attribute, allows to define child models in a hierarchy context."""

    def __init__(self, model: Model):
        self.model = model
        super().__init__()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        return

    def declare(self, name: str, model_cls: Type[Model]) :
        """Declare a sub-model in the interface, and by that

        a) Demand that it will be instantiated, and
        b) Make it available in the hierarchy proxy for browsing from parent
           context.
        """
        if name in self._declared:
            raise KeyError(f"Child model '{name}' already declared")
        self._declared[name] = model_cls

    def add[M: Model](
            self, name: str,
            model_cls: type[M],
            *args: Any, **kwargs: Any
    ) -> ModelProxy:
        """Add an instance of the class ``model_cls`` as child to the current
        (parent) context. A :class:`~simu.core.model.base.ModelProxy` object is
        created, registered, and returned."""
        if name in self._entries:
            raise KeyError(f"Child model '{name}' already exists")
        if (name in self._declared and
                not issubclass(model_cls, self._declared[name])):
            cls_name = self._declared[name].__name__
            msg = f"Model '{name}' is not a subclass of {cls_name} as declared"
            raise ValueError(msg)

        instance = model_cls(*args, **kwargs).create_proxy(name)
        self._entries[name] = instance
        return instance

    @property
    def declared[M: Model](self) -> Map[Type[M]]:
        """Dictionary of declared sub-models"""
        return self._declared

    def create_proxy(self) -> HierarchyProxy:
        """Create a proxy object for configuration in hierarchy context"""
        return self

