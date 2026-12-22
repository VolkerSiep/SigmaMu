# Coding style

**Unless specified otherwise, the [PEP 8](https://peps.python.org/pep-0008/) standard should be followed.**

## Import statements
### External import statements
Except for `numpy`, `casadi`, `pandas` and `matplotlib.pyplot`, we always use the import form
```python
from module import component, another_component
```
Only for mentioned libraries, we always use
```python
import numpy as np
import casadi as cas
import pandas as pd
import matplotlib.pyplot as plt
```
Note that the latter is only used once, in `src/simu/examples/plotting`, where
we also do some style definitions, such that all example plots look coherent.

### Internal import statements
As a basic rule, we always use absolute import statements:
```python
from simu.core.utilities.quantity import Quantity
```
Relative imports are to be used for sibling and parent (cousin) modules, such as
```python
from ..model.base import ModelProxy
from .filter import PropertyFilter
```

We do not use intermediate `__init__.py` files to elevate components for simplifying `import` statements.

To avoid long lines, import statements can be given as follows:
```python
from simu.core.utilities.qstructures import (
    ParameterDictionary, QuantityDict, sqrt, log, FlatQDictionary,
    parse_quantities_in_struct, quantity_dict_to_strings
)
```
Once, the line is broken, the closing parenthesis is placed on a new line without indentation.


Exclusively for client code (and examples), the root module's `__init__.py` is used to make frequently used components conveniently available. Internal code imports components from their location of definition.

## Long function headers
Type annotations often cause function heads to become longer than 80 characters.
The following alternative from `PEP 8` is preferred:
```python
# Add 4 spaces (an extra level of indentation) to distinguish arguments from the rest.
def long_function_name(
        var_one: Sequence[int],
        var_two: Quantity, 
        var_three: Mapping[str, float],
        var_four: MutableMapping[str, Quantity]
) -> tuple[Mapping[str, str], Sequence[Quantity]]:
    ...
```
The closing parenthesis is always in the next line indented to the level of `dev`. This accommodates space for the return type annotation. 

Consider strongly to introduce types or even data classes instead of extensive inline type annotations.
