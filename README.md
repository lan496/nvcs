# nvcs
[![testing](https://github.com/lan496/nvcs/actions/workflows/testing.yml/badge.svg)](https://github.com/lan496/nvcs/actions/workflows/testing.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![PyPI version](https://badge.fury.io/py/nvcs.svg)](https://badge.fury.io/py/nvcs)
![PyPI - Downloads](https://img.shields.io/pypi/dm/nvcs)

nglview wrapper for crystal structure

- GitHub: https://github.com/lan496/nvcs/
- PyPI: https://pypi.org/project/nvcs/

## Gallery

<p>
    <img src="examples/rutile.png" alt="rutile.png" width=200>
    <img src="examples/NiS.png" alt="NiS.png" width=200>
    <img src="examples/hi_quartz.png" alt="hi_quartz.png" width=200>
</p>

## Installation

```
pip install nvcs
```

## Example

See [examples/example.ipynb](examples/example.ipynb) for usage

```python
from nvcs import viewer
from pymatgen.core import Structure

structure = Structure.from_file('some_structure.cif')

view = viewer(structure)
view
```

## Disordered structures

Each species gets a sector of the sphere proportional to its occupancy.
Light gray shows the unoccupied fraction. Fully vacant sites are skipped.
In this example the corner sites are half Fe and half Ni. The center site
is 25% Fe, 50% Ni and 25% vacant.

```python
from pymatgen.core import Lattice, Structure
from nvcs import viewer

structure = Structure(
    Lattice.cubic(4),
    [{"Fe": 0.5, "Ni": 0.5}, {"Fe": 0.25, "Ni": 0.5}],
    [[0, 0, 0], [0.5, 0.5, 0.5]],
)
viewer(structure, show_bonds=False, show_polyhedrons=False)
```

<img src="examples/disordered.png" alt="Fe (orange) and Ni (green) share the corner sites. The center site also has a light gray vacancy sector." width="360">

ASE and neighbor finding require one species per site. For bonds and
coordination polyhedra, the viewer uses the species with the highest
occupancy, choosing the first in a tie. This approximation leaves the
input structure unchanged.
