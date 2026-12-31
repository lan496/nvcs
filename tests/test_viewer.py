from __future__ import annotations

from unittest.mock import patch

import numpy as np
import pytest
from pymatgen.analysis.local_env import VoronoiNN
from pymatgen.core import Lattice, Structure

from nvcs import viewer


@pytest.mark.parametrize("structure_fixture", ["rutile", "afm_nio"])
@pytest.mark.parametrize("local_env_strategy", [None, VoronoiNN()])
def test_viewer(request, structure_fixture, local_env_strategy):
    structure = request.getfixturevalue(structure_fixture)
    viewer(structure, local_env_strategy=local_env_strategy)


@pytest.mark.parametrize("local_env_strategy", [None, VoronoiNN()])
def test_disordered_viewer(rutile, local_env_strategy):
    rutile[0] = {"Ti": 0.5, "Sn": 0.5}
    original = rutile.copy()
    viewer(rutile, local_env_strategy=local_env_strategy)
    assert rutile == original


@pytest.mark.parametrize(
    ("species", "fractions"),
    [
        ({"Ni": 0.5, "Fe": 0.5}, [0.5, 0.5]),
        ({"Ni": 0.75}, [0.75, 0.25]),
        ({"Fe2+": 0.25, "Ni2+": 0.5}, [0.25, 0.5, 0.25]),
    ],
)
def test_site_occupancies(species, fractions):
    structure = Structure(Lattice.cubic(4), [species], [[0.5, 0.5, 0.5]])
    with patch("nvcs.structure.show_pymatgen") as show:
        view = viewer(structure, show_bonds=False, show_polyhedrons=False)

    assert show.call_args.args[0][0].specie.symbol == "Ni"
    view.add_spacefill.assert_not_called()
    areas = []
    colors = []
    for call in view.shape.add_mesh.call_args_list:
        positions, rgb, indices = call.args[:3]
        vertices = np.array(positions).reshape(-1, 3)
        np.testing.assert_allclose(np.linalg.norm(vertices - structure[0].coords, axis=1), 0.5)
        a, b, c = vertices[np.array(indices).reshape(-1, 3)].transpose(1, 0, 2)
        areas.append(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2)
        colors.append(tuple(rgb[:3]))

    assert len(set(colors)) == len(fractions)
    np.testing.assert_allclose(np.array(areas) / sum(areas), fractions)


def test_vacant_sites():
    structure = Structure(Lattice.cubic(4), [{}, {"Ni": 0.5}], [[0, 0, 0], [0.5, 0.5, 0.5]])
    with patch("nvcs.structure.show_pymatgen") as show:
        view = viewer(structure, show_bonds=False, show_polyhedrons=False)
    assert len(show.call_args.args[0]) == 1
    assert view.shape.add_mesh.call_count == 2

    structure.remove_sites([1])
    with pytest.raises(ValueError, match="no occupied sites"):
        viewer(structure)
