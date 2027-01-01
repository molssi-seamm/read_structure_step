"""Extended XYZ crystals whose cell is not in the standard orientation.

SEAMM keeps only the lengths and angles of a cell, so it is always a along x and b in
the xy plane. The reader left the atoms, forces, velocities and stress as they were in
the file, so that they did not fit the cell.
"""

from types import SimpleNamespace

from molsystem import Cell
from molsystem.system_db import SystemDB
import numpy as np
import pytest
import seamm
from seamm_util import Q_

import read_structure_step

STEP = SimpleNamespace(
    parameters=SimpleNamespace(
        current_values_to_dict=lambda context=None: {"save properties": True}
    )
)
PARAMETERS = (4.1, 4.9, 6.3, 82.0, 97.0, 111.0)
UVW = np.array([[0.05, 0.1, 0.15], [0.4, 0.55, 0.3], [0.7, 0.2, 0.8]])
VALUES = np.array([[0.1, -0.2, 0.3], [-0.4, 0.5, 0.6], [0.7, -0.8, 0.9]])
STRESS = np.array([[1.0, 0.6, 0.5], [0.6, 2.0, 0.4], [0.5, 0.4, 3.0]])

# A rotation about (1, 2, 3), for row vectors
AXIS = np.array([1, 2, 3]) / np.sqrt(14)
K = np.cross(np.eye(3), AXIS)
TURN = np.eye(3) + np.sin(1.3) * K + (1 - np.cos(1.3)) * K @ K


@pytest.fixture()
def read(monkeypatch, tmp_path):
    """Write the structure, turned by a rotation, and read it."""
    if seamm.flowchart_variables is None:
        monkeypatch.setattr(seamm, "flowchart_variables", seamm.Variables())
    dbs = []

    def _read(turn, order=(0, 1, 2), stress="Voigt"):
        vectors = Cell(*PARAMETERS).vectors(as_array=True)
        xyz = UVW @ vectors @ turn
        vectors = (vectors @ turn)[list(order)]
        S = turn.T @ STRESS @ turn
        if stress == "Voigt":
            S = S[[0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]]

        def text(array):
            return " ".join(f"{v:.10f}" for v in np.ravel(array))

        path = tmp_path / f"{len(dbs)}.extxyz"
        lines = [
            "3",
            f'Lattice="{text(vectors)}" pbc="T T T" stress="{text(S)}" '
            "Properties=species:S:1:pos:R:3:forces:R:3:velocities:R:3",
        ]
        for symbol, row in zip(
            ("Mg", "O", "H"), np.hstack((xyz, VALUES @ turn, VALUES @ turn))
        ):
            lines.append(f"{symbol} {text(row)}")
        path.write_text("\n".join(lines) + "\n")

        db = SystemDB(filename=f"file:turned{len(dbs)}?mode=memory&cache=shared")
        dbs.append(db)
        system = db.create_system(name="default")
        configuration = system.create_configuration(name="default")
        read_structure_step.read(
            str(path), configuration, system_db=db, system=system, step=STEP
        )
        return configuration

    yield _read
    for db in dbs:
        db.close()


def distances(configuration):
    """The distances from each atom to the others and their images."""
    xyz = configuration.atoms.get_coordinates(fractionals=False, as_array=True)
    n = np.arange(-2, 3)
    images = np.array(np.meshgrid(n, n, n)).reshape(3, -1).T
    images = images @ configuration.cell.vectors(as_array=True)
    d = xyz[:, None, None, :] - xyz[None, :, None, :] + images[None, None, :, :]
    return np.sort(np.linalg.norm(d, axis=-1).ravel())[:150]


@pytest.mark.parametrize("stress", ["Voigt", "3x3"])
@pytest.mark.parametrize("turn", [np.eye(3), TURN], ids=["standard", "turned"])
def test_everything_is_turned_with_the_cell(read, turn, stress):
    configuration = read(turn, stress=stress)
    atoms = configuration.atoms

    assert np.allclose(configuration.cell.parameters, PARAMETERS)
    uvw = atoms.get_coordinates(fractionals=True, as_array=True)
    assert np.allclose(uvw, UVW, atol=1.0e-5)

    factor = Q_("eV/Å").m_as("kJ/mol/Å")
    gradients = atoms.get_gradients(fractionals=False, as_array=True)
    assert np.allclose(gradients, -factor * VALUES, atol=1.0e-3)
    factor = Q_("eV^0.5/amu^0.5").m_as("Å/fs")
    velocities = atoms.get_velocities(fractionals=False, as_array=True)
    assert np.allclose(velocities, factor * VALUES, atol=1.0e-6)

    expected = STRESS
    if stress == "Voigt":
        expected = STRESS[[0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]]
    factor = Q_("eV/Å^3").m_as("MPa")
    value = configuration.properties.get("stress")["stress"]["value"]
    assert np.allclose(value, factor * np.ravel(expected), rtol=1.0e-5)


def test_left_handed_cell(read):
    """The structure is the same, not its mirror image."""
    configuration = read(TURN, order=(1, 0, 2))
    xyz = configuration.atoms.get_coordinates(
        fractionals=False, as_array=True, in_cell=False
    )
    original = read(np.eye(3))
    assert np.allclose(distances(configuration), distances(original), atol=1.0e-5)

    reference = UVW @ Cell(*PARAMETERS).vectors(as_array=True)
    vectors = [v[1:] - v[0] for v in (xyz, reference)]
    gradients = configuration.atoms.get_gradients(fractionals=False, as_array=True)
    triple = [
        np.dot(np.cross(*vectors[0]), gradients[0]),
        np.dot(np.cross(*vectors[1]), -Q_("eV/Å").m_as("kJ/mol/Å") * VALUES[0]),
    ]
    assert triple[0] == pytest.approx(triple[1], rel=1.0e-4)
