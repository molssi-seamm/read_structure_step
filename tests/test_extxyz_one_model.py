"""REF_energy, REF_forces and REF_stress in an extxyz file come from one model.

The writer took each as the last of ``properties.list(pattern)``, which has no
order: the property name defined last in the database, not the value stored last.
With two models on one configuration (a flowchart computing wB97M-V and then
wB97M-D4 on the same structures), the energy, and separately the forces, could
come from either model, silently.
"""

import pytest
from molsystem.system_db import SystemDB

from read_structure_step.formats.extxyz.extxyz import write_extxyz

V = "ORCA#DFT@WB97M-V/def2-TZVPD"
D4 = "ORCA#DFT@WB97M-D4/def2-TZVPD"
FORCE_UNITS = "E_h/Å"


@pytest.fixture()
def db():
    db = SystemDB(filename="file:extxyz_one_model?mode=memory&cache=shared")
    for model in (V, D4):
        db.properties.add(f"total energy#{model}", units="E_h", noerror=True)
        db.properties.add(
            f"gradients#{model}", _type="json", units=FORCE_UNITS, noerror=True
        )
    db.properties.add(f"DfE0#{V}", units="kJ/mol", noerror=True)
    yield db
    db.close()


def _water(db, name="water"):
    system = db.create_system(name=name)
    configuration = system.create_configuration(name=name)
    configuration.atoms.append(
        x=[0.0, 0.0, 0.76], y=[0.0, 0.76, 0.0], z=[0.0, 0.0, 0.0],
        symbol=["O", "H", "H"],
    )  # fmt: skip
    return configuration


def _store(configuration, model, energy, gz):
    p = configuration.properties
    p.put(f"total energy#{model}", energy)
    p.put(f"gradients#{model}", [[0.0, 0.0, gz]] * 3)


def _frame(path):
    lines = path.read_text().splitlines()
    return lines[1], lines[2].split()


def test_the_model_stored_last_with_its_own_forces(db, tmp_path):
    """The D4 gradients were defined (in the database) after the V ones, but the
    pairing must not depend on that."""
    configuration = _water(db)
    _store(configuration, V, -76.0, 0.1)
    _store(configuration, D4, -76.5, 0.2)
    path = tmp_path / "out.extxyz"
    lines = []
    write_extxyz(str(path), [configuration], printer=lines.append)
    header, atom = _frame(path)
    assert f'model="{D4}"' in header
    assert 'REF_energy_property="total energy"' in header
    energy = float(header.split("REF_energy=")[1].split()[0])
    assert energy == pytest.approx(-76.5 * 27.211386, rel=1e-6)
    # force = -gradient, in eV/Å
    assert float(atom[-1]) == pytest.approx(-0.2 * 27.211386, rel=1e-5)
    text = "\n".join(lines)
    assert f"REF_energy is the total energy of {D4} for 1 of the 1" in text
    assert f"also have energies from {V}" in text


@pytest.mark.parametrize("model", [V, "DFT@WB97M-V/def2-TZVPD"])
def test_a_model_can_be_chosen(db, tmp_path, model):
    configuration = _water(db)
    _store(configuration, V, -76.0, 0.1)
    _store(configuration, D4, -76.5, 0.2)
    path = tmp_path / "out.extxyz"
    write_extxyz(str(path), [configuration], model=model)
    header, atom = _frame(path)
    assert f'model="{V}"' in header
    assert float(atom[-1]) == pytest.approx(-0.1 * 27.211386, rel=1e-5)


def test_the_kind_of_energy_is_written_and_can_be_chosen(db, tmp_path):
    """DfE0 is preferred to the total energy, so the header says which it is."""
    configuration = _water(db)
    _store(configuration, V, -76.0, 0.1)
    configuration.properties.put(f"DfE0#{V}", -200.0)
    path = tmp_path / "out.extxyz"
    write_extxyz(str(path), [configuration])
    header, _ = _frame(path)
    assert 'REF_energy_property="DfE0"' in header

    write_extxyz(str(path), [configuration], energy_property="total energy")
    header, _ = _frame(path)
    assert 'REF_energy_property="total energy"' in header
    assert f'model="{V}"' in header


def test_forces_of_another_model_are_not_written(db, tmp_path):
    configuration = _water(db)
    configuration.properties.put(f"total energy#{V}", -76.0)
    configuration.properties.put(f"gradients#{D4}", [[0.0, 0.0, 0.2]] * 3)
    path = tmp_path / "out.extxyz"
    lines = []
    write_extxyz(str(path), [configuration], printer=lines.append)
    header, atom = _frame(path)
    assert "REF_forces" not in header
    assert len(atom) == 4
    assert "has REF_forces" in "\n".join(lines)


def test_no_energy_or_forces_is_reported(db, tmp_path, caplog):
    configuration = _water(db)
    path = tmp_path / "out.extxyz"
    lines = []
    write_extxyz(str(path), [configuration], printer=lines.append)
    text = "\n".join(lines)
    assert "has REF_energy or REF_forces" in text
    assert "storing its energy and gradients as properties" in caplog.text


def test_a_missing_model_is_reported(db, tmp_path):
    configuration = _water(db)
    _store(configuration, V, -76.0, 0.1)
    path = tmp_path / "out.extxyz"
    lines = []
    write_extxyz(str(path), [configuration], printer=lines.append, model="xTB#GFN2")
    header, _ = _frame(path)
    assert "REF_energy" not in header
    assert "for the model xTB#GFN2" in "\n".join(lines)


def test_a_database_with_the_other_model_defined_first(tmp_path):
    """The VV10/D4 flowchart (TC 9558708): ORCA wB97M-V -> Write Structure ->
    ORCA wB97M-D4 -> Write Structure on one configuration. With a database where
    the D4 properties were already defined, the old writer took D4 for the first
    file, which has only the V results."""
    db = SystemDB(filename="file:extxyz_d4_first?mode=memory&cache=shared")
    try:
        for model in (D4, V):  # D4 defined first, as in a database used before
            db.properties.add(f"total energy#{model}", units="E_h", noerror=True)
            db.properties.add(
                f"gradients#{model}", _type="json", units=FORCE_UNITS, noerror=True
            )
        earlier = _water(db, "earlier")
        _store(earlier, D4, -70.0, 0.9)

        configuration = _water(db)
        _store(configuration, V, -76.0, 0.1)
        first = tmp_path / "wb97m_v.extxyz"
        write_extxyz(str(first), [configuration])
        _store(configuration, D4, -76.5, 0.2)
        second = tmp_path / "wb97m_d4.extxyz"
        write_extxyz(str(second), [configuration])

        header, atom = _frame(first)
        assert f'model="{V}"' in header
        assert float(atom[-1]) == pytest.approx(-0.1 * 27.211386, rel=1e-5)
        header, atom = _frame(second)
        assert f'model="{D4}"' in header
        assert float(atom[-1]) == pytest.approx(-0.2 * 27.211386, rel=1e-5)
    finally:
        db.close()
