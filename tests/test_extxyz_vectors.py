"""A stale per-atom property must not truncate a frame or shift its columns."""

import pytest
from molsystem.system_db import SystemDB

from read_structure_step.formats.extxyz.extxyz import write_extxyz


@pytest.fixture()
def water():
    db = SystemDB(filename="file:extxyz_vectors?mode=memory&cache=shared")
    try:
        db.properties.add("gradients#test", _type="json", units="eV/Å", noerror=True)
        db.properties.add("velocities#test", _type="json", units="Å/fs", noerror=True)
        conf = db.create_system(name="water").create_configuration(name="H2O")
        conf.atoms.append(
            symbol=["O", "H", "H"],
            x=[0.0, 0.0, 0.76],
            y=[0.0, 0.76, 0.0],
            z=[0.0, 0.0, 0.0],
        )
        yield conf
    finally:
        db.close()


@pytest.mark.parametrize("key", ["gradients#test", "velocities#test"])
@pytest.mark.parametrize("widths", [(3, 3), (3,) * 4, (2,) * 3, (4,) * 3, (3, 2, 3)])
def test_bad_vectors_do_not_append_a_broken_frame(water, tmp_path, key, widths):
    path = tmp_path / "water.extxyz"
    write_extxyz(path, [water])
    original = path.read_bytes()
    water.properties.put(key, [[0.1] * width for width in widths])
    with pytest.raises(ValueError, match=rf"H2O.*{key}.*\(3, 3\)"):
        write_extxyz(path, [water], append=True)
    assert path.read_bytes() == original


def test_forces_and_velocities_share_a_frame(water, tmp_path):
    water.properties.put("gradients#test", [[0.0, 0.0, z] for z in (1.0, 2.0, 3.0)])
    water.properties.put("velocities#test", [[0.01, 0.0, 0.0]] * 3)
    path = tmp_path / "water.extxyz"
    write_extxyz(path, [water])
    count, header, *atoms = path.read_text().splitlines()
    assert int(count) == len(atoms) == 3
    assert ":REF_forces:R:3:velocities:R:3" in header
    assert [len(row.split()) for row in atoms] == [10, 10, 10]
    assert [float(row.split()[6]) for row in atoms] == [-1.0, -2.0, -3.0]
    assert float(atoms[0].split()[7]) == pytest.approx(0.01 / 0.0982269475)
