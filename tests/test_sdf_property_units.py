"""SDF files without SEAMM's typed/unit-bearing data headers (e.g. plain SDF
properties such as 'dipole moment#MOPAC#PM6-ORG') did not get standard units
when read because molsystem only checks exact keys in standard_properties
(issue #53)."""

from pathlib import Path

import pytest
from molsystem.system_db import SystemDB
import seamm

import read_structure_step

pytest.importorskip("openbabel")

DATA = Path(__file__).parent / "data"


@pytest.fixture()
def db(monkeypatch):
    if seamm.flowchart_variables is None:
        monkeypatch.setattr(seamm, "flowchart_variables", seamm.Variables())
    db = SystemDB(filename="file:sdf_property_units?mode=memory&cache=shared")
    yield db
    db.close()


def _sdf_with_properties(tmp_path, records, name="props.sdf"):
    """Build an SDF file from 3TR_model.sdf with the given property dicts."""
    base_record = (DATA / "3TR_model.sdf").read_text()
    body = base_record.rsplit("$$$$", 1)[0]
    parts = []
    for props in records:
        block = body
        for key, value in props.items():
            block += f">  <{key}>\n{value}\n\n"
        block += "$$$$\n"
        parts.append(block)
    path = tmp_path / name
    path.write_text("".join(parts))
    return path


def test_qualified_standard_properties_get_units_and_metadata(db, tmp_path):
    path = _sdf_with_properties(
        tmp_path,
        [
            {
                "dipole moment#MOPAC#PM6-ORG": "1.85",
                "enthalpy of formation#MOPAC#PM7": "-57.8",
                "HOMO energy#MOPAC#PM6-ORG": "-9.12",
                "density#LAMMPS#oplsaa": "0.998",
                "nuclear repulsion energy#MOPAC#PM6-ORG": "123.4",
                "dipole moment": "1.85",
                "dipole moment#experiment": "1.855",
            }
        ],
    )
    configuration = db.create_system().create_configuration()
    configurations = read_structure_step.read(
        str(path),
        configuration,
        system_db=db,
        system=configuration.system,
    )
    assert len(configurations) == 1
    cf = configurations[0]

    assert cf.properties.units("dipole moment#MOPAC#PM6-ORG") == "D"
    assert cf.properties.type("dipole moment#MOPAC#PM6-ORG") == "float"
    assert cf.properties.get("dipole moment#MOPAC#PM6-ORG")[
        "dipole moment#MOPAC#PM6-ORG"
    ]["value"] == pytest.approx(1.85)

    assert cf.properties.units("enthalpy of formation#MOPAC#PM7") == "kJ/mol"
    assert cf.properties.units("HOMO energy#MOPAC#PM6-ORG") == "eV"
    assert "PM6-ORG" in cf.properties.description("HOMO energy#MOPAC#PM6-ORG")
    assert "{model}" not in cf.properties.description("HOMO energy#MOPAC#PM6-ORG")

    assert cf.properties.units("density#LAMMPS#oplsaa") == "g/mL"
    assert cf.properties.units("nuclear repulsion energy#MOPAC#PM6-ORG") == "eV"
    assert cf.properties.units("dipole moment") == "D"
    assert cf.properties.units("dipole moment#experiment") == "D"


def test_integer_looking_first_record_keeps_float_type_and_units(db, tmp_path):
    """A symmetric first molecule with dipole moment '0' must still register
    the property as float with units 'D', not int with no units."""
    path = _sdf_with_properties(
        tmp_path,
        [
            {"dipole moment#MOPAC#PM6-ORG": "0"},
            {"dipole moment#MOPAC#PM6-ORG": "1.85"},
        ],
        name="zero_then_nonzero.sdf",
    )
    configuration = db.create_system().create_configuration()
    configurations = read_structure_step.read(
        str(path),
        configuration,
        system_db=db,
        system=configuration.system,
    )
    assert len(configurations) == 2
    assert configurations[0].properties.type("dipole moment#MOPAC#PM6-ORG") == "float"
    assert configurations[0].properties.units("dipole moment#MOPAC#PM6-ORG") == "D"
    assert configurations[0].properties.get("dipole moment#MOPAC#PM6-ORG")[
        "dipole moment#MOPAC#PM6-ORG"
    ]["value"] == pytest.approx(0.0)
    assert configurations[1].properties.get("dipole moment#MOPAC#PM6-ORG")[
        "dipole moment#MOPAC#PM6-ORG"
    ]["value"] == pytest.approx(1.85)


def test_nonstandard_and_comma_qualified_properties_stay_untouched(db, tmp_path):
    path = _sdf_with_properties(
        tmp_path,
        [
            {
                "dipole moment,reference#MOPAC#PM6-ORG": "NIST",
                "dipole moment,weight#MOPAC#PM6-ORG": "1.0",
                "custom property#MOPAC#PM6-ORG": "42",
                "dipole moment#MOPAC#PM6-ORG": "unknown",
            }
        ],
        name="nonstandard.sdf",
    )
    configuration = db.create_system().create_configuration()
    configurations = read_structure_step.read(
        str(path),
        configuration,
        system_db=db,
        system=configuration.system,
    )
    cf = configurations[0]

    assert cf.properties.type("dipole moment,reference#MOPAC#PM6-ORG") == "str"
    assert cf.properties.units("dipole moment,reference#MOPAC#PM6-ORG") is None
    assert cf.properties.units("dipole moment,weight#MOPAC#PM6-ORG") is None
    assert cf.properties.units("custom property#MOPAC#PM6-ORG") is None
    # Non-numeric value under a qualified standard property name stays str
    assert cf.properties.type("dipole moment#MOPAC#PM6-ORG") == "str"
    assert (
        cf.properties.get("dipole moment#MOPAC#PM6-ORG")["dipole moment#MOPAC#PM6-ORG"][
            "value"
        ]
        == "unknown"
    )


def test_seamm_headers_preserve_explicit_units_and_fill_missing_standard_units(
    db, tmp_path
):
    path = _sdf_with_properties(
        tmp_path,
        [
            {
                "SEAMM|dipole moment#MOPAC#PM6-ORG|float|C*m": "6.17e-30",
                "SEAMM|dipole moment#MOPAC#PM7|float|": "1.85",
                "SEAMM|ATcT id|str|": "74-82-8_0",
            }
        ],
        name="seamm_headers.sdf",
    )
    configuration = db.create_system().create_configuration()
    configurations = read_structure_step.read(
        str(path),
        configuration,
        system_db=db,
        system=configuration.system,
    )
    cf = configurations[0]

    # Explicit units in SEAMM header are never overridden
    assert cf.properties.units("dipole moment#MOPAC#PM6-ORG") == "C*m"
    # Missing units on a standard property in SEAMM header fall back to standard units
    assert cf.properties.units("dipole moment#MOPAC#PM7") == "D"
    # Non-standard dimensionless SEAMM property stays dimensionless
    assert cf.properties.units("ATcT id") == ""


def test_existing_property_definition_is_not_overwritten(db, tmp_path):
    configuration = db.create_system().create_configuration()
    configuration.properties.add(
        "dipole moment#MOPAC#PM6-ORG",
        _type="float",
        units="e*a_0",
        description="Custom units",
    )
    path = _sdf_with_properties(
        tmp_path,
        [{"dipole moment#MOPAC#PM6-ORG": "0.73"}],
        name="existing.sdf",
    )
    read_structure_step.read(
        str(path),
        configuration,
        system_db=db,
        system=configuration.system,
    )
    assert configuration.properties.units("dipole moment#MOPAC#PM6-ORG") == "e*a_0"
    assert (
        configuration.properties.description("dipole moment#MOPAC#PM6-ORG")
        == "Custom units"
    )
    assert configuration.properties.get("dipole moment#MOPAC#PM6-ORG")[
        "dipole moment#MOPAC#PM6-ORG"
    ]["value"] == pytest.approx(0.73)
