"""
The reader/write for the ASE extended XYZ files, .extxyz
"""

import bz2
import collections
import gzip
import logging
from pathlib import Path
import shlex
import time

from molsystem import REFERENCE_ENERGIES
import numpy as np

from ..registries import register_format_checker
from ..registries import register_reader
from ..registries import register_writer
from ..registries import set_format_metadata
from ...utils import parse_indices
import seamm
from seamm_util import Q_

logger = logging.getLogger(__name__)

set_format_metadata(
    [".extxyz"],
    single_structure=False,
    dimensionality=3,
    coordinate_dimensionality=3,
    property_data=True,
    bonds=False,
    perceive_bonds=True,
    is_complete=True,
    add_hydrogens=False,
    append=True,
    extra_attributes=True,
    reference_data=True,
)


@register_format_checker(".extxyz")
def check_format(path):
    """Check if a file is an ASE style extended XYZ file

    The second line must contain something like

        "Properties=species:S:1:pos:R:3:REF_forces:R:3"

    Check for "Properties="

    Parameters
    ----------
    path : str or Path
    """
    result = False
    with open(path, "r") as fd:
        for lineno, line in enumerate(fd, start=1):
            if lineno == 2:
                if "properties=" in line.lower():
                    result = True
                break
    return result


def _rotate_stress(stress, rotation):
    """Turn a stress as the coordinates are turned.

    Parameters
    ----------
    stress : [float]
        The stress as 6 values in Voigt notation (xx, yy, zz, yz, xz, xy) or all 9.
    rotation : numpy.ndarray
        The 3x3 rotation for row vectors, from ``Cell.from_vectors``.

    Returns
    -------
    [float]
        The stress in the same form.
    """
    if np.array_equal(rotation, np.eye(3)):
        return stress
    if len(stress) == 6:
        xx, yy, zz, yz, xz, xy = stress
        S = np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])
    elif len(stress) == 9:
        S = np.array(stress).reshape(3, 3)
    else:
        raise ValueError(f"The stress should have 6 or 9 values, not {len(stress)}.")
    S = rotation.T @ S @ rotation
    if len(stress) == 9:
        return S.ravel().tolist()
    return [float(S[i, j]) for i, j in ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))]


@register_reader(".extxyz -- ASE style extended XYZ file")
def load_extxyz(
    path,
    configuration,
    extension=".extxyz",
    add_hydrogens=False,
    system_db=None,
    system=None,
    indices="1:end",
    subsequent_as_configurations=False,
    system_name="from file",
    configuration_name="sequential",
    printer=None,
    references=None,
    bibliography=None,
    step=None,
    perceive_bonds=True,
    **kwargs,
):
    """Read an extended XYZ File

    See https://www.ovito.org/manual/reference/file_formats/input/xyz.html
    and https://ase-lib.org/ase/io/formatoptions.html#extxyz
    for a description of the format.

    Parameters
    ----------
    file_name : str or Path
        The path to the file, as either a string or Path.

    configuration : molsystem.Configuration
        The configuration to put the imported structure into.

    extension : str, optional, default: None
        The extension, including initial dot, defining the format.

    add_hydrogens : bool = False
        Whether to add any missing hydrogen atoms.

    system_db : System_DB = None
        The system database, used if multiple structures in the file.

    system : System = None
        The system to use if adding subsequent structures as configurations.

    indices : str = "1:end"
        The generalized indices (slices, SMARTS, etc.) to select structures
        from a file containing multiple structures.

    subsequent_as_configurations : bool = False
        Normally and subsequent structures are loaded into new systems; however,
        if this option is True, they will be added as configurations.

    system_name : str = "from file"
        The name for systems. Can be directives like "SMILES" or
        "Canonical SMILES". If None, no name is given.

    configuration_name : str = "sequential"
        The name for configurations. Can be directives like "SMILES" or
        "Canonical SMILES". If None, no name is given.

    printer : Logger or Printer
        A function that prints to the appropriate place, used for progress.

    references : ReferenceHandler = None
        The reference handler object or None

    bibliography : dict
        The bibliography as a dictionary.

    step : seamm.Node
        The step running, so we can access parameters, etc.

    Returns
    -------
    [Configuration]
        The list of configurations created.
    """
    # Get the values of the parameters, dereferencing any variables
    P = step.parameters.current_values_to_dict(context=seamm.flowchart_variables._data)
    save_properties = P["save properties"]

    configurations = []

    if isinstance(path, str):
        path = Path(path)

    path = path.expanduser().resolve()

    # Get the information for progress output, if requested.
    n_records = 0
    with (
        gzip.open(path, mode="rt")
        if path.suffix == ".gz"
        else bz2.open(path, mode="rt") if path.suffix == ".bz2" else open(path, "r")
    ) as fd:
        # A frame is a line with the number of atoms, a comment line, and the
        # atoms. Count frames that way: the comment line need not say Properties=.
        lines = iter(fd)
        for line in lines:
            if line.strip() == "":
                continue
            try:
                natoms = int(line.strip())
            except ValueError:
                break
            if next(lines, None) is None:
                break
            for _ in range(natoms):
                if next(lines, None) is None:
                    break
            n_records += 1
    if n_records == 0:
        raise ValueError(f"The file {path} contains no structures.")
    if printer is not None:
        printer("")
        printer(f"    The .extxyz file contains {n_records} data blocks.")
        last_percent = 0
        t0 = time.time()
        last_t = t0

    # Get the indices to pick
    indices = parse_indices(indices, n_records)
    n_structures = len(indices)
    if n_structures == 0:
        return configurations
    stop = indices[-1]

    record_no = 0
    n_perceived = 0
    n_perceived_structures = 0
    n_ordered = 0
    n_unordered = 0
    structure_no = 0
    line_no = 0
    section = None
    with (
        gzip.open(path, mode="rt")
        if path.suffix == ".gz"
        else bz2.open(path, mode="rt") if path.suffix == ".bz2" else open(path, "r")
    ) as fd:
        for line in fd:
            line_no += 1
            line = line.strip()
            if section is None:
                record_no += 1
                if record_no > stop:
                    break
                try:
                    natoms = int(line)
                except Exception as e:
                    print(e)
                    print(f"{line_no}: {line}")
                    raise
                section = "header"
                atom = 0
            elif section == "header":
                # the header line like
                # Lattice="10.81905 0..." Properties=species:S:1:pos:R:3:REF_forces:R:3
                # REF_energy=-12.0786 REF_stress="0.0054339 ..." pbc="T T T"
                s = shlex.shlex(line, posix=True)
                s.whitespace_split = True
                header = {}
                for tmp in s:
                    if "=" not in tmp:
                        # A plain word in the comment line
                        continue
                    key, value = tmp.split("=", 1)
                    if key.startswith("REF_"):
                        key = key[4:]
                    header[key] = value
                if "Properties" not in header:
                    # As ASE: just the element symbols and positions
                    header["Properties"] = "species:S:1:pos:R:3"
                tmp = header["Properties"].replace("REF_", "").split(":")
                meta = [
                    (key, kind, int(n))
                    for key, kind, n in zip(tmp[0::3], tmp[1::3], tmp[2::3])
                ]
                data = {key: [] for key, _, _ in meta}
                nvalues = [n for _, _, n in meta]
                ncolumns = sum(nvalues)
                section = "atoms"
            else:
                tmp = line.split()
                if len(tmp) != ncolumns:
                    raise ValueError(
                        f"There is an error in line {line_no}: \n\t{line}\n\t{meta}"
                    )
                i = 0
                for key, kind, n in meta:
                    i0 = i
                    i += n
                    if n == 1:
                        if kind == "S":
                            data[key].append(tmp[i0])
                        elif kind == "R":
                            data[key].append(float(tmp[i0]))
                        elif kind == "I":
                            data[key].append(int(tmp[i0]))
                    else:
                        if kind == "S":
                            data[key].append(tmp[i0:i])
                        elif kind == "R":
                            data[key].append([float(v) for v in tmp[i0:i]])
                        elif kind == "I":
                            data[key].append([int(v) for v in tmp[i0:i]])
                atom += 1
                if atom == natoms:
                    section = None
                    # Last atom ... create the configuration
                    if record_no not in indices:
                        continue

                    structure_no += 1

                    # See if the system and configuration names are given
                    if "SEAMM/system_name" in header:
                        sysname = header["SEAMM/system_name"]
                        have_sysname = True
                    else:
                        have_sysname = False
                        sysname = None
                    if "SEAMM/configuration_name" in header:
                        confname = header["SEAMM/configuration_name"]
                    else:
                        confname = None

                    # See if either the system or configuration names are "title"
                    if (
                        system_name is not None
                        and system_name.lower() in ("keep current name", "title")
                        and have_sysname
                    ):
                        # Reuse the system if it exists
                        if system_db.system_exists(sysname):
                            system = system_db.get_system(sysname)
                        elif structure_no > 1:
                            system = system_db.create_system(name=sysname)
                            # Must create a configuration!
                            configuration = system.create_configuration()
                        if configuration_name.lower() in ("keep current name", "title"):
                            names = system.configuration_names
                            if confname in names:
                                cid = system.get_configuration_id(confname)
                                configuration = system.get_configuration(cid)
                            elif structure_no > 1:
                                configuration = system.create_configuration(
                                    name=confname
                                )
                    elif structure_no > 1:
                        if subsequent_as_configurations:
                            configuration = system.create_configuration()
                        else:
                            system = system_db.create_system()
                            configuration = system.create_configuration()

                    # A frame read over a periodic configuration must not stay
                    # periodic. (Before clearing: molsystem cannot change the
                    # periodicity of an empty periodic configuration.)
                    periodic = "pbc" in header and header["pbc"] == "T T T"
                    if not periodic and configuration.periodicity != 0:
                        configuration.periodicity = 0

                    # Overwriting a configuration that has a structure: start
                    # from an empty one, as the other readers do.
                    if configuration.n_atoms > 0:
                        configuration.clear()

                    # The rotation from the file's orientation to that of SEAMM's cell
                    rotation = np.eye(3)
                    if periodic:
                        configuration.periodicity = 3
                        if "Lattice" not in header:
                            raise ValueError(
                                f"record {record_no} ending at line {line_no} is "
                                "periodic, but no Lattice given"
                            )
                        tmp = [float(v) for v in header["Lattice"].split(" ")]
                        vectors = [tmp[i : i + 3] for i in range(0, 9, 3)]
                        # SEAMM's cell is always in the standard orientation, so the
                        # positions, forces, etc. must be turned as the cell is.
                        rotation = configuration.cell.from_vectors(vectors)

                        # Stresses?
                        if save_properties and "stress" in header:
                            prop = (
                                "stress"
                                if "model" not in header
                                else f"stress#{header['model']}"
                            )
                            if not configuration.properties.exists(prop):
                                configuration.properties.add(
                                    prop,
                                    _type="json",
                                    units="MPa",
                                    description="Stress in Voigt notation 6-vector",
                                )
                            units = configuration.properties.units(prop)
                            factor = Q_("eV/Å^3").m_as(units)
                            stress = [
                                float(v) * factor for v in header["stress"].split()
                            ]
                            stress = _rotate_stress(stress, rotation)
                            configuration.properties.put(prop, stress)

                    configuration.atoms.append(symbol=data["species"])
                    configuration.atoms.set_coordinates(
                        np.array(data["pos"]) @ rotation, fractionals=False
                    )
                    # Extended XYZ carries no connectivity, so perceive the bonds
                    # from the geometry if asked (molsystem >= 2026.9.17).
                    if perceive_bonds and configuration.bonds.n_bonds == 0:
                        n_perceived += configuration.perceive_bonds()
                        n_perceived_structures += 1
                        # The perceived bonds are single bonds: give the molecules
                        # their bond orders, or ethylene reads as [CH2+][CH2-]
                        if configuration.periodicity == 0:
                            charge = header.get("charge", header.get("total_charge"))
                            try:
                                charge = None if charge is None else int(charge)
                            except ValueError:
                                charge = None
                            ok, failed = configuration.assign_bond_orders(charge=charge)
                            n_ordered += ok
                            n_unordered += failed
                    if save_properties and "forces" in data:
                        factor = Q_("eV/Å").m_as("kJ/mol/Å")
                        g = -factor * np.array(data["forces"]) @ rotation
                        configuration.atoms.set_gradients(g, fractionals=False)
                    if save_properties and "velocities" in data:
                        # Extended XYZ (ASE) velocities are in (eV/amu)^0.5, the
                        # inverse of what the writer converts to
                        factor = Q_("eV^0.5/amu^0.5").m_as("Å/fs")
                        velocities = factor * np.array(data["velocities"]) @ rotation
                        configuration.atoms.set_velocities(
                            velocities, fractionals=False
                        )
                    if save_properties and "charge" in data:
                        # Per-atom charges (a 'charge:R:1' column) go onto the
                        # structure's standard 'charge' attribute.
                        atoms = configuration.atoms
                        if "charge" not in atoms:
                            atoms.add_attribute(
                                "charge",
                                coltype="float",
                                configuration_dependent=True,
                            )
                        atoms["charge"][0:] = data["charge"]

                    # Add other properties from the header
                    if save_properties and "energy" in header:
                        prop = (
                            "energy"
                            if "model" not in header
                            else f"energy#{header['model']}"
                        )
                        if not configuration.properties.exists(prop):
                            configuration.properties.add(
                                prop,
                                _type="float",
                                units="kJ/mol",
                                description="The energy -- usually potential energy",
                            )
                        units = configuration.properties.units(prop)
                        factor = Q_("eV").m_as(units)
                        configuration.properties.put(
                            prop, float(header["energy"]) * factor
                        )

                    configurations.append(configuration)

                    logger.debug(f"   added system {system_db.n_systems}: {record_no}")

                    # Set the system name
                    if system_name is not None and system_name != "":
                        lower_name = system_name.lower()
                        if lower_name in ("keep current name", "title"):
                            if sysname is not None:
                                system.name = sysname
                            else:
                                system.name = f"{path.stem}_{record_no}"
                        elif "canonical smiles" in lower_name:
                            system.name = configuration.canonical_smiles
                        elif "isomeric smiles" in lower_name:
                            system.name = configuration.isomeric_smiles
                        elif "smiles" in lower_name:
                            system.name = configuration.smiles
                        elif "iupac" in lower_name:
                            system.name = configuration.PC_iupac_name
                        elif "inchikey" in lower_name:
                            system.name = configuration.inchikey
                        elif "inchi" in lower_name:
                            system.name = configuration.inchi
                        elif "file name" in lower_name:
                            system.name = path.stem
                        elif "formula" in lower_name:
                            system.name = configuration.formula()[0]
                        elif "empirical formula" in lower_name:
                            system.name = configuration.formula()[1]
                        else:
                            system.name = system_name

                    # And the configuration name
                    if configuration_name is not None and configuration_name != "":
                        lower_name = configuration_name.lower()
                        if lower_name in ("keep current name", "title"):
                            if confname:
                                configuration.name = confname
                            else:
                                configuration.name = f"{path.stem}_{record_no}"
                        elif "canonical smiles" in lower_name:
                            configuration.name = configuration.canonical_smiles
                        elif "smiles" in lower_name:
                            configuration.name = configuration.smiles
                        elif "iupac" in lower_name:
                            configuration.name = configuration.PC_iupac_name
                        elif "inchikey" in lower_name:
                            configuration.name = configuration.inchikey
                        elif "inchi" in lower_name:
                            configuration.name = configuration.inchi
                        elif lower_name == "sequential":
                            configuration.name = str(record_no)
                        elif "file name" in lower_name:
                            configuration.name = path.stem
                        elif "formula" in lower_name:
                            configuration.name = configuration.formula()[0]
                        elif "empirical formula" in lower_name:
                            configuration.name = configuration.formula()[1]
                        else:
                            configuration.name = configuration_name
                    logger.debug(f"   added system {system_db.n_systems}: {record_no}")

                    if printer:
                        percent = int(100 * structure_no / n_structures)
                        if percent > last_percent:
                            t1 = time.time()
                            if t1 - last_t >= 60:
                                t = int(t1 - t0)
                                rate = structure_no / (t1 - t0)
                                t_left = int((n_structures - structure_no) / rate)
                                printer(
                                    f"\t{structure_no:6} ({percent}%) structures "
                                    f"read in {t} seconds. About {t_left} seconds "
                                    "remaining."
                                )
                                last_t = t1
                                last_percent = percent

    if printer:
        t1 = time.time()
        rate = structure_no / (t1 - t0)
        printer(
            f"    Read {structure_no} structures in {t1 - t0:.1f} "
            f"seconds = {rate:.2f} per second."
        )
        if n_perceived_structures > 0:
            printer(
                f"    Perceived {n_perceived} bonds from the geometry in "
                f"{n_perceived_structures} structures."
            )
            if n_ordered + n_unordered > 0:
                text = f"    Assigned bond orders to {n_ordered} molecules"
                if n_unordered > 0:
                    text += (
                        f"; {n_unordered} could not be assigned (e.g. hypervalent "
                        "ones such as PF6-) and have single bonds only"
                    )
                printer(text + ".")

        ns = len({c.system.name for c in configurations})
        nc = len({c.name for c in configurations})
        printer(
            f"    {ns} systems and {nc} configurations store the trajectory. The last"
            " is"
        )
        printer(f"               system = {configurations[-1].system.name}")
        printer(f"        configuration = {configurations[-1].name}")

    return configurations


def _latest_property(properties, pattern):
    """The most recent property matching ``pattern``, ignoring its statistics.

    A quantity averaged over an MD trajectory is stored alongside its
    statistics, named with a comma: ``potential energy#LAMMPS#oplsaa+`` comes
    with ``potential energy, stderr#...``, ``, tau#...`` and
    ``, inefficiency#...``. The trailing ``*`` in a pattern matches those too,
    so taking the last match picked ``inefficiency`` -- a dimensionless
    diagnostic rather than the energy.

    That surfaced as a crash, because ``inefficiency`` carries no units and
    ``Q_("")`` raises. The quieter danger is the same selection landing on
    ``stderr``, which *is* an energy in the right units: the standard error
    would then have been written as ``REF_energy`` with nothing to show for
    it. Reference data is the last place to guess.

    The base quantity never has a comma in its name, which is what separates
    it from its statistics. Anything after ``#`` is the code and model and is
    left alone.

    Returns the property key, or None when nothing matches.
    """
    matches = [key for key in properties.list(pattern) if "," not in key.split("#")[0]]
    if len(matches) == 0:
        return None
    # More than one means several models; the most recent is the likely one.
    return matches[-1]


def _reference(configuration, model, kinds):
    """The energy, gradients and stress to write, all from one model.

    The first of ``kinds`` that the configuration has (for ``model``, if given)
    is the energy. One without units cannot be converted, and writing it
    unconverted would put an unknown scale in a reference-data file, so it is
    passed over with a warning.

    Returns the dict from molsystem's ``properties.reference()``.
    """
    properties = configuration.properties
    for kind in kinds:
        reference = properties.reference(model=model, energy=kind)
        key = reference["energy"]
        if key is None:
            continue
        units = properties.units(key)
        if units is None or units == "":
            logger.warning(
                f"Not writing REF_energy from '{key}': the property carries no "
                "units, so it cannot be converted to eV."
            )
            continue
        return reference
    # No energy: the gradients of the model, or the latest, if any
    return properties.reference(model=model, energy="")


def _vector_property(configuration, key, natoms):
    """An extxyz R:3 property needs one three-vector per atom."""
    data = configuration.properties.get(key)[key]["value"]
    expected = (natoms, 3)
    message = f"{configuration.name}: expected {key} to have shape {expected}"
    try:
        vectors = np.asarray(data)
    except ValueError as exc:
        raise ValueError(message) from exc
    if vectors.shape != expected:
        raise ValueError(f"{message}, got {vectors.shape}")
    return vectors


def quoted(value):
    """A value for the comment line of an extended XYZ file: in double quotes, with
    any backslash or double quote in it escaped, so that a value with spaces, '=' or
    quotes reads back as itself -- here and in ASE. (ASE does not quote a value that
    only contains '=', and then reads 'a_toO= pbc="F F F"' as the one value
    'a_toO=pbc=F F F'.)"""
    text = str(value).replace("\\", "\\\\").replace('"', '\\"')
    return f'"{text}"'


@register_writer(".extxyz -- ASE style extended XYZ file")
def write_extxyz(
    path,
    configurations,
    extension=None,
    remove_hydrogens="no",
    printer=None,
    references=None,
    bibliography=None,
    append=False,
    extra_attributes="",
    model=None,
    energy_property=None,
    **kwargs,
):
    """Write to .extxyz files.

    Parameters
    ----------
    path : str
        Name of the file

    configurations : [Configuration]
        The SEAMM configurations to write

    extension : str, optional, default: None
        The extension, including initial dot, defining the format.

    remove_hydrogens : str = "no"
        Whether to remove hydrogen atoms before writing the structure to file.

    printer : Logger or Printer
        A function that prints to the appropriate place, used for progress.

    references : ReferenceHandler = None
        The reference handler object or None

    bibliography : dict
        The bibliography as a dictionary.

    append : bool
        Whether to append to the file.

    extra_attributes : str
        Extra attributes of the configuration as a string with key="value" ...
        Where quotes are needed if the value contains blanks.

    model : str, optional
        The code and model whose energy, forces and stress to write, e.g.
        'ORCA#DFT@B3LYP/def2-SVP', or the model alone. By default the model of the
        energy stored last. The energy, forces and stress always come from one
        model: see ``molsystem``'s ``properties.reference()``.

    energy_property : str, optional
        The kind of energy to write as REF_energy, e.g. 'total energy'. By default
        the first stored of ``molsystem.REFERENCE_ENERGIES``.
    """
    if model is not None and str(model).strip() in ("", "most recent"):
        model = None
    if energy_property is not None and str(energy_property).strip() in (
        "",
        "default",
    ):
        energy_property = None
    if energy_property is None:
        kinds = REFERENCE_ENERGIES
    else:
        kinds = (energy_property,)
    choices = collections.Counter()  # (energy kind, model) -> number of structures
    alternatives = set()  # the other models with the chosen kind of energy

    if isinstance(path, str):
        path = Path(path)
    path = path.expanduser().resolve()

    n_structures = len(configurations)
    last_percent = 0
    last_t = t0 = time.time()
    structure_no = 0
    present = []  # (name, the data written) for each structure

    mode = "a" if append else "w"
    with (
        gzip.open(path, mode=mode + "t")
        if path.suffix == ".gz"
        else (
            bz2.open(path, mode=mode + "t")
            if path.suffix == ".bz2"
            else open(path, mode)
        )
    ) as fd:
        for configuration in configurations:
            natoms = configuration.n_atoms
            text = [str(natoms)]
            header = "Properties=species:S:1:pos:R:3"
            model_written = ""
            has = set()

            # The energy, gradients and stress, all from one model
            reference = _reference(configuration, model, kinds)
            if reference["model"]:
                model_written = reference["model"]

            # Other columns for the atoms...
            have_gradients = "no"
            if reference["gradients"] is not None:
                header += ":REF_forces:R:3"
                have_gradients = reference["gradients"]
            elif (
                configuration.atoms.have_gradients
                and model is None
                and reference["energy"] is None
            ):
                # In the atom tables, from whichever calculation set them. Not
                # with an energy, whose model they may not be.
                header += ":REF_forces:R:3"
                have_gradients = "atoms"

            have_velocities = "no"
            if configuration.atoms.have_velocities:
                # In the atom tables
                header += ":velocities:R:3"
                have_velocities = "atoms"
            else:
                key = _latest_property(configuration.properties, "velocities*")
                if key is not None:
                    header += ":velocities:R:3"
                    have_velocities = key

            # Per-atom charges, if the structure carries them (e.g. set by the
            # Atomic Charges step). Written as a 'charge:R:1' column, in elementary
            # charge units. Only the 'charge' Properties column is added here; it
            # must precede the space-separated attributes (pbc/Lattice/...) below.
            # A configuration whose calculation failed can have the column (from
            # the others) but no values: then it has no charges
            have_charges = "charge" in configuration.atoms and all(
                q is not None for q in configuration.atoms["charge"]
            )
            if have_charges:
                header += ":charge:R:1"

            key = reference["energy"]
            if key is not None:
                units = configuration.properties.units(key)
                E = configuration.properties.get(key)[key]["value"]
                E *= Q_(units).m_as("eV")
                header += f" REF_energy={E:.5f}"
                header += f" REF_energy_property={quoted(reference['energy kind'])}"
                has.add("REF_energy")
                choices[(reference["energy kind"], reference["model"])] += 1
                alternatives.update(
                    m for m in reference["models"] if m != reference["model"]
                )

            if configuration.periodicity == 3:
                header += ' pbc="T T T" Lattice="'
                vectors = configuration.cell.vectors()
                vectors = [f"{v:.5f}" for row in vectors for v in row]
                header += " ".join(vectors)
                header += '"'

                # The stress, from the same model as the energy and forces
                key = reference["stress"]
                if key is not None and configuration.properties.units(key):
                    stresses = configuration.properties.get(key)[key]["value"]
                    units = configuration.properties.units(key)
                    header += ' REF_stress="'
                    factor = Q_(units).m_as("eV/Å^3")
                    stresses = [f"{factor * v:.7f}" for v in stresses]
                    header += " ".join(stresses)
                    header += '"'

            if "model=" not in extra_attributes and model_written != "":
                header += f" model={quoted(model_written)}"

            header += f" SEAMM/system_name={quoted(configuration.system.name)}"
            header += f" SEAMM/configuration_name={quoted(configuration.name)}"

            if extra_attributes != "":
                header += " "
                header += extra_attributes

            text.append(header)

            # Now for the atoms, potentially with forces and velocities
            symbols = configuration.atoms.symbols
            xyzs = configuration.atoms.get_coordinates(fractionals=False)

            if have_gradients == "no":
                forces = [[0.0] * 3 for _ in range(natoms)]
            elif have_gradients == "atoms":
                gradients = configuration.atoms.get_gradients(
                    fractionals=False, as_array=True
                )
                factor = Q_("kJ/mol/Å").m_as("eV/Å")
                forces = (-gradients * factor).tolist()
            else:
                gradients = _vector_property(configuration, have_gradients, natoms)
                units = configuration.properties.units(have_gradients)
                factor = Q_(units).m_as("eV/Å")
                forces = (-gradients * factor).tolist()

            if have_velocities == "no":
                velocities = [[0.0] * 3 for _ in range(natoms)]
            elif have_velocities == "atoms":
                velocities = configuration.atoms.get_velocities(
                    fractionals=False, as_array=True
                )
                factor = Q_("Å/fs").m_as("eV^0.5/amu^0.5")
                velocities = (velocities * factor).tolist()
            else:
                velocities = _vector_property(configuration, have_velocities, natoms)
                units = configuration.properties.units(have_velocities)
                factor = Q_(units).m_as("eV^0.5/amu^0.5")
                velocities = (velocities * factor).tolist()

            if have_charges:
                charges = list(configuration.atoms["charge"])
            else:
                charges = [0.0] * natoms

            for symbol, xyz, force, velocity, charge in zip(
                symbols, xyzs, forces, velocities, charges, strict=True
            ):
                line = f"{symbol:<2} "
                line += " ".join([f"{v:14.8f}" for v in xyz])

                if have_gradients != "no":
                    line += " "
                    line += " ".join([f"{v:14.8f}" for v in force])

                if have_velocities != "no":
                    line += " "
                    line += " ".join([f"{v:14.8f}" for v in velocity])

                if have_charges:
                    line += f" {charge:14.8f}"

                text.append(line)
            text = "\n".join(text)

            if have_gradients != "no":
                has.add("REF_forces")
            if have_charges:
                has.add("charges")
            present.append((configuration.name, has))
            structure_no += 1

            fd.write(text)
            fd.write("\n")

            if printer:
                percent = int(100 * structure_no / n_structures)
                if percent > last_percent:
                    t1 = time.time()
                    if t1 - last_t >= 60:
                        t = int(t1 - t0)
                        rate = structure_no / (t1 - t0)
                        t_left = int((n_structures - structure_no) / rate)
                        printer(
                            f"\t{structure_no:6} ({percent}%) structures wrote in {t} "
                            f"seconds. About {t_left} seconds remaining."
                        )
                        last_t = t1
                        last_percent = percent

    if printer:
        t1 = time.time()
        rate = structure_no / (t1 - t0)
        printer(
            f"    Wrote {structure_no} structures in {t1 - t0:.1f} seconds = "
            f"{rate:.2f} per second"
        )

    # What was written as the reference energy, and from which model
    if printer and structure_no > 0:
        for (kind, which), n in sorted(choices.items(), key=lambda x: -x[1]):
            printer(
                f"    REF_energy is the {kind} of {which or 'no named model'} for "
                f"{n} of the {structure_no} structures."
            )
        if alternatives and model is None:
            printer(
                "    The structures also have energies from "
                + ", ".join(sorted(alternatives))
                + ". The energy stored last was written; give the model to choose."
            )

    # A file of reference data without any energy or forces is likely a mistake,
    # e.g. the calculation's energy or gradients were not stored as properties.
    if structure_no > 0:
        found = set().union(*(data for _, data in present))
        missing = [x for x in ("REF_energy", "REF_forces") if x not in found]
        if missing:
            which = "" if model is None else f" for the model {model}"
            text = (
                f"Warning: none of the {structure_no} structures written to "
                f"{path.name} has {' or '.join(missing)}{which}. Is the "
                "calculation storing its energy and gradients as properties?"
            )
            logger.warning(text)
            if printer:
                printer("    " + text)

    # Structures without data that others in the file have, e.g. from a failed
    # calculation: written, but said loudly, since a training set may need it
    found = set().union(*(data for _, data in present))
    lacking = [(name, sorted(found - data)) for name, data in present if found - data]
    if lacking:
        lines = [
            f"Warning: {len(lacking)} of the {structure_no} structures written to "
            f"{path.name} lack data that the others have:"
        ]
        for name, missing in lacking[:20]:
            lines.append(f"    {name}: no {', '.join(missing)}")
        if len(lacking) > 20:
            lines.append(f"    ... and {len(lacking) - 20} more")
        text = "\n".join(lines)
        logger.warning(text)
        if printer:
            printer("    " + text.replace("\n", "\n    "))
    return configurations
