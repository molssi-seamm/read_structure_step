=======
History
=======
2027.1.1 -- Bugfix: extended XYZ crystals whose cell is turned
    * SEAMM keeps cells in a standard orientation: a along x, and b in the xy plane. For
      a crystal in an extended XYZ file whose lattice vectors were in any other
      orientation, the atoms were left as they were in the file, so they did not fit the
      cell, and the structure was wrong without any message. They are now turned with
      the cell, and so are the forces, velocities and stress.
    * Files with the cell in the standard orientation, which includes all those that
      SEAMM writes, were and are read correctly, as were crystals in CIF files.

2026.12.29 -- Write Structure: job: file names
    * ``job:NAME`` in Write Structure now writes the file at the top of the job, as in
      the rest of SEAMM and as ``/NAME`` already did, for example to append the
      structures of all the iterations of a loop to one file. It used to write a file
      literally named "job:NAME" in the folder of each iteration. ``job://<n>/NAME``,
      in another job, is an error.

2026.12.20 -- job: references through SEAMM's shared code
    * A ``job:`` file name is now resolved by SEAMM itself, the one place for such
      references, rather than by code of this step's own. A file of another job
      (``job://<n>/...``) that is archived in a loop's ``seamm_iterations.zip`` is
      copied into this job and read from there. ``job:NAME`` names a file of this
      job, as elsewhere in SEAMM. Needs seamm 2026.12.20.

2026.12.16 -- Extended XYZ: the energy, forces and stress always from one model
    * REF_energy and REF_forces were chosen separately, each as the last of the
      matching properties in the database's order: the property defined last, not
      the value stored last. With two models on the same structures, the energy,
      and separately the forces, could silently come from either. Now the energy is
      the one stored last, and the forces and stress are from the same model; forces
      from another model only are not written.
    * The comment line now says which energy was written, e.g.
      ``REF_energy_property="total energy"``, next to ``model=``: DfE0, when stored,
      is preferred to the total energy. The job's output says the kind and model,
      and which other models the structures have energies from.
    * New options of Write Structure for extended XYZ: "Energy and forces from"
      (a code and model, e.g. ORCA#DFT@B3LYP/def2-SVP, or a variable; by default the
      most recent) and "Energy to write" (e.g. total energy).
    * A file written with no REF_energy or no REF_forces at all is reported in the
      job's output, since the energy or gradients were likely not stored.
    * Splitting the output into several files now passes the extra attributes on.
    * Needs molsystem 2026.12.16 (``properties.reference()``).

2026.11.19.2 -- MOPAC files: blank lines of the geometry kept as "."
    * The verbatim geometry of a MOPAC file (``MOPAC geometry``) had empty lines, which
      a data item of an SDF file cannot hold; they are now written as ".", as in the
      PM-8 reference set's SDF records.
    * Needs molsystem 2026.11.19.1, whose bond orders give species with no
      closed-shell Lewis structure radicals, lone-atom ligands of metals their anions,
      and leave Open Babel's own data out of the properties.

2026.11.19.1 -- The reference data of MOPAC files are kept
    * MOPAC parameterization files (.mop) carry reference data on their reference line:
      experimental or calculated enthalpies of formation, entropies, heat capacities,
      dipole moments, ionization energies and geometries, with their sources. They
      were dropped; they are now stored as properties, in SEAMM's units and with the
      names of the PM-8 reference set's SDF records, as are the MOPAC heat of
      formation in the comment lines and the keyword and reference lines themselves.
    * The sources are keys into a BibTeX bibliography. With a references.bib in the
      file's directory or a parent, each value also says where in the source it is and
      how it was derived, the cited BibTeX entries are kept with the structure, and
      values from calculated sources are tagged with the source rather than as
      experimental.

2026.11.19 -- MOPAC files: geometries read without MOPAC, and metal complexes bonded correctly
    * The bonds of MOPAC (.mop) files came from Open Babel's perception, which gets
      metal complexes wrong: CO as [C+2][O-], acetates with charged carbons, Cp as
      sigma-bonded radicals. They are now perceived from the distances and assigned
      as molsystem does, with metal complexes ionic + dative: every metal-ligand bond
      is a dative bond from the ligand's donor atom to the metal, each ligand has its
      closed-shell Lewis structure, metal-metal bonds are single bonds, and the metals
      carry the rest of the charge.
    * The geometry is converted as MOPAC reads it (Cartesians, Z-matrices with dummy
      atoms, or both mixed) without running MOPAC. Files with dummy atoms needed a
      MOPAC run before, and reading one outside a Read Structure step failed.
      Geometries with translation vectors are still read with Open Babel.
    * Needs molsystem 2026.11.19.

2026.11.9 -- Bugfix: XYZ files with several structures and no blank lines between them
    * An XYZ file with several structures, each starting with its number of atoms but
      with no blank line between them, was read as one structure: the first, with the
      rest lost. The step now reads the number of atoms and takes that many, so such
      files read in full (a 1694-structure thermochemistry set now gives 1694
      structures). Files without atom counts, where blank lines separate the
      structures, and the Minnesota layout read as before; each structure's layout is
      decided from its own first lines.
    * Structures to read now counts structures rather than blank lines.
    * A message from Open Babel with a character outside ASCII stopped the reading
      with a UnicodeDecodeError; such messages are now read whole.
    * A structure without an atom count lost its comment line, which was joined to the
      count put in its place.

2026.11.6 -- Says which structure is current after reading several
    * When a file holds more than one structure, the step now says which one is the
      current configuration afterwards: the last one read, which the following steps
      work on. A file with an unexpected extra structure, for example an SDF file with
      a second molecule appended, otherwise silently changes what the rest of the
      flowchart computes. Set "Structures to read" to 1 to read only the first.
    * Reading a tar file now ends with the same information, and its summary names
      the tar file instead of printing an internal object.
    * The user guide describes reading files with several structures.

2026.10.31 -- Bugfix: molecules read from extended XYZ had no bond orders
    * With "perceive bonds", the bonds found from the geometry of an extended XYZ file
      were all single bonds, so the molecules' SMILES were charge-separated (ethylene
      ``[CH2+][CH2-]``, acetone ``C[C+](C)[O-]``) and steps that use them, such as the
      Thermochemistry step's CBH fragments, silently worked with the wrong molecules.
      The molecules now get their bond orders and formal charges (molsystem
      2026.10.31); the output says how many, and how many could not be assigned (e.g.
      hypervalent PF6-, which keeps its single bonds). A charge given in the file's
      header is used to check the molecules' charges.

2026.10.30 -- Bugfix: SDF files written by SEAMM put later structures in the first system
    * An SDF file with several structures written by SEAMM, which carries the system
      and configuration names, was read wrongly when the configuration name was not
      taken from the file (the default, the canonical SMILES): every structure after
      the first went into the first structure's configuration, overwriting it, and
      the later systems were left empty, so a calculation ran on the wrong molecule
      under the right name. Each structure now goes into a configuration of its own
      system.

2026.10.29.1 -- Bugfix: Li+ and other ions were bonded in plain XYZ files
    * A plain XYZ file is read with Open Babel, which bonds atoms by their distances,
      so an Li+ 1.9 Å from a carbonyl O was bonded to it, making an odd-electron
      "molecule" that steps such as MBE refuse. Bonds to the alkali and alkaline-earth
      metals are now removed, as SEAMM's own bond perception (used for extended XYZ
      and periodic structures) already does: in molecular systems they are ions. A
      salt molecule such as LiF read from an XYZ file is now two ions; read it from
      SMILES or an SDF file with its bond to keep it bonded.

2026.10.29 -- Bugfix: names with quotes in extended XYZ files
    * The system and configuration names and the model on the comment line of an
      extended XYZ file were quoted but not escaped, so a name with a double quote or
      a backslash in it broke the line. They are now escaped, so that any name --
      with spaces, '=', quotes or backslashes -- reads back as itself, here and in
      ASE. (ASE itself writes a value with '=' but no space without quotes, and then
      reads 'a_toO= pbc="F F F"' as the one value 'a_toO=pbc=F F F'.)

2026.10.25 -- Bugfix: one failed calculation stopped an extxyz file part way
    * When the structures had per-atom charges (e.g. DDEC6) and one structure's
      calculation had failed, writing an extended XYZ file stopped with a TypeError at
      that structure, and the ones after it were not written (job 5413: 19 of 36). The
      failed structure is now written without the charges, energy or forces it lacks,
      and the others in full.
    * After writing, any structures that lack data the others in the file have are
      listed in a warning, e.g. "failed: no REF_energy, charges", so a training set
      can leave them out.

2026.10.22 -- Bugfix: the structures in an SDF file are named by their titles
    * Reading an SDF file without SEAMM's data block, with "title" or "keep current
      name", named every configuration "None". The systems and configurations are now
      named by each record's title line, or the file's name and the record's number
      when the title is empty.
    * "keep current name" now keeps the name of a system or configuration that has
      one, as for the other formats, rather than replacing it with the file's.

2026.10.20 -- Bugfix: reading no structure did not stop the flowchart
    * When no structure in a file could be read, the step reported the errors and
      the flowchart went on with an empty structure. It now stops with an error.

2026.10.18 -- Internal: read the output files from disk
    * seamm-exec 2026.10.18 no longer reads the files a calculation returns into memory,
      since they can be gigabytes. Reading MOPAC input through MOPAC now reads the ones
      it needs from the step's directory, which works with earlier versions of seamm-
      exec too.

2026.10.9 -- Bugfix: "keep current name" was used as the name itself
    * Reading XYZ, SMILES, MOL2, MOPAC, CIF, mmCIF and other files through Open Babel
      with the system or configuration name set to "keep current name" (the default
      for the system) named the system "keep current name": every structure read that
      way had the same name, and steps selecting systems by name could not tell them
      apart. Now a system or configuration keeps its name, and one without a name yet
      takes the name in the file -- its title, else the file's name -- as SDF and
      extended XYZ files already did.
    * Internal: requires Python 3.12.

2026.10.6 -- Bugfix: extended XYZ files with velocities could not be read
    * Reading an extended XYZ file with a velocities column failed: the velocities,
      in (eV/amu)^0.5 as the writer writes them, were converted from ASE's unit of
      time instead. They are now read in Å/fs, and a file written by this step reads
      back the same.

2026.10.5 -- Job-level files for parallel loops
    * Files named ``/name`` are written to the job's own directory (``Node.job_path``)
      and read from it or, in an iteration of a parallel loop (loop_step 2026.10.5),
      from the enclosing iterations and the job. Nothing changes for other jobs.
    * Requires seamm 2026.10.5.
2026.10.4.1 -- Bugfix: appending structures is safe to repeat
    * When Write Structure appends to a file and a job resumed from its checkpoint
      (seamm 2026.10.4) runs the step again, it first removes what that step
      appended before the job stopped, so the structures are not in the file twice.
      A rerun from the top is a new run and appends as before; loop iterations have
      their own directories, so their appends accumulate as before.
    * Requires seamm 2026.10.4.

2026.10.4 -- Bugfix: extended XYZ over an existing structure, and without Properties
    * Reading an extended XYZ file into a configuration that already has a structure
      ("Overwrite the current configuration", or rerunning a job in its directory)
      replaces the structure, as the other formats do. It failed with "The number of
      values ... must be 1 or the size of the slice" when the sizes differed, and a
      non-periodic structure read over a periodic one stayed periodic
      (seamm_exec#41).
    * A file whose comment line has no ``Properties=`` is read as element symbols and
      positions, as ASE does; it was read as containing no structures (#81). A file
      with no structures now says so plainly.

2026.9.18.1 -- Standard structure selection in Write Structure; list syntax for reading
    * Write Structure now uses SEAMM's standard structure selection: the current
      configuration (the default, as before), all or the last or first configurations
      of the current system, of all systems, or of systems chosen by name, or a
      variable holding a list of configurations. Flowcharts saved with the old
      "Structures to write" / "Configuration(s) to write" options are translated when
      loaded.
    * Read Structure's "Structures to read" now uses the standard SEAMM list syntax
      (``seamm_util.parse_list``): comma-separated indices and ranges
      ``start:stop[:step]`` with the stop included, e.g. ``1:10:2, 20:end``, where
      ``end`` (or ``last``) is the last structure in the file. The previous ad hoc
      syntax (``1-10 by 2, 20-end``) is no longer accepted; the default is now
      ``1:end``. Out-of-range indices are reported instead of silently ignored.
    * Requires seamm 2026.9.18.1 and molsystem 2026.9.17.2 or later.

2026.9.18 -- Internal: CI takes the pure-Python dependencies from PyPI
    * The CI environment now installs the SEAMM packages from PyPI, which has a new
      release within minutes of the tag, rather than from conda-forge, which can take
      hours to build and propagate. Only the compiled packages (numpy, openbabel,
      rdkit) still come from conda-forge. No effect on users.

2026.9.17 -- Perceive bonds when reading extended XYZ files
    * Extended XYZ files carry no connectivity, so structures read from them had
      atoms but no bonds and anything working with molecules (finding molecules,
      keeping them whole across a periodic boundary, extracting clusters) had
      nothing to go on. Read Structure now perceives the bonds from the geometry
      for such files, using molsystem's ``perceive_bonds`` (covalent radii, with
      the periodic cell taken into account). The new "Perceive bonds" option,
      shown only for formats that need it, defaults to yes; set it to no to keep
      the structure bond-free. Requires molsystem 2026.9.17.1 or later.

2026.9.15.1 -- Bugfix: writing any extended XYZ file failed
    * The helper added in 2026.9.15 was placed between the ``@register_writer``
      decorator and the function it decorates, so the decorator bound the helper
      instead. Every attempt to write an extxyz file then failed with
      "TypeError: _latest_property() got an unexpected keyword argument 'extension'".
      The tests did not catch it because they call the helper directly and never go
      through the writer registry; there are now checks that the registered writer is
      the writer, and that a file can actually be written end to end.

2026.9.15 -- Bugfix: wrong property written as REF_energy in extended XYZ
    * A quantity averaged over an MD trajectory is stored alongside its statistics,
      named with a comma: 'potential energy#LAMMPS#oplsaa+' comes with
      'potential energy, stderr#...', ', tau#...' and ', inefficiency#...'. When
      searching for the energy, the pattern matched those too and the last match was
      taken, which selected 'inefficiency'. That has no units, so writing an extxyz
      file at the end of an MD run failed with "Expression to parse as PlainQuantity
      cannot be an empty string".
    * The crash was the fortunate case. Had the ordering put 'stderr' last it would
      have been converted and written as REF_energy without complaint, putting the
      standard error of the energy into a reference-data file in place of the energy.
      The statistics are now excluded when choosing any property, for the energy,
      the stress, the gradients and the velocities alike.
    * A property carrying no units is no longer written at all, with a warning saying
      why, rather than guessing at its scale.

2026.7.13 -- Read and write per-atom charges in extended XYZ
    * Extended-XYZ (.extxyz) files now round-trip per-atom charges. On writing,
      charges carried by the structure (the standard ``charge`` attribute, e.g.
      set by the Atomic Charges step) are emitted as a ``charge:R:1`` column, to
      export charges for machine-learning training; no column is written when the
      structure has no charges. On reading, a ``charge:R:1`` column is loaded back
      onto the structure's ``charge`` attribute (when 'save properties' is on).

2026.1.6 -- Bugfix: Fixed error reading multiple structure from .extxyz file
    * Fixes a crash on reading multiple structures from a .extxyz file when using the
      system name from the file ("keep current name" or "title") with a given
      configuration name, like "initial".

2026.1.1 -- Bugfix: Incorrect blockname used when reading CIF files
    * The blockname, which can be used as the name of the system and/or configuration
      was incorrect when only some structures where read from a mult-block CIF file.

2025.11.26 -- Added an option for whether to save properties and forces when reading
    * The new option "Save properties" determines whether to save any properties,
      gradients, or velocities in the file to the configuration. If False, only the
      structure is loaded into the configuration.

2025.11.19 -- Finalized support for ASE style .extxyz files
    * Added handling of the system and configuration names encoded in the header of the
      files, both on writing and reading.
    * Fixed errors in units for velocities
    * Cleaned up and standardized handling of compressed (gzip and bzip2) files across
      the formats that support compression, currently CIF, SDF, and extended XYZ.

2025.11.11 -- Added support for ASE style .extxyz files.

    This release adds support for ASE (Atomic Simulation Environment) style
    extended XYZ files (.extxyz) with appropriate unit handling (eV, Å, and
    time = Å*amu^0.5/eV^0.5). The changes also introduce file appending capabilities
    and support for reading compressed (bz2) SDF files.

    * Added complete .extxyz format reader and writer with ASE compatibility
    * Added append mode option for file writers where applicable
    * Added extra_attributes parameter for .extxyz files to include custom metadata
    * Updated multiple file format handlers to support the new append functionality
    
2025.8.6 -- Bugfix: Corrected handling of paths relative to the home directory
  * The code did not correctly handle reading structures from files relative to home
    directories.

2025.5.14 -- Standardized citations to OpenBabel
  * Internal change which should not affect users.
    
2025.3.4 -- Improved handling of system names in SDF files
  * Switched to new handling of system and configuration names as properties in SDF
    files, rather than encoded in the title. This avoids problems with special
    characters in name, for example when using SMILES as the name.
    
2025.1.15 -- Added ability to write using an arbitrary list of structures.

2025.1.3.1 -- Bugfix: Issue with reading XYZ files
  * If the XYZ file had the charge and spin multiplicity encoded in the comment line,
    and the spin multiplicity came before the charge, the spin multiplicity was not
    correctly set. This fixes that issue.
    
2025.1.3 -- Enhancements to SDF and XYZ files
  * Added more keywords to the header of XYZ files to allow for more flexibility in
    reading them. Specifically 'title', 'model', and 'name', which can be used to name
    the system and/or configuration.
  * When reading SDF files, 'keep current name' will use the encoded system name in SDF
    files written by SEAMM, if it exists.
  * Fixed minor issue writing SDF files where the 'configurations' widget was displayed
    when writing the current configuration. The widget is now correctly hidden.
    
2024.12.29 -- Bugfix: Issue with reusing systems matching SDF files.
  * The logic was faulty, so if the first structure in an SDF file was a configuration
    of an existing system, it was not added to the system correctly.
    
2024.12.7 -- Minor update due to changes in molsystem
  * The molsystem was updated to improve the handling of properties. This required
    changes in this module to match the new molsystem.
    
2024.11.29 -- Added chemical formula as option for system/configuration names

2024.11.13 -- Bugfix: Issues with the names of properties
  * Fixed syntax of the properties pulled out from MOPAC encoded parameterization
    inputs.
    
2024.11.3 -- Bugfix: MOPAC files with references in comments
  * Fixed a bug that caused a crash when reading MOPAC files with references in the
    comments.
  * Updated the MOPAC reader to the new approach for running MOPAC in the cases that
    it is needed: Z-matrices and mixed inputs that OpenBabel can't handle.
      
2024.8.23 -- Enhancements to directory handling
  * Changed the handling of paths to make them relative to the directory that the step
    is running in. In a loop, for instance, files are relative to the iteration
    directory.
  * When reading files, allow the syntax 'job://<job number>/...' to read files from
    another job. If the job number is omitted, so the prefix is 'job:///...', the top
    directory of the current job is used.

2024.7.28 -- Added new names for systems and configurations
  * Made the naming of systems and configurations consistent with the standard
    parameters for them in the GUI.
  * Removed all "from file" options, replacing them with "title", which means the title
    from the file, if it exists, or the filename if it doesn't.
    
2023.11.16 -- Bugfix: titles in SDF files
  * Crashed reading some SDF files write by SEAMM due to the system and configuration
    names encoded in the title having multiple slashes (/).

2023.11.5 -- Added writers for CIF and mmCIF.

2023.11.2 -- Initial changes to structure handling
  * Moving towards the standard structure handling that has developed across SEAMM.
  
2023.8.30 -- Support for spacegroup symmetry

2023.7.28 -- Implemented ranges for reading XYZ and SDF files.

2023.7.27.1 -- Removed debug printing.

2023.7.27 -- Support for .gz and .bz2 files, and multi-structure .xyz files
  * Handle .gz and .bz2 files for .sdf and .xyz extensions.
  * Handle multi-structure XYZ files with a blank line between records.
    
2023.7.6 -- Bugfixes
  * Fixed output of number of structures written to SDF files, which was off by 1.
  * Cleaned up the output for the write-structure step
    
2023.1.30 -- Fixed issue#43, duplicate systems or configuration created

  * Reading a single structure from e.g. a .sdf file created a second system or
    configuration, depending on the stucture control options.

2023.1.24 -- Added handler for XYZ files and added properties

  * Added a custom handler for XYZ files to cope with some of the variant formats.

    * Supports files with no atom count on the first line

    * Supports the variant used in the Minnesota Solubility database, which has 3 header
      lines.

  * Add capability to store properties into the database for formats such as MOPAC and
    SDF that can handle properties. Also can output the properties when writing the
    files.

  * Fixed bugs if the system name or configuration name is not a string, but rather a number.

2022.10.28 -- Fixed bug reading cif and mmcif files

  * There was a bug that caused a crash when reading cif and mmcif files, and potentially
    some other formats. It has been fixed throughout.

  * The standard error for properties were missing a commma in the property name. The
    comma is standard elsewhere in SEAMM so add it here: '<prop>, stderr'

2022.10.26 -- Handling OpenBabel error messages for MOPAC .mop files
  Hiding messages about errors Kekulizing structures, which doesn't seem to be a serious
  issue, and printing any other messages as warnings.

2021.2.12 (12 February 2021)

  * Updated the README file to give a better description.

  * Updated the short description in setup.py to work with the new installer.

  * Added keywords for better searchability.

2021.2.4 (4 February 2021)
  Updated for compatibility with the new system classes in MolSystem
  2021.2.2 release.

2020.12.5 (5 December 2020)
  Internal: switching CI from TravisCI to GitHub Actions, and in the
  process moving documentation from ReadTheDocs to GitHub Pages where
  it is consolidated with the main SEAMM documentation.

2020.8.1 (1 August 2020)
  Removed leftover debug print statements.

0.9 (15 April 2020)

  * General bug fixing and code cleanup.

  * Part of release of all modules.

0.7.1 (23 November 2019)
  First release on PyPI.
