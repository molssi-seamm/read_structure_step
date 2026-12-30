# -*- coding: utf-8 -*-

"""Non-graphical part of the Write Structure step in a SEAMM flowchart

In addition to the normal logger, two logger-like printing facilities are
defined: 'job' and 'printer'. 'job' send output to the main job.out file for
the job, and should be used very sparingly, typically to echo what this step
will do in the initial summary of the job.

'printer' sends output to the file 'step.out' in this steps working
directory, and is used for all normal output from this step.
"""

import json
import logging
import os
from pathlib import Path
import textwrap

import read_structure_step
from .write import write
import seamm
from seamm import data  # noqa: F401
from seamm_util import ureg, Q_  # noqa: F401
import seamm_util.printing as printing
from seamm_util.printing import FormattedText as __

logger = logging.getLogger(__name__)
job = printing.getPrinter()
printer = printing.getPrinter("Write Structure")


class WriteStructure(seamm.Node):
    def __init__(self, flowchart=None, title="Write Structure", extension=None):
        """A step for Write Structure in a SEAMM flowchart.

        You may wish to change the title above, which is the string displayed
        in the box representing the step in the flowchart.

        Parameters:
            flowchart: The flowchart that contains this step.
            title: The name displayed in the flowchart.

            extension: ??

        Returns:
            None
        """
        logger.debug("Creating Write Structure {}".format(self))

        # Set the logging level for this module if requested
        # if 'write_structure_step_log_level' in self.options:
        #     logger.setLevel(self.options.write_structure_step_log_level)

        super().__init__(
            flowchart=flowchart, title=title, extension=extension, logger=logger
        )  # yapf: disable

        self.parameters = read_structure_step.WriteStructureParameters()

    @property
    def version(self):
        """The semantic version of this module."""
        return read_structure_step.__version__

    @property
    def git_revision(self):
        """The git version of this module."""
        return read_structure_step.__git_revision__

    def description_text(self, P=None):
        """Create the text description of what this step will do.
        The dictionary of control values is passed in as P so that
        the code can test values, etc.

        Keyword arguments:
            P: An optional dictionary of the current values of the control
               parameters.
        """

        if not P:
            P = self.parameters.values_to_dict()

        ignore_missing = P["ignore missing"]
        if isinstance(ignore_missing, bool):
            ignore_missing = "yes" if ignore_missing else "no"

        n_per_file = P["number per file"]

        text = seamm.standard_parameters.structure_selection_description(P).replace(
            "will be used", f"will be written to {P['file']}"
        )
        if ignore_missing == "no":
            text += " It will be an error if the selection matches no structures."
        elif ignore_missing != "yes":
            text += (
                f" The value of {ignore_missing} will determine whether it is an "
                "error if the selection matches no structures."
            )
        if n_per_file != "all":
            text += (
                " The output will be broken into multiple files containing no "
                f"more than {n_per_file} structures each."
            )

        model = P.get("model", "most recent")
        energy = P.get("energy property", "default")
        if model not in ("", "most recent"):
            text += (
                f" In formats with reference data, such as extended XYZ, the energy, "
                f"forces and stress will be those from {model}"
            )
            if energy not in ("", "default"):
                text += f", with the {energy} as the energy."
            else:
                text += "."
        elif energy not in ("", "default"):
            text += (
                " In formats with reference data, such as extended XYZ, the energy "
                f"will be the {energy}."
            )

        text = textwrap.fill(text, initial_indent=4 * " ", subsequent_indent=4 * " ")
        return self.header + "\n" + text

    def _output_path(self, filename):
        """The path of the file to write.

        A plain name is in the folder that holds this step's, e.g. that of the
        iteration in a loop. ``/NAME`` and ``job:NAME`` are at the top of this job.
        ``job://<n>/NAME`` is an error: a job cannot write in another job.
        """
        if filename.startswith("/"):
            return self.job_path / filename[1:]
        if filename[:4].lower() == "job:":
            return self.file_path("job:" + filename[4:])
        return Path(self.directory).parent / filename

    @staticmethod
    def _target_files(path, n_per_file, n_configurations):
        """The files that will be written, as run() names them."""
        if n_per_file == "all" or n_configurations <= n_per_file:
            return [path]
        n_per_file = int(n_per_file)
        if path.suffix == ".gz":
            base = path.with_suffix("")
            suffix = base.suffix + ".gz"
            stem = str(base.with_suffix(""))
        else:
            suffix = path.suffix
            stem = str(path.with_suffix(""))
        return [
            Path(stem + f"_{first}" + suffix)
            for first in range(1, n_configurations + 1, n_per_file)
        ]

    def _undo_earlier_appends(self, paths):
        """Make appending safe to repeat.

        The first time this step appends to a file in this directory, in this
        run of the job, it records the file's size; if the step runs here again
        in the same run (the job resumed after stopping part way through it), it
        first cuts each file back to that size, so the structures are not
        appended twice. The run is the checkpoint's: a resume continues it, a
        rerun from the top is a new one, whose appends start from the files as
        they are.
        """
        checkpointer = seamm.checkpoint.get_checkpointer()
        run = None if checkpointer is None else checkpointer.run_id
        record = Path(self.directory) / "appended_files.json"
        sizes = {}
        if run is not None and record.exists():
            try:
                saved = json.loads(record.read_text())
            except ValueError:
                saved = {}
            if isinstance(saved, dict) and saved.get("run") == run:
                sizes = saved.get("sizes", {})
        for path in paths:
            key = str(path)
            if key in sizes:
                size = sizes[key]
                if size < 0:
                    path.unlink(missing_ok=True)
                elif path.exists() and path.stat().st_size > size:
                    with open(path, "r+b") as fd:
                        fd.truncate(size)
            else:
                sizes[key] = path.stat().st_size if path.exists() else -1
        record.parent.mkdir(parents=True, exist_ok=True)
        tmp = record.with_suffix(".tmp")
        tmp.write_text(json.dumps({"run": run, "sizes": sizes}, indent=2))
        os.replace(tmp, record)

    def run(self):
        """Run a Write Structure step."""
        next_node = super().run(printer)

        # Get the values of the parameters, dereferencing any variables
        P = self.parameters.current_values_to_dict(
            context=seamm.flowchart_variables._data
        )

        # What type of file?
        path = self._output_path(P["file"].strip())
        file_type = P["file type"]

        if file_type != "from extension":
            extension = file_type.split()[0]
        else:
            extension = path.suffix
            if extension == ".gz":
                extension = path.with_suffix("").suffix

        if extension == "":
            raise RuntimeError(
                "Can't write the file without knowing the type (extension)"
            )

        # Print what we are doing
        printer.important(self.description_text(P))

        # Write the file into the system
        errors = not P["ignore missing"]
        configurations = self.select_configurations(P, errors=errors)
        n_systems = len({c.system.id for c in configurations})

        n_per_file = P["number per file"]
        n_configurations = len(configurations)
        if n_configurations > 1:
            printer.important(
                __(
                    f"\n    Writing out {n_configurations} structures from {n_systems} "
                    "systems.",
                    indent=4 * " ",
                )
            )
        if P["append"]:
            self._undo_earlier_appends(
                self._target_files(path, n_per_file, n_configurations)
            )

        if n_per_file == "all" or n_configurations <= n_per_file:
            write(
                str(path),
                configurations,
                extension=extension,
                remove_hydrogens=P["remove hydrogens"],
                printer=printer.important,
                references=self.references,
                bibliography=self._bibliography,
                append=P["append"],
                extra_attributes=P["extra attributes"],
                model=P["model"],
                energy_property=P["energy property"],
            )
        else:
            n_per_file = int(n_per_file)
            if path.suffix == ".gz":
                base = path.with_suffix("")
                suffix = base.suffix + ".gz"
                stem = str(base.with_suffix(""))
            else:
                suffix = path.suffix
                stem = str(path.with_suffix(""))
            last = 1  # Note that counting from 1 for users.

            while last <= n_configurations:
                first = last
                last += n_per_file
                tmp_name = stem + f"_{first}" + suffix
                write(
                    tmp_name,
                    configurations[first - 1 : last - 1],
                    extension=extension,
                    remove_hydrogens=P["remove hydrogens"],
                    printer=printer.important,
                    references=self.references,
                    bibliography=self._bibliography,
                    append=P["append"],
                    extra_attributes=P["extra attributes"],
                    model=P["model"],
                    energy_property=P["energy property"],
                )

        # Finish the output
        if n_configurations == 1:
            configuration = configurations[0]
            printer.important(
                __(
                    f"\n    Wrote the structure with {configuration.n_atoms} "
                    "atoms."
                    f"\n           System name = {configuration.system.name}"
                    f"\n    Configuration name = {configuration.name}",
                    indent=4 * " ",
                )
            )
        printer.important("")

        return next_node
