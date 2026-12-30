"""Read Structure resolves job: references through seamm.Node.file_path, the one
place for them, so a file archived in another job's loop is read too."""

from pathlib import Path
import types
import zipfile

import pytest
import seamm

from read_structure_step.read_structure import ReadStructure
from read_structure_step.write_structure import WriteStructure


class _Fake:
    file_path = seamm.Node.file_path
    _parse_job_reference = staticmethod(seamm.Node._parse_job_reference)
    _other_job_path = seamm.Node._other_job_path
    job_file = seamm.Node.job_file
    _resolve_file = ReadStructure._resolve_file

    def __init__(self, job):
        self.job_path = job
        self.wd = job / "2"
        self.directory = str(job / "2")
        self.flowchart = types.SimpleNamespace(
            root_directory=str(job), job_directory=str(job), job_read_directories=[]
        )


@pytest.fixture
def jobs(tmp_path):
    root = tmp_path / "Jobs" / "projects"
    this = root / "P" / "Job_000002"
    (this / "data").mkdir(parents=True)
    (this / "data" / "mine.xyz").write_text("mine\n")
    other = root / "Q" / "Job_000001"
    (other / "7").mkdir(parents=True)
    (other / "start.sdf").write_text("start\n")
    with zipfile.ZipFile(other / "7" / "seamm_iterations.zip", "w") as z:
        z.writestr("iter_3/final.sdf", "final\n")
    return _Fake(this), this, other


def test_this_job(jobs):
    node, this, _ = jobs
    assert node._resolve_file("job:data/mine.xyz") == this / "data" / "mine.xyz"
    assert node._resolve_file("job:///data/mine.xyz") == this / "data" / "mine.xyz"
    assert node._resolve_file("data/mine.xyz") == this / "data" / "mine.xyz"


def test_another_job(jobs):
    node, this, other = jobs
    assert node._resolve_file("job://1/start.sdf") == other / "start.sdf"
    assert node._resolve_file("JOB://1/start.sdf") == other / "start.sdf"
    path = node._resolve_file("job://1/7/iter_3/final.sdf")
    assert path == this / "job_refs" / "1" / "7" / "iter_3" / "final.sdf"
    assert Path(path).read_text() == "final\n"


def test_errors(jobs):
    node, _, _ = jobs
    with pytest.raises(RuntimeError, match="does not exist"):
        node._resolve_file("job://1/7/iter_9/final.sdf")
    with pytest.raises(RuntimeError, match="Could not find job '4'"):
        node._resolve_file("job://4/start.sdf")
    with pytest.raises(RuntimeError, match="Malformed"):
        node._resolve_file("job://x/start.sdf")


@pytest.mark.parametrize(
    "name, expected",
    [
        ("all.sdf", "3/iter_1/all.sdf"),
        ("/all.sdf", "all.sdf"),
        ("job:all.sdf", "all.sdf"),
        ("JOB:all.sdf", "all.sdf"),
        ("job:///data/all.sdf", "data/all.sdf"),
    ],
)
def test_write_structure(jobs, name, expected):
    """In a loop, job: is the top of the job, not a file named "job:..."."""
    node, this, _ = jobs
    node.directory = str(this / "3" / "iter_1" / "4")
    assert WriteStructure._output_path(node, name) == this / expected


def test_write_structure_not_in_another_job(jobs):
    node, _, _ = jobs
    with pytest.raises(ValueError, match="cannot write into another"):
        WriteStructure._output_path(node, "job://1/all.sdf")
