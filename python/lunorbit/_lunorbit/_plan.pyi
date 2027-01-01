"""
The native part of lunorbit.plan (spec 0042 section 4.5): see that module.
"""

import os


def schema() -> str:
    """The JSON Schema of plan files (spec 0021)."""

def result_schema() -> str:
    """The JSON Schema of plan documents (spec 0021)."""

def _run_reporting(path: str | os.PathLike, directory: str | os.PathLike | None = ...) -> object:
    """
    run for the command line (spec 0021): {'document', 'directory'}, or for a failed plan {'stage', 'text', 'error_document'} (the error document's path, None if it could not be written).
    """

def run(path: str | os.PathLike, *, directory: str | os.PathLike | None = ...) -> object:
    """
    Runs a plan file (spec 0021): the burns of its strategy solved for its targets, their uncertainty, the orbit with them as an OEM; the plan document as a dictionary. Products go to the file's products directory or `directory`; a failure raises lunorbit.Error and leaves error.json there.
    """

def read_result(path: str | os.PathLike) -> object:
    """A plan document (JSON) as a dictionary, validated."""
