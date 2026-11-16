"""The interface of a batch scheduler: submit a job script for a run, list the jobs of this account."""

from abc import ABC, abstractmethod
from dataclasses import dataclass


@dataclass(frozen=True)
class Job:
    """A submitted job: its id, name, state (waiting, running, ended) and exit status once ended."""

    id: str
    name: str
    state: str
    exit_status: int | None = None


class Scheduler(ABC):
    """A batch scheduler."""

    name = "base"

    @abstractmethod
    def submit(self, script, args, *, name, nodes, walltime_h, log, after=None, env=None, cores=None):
        """Submit `script` with `args` as job `name` on `nodes` nodes for `walltime_h` hours; return the Job.

        `after` is the id of a job this one starts after (a chain); `log` receives the output; `env` holds
        variables set for the script; `cores` asks for part of one node instead of whole nodes.
        """

    @abstractmethod
    def jobs(self, name=None):
        """Return the jobs of this account, only those named `name` if given."""
