"""Reports of the presolve stages of a network.

The presolve of a :py:class:`~tespy.networks.network.Network` runs in stages,
each of which returns a :py:class:`StageReport` instead of raising. The
integrating method raises the first error of the reports.
"""
from dataclasses import dataclass
from dataclasses import field


@dataclass
class Finding:
    """A single finding of a presolve stage.

    Parameters
    ----------
    severity : str
        :code:`"error"` stops the presolve after the stage, :code:`"warning"`
        does not.
    message : str
        Message for the user, the same text as the raised exception.
    objects : list
        Components, connections or other network objects the finding is
        about.
    exception : Exception
        The exception the integrating method raises for an error.
    """

    severity: str
    message: str
    objects: list = field(default_factory=list)
    exception: Exception = None


@dataclass
class StageReport:
    """Findings of one presolve stage.

    Parameters
    ----------
    stage : str
        Name of the stage.
    findings : list
        :py:class:`Finding` objects in the order of their detection.
    """

    stage: str
    findings: list = field(default_factory=list)

    def error(self, exception, objects=()):
        """Add an error finding carrying the exception to raise."""
        self.findings.append(
            Finding("error", str(exception), list(objects), exception)
        )

    @property
    def errors(self):
        return [f for f in self.findings if f.severity == "error"]

    @property
    def ok(self):
        return not self.errors
