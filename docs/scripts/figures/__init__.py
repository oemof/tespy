"""Figures of the documentation, rendered in the TESPy styles.

Every figure job is a function that receives a :code:`tespy.plotting.Style`
and returns a dictionary: the target of each figure relative to
:code:`docs/_static/images` without suffix, and a matplotlib figure or the
path of a file written by a tutorial. :code:`docs/scripts/update_figures.py`
runs the jobs once with the light and once with the dark style and writes
:code:`<target>.svg` and :code:`<target>_darkmode.svg`.

Register a job with the :code:`job` decorator in one of the modules of this
package.
"""
JOBS = {}


def job(name):
    """Register a figure job under a name for the command line."""
    def register(func):
        JOBS[name] = func
        return func
    return register
