"""Figures of the documentation, rendered in the TESPy styles.

Every figure job is a function that draws its figures with a
:code:`tespy.plotting.Style` and returns a dictionary: the target of each
figure relative to :code:`docs/_static/images` without suffix, and a
matplotlib figure or the path of a file written by a tutorial.
:code:`docs/scripts/update_figures.py` calls the jobs once with the light and
once with the dark style and writes :code:`<target>.svg` and
:code:`<target>_darkmode.svg`.

A job that computes its data, e.g. solves a model or runs a notebook, names a
:code:`prepare` function. It runs once, and the job receives its result
before the style, so both variants show the same data. Jobs without it run
completely for every style, e.g. the tutorials that draw their own figures.

Register a job with the :code:`job` decorator in one of the modules of this
package.
"""
JOBS = {}


def job(name, prepare=None):
    """Register a figure job and its optional data preparation."""
    def register(func):
        JOBS[name] = (func, prepare)
        return func
    return register
