"""delscan: coverage-based deletion discovery and genotyping from short-read BAMs."""
import os
import sys
from importlib.metadata import PackageNotFoundError, version as _version

try:
    __version__ = _version("delscan")
except PackageNotFoundError:  # running from a source tree that was never installed
    __version__ = "unknown"


def version_string():
    """The version, plus the git commit the installation was made from when `scripts/install.sh`
    recorded it (so a run can say exactly which code produced it)."""
    path = os.path.join(sys.prefix, "share", "delscan", "installed-from.txt")
    try:
        with open(path) as fh:
            for line in fh:
                if line.startswith("commit:"):
                    return "%s (commit %s)" % (__version__, line.split(":", 1)[1].strip()[:7])
    except OSError:
        pass
    return __version__
