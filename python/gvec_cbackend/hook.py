"""Startup hook (imported from a .pth file in site-packages, see install.sh, or from sitecustomize.py of the package):
activates the C backend if the environment variable GVEC_BACKEND is "c". Does nothing otherwise.
If the C backend was requested but cannot be activated, the process stops with a clear message: silently falling back
to the Fortran library would give correct results but hide the missing speed-up."""
import os
import sys

if os.environ.get("GVEC_BACKEND", "").strip().lower() == "c":
    try:
        import gvec_cbackend

        gvec_cbackend.activate()
    except BaseException as e:  # noqa: BLE001
        sys.stderr.write(
            f"GVEC_BACKEND=c was requested but the GVEC C backend could not be activated: {type(e).__name__}: {e}\n"
            "Run install.sh of the gvec_fast package again, or unset GVEC_BACKEND to use the Fortran library.\n"
        )
        sys.stderr.flush()
        os._exit(3)
