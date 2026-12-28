"""Python runs this at start-up of every interpreter that has this directory on PYTHONPATH, including the worker
processes of multiprocessing (spawn or fork) that inherit PYTHONPATH. With GVEC_BACKEND=c it activates the GVEC C
backend before gvec is imported; without the variable it does nothing."""
import os

if os.environ.get("GVEC_BACKEND", "").strip().lower() == "c":
    import gvec_cbackend.hook  # noqa: F401  (stops the process with a message if the backend cannot be activated)
