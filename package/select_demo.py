"""Demo / test of choosing the GVEC backend from inside a script (see README.md, "Use it").
usage: python select_demo.py fast|fortran      prints the backend of the main process and of spawned workers"""
import multiprocessing as mp
import os
import sys


def use_fast_gvec(fast: bool):
    """Choose the backend. Call before the first `import gvec` in the process and before starting worker processes."""
    if fast:
        os.environ["GVEC_BACKEND"] = "c"  # inherited by worker processes (their start-up hook activates the backend)
        import gvec_cbackend

        gvec_cbackend.activate()
    else:
        cb = sys.modules.get("gvec_cbackend")
        if cb is not None and cb.active():  # the start-up hook already activated it: it cannot be undone in this process
            raise RuntimeError("fast mode is already active in this process (GVEC_BACKEND=c was set before Python "
                               "started, e.g. exported by the launcher). Unset it to use the Fortran library.")
        os.environ.pop("GVEC_BACKEND", None)


def worker_backend(_):
    import gvec

    return getattr(gvec.lib, "BACKEND", "fortran")


if __name__ == "__main__":
    use_fast_gvec(sys.argv[1] == "fast")
    import gvec

    with mp.get_context("spawn").Pool(2) as pool:
        workers = sorted(set(pool.map(worker_backend, range(4))))
    print("main:", getattr(gvec.lib, "BACKEND", "fortran"), "| workers:", workers)
