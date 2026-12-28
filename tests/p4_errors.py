"""Phase 4: error handling of the pygvec backend. Run with both backends and diff the output.
usage: python [-m gvec_cbackend] p4_errors.py <workdir> <lr_fixiota ref dir>
1. a parameter file without required keys -> MissingParameterError from inside the library (State and run)
2. an invalid quantity name in a state routine -> FortranError
3. after the errors: the library is still usable (load the reference state and evaluate the well depth)."""
import shutil
import sys
from pathlib import Path

import numpy as np

import gvec
import gvec.core.run as grun
from gvec.lib import _state

wd, ref = Path(sys.argv[1]), Path(sys.argv[2])
wd.mkdir(parents=True, exist_ok=True)
bad = wd / "parameter.ini"
bad.write_text("ProjectName = broken\nwhich_hmap = 21\n")


def show(tag, fn):
    try:
        fn()
        print(f"{tag}: no error")
    except Exception as e:  # noqa: BLE001
        msg = str(e).strip().splitlines()[0] if str(e).strip() else ""
        print(f"{tag}: {type(e).__name__}: {msg[:160]}")


show("state init, missing parameters", lambda: gvec.State(bad).nfp)
show("run, missing parameters", lambda: grun.fortran_run(str(bad), stdout_path=str(wd / "run_stdout.txt")))
for f in ref.iterdir():
    shutil.copy(f, wd / f.name)
sf = sorted(wd.glob("*_State_*.dat"))[-1]
st = gvec.load_state(wd / "parameter.ini", sf)
print("nfp after errors:", st.nfp)
show("unknown variable", lambda: _state.get_modes("XX"))
show("unknown profile", lambda: _state.evaluate_profile(1, np.array([0.5]), 0, "foo", np.zeros(1)))
g = st.evaluate("vacuum_magnetic_well_depth", rho="int", theta="int", zeta="int")
print("well depth after errors: %.17g" % float(g.vacuum_magnetic_well_depth))
