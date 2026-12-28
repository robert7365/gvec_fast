"""Run a Python script with pygvec on the C backend:  python -m gvec_cbackend script.py [args...]
(same as ``python script.py args...``: the script directory goes first on sys.path)"""
import os
import runpy
import sys

import gvec_cbackend

if len(sys.argv) < 2:
    sys.exit("usage: python -m gvec_cbackend script.py [args...]")
gvec_cbackend.activate()
script = sys.argv[1]
sys.argv = sys.argv[1:]
sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
runpy.run_path(script, run_name="__main__")
