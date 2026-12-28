"""C backend for pygvec 1.5.1: a drop-in replacement of the module ``gvec.lib`` on top of ``libgvec_c.so``.

``gvec.lib`` is the only place where pygvec touches the Fortran library (``gvec._lib`` / ``_libpygvec``). This
package builds a module with the same objects (``_binding``, ``_run``, ``_state``, ``_globals``, ``t_sfl_boozer``,
...) and the same call signatures as the f90wrap wrappers, implemented with ctypes on the C port. The rest of pygvec
(run driver, Picard current loop, quantities, State) runs unchanged.

Use, before ``gvec`` is imported:

    import gvec_cbackend; gvec_cbackend.activate()

or run a script with ``python -m gvec_cbackend script.py args...``, or set ``GVEC_BACKEND=c`` with the startup hook
installed (``tools/install_cbackend.sh``). The library is found via ``GVEC_C_LIB`` or ``~/gvec_c_build/libgvec_c.so``.

The Boozer transform (``State.get_boozer``, ``get_boozer_angles``, ``evaluate_sfl(..., sfl="boozer")``) is ported.
Not ported: ``_state.minimize``, Biot-Savart (``gvec.coils``) and the f90wrap profile/basis classes; these raise
NotImplementedError.
"""

import ctypes
import os
import sys
import types
import weakref
from pathlib import Path

import numpy as np

__all__ = ["activate", "load_library", "lib_module", "active"]

_DP = ctypes.POINTER(ctypes.c_double)
_IP = ctypes.POINTER(ctypes.c_int)
_lib = None
_module = None


def _find_library():
    cands = []
    if os.environ.get("GVEC_C_LIB"):
        env = Path(os.environ["GVEC_C_LIB"])
        if not env.is_file():  # an explicitly requested library must exist: no silent fall-back to another one
            raise OSError(f"GVEC_C_LIB={env} does not exist")
        return env
    here = Path(__file__).resolve()
    cands += [
        here.with_name("libgvec_c.so"),
        here.parents[2] / "lib" / "libgvec_c.so",  # package layout: <root>/python/gvec_cbackend/ and <root>/lib/
        Path.home() / "gvec_c_build" / "libgvec_c.so",
    ]
    for c in cands:
        if c.is_file():
            return c
    raise OSError("libgvec_c.so not found (set GVEC_C_LIB); looked in: " + ", ".join(map(str, cands)))


def load_library():
    """Load libgvec_c.so (once) and declare the argument types."""
    global _lib
    if _lib is not None:
        return _lib
    L = ctypes.CDLL(str(_find_library()))
    c_int, c_char_p, c_double = ctypes.c_int, ctypes.c_char_p, ctypes.c_double
    PP = ctypes.POINTER(_DP)
    sig = {
        "gvec_lib_error": (c_char_p, []),
        "gvec_lib_maxlen": (c_int, []),
        "gvec_lib_version": (c_char_p, []),
        "gvec_lib_redirect_stdout": (c_int, [c_char_p]),
        "gvec_lib_flush_stdout": (c_int, []),
        "gvec_lib_run": (c_int, [c_char_p, c_char_p]),
        "gvec_lib_run_initialized": (c_int, []),
        "gvec_lib_run_cleanup": (c_int, []),
        "gvec_lib_state_init": (c_int, [c_char_p]),
        "gvec_lib_state_readstate": (c_int, [c_char_p]),
        "gvec_lib_state_initsolution": (c_int, []),
        "gvec_lib_state_finalize": (c_int, []),
        "gvec_lib_state_initialized": (c_int, []),
        "gvec_lib_state_nfp": (c_int, []),
        "gvec_lib_get_integration_points_num": (c_int, [c_char_p, _IP, _IP, _IP]),
        "gvec_lib_get_integration_points": (c_int, [c_char_p, _DP, _DP, _DP, _DP]),
        "gvec_lib_get_sgrid_nelems": (c_int, [_IP]),
        "gvec_lib_get_sgrid_positions": (c_int, [_DP]),
        "gvec_lib_get_modes": (c_int, [c_char_p, _IP]),
        "gvec_lib_get_mn_max": (c_int, [c_char_p, _IP, _IP]),
        "gvec_lib_get_mn_ip": (c_int, [c_char_p, _IP]),
        "gvec_lib_get_s_nbase": (c_int, [c_char_p, _IP]),
        "gvec_lib_get_s_ip": (c_int, [c_char_p, _DP]),
        "gvec_lib_evaluate_base_list_tz": (c_int, [c_int, c_int, _DP, _DP, c_char_p, c_char_p, c_char_p, _DP]),
        "gvec_lib_evaluate_base_list_tz_all": (c_int, [c_int, c_int, _DP, _DP, c_char_p, PP]),
        "gvec_lib_evaluate_base_list_stz_all": (c_int, [c_int, _DP, _DP, c_char_p, PP]),
        "gvec_lib_evaluate_base_tens": (c_int, [c_int, c_int, c_int, _DP, _DP, _DP, c_char_p, c_char_p, c_char_p, _DP]),
        "gvec_lib_evaluate_base_tens_all": (c_int, [c_int, c_int, c_int, _DP, _DP, _DP, c_char_p, PP]),
        "gvec_lib_evaluate_hmap": (c_int, [c_int, PP, PP, c_int]),
        "gvec_lib_evaluate_hmap_only": (c_int, [c_int, PP, PP, c_int]),
        "gvec_lib_evaluate_hmap_derivs": (c_int, [c_int, PP, PP]),
        "gvec_lib_evaluate_metric_derivs": (c_int, [c_int, PP, PP]),
        "gvec_lib_evaluate_jac_h_derivs": (c_int, [c_int, PP, PP, c_int]),
        "gvec_lib_evaluate_rho2_profile": (c_int, [c_int, _DP, c_int, c_char_p, _DP]),
        "gvec_lib_evaluate_profile": (c_int, [c_int, _DP, c_int, c_char_p, _DP]),
        "gvec_lib_find_pest_angles_2d": (c_int, [c_int, _DP, c_int, _DP, _DP]),
        "gvec_lib_boozer_init": (c_int, [_IP, _IP, c_char_p, c_int, _DP, c_int, ctypes.POINTER(ctypes.c_void_p)]),
        "gvec_lib_boozer_get": (c_int, [ctypes.c_void_p]),
        "gvec_lib_boozer_free": (c_int, [ctypes.c_void_p]),
        "gvec_lib_boozer_info": (c_int, [ctypes.c_void_p, _IP, _IP, _IP, _IP]),
        "gvec_lib_boozer_dofs": (c_int, [ctypes.c_void_p, _DP, _DP]),
        "gvec_lib_boozer_find_angles": (c_int, [ctypes.c_void_p, c_int, _DP, _DP]),
        "gvec_lib_boozer_find_angles_irho": (c_int, [ctypes.c_void_p, c_int, c_int, _DP, _DP]),
        "gvec_lib_boozer_eval_tz_all": (c_int, [ctypes.c_void_p, c_int, c_int, _IP, _DP, c_char_p, PP]),
    }
    for name, (res, args) in sig.items():
        f = getattr(L, name)
        f.restype, f.argtypes = res, args
    del c_double
    _lib = L
    return L


# ---------------------------------------------------------------------------------------------- helpers
def _check(rc):
    """A GVEC abort in C returns 1: raise RuntimeError with the Fortran-layout message, like f90wrap_abort
    (which passes the message in a 1023-character buffer, padded with blanks)."""
    if rc != 0:
        msg = _lib.gvec_lib_error().decode(errors="replace")
        raise RuntimeError(msg[:1023].ljust(1023))


def _s(x):
    """str/Path/bytes -> bytes (NUL-terminated by ctypes)."""
    if x is None:
        return None
    if isinstance(x, bytes):
        return x
    return os.fspath(x).encode()


class _In:
    """Input array: float64, Fortran order (a copy only if needed). size >= n checked."""

    def __init__(self, a, n=None, name="array"):
        self.a = np.asfortranarray(a, dtype=np.float64)
        if n is not None and self.a.size < n:
            raise ValueError(f"{name}: expected at least {n} values, got {self.a.size}")
        self.p = self.a.ctypes.data_as(_DP)


class _Out:
    """Output array updated in place (f2py semantics). Works on a temporary if the array is not float64/F-contiguous."""

    def __init__(self, a, n, name="array"):
        if not isinstance(a, np.ndarray):
            raise TypeError(f"{name}: output must be a numpy array")
        if a.size < n:
            raise ValueError(f"{name}: expected at least {n} values, got {a.size}")
        self.orig = a
        if a.dtype == np.float64 and a.flags.f_contiguous and a.flags.writeable:
            self.a = a
        else:
            self.a = np.asfortranarray(a, dtype=np.float64).copy()
        self.p = self.a.ctypes.data_as(_DP)

    def done(self):
        if self.a is not self.orig:
            np.copyto(self.orig, self.a.reshape(self.orig.shape, order="F"), casting="unsafe")


def _ptrs(objs):
    arr = (_DP * len(objs))(*[o.p for o in objs])
    return ctypes.cast(arr, ctypes.POINTER(_DP)), arr


def _call_arrays(fname, n, ins, outs, *extra, nvec=1):
    """f(n, in**, out**, *extra) with len(ins) inputs of size n and outputs of size nvec*n."""
    I = [_In(a, n) for a in ins]
    O = [_Out(a, nvec * n) for a in outs]
    pi, _ki = _ptrs(I)
    po, _ko = _ptrs(O)
    _check(getattr(_lib, fname)(int(n), pi, po, *extra))
    for o in O:
        o.done()


def _not_ported(what):
    raise NotImplementedError(f"{what} is not available in the GVEC C backend (not ported)")


# ---------------------------------------------------------------------------------------------- module objects
class _Binding:
    """MODgvec_py_binding"""

    @staticmethod
    def redirect_stdout(filename, interface_call=False):
        _check(_lib.gvec_lib_redirect_stdout(_s(filename)))

    @staticmethod
    def flush_stdout(interface_call=False):
        _check(_lib.gvec_lib_flush_stdout())

    @staticmethod
    def redirect_abort(interface_call=False):
        pass  # aborts always raise RuntimeError in the C backend


class _Run:
    """MODgvec_py_run"""

    @staticmethod
    def start_rungvec(parameterfile, restartfile_in=None, comm_in=None, interface_call=False):
        if comm_in is not None:
            _not_ported("MPI (comm_in)")
        _check(_lib.gvec_lib_run(_s(parameterfile), _s(restartfile_in)))

    @staticmethod
    def cleanup(interface_call=False):
        _check(_lib.gvec_lib_run_cleanup())

    @property
    def initialized(self):
        return bool(_lib.gvec_lib_run_initialized())


class _Globals:
    """MODgvec_Globals (the parts pygvec reads)"""

    wp = 8
    pi = float(np.pi)
    twopi = float(2 * np.pi)

    @property
    def maxlen(self):
        return int(_lib.gvec_lib_maxlen())

    def __getattr__(self, name):
        _not_ported(f"gvec.lib._globals.{name}")


def _free_boozer(handle):
    """finalizer of t_sfl_boozer; must not raise (called at garbage collection or interpreter exit)"""
    try:
        if _lib is not None:
            _lib.gvec_lib_boozer_free(handle)
    except Exception:  # pragma: no cover
        pass


class t_sfl_boozer:  # noqa: N801 - name as in f90wrap
    """Boozer transform object (MODgvec_SFL_Boozer t_sfl_boozer) on the C library. Created by
    ``_state.init_boozer``; freed when the Python object is garbage collected, like the f90wrap finalizer.
    Attributes as in the f90wrap class: ``initialized``, ``nrho``, ``relambda``, ``lambda_``, ``nu`` (modes, nrho)."""

    def __init__(self, handle=None):
        if handle is None:
            _not_ported("Creating a t_sfl_boozer without init_boozer")
        self._handle = ctypes.c_void_p(handle)
        self._finalizer = weakref.finalize(self, _free_boozer, self._handle)

    def _info(self):
        n, r, m, i = (ctypes.c_int() for _ in range(4))
        _check(_lib.gvec_lib_boozer_info(self._handle, n, r, m, i))
        return n.value, r.value, m.value, i.value

    @property
    def nrho(self):
        return self._info()[0]

    @property
    def relambda(self):
        return self._info()[1]  # int 0/1 like the f90wrap logical getter

    @property
    def initialized(self):
        return self._info()[3]

    def _dofs(self):
        n, _, m, _ = self._info()
        lam = np.zeros((m, n), order="F")
        nu = np.zeros((m, n), order="F")
        _check(_lib.gvec_lib_boozer_dofs(self._handle, lam.ctypes.data_as(_DP), nu.ctypes.data_as(_DP)))
        return lam, nu

    @property
    def lambda_(self):
        return self._dofs()[0]

    @property
    def nu(self):
        return self._dofs()[1]

    def find_angles(self, tz_dim, tz_boozer, thetzeta_out, interface_call=False):
        n = self.nrho
        TZ = _In(tz_boozer, 2 * tz_dim, "tz_boozer")
        O = _Out(thetzeta_out, 2 * tz_dim * n, "thetzeta_out")
        _check(_lib.gvec_lib_boozer_find_angles(self._handle, int(tz_dim), TZ.p, O.p))
        O.done()

    def find_angles_irho(self, irho, tz_dim, tz_boozer, thetzeta_out, interface_call=False):
        TZ = _In(tz_boozer, 2 * tz_dim, "tz_boozer")
        O = _Out(thetzeta_out, 2 * tz_dim, "thetzeta_out")
        _check(_lib.gvec_lib_boozer_find_angles_irho(self._handle, int(irho), int(tz_dim), TZ.p, O.p))
        O.done()


class _NotPorted:
    def __init__(self, what):
        self._what = what

    def __getattr__(self, name):
        _not_ported(f"{self._what}.{name}")

    def __call__(self, *a, **k):
        _not_ported(self._what)


class _State:
    """MODgvec_py_state"""

    # --- lifecycle
    @staticmethod
    def init(parameterfile, interface_call=False):
        _check(_lib.gvec_lib_state_init(_s(parameterfile)))

    @staticmethod
    def initsolution(interface_call=False):
        _check(_lib.gvec_lib_state_initsolution())

    @staticmethod
    def readstate(statefile, interface_call=False):
        _check(_lib.gvec_lib_state_readstate(_s(statefile)))

    @staticmethod
    def minimize(dt_in=None, interface_call=False):
        _not_ported("State minimize")

    @staticmethod
    def finalize(interface_call=False):
        _check(_lib.gvec_lib_state_finalize())

    @property
    def initialized(self):
        return bool(_lib.gvec_lib_state_initialized())

    @property
    def nfp(self):
        return int(_lib.gvec_lib_state_nfp())

    # --- properties of the bases
    @staticmethod
    def get_integration_points_num(var, interface_call=False):
        a, b, c = ctypes.c_int(), ctypes.c_int(), ctypes.c_int()
        _check(_lib.gvec_lib_get_integration_points_num(_s(var), a, b, c))
        return a.value, b.value, c.value

    @staticmethod
    def get_integration_points(var, s_gp, s_w, interface_call=False):
        n_s, _, _ = _State.get_integration_points_num(var)
        o1, o2 = _Out(s_gp, n_s, "s_gp"), _Out(s_w, n_s, "s_w")
        tw, zw = ctypes.c_double(), ctypes.c_double()
        _check(_lib.gvec_lib_get_integration_points(_s(var), o1.p, o2.p, tw, zw))
        o1.done(); o2.done()
        return tw.value, zw.value

    @staticmethod
    def get_sgrid_nelems(interface_call=False):
        n = ctypes.c_int()
        _check(_lib.gvec_lib_get_sgrid_nelems(n))
        return n.value

    @staticmethod
    def get_sgrid_positions(s_pos, interface_call=False):
        o = _Out(s_pos, _State.get_sgrid_nelems() + 1, "s_pos")
        _check(_lib.gvec_lib_get_sgrid_positions(o.p))
        o.done()

    @staticmethod
    def get_modes(var, interface_call=False):
        n = ctypes.c_int()
        _check(_lib.gvec_lib_get_modes(_s(var), n))
        return n.value

    @staticmethod
    def get_mn_max(var, interface_call=False):
        a, b = ctypes.c_int(), ctypes.c_int()
        _check(_lib.gvec_lib_get_mn_max(_s(var), a, b))
        return a.value, b.value

    @staticmethod
    def get_mn_ip(var, interface_call=False):
        n = ctypes.c_int()
        _check(_lib.gvec_lib_get_mn_ip(_s(var), n))
        return n.value

    @staticmethod
    def get_s_nbase(var, interface_call=False):
        n = ctypes.c_int()
        _check(_lib.gvec_lib_get_s_nbase(_s(var), n))
        return n.value

    @staticmethod
    def get_s_ip(var, s_ip, interface_call=False):
        o = _Out(s_ip, _State.get_s_nbase(var), "s_ip")
        _check(_lib.gvec_lib_get_s_ip(_s(var), o.p))
        o.done()

    # --- basis evaluation
    @staticmethod
    def evaluate_base_list_tz(n_s, n_tz, s, thetazeta, var, sel_deriv_s, sel_deriv_f, result, interface_call=False):
        S, TZ = _In(s, n_s, "s"), _In(thetazeta, 2 * n_tz, "thetazeta")
        R = _Out(result, n_s * n_tz, "result")
        _check(_lib.gvec_lib_evaluate_base_list_tz(n_s, n_tz, S.p, TZ.p, _s(var), _s(sel_deriv_s), _s(sel_deriv_f), R.p))
        R.done()

    @staticmethod
    def evaluate_base_list_tz_all(n_s, n_tz, s, thetazeta, qsel, *out, interface_call=False):
        S, TZ = _In(s, n_s, "s"), _In(thetazeta, 2 * n_tz, "thetazeta")
        O = [_Out(o, n_s * n_tz) for o in out[:10]]
        po, _k = _ptrs(O)
        _check(_lib.gvec_lib_evaluate_base_list_tz_all(n_s, n_tz, S.p, TZ.p, _s(qsel), po))
        for o in O:
            o.done()

    @staticmethod
    def evaluate_base_list_stz_all(n_stz, s, thetazeta, qsel, *out, interface_call=False):
        S, TZ = _In(s, n_stz, "s"), _In(thetazeta, 2 * n_stz, "thetazeta")
        O = [_Out(o, n_stz) for o in out[:10]]
        po, _k = _ptrs(O)
        _check(_lib.gvec_lib_evaluate_base_list_stz_all(n_stz, S.p, TZ.p, _s(qsel), po))
        for o in O:
            o.done()

    @staticmethod
    def evaluate_base_tens(s, theta, zeta, var, sel_deriv_s, sel_deriv_f, result, interface_call=False):
        S, T, Z = _In(s), _In(theta), _In(zeta)
        ns, nt, nz = S.a.size, T.a.size, Z.a.size
        R = _Out(result, ns * nt * nz, "result")
        _check(_lib.gvec_lib_evaluate_base_tens(ns, nt, nz, S.p, T.p, Z.p, _s(var), _s(sel_deriv_s), _s(sel_deriv_f), R.p))
        R.done()

    @staticmethod
    def evaluate_base_tens_all(n_s, n_t, n_z, s, theta, zeta, qsel, *out, interface_call=False):
        S, T, Z = _In(s, n_s, "s"), _In(theta, n_t, "theta"), _In(zeta, n_z, "zeta")
        O = [_Out(o, n_s * n_t * n_z) for o in out[:10]]
        po, _k = _ptrs(O)
        _check(_lib.gvec_lib_evaluate_base_tens_all(n_s, n_t, n_z, S.p, T.p, Z.p, _s(qsel), po))
        for o in O:
            o.done()

    # --- map
    @staticmethod
    def evaluate_hmap(n, *args, interface_call=False):
        _call_arrays("gvec_lib_evaluate_hmap", n, args[:9], args[9:13], 0, nvec=3)

    @staticmethod
    def evaluate_hmap_pw(n, *args, interface_call=False):
        _call_arrays("gvec_lib_evaluate_hmap", n, args[:9], args[9:13], 1, nvec=3)

    @staticmethod
    def evaluate_hmap_only(n, *args, interface_call=False):
        _call_arrays("gvec_lib_evaluate_hmap_only", n, args[:3], args[3:7], 0, nvec=3)

    @staticmethod
    def evaluate_hmap_only_pw(n, *args, interface_call=False):
        _call_arrays("gvec_lib_evaluate_hmap_only", n, args[:3], args[3:7], 1, nvec=3)

    @staticmethod
    def evaluate_hmap_derivs(n, *args, interface_call=False):
        _call_arrays("gvec_lib_evaluate_hmap_derivs", n, args[:3], args[3:9], nvec=3)

    @staticmethod
    def evaluate_metric_derivs(n, *args, interface_call=False):
        _call_arrays("gvec_lib_evaluate_metric_derivs", n, args[:21], args[21:39])

    @staticmethod
    def evaluate_jac_h_derivs(n, *args, interface_call=False):
        _call_arrays("gvec_lib_evaluate_jac_h_derivs", n, args[:9], args[9:12], 0)

    @staticmethod
    def evaluate_jac_h_derivs_pw(n, *args, interface_call=False):
        _call_arrays("gvec_lib_evaluate_jac_h_derivs", n, args[:9], args[9:12], 1)

    # --- profiles
    @staticmethod
    def evaluate_rho2_profile(n_s, rho2, deriv, var, result, interface_call=False):
        X, R = _In(rho2, n_s, "rho2"), _Out(result, n_s, "result")
        _check(_lib.gvec_lib_evaluate_rho2_profile(n_s, X.p, int(deriv), _s(var), R.p))
        R.done()

    @staticmethod
    def evaluate_profile(n_s, s, deriv, var, result, interface_call=False):
        X, R = _In(s, n_s, "s"), _Out(result, n_s, "result")
        _check(_lib.gvec_lib_evaluate_profile(n_s, X.p, int(deriv), _s(var), R.p))
        R.done()

    # --- straight-field-line angles
    @staticmethod
    def find_pest_angles_2d(n_s, s, n_tz, tz_pest, tz_out, interface_call=False):
        S, TZ = _In(s, n_s, "s"), _In(tz_pest, 2 * n_tz, "tz_pest")
        O = _Out(tz_out, 2 * n_tz * n_s, "tz_out")
        _check(_lib.gvec_lib_find_pest_angles_2d(n_s, S.p, n_tz, TZ.p, O.p))
        O.done()

    # --- Boozer transform
    @staticmethod
    def init_boozer(mn_max, mn_nyq, sin_cos, nrho, rho_pos, relambda, interface_call=False):
        mm = (ctypes.c_int * 2)(int(mn_max[0]), int(mn_max[1]))
        nn = (ctypes.c_int * 2)(int(mn_nyq[0]), int(mn_nyq[1]))
        R = _In(rho_pos, nrho, "rho_pos")
        h = ctypes.c_void_p()
        _check(_lib.gvec_lib_boozer_init(mm, nn, _s(sin_cos), int(nrho), R.p, int(bool(relambda)), ctypes.byref(h)))
        return t_sfl_boozer(h.value)

    @staticmethod
    def get_boozer(sfl_boozer, interface_call=False):
        _check(_lib.gvec_lib_boozer_get(sfl_boozer._handle))

    @staticmethod
    def evaluate_boozer_list_tz_all(sfl_boozer, n_s, n_tz, irho, thetazeta, qsel, *out, interface_call=False):
        ir = np.ascontiguousarray(irho, dtype=np.int32)
        if ir.size < n_s:
            raise ValueError(f"irho: expected at least {n_s} values, got {ir.size}")
        TZ = _In(thetazeta, 2 * n_tz, "thetazeta")
        O = [_Out(o, n_s * n_tz) for o in out[:6]]
        po, _k = _ptrs(O)
        _check(_lib.gvec_lib_boozer_eval_tz_all(sfl_boozer._handle, int(n_s), int(n_tz), ir.ctypes.data_as(_IP), TZ.p,
                                                _s(qsel), po))
        for o in O:
            o.done()


def lib_module():
    """The replacement for ``gvec.lib`` (created once)."""
    global _module
    if _module is not None:
        return _module
    load_library()
    m = types.ModuleType("gvec.lib", "gvec.lib replaced by the GVEC C backend (gvec_cbackend)")
    m.__file__ = __file__
    m._binding = _Binding()
    m._run = _Run()
    m._state = _State()
    m._globals = _Globals()
    m._sfl_boozer = _NotPorted("gvec.lib._sfl_boozer (Boozer transform)")
    m._biotsavart = _NotPorted("gvec.lib._biotsavart (Biot-Savart)")
    m._lib = _NotPorted("gvec.lib._lib (f90wrap module)")
    m.t_sfl_boozer = t_sfl_boozer
    for name in ("c_rProfile", "t_rProfile_poly", "t_rProfile_bspl", "t_fBase"):
        setattr(m, name, _NotPorted(f"gvec.lib.{name}"))
    m.BACKEND = "c"
    _module = m
    return m


class _Finder:
    """Meta path finder that serves ``gvec.lib`` from this package (the import system then also binds the attribute
    ``gvec.lib`` on the package, as for a normal submodule)."""

    @staticmethod
    def find_spec(fullname, path=None, target=None):
        if fullname != "gvec.lib":
            return None
        import importlib.machinery

        return importlib.machinery.ModuleSpec(fullname, _Finder, origin=__file__)

    @staticmethod
    def create_module(spec):
        return lib_module()

    @staticmethod
    def exec_module(module):
        pass


def active():
    """True if gvec.lib is (or will be) the C backend in this process."""
    return any(f is _Finder for f in sys.meta_path)


def activate():
    """Make ``import gvec`` use the C backend. Must run before gvec (or any gvec submodule) is imported."""
    if active():
        return
    if "gvec.lib" in sys.modules or "gvec" in sys.modules:
        raise RuntimeError("gvec_cbackend.activate() must be called before gvec is imported")
    lib_module()  # load libgvec_c.so now, so that a missing library fails here
    sys.meta_path.insert(0, _Finder)
