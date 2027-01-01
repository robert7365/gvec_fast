#!/usr/bin/env python3
"""Create the instrumented GVEC v1.5.1 copy GVEC_DBG (default ~/gvec_dbg) from the pristine worktree GVEC_UPSTREAM
(default ~/gvec_v151).

Idempotent: every patched file is regenerated from the pristine file in GVEC_UPSTREAM (never read back from GVEC_DBG),
and only written if the content changed (to avoid needless rebuilds).
Every anchor must be found EXACTLY once, otherwise the script aborts.
Adds only calls to the dump module (src/globals/dump.F90 = tools/dbg_dump.F90); no numerics are changed.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.expanduser(os.environ.get("GVEC_UPSTREAM", "~/gvec_v151"))
DST = os.path.expanduser(os.environ.get("GVEC_DBG", "~/gvec_dbg"))
MHD = "src/functionals/mhd3d/"


def read(path):
    with open(path, "r", newline="") as f:
        return f.read()


def write_if_changed(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if os.path.exists(path) and read(path) == text:
        return False
    with open(path, "w", newline="") as f:
        f.write(text)
    return True


class Patcher:
    def __init__(self, rel):
        self.rel = rel
        self.text = read(os.path.join(SRC, rel))
        self.n = 0

    def _find(self, anchor):
        c = self.text.count(anchor)
        if c != 1:
            sys.exit(f"PATCH FAILED: {self.rel}: anchor found {c} times (need exactly 1):\n{anchor!r}")
        return self.text.index(anchor)

    def before(self, anchor, new):
        i = self._find(anchor)
        self.text = self.text[:i] + new + self.text[i:]
        self.n += 1

    def after(self, anchor, new):
        i = self._find(anchor) + len(anchor)
        self.text = self.text[:i] + new + self.text[i:]
        self.n += 1

    def save(self):
        ch = write_if_changed(os.path.join(DST, self.rel), self.text)
        print(f"{self.rel}: {self.n} insertions, {'written' if ch else 'unchanged'}")


def dumps(indent, items, tag):
    """items: list of (dumpname, expression)"""
    return "".join(f"{indent}CALL dump_arr('{n}',{e},'{tag}')\n" for n, e in items)


# ---------------------------------------------------------------------------------------------------------------------------
# new module
ch = write_if_changed(os.path.join(DST, "src/globals/dump.F90"), read(os.path.join(HERE, "dbg_dump.F90")))
print(f"src/globals/dump.F90: {'written' if ch else 'unchanged'}")

# ---------------------------------------------------------------------------------------------------------------------------
# mhd3d_evalfunc.F90
p = Patcher(MHD + "mhd3d_evalfunc.F90")
p.after("  USE sll_m_spline_matrix_banded, ONLY : sll_t_spline_matrix_banded\n",
        "  USE MODgvec_dump,               ONLY : dump_arr,dump_on  !DBG\n")

# (b) end of EvalAux
aux = [("aux_X1_IP_GP", "X1_IP_GP"), ("aux_X2_IP_GP", "X2_IP_GP"),
       ("aux_dX1_ds", "dX1_ds"), ("aux_dX2_ds", "dX2_ds"),
       ("aux_dX1_dthet", "dX1_dthet"), ("aux_dX2_dthet", "dX2_dthet"),
       ("aux_dX1_dzeta", "dX1_dzeta"), ("aux_dX2_dzeta", "dX2_dzeta"),
       ("aux_dLA_dthet", "dLA_dthet"), ("aux_dLA_dzeta", "dLA_dzeta"),
       ("aux_J_h", "J_h"), ("aux_g_tt", "g_tt"), ("aux_g_tz", "g_tz"), ("aux_g_zz", "g_zz"),
       ("aux_Jh_dq1", "Jh_dq1"), ("aux_Jh_dq2", "Jh_dq2"),
       ("aux_gtt_dq1", "gtt_dq1"), ("aux_gtt_dq2", "gtt_dq2"),
       ("aux_gtz_dq1", "gtz_dq1"), ("aux_gtz_dq2", "gtz_dq2"),
       ("aux_gzz_dq1", "gzz_dq1"), ("aux_gzz_dq2", "gzz_dq2"),
       ("aux_g_t1", "g_t1"), ("aux_g_t2", "g_t2"), ("aux_g_z1", "g_z1"), ("aux_g_z2", "g_z2"),
       ("aux_Gh11", "Gh11"), ("aux_Gh22", "Gh22"),
       ("aux_J_p", "J_p"), ("aux_detJ", "detJ"),
       ("aux_b_thet", "b_thet"), ("aux_b_zeta", "b_zeta"),
       ("aux_sJ_bcov_thet", "sJ_bcov_thet"), ("aux_sJ_bcov_zeta", "sJ_bcov_zeta"),
       ("aux_bbcov_sJ", "bbcov_sJ")]
p.before("  __PERFOFF('loop_2')\n\n  __PERFOFF('EvalAux')\n\nEND SUBROUTINE EvalAux",
         "  IF(dump_on())THEN !DBG\n" + dumps("    ", aux, "EvalAux") + "  END IF !DBG\n")

# (c) EvalEnergy result
p.after("  __PERFOFF('reduce_W_MHD3D')\n",
        "  CALL dump_arr('energy_W',W_MHD3D,'EvalEnergy') !DBG\n")

# (d) EvalForce: raw force (after reduce + applyBCtoRHS, before ApplyPrecond) and final force
for v in ("X1", "X2", "LA"):
    p.before(f"  IF(PrecondType.GT.0)THEN\n    SELECT TYPE(precond_{v}); TYPE IS(sll_t_spline_matrix_banded)\n",
             f"  CALL dump_arr('force_raw_{v}',F_MHD3D%{v},'EvalForce:before_ApplyPrecond') !DBG\n")
p.before("  IF(PRESENT(noBC))THEN\n    IF(noBC)THEN\n      __PERFOFF('EvalForce')\n",
         "  IF(dump_on())THEN !DBG\n"
         "    CALL dump_arr('force_X1',F_MHD3D%X1,'EvalForce')\n"
         "    CALL dump_arr('force_X2',F_MHD3D%X2,'EvalForce')\n"
         "    CALL dump_arr('force_LA',F_MHD3D%LA,'EvalForce')\n"
         "  END IF !DBG\n")

# (d2) EvalForce intermediates of the X1 part: grid arrays before the Fourier projection, and after it (before the radial one)
p.after("  __PERFOFF('loop_prepare')\n",
        "  IF(dump_on())THEN !DBG\n" + dumps("    ", [("f_dW", "dW"), ("f_btt", "btt_sJ"), ("f_btz", "btz_sJ"), ("f_bzz", "bzz_sJ")],
                                            "EvalForce") + "  END IF !DBG\n")
p.before("  __PERFON('fbase')\n!$OMP PARALLEL DO &\n!$OMP   SCHEDULE(STATIC) DEFAULT(SHARED) PRIVATE(iGP,w_GP_IP)\n"
         "  DO iGP=nGP_str,nGP_end\n    w_GP_IP=w_GP(iGP)*dthet_dzeta\n    CALL X1_base%f%projectIPtoDOF(.FALSE.",
         "  IF(dump_on())THEN !DBG\n" + dumps("    ", [("f_cY1", "coefY"), ("f_cYt1", "coefY_thet"), ("f_cYz1", "coefY_zeta"),
                                                    ("f_cYs1", "coefY_s")], "EvalForce") + "  END IF !DBG\n")
p.before("  __PERFON('sbase')\n!$OMP PARALLEL DO &\n!$OMP   SCHEDULE(STATIC) DEFAULT(SHARED) PRIVATE(iMode,iElem,iGP,iBase)\n"
         "  DO iMode=1,modes\n    F_MHD3D%X1(:,iMode)=0.0_wp",
         "  IF(dump_on())THEN !DBG\n" + dumps("    ", [("f_FGP1", "F_X1_GP_IP"), ("f_FdsGP1", "F_X1ds_GP_IP")], "EvalForce")
         + "  END IF !DBG\n")

# (e) BuildPrecond
p.after("  CALL par_AllReduce(D_buf,'SUM')\n  __PERFOFF('par_Reduce_D_buf')\n",
        "  CALL dump_arr('precond_Dbuf',D_buf,'BuildPrecond') !DBG\n")
p.before("  !  WRITE(*,*)'    ---> FACTORIZE PRECONDITIONER MATRICES ...'\n",
         "  IF(dump_on())THEN !DBG: band array of the first mode, assembled + BC applied, before factorize\n"
         "    SELECT TYPE(precond_X1); TYPE IS(sll_t_spline_matrix_banded)\n"
         "      CALL dump_arr('precond_X1_q_mode1',precond_X1(X1_Base%f%modes_str)%q,'BuildPrecond')\n"
         "    END SELECT\n"
         "    SELECT TYPE(precond_X2); TYPE IS(sll_t_spline_matrix_banded)\n"
         "      CALL dump_arr('precond_X2_q_mode1',precond_X2(X2_Base%f%modes_str)%q,'BuildPrecond')\n"
         "    END SELECT\n"
         "    SELECT TYPE(precond_LA); TYPE IS(sll_t_spline_matrix_banded)\n"
         "      CALL dump_arr('precond_LA_q_mode1',precond_LA(LA_Base%f%modes_str)%q,'BuildPrecond')\n"
         "    END SELECT\n"
         "  END IF !DBG\n")
p.save()

# ---------------------------------------------------------------------------------------------------------------------------
# mhd3d.F90 : (a) initial solution
p = Patcher(MHD + "mhd3d.F90")
p.after("  USE MODgvec_MHD3D_minimize, ONLY: t_minimizer_mhd3d\n",
        "  USE MODgvec_dump, ONLY: dump_arr,dump_on  !DBG\n")
p.after("  USE MODgvec_MHD3D_Vars     , ONLY: which_init,init_LA,boundary_perturb,boundary_perturb_depth,boundary_perturb_type\n",
        "  USE MODgvec_MHD3D_Vars     , ONLY: dbg_X1_b=>X1_b,dbg_X2_b=>X2_b,dbg_X1_a=>X1_a,dbg_X2_a=>X2_a  !DBG\n")
p.before("    JacCheck=2\n    CALL InitProfilesGP()",
         "    IF(dump_on())THEN !DBG\n"
         + dumps("      ", [("init_X1", "vars%dofs(0)%X1"), ("init_X2", "vars%dofs(0)%X2"), ("init_LA", "vars%dofs(0)%LA")],
                 "InitSolutionMHD3D")
         + "      IF(ALLOCATED(dbg_X1_b)) CALL dump_arr('init_X1_b',dbg_X1_b,'InitSolutionMHD3D')\n"
         + "      IF(ALLOCATED(dbg_X2_b)) CALL dump_arr('init_X2_b',dbg_X2_b,'InitSolutionMHD3D')\n"
         + "      IF(ALLOCATED(dbg_X1_a)) CALL dump_arr('init_X1_a',dbg_X1_a,'InitSolutionMHD3D')\n"
         + "      IF(ALLOCATED(dbg_X2_a)) CALL dump_arr('init_X2_a',dbg_X2_a,'InitSolutionMHD3D')\n"
         + "    END IF !DBG\n")
p.save()

# ---------------------------------------------------------------------------------------------------------------------------
# mhd3d_minimize.F90 : (f) minimizer loop
p = Patcher(MHD + "mhd3d_minimize.F90")
p.after("        USE MODgvec_MHD3D_visu, ONLY:WriteSFLoutfile\n"
        "        USE MODgvec_sol_var_MHD3D, ONLY: t_sol_var_MHD3D\n",
        "        USE MODgvec_dump, ONLY: dump_set_iter,dump_on,dump_arr  !DBG\n")
p.after("        INTEGER :: maxIter !! maximum number of iterations\n",
        "        REAL(wp) :: dbg_tau_bar,dbg_sc(7) !DBG\n")
p.after("            DO WHILE(vars%iter.LT.maxIter)\n",
        "                CALL dump_set_iter(vars%iter) !DBG\n")
p.before("                    vars%nSkip_Jac=vars%nSkip_Jac+1\n",
         "                    CALL dump_arr('iter_reject',1,'MinimizeMHD3D_descent') !DBG\n")
p.before("                        vars%nSkip_dW=vars%nSkip_dW+1\n",
         "                        CALL dump_arr('iter_reject',2,'MinimizeMHD3D_descent') !DBG\n")
p.after("                        vars%Fnorm=SQRT(vars%force(0)%norm_2())\n"
        "                        vars%nstepDecreased=0\n",
        "                        IF(dump_on())THEN !DBG\n"
        "                            dbg_tau_bar=0.0_wp\n"
        "                            SELECT TYPE(vars)\n"
        "                            TYPE IS(t_accelerated_gradient_descent_vars)\n"
        "                                dbg_tau_bar=vars%tau_bar\n"
        "                            END SELECT\n"
        "                            CALL dump_arr('iter_X1',vars%dofs(0)%X1,'MinimizeMHD3D_descent')\n"
        "                            CALL dump_arr('iter_X2',vars%dofs(0)%X2,'MinimizeMHD3D_descent')\n"
        "                            CALL dump_arr('iter_LA',vars%dofs(0)%LA,'MinimizeMHD3D_descent')\n"
        "                            dbg_sc=(/vars%dt,dbg_tau_bar,vars%dofs(0)%W_MHD3D, &\n"
        "                                     vars%Fnorm(1),vars%Fnorm(2),vars%Fnorm(3),vars%deltaW/)\n"
        "                            CALL dump_arr('iter_scalars',dbg_sc,'MinimizeMHD3D_descent')\n"
        "                        END IF !DBG\n")
p.save()
print("patch OK")
