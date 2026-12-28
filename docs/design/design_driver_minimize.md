# Design: driver + minimizer (mhd3d_minimize.F90, rungvec.F90, gvec.F90)

Paths under `gvec_c/upstream/src/`. `MIN` = `functionals/mhd3d/mhd3d_minimize.F90`, `M3D` = `functionals/mhd3d/mhd3d.F90`, `SV` = `functionals/mhd3d/sol_var_mhd3d.F90`.
Lines marked `~` were read from a chunked view and are approximate (+-2). Everything else was confirmed by grep.
EvalAux/EvalEnergy/EvalForce are cited from `design_mhd3d_evalfunc_A.md`; I did not re-read them.

## 1. Program flow

`gvec.F90` (PROGRAM GVEC)
1. L29 `enter_subregion("startup")`, L30 `par_Init()`.
2. L33-54, MPIroot only: `cla_init`, register positional args `parameterfile` (mandatory) and `statefile` (optional, L36-40), `cla_validate`, `cla_get` (L41-45). `dorestart = LEN(TRIM(restartfile))>0` (L51). Empty parameterfile prints help and `STOP " ...check your command line arguments!"` (L47-54).
3. L55 `exit_subregion`; L56-61 call `rungvec(parameterfile[,restartfile_in=restartfile])`; L62 `par_finalize()`.
   Note: `dorestart` is only set on MPIroot. It is uninitialised on the other ranks. In C use a single process, or broadcast it.

`rungvec.F90` (`rungvec`, L26-164)
1. L49-50 `__PERFINIT`, `__PERFON('main')`, `reset_subregion()`. L53 `StartTimeTotal=GetTime()`.
2. L54-57 banner: separator, system date, ASCII logo (L59-87), OpenMP thread count, MPI task count, then `configuration-cmake.F90` (L89).
3. L90 `FillStrings(ParameterFile)`. This reads the whole parameter file into a string table.
4. L92 `testdbg=GETLOGICAL('testdbg',F)`. L93 `testlevel=GETINT('testlevel',-1)`. If `testlevel>0` (L95-102) open `tests_<rank:I4.4>.out` with STATUS=REPLACE.
5. L103 `enter_subregion("initialize")`. L105-108 `dorestart` is recomputed from the optional argument.
6. L109 `InitRestart(file)` if `dorestart`. L110 `InitOutput()`. L111 `InitAnalyze()`.
7. L113 `ALLOCATE(t_functional_mhd3d::functional)` then `functional%init()` = `InitMHD3D` (M3D L50-497). This reads all parameters and builds the bases and grids. It ends with `new_minimizer` (M3D L484) and `InitializeMHD3D_EvalFunc()` (L493).
8. L115 `IgnoredStrings()`. This warns about unread parameters, so every GET* must happen before it.
9. L117 `functional%InitSolution()` = `InitSolutionMHD3D` (M3D L711-819). Order:
   - Initialise `dofs(0)`, or restart from a file.
   - `dofs(-1),(-2),(-3)=dofs(0)`.
   - `JacCheck=2`, `InitProfilesGP`.
   - `dofs(0)%W_MHD3D=EvalEnergy(dofs(0),.TRUE.,JacCheck)`.
   - If `JacCheck<=-1`: `Analyze(0,..)` and abort. Cases -1, -2, -3 have separate messages, all TypeInfo="InitializationError".
   - `dofs(-3)=dofs(0)` (the "initial valid solution").
   - If `do_WriteState`: `WriteState(dofs(0),0)`.
   - `EvalForce(dofs(0),.FALSE.,JacCheck,force(0))` (L~808).
   - Print `|Force|= SQRT(norm_2)` with `3E11.4`.
   - If `do_WriteState`: `Analyze(0,dofs(0),force(0))`.
10. L119-121 print " INITIALIZATION FINISHED! [t sec ]". L122 `exit_subregion`.
11. L124 `functional%minimize()` = `MinimizeMHD3D` (M3D L1442-1481). It sets `vars%dt=dt_in` if present, takes `minimize_tol_used` and `maxIter_minimize` from the args or from `minimize_tol` and `maxIter`, then calls `minimizer%minimize(tol,maxIter,logfinaliter_in)` (L1478).
12. L126-128 print " FUNCTIONAL MINIMISATION FINISHED! [..] ... msec/iteration" using `(EndTime-StartTime)/iter*1e3`. **Division by `iter`: if `iter==0` this gives Inf or NaN. In C, reproduce it or guard it.**
13. L129-131 `functional%free()` (= FinalizeMHD3D, which calls `Free_minimizer` and so closes the CSV unit), then DEALLOCATE.
14. L132-136 `enter_subregion("finalize")`, `FinalizeAnalyze`, `FinalizeOutput`, `FinalizeRestart` (if restart), `FinalizeReadIn`.
15. L139-153 if `testlevel>0`: print the test banner, `n_warnings_occured += nFailedMsg`, close `testUnit`.
16. L153-165 `exit_subregion`, end date, "GVEC SUCESSFULLY FINISHED! [..]" or "GVEC FINISHED! ... WITH n WARNINGS!!!!", `__PERFOFF`, `__PERFOUT` on root.

Free boundary: `FreeBoundary` is read at M3D L121. When true, `InitFreeBoundary` runs (M3D L440-443, L499-598) and `update_boundary` (L1342) is used. It has its own minimizers (GD, ADAM, mGD, aGD, BFGS, dBFGS, SR1, lBFGS). **None of this is called from `MinimizeMHD3D_descent`**, so it is out of scope (note only).

## 2. Minimizer (MIN)

### 2.1 State (`new_minimizer`, L91-194)

`MinType` 0 gives a gradient descent object. `MinType` 10 gives the accelerated GD (Hirshman) object. Any other value aborts with "requested MinimizeType does not exist, expecting 0 or 10", TypeInfo="InvalidParameterError" (L127-130).

- `dt = max_dt = dt_initial`. `max_dt` is never used afterwards.
- `dW_allowed` is set from the argument.
- `dofs(-3:1)`: `dofs(1)` is initialised with the given sizes and `dofs(-3..0)` are copies of it. `force(-1:0)` and `temp_dofs(-1:1)` are copies of `dofs(1)`.
- Accelerated GD only: `velocity(-1:1)`, `tau_bar=0.075`, `ndamp=10`, `tau(1:10)=0`, `Vnorm=0`.
- `JacCheck=1`, `nStepDecreased=0`, `nSkip_Jac=0`, `nSkip_dW=0`, `t_pseudo=0`, `lastOutputIter=0`, `iter=0`.
- `logiter_ramp=1`, `logscreen=1`.
- `logUnit_open=F`, `restart_iter=T`, `logger_is_initialized=F`.
- `Fnorm=Fnorm0=10`. `W_MHD3D_0=0`, `deltaW=0`.
- `Fnorm_old` is **uninitialised** until the first reset.
- `outputIter`, `nlogScreen`, `logIter`, `DoCheckDistance`, `DoCheckAxis` are copied from the arguments.

The state arrays are flat `q(1:offset(3))`, with `X1`, `X2`, `LA` as views into it (SV L159-298).

### 2.2 Reset (`MinimizeMHD3d_ResetDescent`, L203-243)

```
JacCheck = 1                                   # abort mode on detJ<0
EvalAux(dofs(0), JacCheck)
dofs(0).W = EvalEnergy(dofs(0), False, JacCheck)
W0 = dofs(0).W
EvalForce(dofs(0), False, JacCheck, force(0))
Fnorm0 = sqrt(norm_2(force(0)))                # 3-vector, elementwise
Fnorm = Fnorm0
Fnorm_old = 1.1 * Fnorm0
dofs(-1) = dofs(0);  dofs(-2) = dofs(0)        # set_to copies W as well
if accel:
    velocity(-1) = 0;  velocity(0) = 0         # set_to(scalar) also sets W=0
    tau(1:ndamp) = 0.15 / dt                   # uses the CURRENT dt
    tau_bar = 0.075
min_dt_out = 1e30; max_dt_out = 0
min_dW_out = 1e30; max_dW_out = -1e30
sum_dW_out = 0;  nSkip_dW = 0
restart_iter = False
```

- **Reset does not touch** `nStepDecreased`, `nSkip_Jac`, `iter`, `t_pseudo`, `logiter_ramp`, `logscreen`, `Vnorm`, `dofs(-3)`, or `velocity(1)`.
- `W0` is recomputed at every reset, so it is the current W. It is not the W of iteration 0 after a dW-rejection restart.
- After a dW rejection, `dofs(0)` is unchanged. After a Jacobian rejection, `dofs(0)` was set to `dofs(-3)` (see 2.3).
- Reset runs `EvalAux` and the energy with `JacCheck=1`, which aborts on detJ<0 inside EvalAux/EvalEnergy.

### 2.3 Main loop (`MinimizeMHD3D_descent`, L436-~600)

```
logfinaliter = logfinaliter_in if present else True
maxIter = iter + maxIter_in                          # L463
while iter < maxIter:                                # L464
    if restart_iter: reset()                         # L466
    if not logger_is_initialized: StartLogging()     # L470  (sets flag true at end)

    # --- prediction (L474-488)
    if GD (MinType 0):
        temp(1) = 1.0*dofs(0) + dt*force(0)          # AXBY(1,dofs0,dt,force0)
    else:  # accelerated GD
        tau(1:ndamp-1) = tau(2:ndamp)                # forward shift, oldest dropped
        tau(ndamp) = min(0.15, abs(log(sum(Fnorm**2)/sum(Fnorm_old**2)))) / dt
        tau_bar = 0.5*dt*sum(tau)/ndamp              # sum over tau(1:ndamp), index 1..10 in order
        velocity(1) = ((1-tau_bar)/(1+tau_bar))*velocity(0) + (dt/(1+tau_bar))*force(0)
        temp(1)     = 1.0*dofs(0) + dt*velocity(1)
        Vnorm = sqrt(norm_2(velocity(1)))            # 3-vector
    JacCheck = 2                                     # no abort; <=-1 on bad detJ
    temp(1).W = EvalEnergy(temp(1), True, JacCheck)  # True => EvalAux inside
    if JacCheck <= -1:                               # L492
        nStepDecreased += 1
        if iter > 100:   WriteState(dofs(0), iter); abort("detJ<0 ... (iteration count>100) ...", RuntimeError)
        if nStepDecreased > 130:
                         WriteState(dofs(0), iter); abort("detJ<0 ... factor of 1e-6 ...", RealInfo=dt, InitializationError)
        dt = 0.9*dt
        nSkip_Jac += 1
        restart_iter = True
        dofs(0) = dofs(-3)                           # back to INITIAL state, not last
        print "<iter>...detJac<0, iter<=100, decrease stepsize to dt=<dt> and RESTART simulation!!!!!!!"
    else:
        deltaW = temp(1).W - dofs(0).W               # L513
        if deltaW <= dW_allowed * W0:                # L514 accept
            if all(Fnorm <= abstol):                 # L515; uses Fnorm of CURRENT dofs(0)
                Logging(quiet=False)
                print "==>Iteration finished, |force| in relative tolerance"
                iter += 1
                break                                # L519; temp(1) is NOT accepted; output check below is skipped
            iter += 1
            t_pseudo += dt
            dofs(-1) = dofs(0)
            dofs(0)  = temp(1)                       # copies W
            if accel:
                velocity(-1) = velocity(0)
                velocity(0)  = velocity(1)
            EvalForce(temp(1), False, JacCheck, force(0))   # EvalAux was done in EvalEnergy(...,True)
            Fnorm_old = Fnorm
            Fnorm = sqrt(norm_2(force(0)))
            nStepDecreased = 0                       # only reset on accept
            min_dt_out = min(min_dt_out, dt); max_dt_out = max(max_dt_out, dt)
            min_dW_out = min(min_dW_out, deltaW); max_dW_out = max(max_dW_out, deltaW)
            sum_dW_out += deltaW
            if iter % logiter_ramp == 0:             # L541
                Logging(quiet = not (logiter_ramp >= logIter and logscreen % nLogScreen == 0))
                if not (logiter_ramp < logIter):     # i.e. logiter_ramp == logIter
                    logscreen += 1
                    min_dt_out=1e30; max_dt_out=0; min_dW_out=1e30; max_dW_out=-1e30
                    sum_dW_out=0; nSkip_dW=0
                logiter_ramp = min(logIter, 2*logiter_ramp)
        else:                                        # reject
            dt = 0.9*dt
            nStepDecreased += 1
            nSkip_dW += 1
            restart_iter = True
            print "<iter>...deltaW=<E8.2>><dW_allowed E8.1>*W_MHD3D_0, skip step and decrease stepsize to dt=<E11.4>"
            if nStepDecreased > 130:
                print "Iteration stopped since no decent direction found with decreased timestep: <dt E21.11>"
                print separator
                return                               # L564: skips the "DONE" block and the final output
    # --- periodic output (L569), reached after accept/reject/Jac-reject, not after break
    if iter % outputIter == 0 and lastoutputIter != iter:
        print "##########################  OUTPUT ####...";
        Analyze(iter, dofs(0), force(0)); WriteState(dofs(0), iter)
        print "#####...#####"
        lastoutputIter = iter

# after loop (L~583-600)
if iter >= maxIter: print "maximum iteration count exceeded"    # also printed when convergence happened at iter==maxIter
print "... DONE."; print separator
if logfinaliter:
    if lastoutputIter != iter: Analyze(min(iter,maxIter),dofs(0),force(0)); WriteState(dofs(0), min(iter,maxIter))
    writeSFLoutfile(dofs(0), min(iter,maxIter))
```

Notes on the algorithm:
- **dt adaptation.** dt only ever decreases, by a factor of 0.9 on a rejected step. There is no increase. `max_dt` is dead.
- **Tolerance.** `abstol` is `minimize_tol` (default 1e-12). It is compared **absolutely** against `Fnorm` (the 3-vector `|F_X1|,|F_X2|,|F_LA|`). The message says "relative", but `Fnorm0` is not used in the test. The test is `ALL(Fnorm<=abstol)`, so all three components must pass. It is evaluated only after a step has passed the dW check, so at least one trial `EvalEnergy` is done first. Convergence therefore costs one extra prediction.
- **Reject on a repeated state.** After a dW rejection the next pass runs `reset()` (restart_iter). That re-evaluates Aux, W, Force at `dofs(0)`, zeroes the velocity and sets `tau=0.15/dt_new`. After any rejection the accelerated GD loses its momentum.
- **`iter>100` Jacobian abort.** Before iteration 100 a Jacobian failure restarts from `dofs(-3)` with the same `iter`, `t_pseudo` and the accumulated `nStepDecreased`. `dofs(-3)` was set to the initial valid state in `InitSolution` and is never updated afterwards.
- **First `tau` entry.** `Fnorm_old=1.1*Fnorm0` gives `abs(log(1/1.21))=0.19`, so `min` picks 0.15. At first pass `tau(ndamp)=0.15/dt`.
- **NaN/Inf.** If `Fnorm` is 0 then `log(0)=-Inf` and `abs`=Inf. `MIN(0.15,Inf)=0.15`. A NaN result of `MIN` is compiler dependent. In C use `fmin` with care: Fortran `MIN(0.15,NaN)` behaviour differs between gfortran and Intel.
- **Overlapping assignment.** `tau(1:n-1)=tau(2:n)` is a forward copy. A simple ascending loop in C is correct.
- **`dofs(0)%W_MHD3D`.** It is set by `reset()`, and it is copied from `temp(1)` on accept (via `set_to`). `AXBY` does not write W, so `temp(1)%W` comes only from `EvalEnergy`.
- **Unused fields.** `dofs(-1)`, `force(-1)`, `temp_dofs(-1:0)`, `velocity(-1)` are written (or allocated) but never read afterwards.

### 2.4 Logging routines

`StartLogging_MHD3D` (L250-328), MPIroot only:
- Prints `%%%%%  START ITERATION, dt= <E11.4>  %%%%%...`, the date, `%% dU = |Force|= 3E21.14`, and for accelerated GD `%% accel.GD: tau= <E11.4> |vel|= 3E11.4`, then `40(" -")`.
- Saves `StartTimeArray`.
- Opens `logMinimizer_<ProjectName>_<outputLevel:I4.4>.csv` with STATUS=REPLACE.
- Header (`ADVANCE="NO"`): `"#iterations","runtime(s)","min_dt","max_dt","W_MHD3D","min_dW","max_dW","sum_dW","normF_X1","normF_X2","normF_LA"`.
  - Accelerated GD adds `,"tau","normV_X1","normV_X2","normV_LA"`.
  - `doCheckDistance` adds `,"max_Dist","avg_Dist"`.
  - `doCheckAxis` adds `,"X1_axis_0","X2_axis_0","X1_axis_1","X2_axis_1"`.
- Then `WRITE(' ')` ends the header line. First data line: `0,0,dt,dt,W,0,0,0,Fnorm(1:3)` then `tau_bar, Vnorm(1:3)` (accel), `0,0` (dist), and the axis positions from `CheckPos(dofs(0),0,2,Pos)` flattened column-major (`RESHAPE(Pos,(/4/))`: X1(0),X2(0),X1(pi/nfp),X2(pi/nfp)).
- Data lines use `(*(e23.15,:,","))`.
- Uses `Fnorm=10` (initial) or the value after the first `reset()`. Because `StartLogging` is called after `reset()`, it prints the post-reset `Fnorm=Fnorm0`.

`Logging_MHD3D(quiet)` (L335-428):
- Reopens the CSV (STATUS=OLD, ACCESS=APPEND) if the unit is not open.
- If `.NOT.quiet`: `80("%")`, date, `%% #ITERATIONS=`, `iter`, `#skippedIter (Jac/dW)=`, `nSkip_Jac, nSkip_dW`, `t_pseudo`, `min/max dt`, `W_MHD3D`, `min/max/sum deltaW`, the force norms, optional accel line, optional distance line, optional axis lines, and `40(" -")`.
- `runtime_ms = MAX(0, SUM((now(5:8)-start(5:8))*(/360000,6000,100,1/)))`. This is hours, minutes, seconds, ms in the `DATE_AND_TIME` array. Runtime in the CSV is `runtime_ms/100.0` (so the unit is not seconds: the factor 100 is applied to the milli-count; keep as is).
- CSV row: `iter, runtime_ms/100, min_dt_out, max_dt_out, W, min_dW_out, max_dW_out, sum_dW_out, Fnorm(1:3)`, then the accel columns, then `CheckDistance(dofs(0),dofs(-2),maxDist,avgDist)` followed by `dofs(-2)=dofs(0)` (distance columns), then the axis columns.
- **Side effect:** with `doCheckDistance`, every call of `Logging` (including the final one on convergence) overwrites `dofs(-2)`.

## 3. Parameters read (name, type, default, line)

In `InitMHD3D` (M3D) unless noted. The ones relevant to the driver and minimizer come first.

| name | type | default | line |
|---|---|---|---|
| testdbg (rungvec) | logical | .FALSE. | rungvec L92 |
| testlevel (rungvec) | int | -1 | rungvec L93 |
| whichInitEquilibrium | int | 0 | M3D L104 |
| MinimizerType | int | 10 | M3D L108 |
| PrecondType | int | 1 | M3D L109 (used in EvalFunc/precond, not here) |
| dW_allowed | real | 1.0e-10 | M3D L111 |
| maxIter | int | 5000 | M3D L112 |
| outputIter | int | = maxIter | M3D L113 |
| logIter | int | = maxIter | M3D L114 |
| nLogScreen | int | 1 | M3D L115 |
| minimize_tol | real | 1.0e-12 | M3D L116 |
| start_dt | real | 0.1 | M3D L117 |
| doCheckDistance | logical | .FALSE. | M3D L118 |
| doCheckAxis | logical | .TRUE. | M3D L119 |
| FreeBoundary | logical | .FALSE. | M3D L121 |
| fac_nyq, init_LA, which_hmap, nfp, PHIEDGE | int/logical/int/int/real | 4 / .TRUE. / 1 / required / 1.0 | M3D L123, L130, L138, L143, L146 (not minimizer) |

Command line (gvec.F90): positional `parameterfile` (mandatory) and `statefile` (optional, default empty).
The other parameters read in `InitMHD3D` (discretisation, boundary, init, free boundary) are outside this file set.

`ProjectName` and `outputLevel` come from `MODgvec_Output_Vars` (set in `InitOutput`).

## 4. Scalar reductions and order

- `norm_2(sf)` (SV L247-264): three **serial** Fortran `SUM`s over the full 2D arrays: `SUM(X1*X1)`, `SUM(X2*X2)`, `SUM(LA*LA)`. No OpenMP and no MPI reduction. The Fortran intrinsic `SUM` order is compiler dependent (it may vectorise). Rounding-level differences are expected. The natural order is column-major: the first index (radial spline index) runs fastest.
- `Fnorm = SQRT(norm_2(force(0)))` and `Vnorm = SQRT(norm_2(velocity(1)))`: elementwise on a 3-vector. There is no combined norm.
- `tau(ndamp) = MIN(0.15, ABS(LOG(SUM(Fnorm**2)/SUM(Fnorm_old**2)))) / dt`. The sums are over 3 elements in order 1,2,3.
- `tau_bar = 0.5*dt*SUM(tau)/REAL(ndamp)`. The sum is over 10 elements in order 1..10, then multiplied by `0.5*dt` and divided by 10.0: `((0.5*dt)*S)/10`. Keep that exact association.
- `deltaW = temp(1)%W - dofs(0)%W`. `W` comes from `EvalEnergy` (see design A).
- The accept test is `deltaW <= dW_allowed*W0`, with the product computed as written.
- `AXBY`: `q(i)=aa*X%q(i)+bb*Y%q(i)`. For the velocity update `aa=(1-tau_bar)/(1+tau_bar)` and `bb=dt/(1+tau_bar)`. Do not fuse the multiply-add. Compile with `-ffp-contract=off` to match gfortran without `-ffast-math` (check upstream flags).
- `runtime` and `t_pseudo += dt` are plain scalar additions.

## 5. OpenMP regions (in the scope files)

- `MIN` and `rungvec.F90` and `gvec.F90` contain **no** `!$OMP` directives. `rungvec` only uses `OMP_GET_MAX_THREADS()` for the banner (L~90 under `!$`).
- The vector operations of the minimizer are in `SV`. All are `!$OMP PARALLEL DO SCHEDULE(STATIC) DEFAULT(SHARED) PRIVATE(i)` over `i=1..offset(3)` and elementwise (no reduction, so results do not depend on the thread count):
  - copy `sol_var_MHD3D_copy` (L159-164)
  - `set_to_scalar` (L190-195)
  - `set_to_solvar`, with an optional `scal_in` factor (L223-236)
  - `AXBY` (L293-298)
- `norm_2` is serial.

## 6. Error handling

- `abort(__STAMP__, msg, [intinfo|RealInfo], TypeInfo=...)` is used in the minimizer at L127 (invalid MinType), L496 (detJ<0 with iter>100, "RuntimeError"), and L502 (nStepDecreased>130, "InitializationError", RealInfo=dt). Both detJ aborts first call `WriteState(dofs(0),iter)`.
- **dW rejection streak:** after 130 consecutive failed attempts (`nStepDecreased>130`) the routine prints the message and **returns normally** (no abort, no final state written). `rungvec` then continues with "FUNCTIONAL MINIMISATION FINISHED" and "GVEC SUCESSFULLY FINISHED" unless warnings were counted. The exit code is 0.
- `new_minimizer` and init failures in `InitSolutionMHD3D` (M3D L~782-800): JacCheck -1 (sign change), -2 (relative Jacobian too small), -3 (all negative / left-handed), all after `Analyze(0,...)`.
- In `gvec.F90`: missing parameter file gives `STOP " ...check your command line arguments!"`.
- `sol_var` routines abort when used uninitialised (SV L~189, 260, 292).
- Parameters without a default (`GETINT("X1X2_deg")` etc.) abort in the ReadInTools when missing. That code is outside this scope.
- `n_warnings_occured` and `nFailedMsg` are only consumed at the end (rungvec L~143-165).

## 7. C API (proposal)

```c
typedef struct gvec_minimizer gvec_minimizer_t;      /* opaque: vars, dofs[-3..1], force[-1..0], temp[-1..1], velocity[-1..1] */

int  gvec_main(int argc, char **argv);               /* = PROGRAM GVEC */
int  gvec_run(const char *paramfile, const char *restartfile /* NULL or "" */);   /* = rungvec */

int  gvec_minimizer_new(gvec_minimizer_t **sf, const int varsize[6], double dt_initial,
                        int min_type /*0|10*/, double dW_allowed,
                        int do_check_distance, int do_check_axis,
                        int output_iter, int nlog_screen, int log_iter);
void gvec_minimizer_reset(gvec_minimizer_t *sf);
void gvec_minimizer_start_logging(gvec_minimizer_t *sf);
void gvec_minimizer_logging(gvec_minimizer_t *sf, int quiet);
int  gvec_minimizer_run(gvec_minimizer_t *sf, double abstol, int max_iter,
                        int logfinaliter /* default 1 */);
void gvec_minimizer_free(gvec_minimizer_t *sf);      /* closes CSV */

/* sol_var helpers: all elementwise except norm2 */
void   solvar_axby(solvar_t *res, double a, const solvar_t *x, double b, const solvar_t *y);
void   solvar_set_to(solvar_t *dst, const solvar_t *src);   /* copies W */
void   solvar_fill(solvar_t *dst, double s);                /* sets W=0 */
void   solvar_norm2(const solvar_t *s, double out[3]);
```

- Return codes: 0 for OK. Negative codes for `abort`: `GVEC_ERR_RUNTIME`, `GVEC_ERR_INIT`, `GVEC_ERR_INVALID_PARAM`. The "no decent direction" exit returns 0 (to match Fortran) but should set a flag, `sf->vars.stopped_dt`, readable through an accessor.
- All integers are 32-bit `int`; `W`, `dt` and so on are `double`.
- Index `dofs[-3..1]` as `dofs[i+3]`.
- Keep `functional%minimizer%vars%iter` available (rungvec L128).

## 8. Per-iteration dump points

Suggested instrumentation (env var or compile flag), in this order. These are the points where the Fortran and C values should match to rounding:
1. After `reset()`: `W0`, `Fnorm0(3)`, `Fnorm_old(3)`, `tau(1)`, `dt`.
2. After the prediction: `tau(10)`, `tau_bar`, `||velocity(1)||^2(3)`, `Vnorm(3)`, `||temp(1)||^2(3)`.
3. After `EvalEnergy(temp(1))`: `JacCheck`, `temp(1)%W`, `deltaW`, `dW_allowed*W0`, accept/reject.
4. After accept: `iter`, `t_pseudo`, `dt`, `Fnorm(3)`, `Fnorm_old(3)`, `||dofs(0)||^2(3)`, `nStepDecreased`.
5. Logging rows: the CSV file itself (`e23.15`) is a dump, and it is the main comparison target.
6. On OUTPUT: `WriteState` file at `iter` (outputIter, final, and the two abort paths).
7. Sub-quantities inside EvalAux/Energy/Force: see design A (`W` terms, force norms) and design B (preconditioner).

## 9. Open questions

1. `SUM` reduction order for `norm_2`: gfortran with `-O2/-O3` may vectorise and reassociate (only under `-ffast-math`; check `cmake` flags). Compare to a plain sequential loop and check the Fortran build flags. Needs the CMake files.
2. `runtime(s)` column: `runtime_ms/100`. The comment suggests seconds, but the unit is 1/10 of a second. Confirm on a real CSV. Not needed for matching.
3. `Fnorm` in `StartLogging` is printed after `reset()`; confirm that `StartLogging` always runs after `reset()` (yes by loop order, L466 before L470).
4. `MIN(0.15, NaN)` semantics and `LOG(0)` behaviour in the compiler used (see 2.3 notes).
5. `MOD(iter,outputIter)` with `outputIter=0` would fault. The default is `maxIter`, so this only occurs for a user value of 0. Is a guard wanted in C?
6. Exact lines for some `~` items (L523-535, L569-600); line-level cross-checks should be done when implementing.
7. `dorestart` on non-root MPI ranks is uninitialised (gvec.F90 L27, L51). The C port is single-process, so ignore it.
8. Whether `InitSolution` uses `do_WriteState_in` default true when called with no argument (rungvec L117 passes none). I did not read the lines M3D L711-770.
9. The message "relative tolerance" vs the absolute test (2.3). Fortran behaviour is kept.
10. The `runtime(s)` factor and the `-ffp-contract=off` advice in section 4 are my inference, not read from source.
