/*
 * libterco_opt's C ABI -- GENERATED, do not edit by hand.
 *
 * tools/gen_capi_headers.py parses src/opt/trc_opt_capi.F90's own
 * `bind(c, name=...)` procedures and public TRC_OPT_* parameters and
 * writes this file and include/trc_opt_c_interfaces.f90 from the same
 * pass, exactly as it does terco.h/trc_c_interfaces.f90 from
 * src/api/trc_capi.F90 -- see that pair for the full rationale.
 * Regenerate with that script; do not edit the output.
 *
 * Needs terco.h for `trc_handle_t` and the TRC_OK/TRC_ERR_* status
 * codes: this ABI defines neither again, it reuses terco's own (the
 * handle trc_opt_run below takes is the SAME context handle
 * trc_create returned). Only built/installed with
 * -DTERCO_ENABLE_DLFIND=ON (libterco_opt links libdlfind,
 * LGPL-3.0-or-later -- see the root CMakeLists.txt's option).
 */
#ifndef TERCO_OPT_H
#define TERCO_OPT_H

#include "terco.h"

#ifdef __cplusplus
extern "C" {
#endif

/* Enum values (see each function's own doc for which one). */
#define TRC_OPT_COORDS_CARTESIAN 0
#define TRC_OPT_COORDS_HDLC 1
#define TRC_OPT_COORDS_HDLC_TC 2
#define TRC_OPT_COORDS_DLC 3
#define TRC_OPT_COORDS_DLC_TC 4
#define TRC_OPT_GUESS_DENSITY 0
#define TRC_OPT_GUESS_PROJECTED 1
#define TRC_OPT_GUESS_NONE 2
#define TRC_OPT_ALG_SD 0
#define TRC_OPT_ALG_CG_AUTO 1
#define TRC_OPT_ALG_CG 2
#define TRC_OPT_ALG_LBFGS 3
#define TRC_OPT_ALG_PRFO 10
#define TRC_OPT_ALG_NR 20
#define TRC_OPT_ALG_DAMPED 30
#define TRC_OPT_TARGET_MINIMUM 0
#define TRC_OPT_TARGET_SADDLE 1
#define TRC_OPT_SADDLE_PRFO 0
#define TRC_OPT_SADDLE_DIMER 1
#define TRC_OPT_HESS_TERCO 0
#define TRC_OPT_HESS_DLFIND 1

/**
 * Whether THIS build of libterco_opt can optimise a geometry at
 * all -- always true: with TERCO_ENABLE_DLFIND=OFF the library
 * itself is not built, so there is no trc_opt_available to call in
 * the first place. Kept for the same reason app/main.F90 still
 * calls trc_dlfind_bridge%trc_dlfind_available() itself rather than
 * assuming: a caller that detects this library at runtime (dlopen)
 * rather than at link time can ask instead of guessing.
 */
int trc_opt_available(void);

/**
 * A fresh options handle, every field at trc_opt_options_t's own
 * default (app/main.F90's unoptimised run is --opt-algorithm lbfgs,
 * --opt-coords cartesian, --opt-gtol 4.5e-4, ... -- trc_dlfind_bridge.F90's
 * own type definition).
 */
int trc_opt_options_create(trc_handle_t* handle);

int trc_opt_options_destroy(trc_handle_t handle);

/**
 * TRC_OPT_TARGET_MINIMUM or TRC_OPT_TARGET_SADDLE (--opt-target).
 */
int trc_opt_set_target(trc_handle_t handle, int target_kind);

/**
 * TRC_OPT_ALG_* (--opt-algorithm). Only meaningful for a minimum
 * search (--opt-target minimum); a saddle search picks its own
 * algorithm from --opt-saddle-method instead, same as the CLI.
 * TRC_OPT_ALG_PRFO with a minimum target makes trc_opt_run return
 * TRC_ERR_BADARG: DL-FIND's P-RFO is a transition-state search that
 * always climbs the lowest Hessian mode, so it is reached only
 * through TRC_OPT_TARGET_SADDLE with TRC_OPT_SADDLE_PRFO. Use
 * TRC_OPT_ALG_NR for a Hessian-based minimum.
 */
int trc_opt_set_algorithm(trc_handle_t handle, int algorithm);

/**
 * TRC_OPT_COORDS_* (--opt-coords).
 */
int trc_opt_set_coords(trc_handle_t handle, int coords_kind);

/**
 * TRC_OPT_SADDLE_PRFO or TRC_OPT_SADDLE_DIMER (--opt-saddle-method).
 */
int trc_opt_set_saddle_method(trc_handle_t handle, int method);

/**
 * --opt-max-steps: the cycle cap (DL-FIND's own `maxcycle`).
 */
int trc_opt_set_max_steps(trc_handle_t handle, int maxiter);

/**
 * --opt-gtol, Eh/Bohr: the max CARTESIAN COMPONENT of the gradient
 * at the last accepted step, same test trc_dlfind_bridge's own
 * convergence verdict uses (never DL-FIND's internal one -- that
 * file's own header).
 */
int trc_opt_set_gtol(trc_handle_t handle, double gtol);

/**
 * --opt-max-step, Bohr: the trust radius / max Cartesian step
 * DL-FIND's own `maxstep` enforces per cycle. A non-positive value
 * leaves DL-FIND's own default (0.5 Bohr, trc_opt_options_t's own
 * sentinel for "not set").
 */
int trc_opt_set_max_step(trc_handle_t handle, double max_step);

/**
 * TRC_OPT_HESS_TERCO or TRC_OPT_HESS_DLFIND (--opt-init-hessian),
 * for P-RFO/NR only -- ignored by every other algorithm, same as
 * the CLI.
 */
int trc_opt_set_hessian_source(trc_handle_t handle, int source);

/**
 * TRC_OPT_GUESS_* (--opt-guess): the warm start between steps.
 */
int trc_opt_set_guess(trc_handle_t handle, int guess_kind);

/**
 * Non-zero: run trc_run_rimp2 after every SCF of the optimisation, so
 * each step's energy and gradient are the correlated ones (RI-MP2,
 * or a double hybrid's E_KS + c_os E_os + c_ss E_ss) -- what a
 * double hybrid always needs, since its SCF energy alone is not the
 * functional's energy. Needs the auxiliary basis set on the context
 * (trc_set_aux_*), as trc_run_rimp2 does; trc_opt_run checks the
 * setup with trc_check_rimp2_gradient before the first SCF and
 * returns its refusal instead of starting. Zero (the default): the
 * SCF energy and gradient.
 */
int trc_opt_set_rimp2(trc_handle_t handle, int enable);

/**
 * Non-zero: run trc_run_rccsd after every SCF of the optimisation, so each step's energy and
 * gradient are those of E_RHF + E_RI-CCSD, or RI-CCSD(T) when trc_set_rccsd on the context asked
 * for the triples (its frozen core and trc_set_rccsd_convergence apply too). Needs the auxiliary
 * basis on the context (trc_set_aux_*). trc_opt_run checks the setup with
 * trc_check_rccsd_gradient before the first SCF and returns its refusal instead of starting: a
 * closed-shell, exact-ERI RHF reference without ECP or PCM, on one rank. Also refused there, with
 * TRC_ERR_UNSUPPORTED: together with trc_opt_set_rimp2 or trc_opt_set_tddft, and a P-RFO saddle
 * search or a Newton-Raphson step with terco's own Hessian (trc_opt_set_hessian_source, the
 * default), which RI-CCSD does not have: choose the DL-FIND Hessian source. An RI-CCSD that does
 * not converge at some step fails that evaluation (see this module's header: DL-FIND's
 * `error stop`). Zero (the default): the SCF energy and gradient.
 */
int trc_opt_set_rccsd(trc_handle_t handle, int enable);

/**
 * Non-zero: optimise the geometry of the excited state the context follows (the target root of
 * trc_set_tddft, read from the context at every step): run trc_run_tddft after every SCF of the
 * optimisation, so each step's energy is trc_tddft_energy's (E_SCF + omega of that root) and its gradient
 * trc_run_gradient's derivative of it. The context needs trc_set_tddft with enough roots (give one more
 * than the target to watch the root above it); trc_opt_run checks the setup with trc_check_tddft before the
 * first SCF and returns its refusal instead of starting. Set trc_set_tddft_missed_root_iterations to
 * 24 first, as the CLI does: at its default 0 a missed candidate can make a step follow another
 * state. A P-RFO saddle search or a Newton-Raphson step with
 * terco's own Hessian (trc_opt_set_hessian_source, the default) is refused too, with TRC_ERR_UNSUPPORTED:
 * the excited-state gradient has no Hessian to difference; choose the DL-FIND Hessian source. The followed
 * state is watched: a warning when another solved root lies within `gap_warn` hartree of it, or when its
 * dominant orbital pair differs from that of the previous accepted step (the first step is the reference);
 * trc_opt_set_tddft_strict turns the second into a failure, trc_opt_result_gap_warnings and
 * trc_opt_result_state_changes count them. `gap_warn` is not negative and finite, otherwise TRC_ERR_BADARG;
 * zero switches the gap warning off. Zero `enable` (the default): the SCF energy and gradient.
 */
int trc_opt_set_tddft(trc_handle_t handle, int enable, double gap_warn);

/**
 * Non-zero: with trc_opt_set_tddft, a change of the followed root's dominant orbital pair since the last
 * accepted step (a sign that the states swapped, which the root number does not show) fails the
 * evaluation with a message instead of logging a warning. A failed evaluation is DL-FIND's: the run writes
 * what it can and DL-FIND's `error stop` may end the calling process (see this module's header), so a caller
 * that cannot tolerate that should leave the default, zero, and read trc_opt_result_state_changes after the
 * run. Not checked in a NEB run. Has no effect without trc_opt_set_tddft.
 */
int trc_opt_set_tddft_strict(trc_handle_t handle, int strict);

/**
 * --opt-frozen: `atoms` holds `n` 1-based indices into trc_opt_run's
 * own atom order. Replaces whatever a previous call set (not
 * additive): a caller that wants to grow the list reads it back
 * itself first -- there is no getter for it, cheap enough to track
 * on the caller's own side instead.
 */
int trc_opt_set_frozen_atoms(trc_handle_t handle, int n, const int* atoms);

int trc_opt_result_create(trc_handle_t* handle);

int trc_opt_result_destroy(trc_handle_t handle);

int trc_opt_result_converged(trc_handle_t handle, int* converged);

/**
 * Whether this run stopped on a recoverable failure (an SCF that
 * would not converge mid-optimisation) BEFORE DL-FIND's own
 * `error stop` could fire -- see this module's own header for why
 * that is not the only way an evaluation failure ends a run.
 */
int trc_opt_result_failed(trc_handle_t handle, int* failed);

int trc_opt_result_steps(trc_handle_t handle, int* steps);

int trc_opt_result_energy_evaluations(trc_handle_t handle, int* n);

/**
 * After a trc_opt_set_tddft run: the evaluations (rejected line-search trials included) at which the
 * followed root's dominant orbital pair differed from the last accepted step's, each of which logged a
 * warning (or, with trc_opt_set_tddft_strict, failed the run). Non-zero: the optimisation may have switched
 * to another state. Zero without trc_opt_set_tddft.
 */
int trc_opt_result_state_changes(trc_handle_t handle, int* n);

/**
 * After a trc_opt_set_tddft run: the gap warnings logged, one per other root within `gap_warn` of the
 * followed one at an evaluation. Zero without trc_opt_set_tddft.
 */
int trc_opt_result_gap_warnings(trc_handle_t handle, int* n);

int trc_opt_result_energy(trc_handle_t handle, double* energy);

int trc_opt_result_gradient_max(trc_handle_t handle, double* gmax);

int trc_opt_result_gradient_rms(trc_handle_t handle, double* grms);

/**
 * The last ACCEPTED geometry, atom-major Bohr (x1 y1 z1 x2 ...),
 * same convention as terco.h's trc_set_geometry/trc_gradient --
 * `xyz` is the caller's own buffer, length 3*natm.
 */
int trc_opt_result_geometry(trc_handle_t handle, int natm, double* xyz);

/**
 * The number of ACCEPTED-step frames available from
 * trc_opt_result_trajectory below (0: none, or the caller asked for
 * no trajectory to be kept -- there is no such switch in this v1
 * ABI, the trajectory trc_dlfind_optimize always collects is always
 * cheap enough to keep, same as app/main.F90's own --opt).
 */
int trc_opt_result_trajectory_count(trc_handle_t handle, int* n_traj);

/**
 * `xyz` is the caller's own buffer, length 3*natm*n_traj, frame
 * `k` (1-based) at offset 3*natm*(k-1); `energy` is length n_traj.
 * Both `natm` and `n_traj` must match trc_opt_run's own atom count
 * and trc_opt_result_trajectory_count's own answer exactly.
 */
int trc_opt_result_trajectory(trc_handle_t handle, int natm, int n_traj, double* xyz, double* energy);

/**
 * The run's own message (why it failed, or "" for an ordinary
 * finish), NUL-terminated into `buffer` of `buflen` chars -- same
 * contract as terco.h's trc_message.
 */
int trc_opt_result_message(trc_handle_t handle, char* buffer, int buflen);

/**
 * Optimise (or find a saddle on) the molecule already set up on
 * `handle` through terco.h (molecule, basis and method, matching
 * `z`/`xyz` -- same requirement as trc_dlfind_bridge%trc_dlfind_optimize,
 * which this calls directly). `z` (nuclear charges) and `xyz`
 * (atom-major Bohr, length 3*natm) are the caller's OWN copy of what
 * it already gave trc_set_molecule -- there is no getter for them on
 * the context handle (terco.h has none), so the caller hands them in
 * again rather than this ABI reading them back out of an opaque
 * object.
 *
 * `options` may be a null handle (every default); `result_handle`
 * must already exist (trc_opt_result_create) and is overwritten in
 * place. Returns TRC_OK when converged, TRC_ERR_NOCONV when the run
 * finished without converging (the usual "ran out of steps"),
 * TRC_ERR_STATE when an evaluation failed outright (the message is
 * on result_handle either way, trc_opt_result_message). With
 * trc_opt_set_rimp2, a setup the RI-MP2 gradient refuses (an
 * unrestricted reference, PCM, no auxiliary basis, ...) is refused
 * BEFORE the first SCF, with trc_check_rimp2_gradient's own status
 * (TRC_ERR_UNSUPPORTED or TRC_ERR_STATE) and message, and likewise
 * with trc_opt_set_rccsd and trc_check_rccsd_gradient -- but see
 * this module's own header: DL-FIND's `error stop` can still end the
 * calling PROCESS before this function ever returns at all.
 */
int trc_opt_run(trc_handle_t handle, int natm, const int* z, const double* xyz, trc_handle_t options, trc_handle_t result_handle);

#ifdef __cplusplus
}
#endif

#endif /* TERCO_OPT_H */
