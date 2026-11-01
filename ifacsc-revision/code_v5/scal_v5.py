"""Timings of the v5 certificate for Section 10.2 (sec:scal, tab:scal) of the revised paper.
Writes only results/v5/scal_v5.json, results/v5/scal_v5.md and results/v5/scal_v5_work/.
Sources, in this order:
 (1) the logs and stage files of the v5 build in results/v5/synth_v5_work/ (full-family LMI solve at alpha = 0, the rate
     bisection, the two volume SDPs, constraint generation);
 (2) where (1) has no timing, the existing functions timed once on this machine:
     'check'  Proposition 1 check (eq:Mi, code_v5/cert_v5.mi_max) for the final P on the 1, 0.5 and 0.1 m/s grids, one
              process, OPENBLAS_NUM_THREADS = 1, nothing else running; vertex build timed separately; 5 repetitions;
     'alg1'   Algorithm 1 end to end (synth_v5.py stages trim .. post, the order of the v5 build, each stage its own
              process, pools of 5 workers where the stage has a pool), with the stage files written to
              results/v5/scal_v5_work/alg1/ instead of synth_v5_work/; gives the total offline time and the stage times
              missing from (1), and checks that the rerun reproduces P, alpha and c.
Usage (from code_v5, venv python): python -B scal_v5.py check | alg1 | report"""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import os, sys, json, time, subprocess, platform, statistics
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
RES5 = IFAC + "results/v5/"; SW = RES5 + "synth_v5_work/"; OUT = RES5 + "scal_v5_work/"; A1 = OUT + "alg1/"
CODE = os.path.dirname(os.path.abspath(__file__)); PY = sys.executable
STAGES = [("trim",), ("lmi0", "1"), ("lmibis", "1"), ("volume",), ("verify",), ("region",), ("cg",), ("prop4",), ("feas",), ("cor2",), ("post",)]
os.makedirs(A1, exist_ok=True)

def machine():
    def sh(c):
        try: return subprocess.run(c, shell=True, capture_output=True, text=True).stdout.strip()
        except Exception: return None
    import cvxpy, clarabel, scipy
    return dict(cpu=sh("sysctl -n machdep.cpu.brand_string"), cores=sh("sysctl -n hw.ncpu"), mem_bytes=sh("sysctl -n hw.memsize"), os=platform.platform(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__, cvxpy=cvxpy.__version__, clarabel=getattr(clarabel, "__version__", "?"),
                blas_threads=os.environ.get("OPENBLAS_NUM_THREADS"))

# ------------------------------------------------------------------ (2a) Proposition 1 check
def stage_check(reps=5):
    import synth_v5 as S, cert_v5 as C
    S.load_ghat(); Vo = S.jload("volume.json"); Z = np.load(SW + "volume_final.npz"); Pbar, Kbar = Z["Pbar"], Z["Kbar"]
    fin = Vo["final"]; alpha, eps, dP = fin["alpha"], fin["eps"], fin["delta_P"]; ver = S.jload("verify.json"); out = dict(alpha=alpha, eps=eps, delta_P=dP, reps=reps)
    for name, grid, with_rem in (("grid_1mps", C.V_VERT, True), ("grid_0p5mps", C.GRID_FINE, True), ("grid_0p1mps", C.GRID_01, False)):
        t0 = time.perf_counter(); verts = C.family(grid); tb = time.perf_counter() - t0
        t0 = time.perf_counter(); Acl = C.closed_loop(verts, Kbar); tc = time.perf_counter() - t0
        ts = []
        for _ in range(reps):
            t0 = time.perf_counter(); vals = C.mi_max(Acl, Pbar, alpha, eps, dP) if with_rem else C.mi_max(Acl, Pbar, alpha); ts.append(time.perf_counter() - t0)
        ref = ver[name]["max_eig_Mi"] if name != "grid_0p1mps" else ver["direct_0p1mps"]["max_eig"]
        n = len(vals)
        out[name] = dict(n_vertices=n, n_airspeeds=len(grid), remainder_term=with_rem, build_s=tb, build_us_per_vertex=1e6 * tb / n, closed_loop_s=tc,
                         check_s_all=ts, check_s_median=statistics.median(ts), check_s_min=min(ts), check_us_per_vertex_median=1e6 * statistics.median(ts) / n,
                         check_plus_build_s=tb + tc + statistics.median(ts), max_eig=float(vals.max()), max_eig_verify_json=float(ref),
                         same_as_verify_json=bool(abs(float(vals.max()) - float(ref)) < 1e-9), n_violating=int((vals >= 0).sum()))
        print(name, {k: v for k, v in out[name].items() if k != "check_s_all"}, flush=True)
    out["machine"] = machine(); json.dump(out, open(OUT + "check.json", "w"), indent=1, default=float)

# ------------------------------------------------------------------ (2b) Algorithm 1 end to end
def stage_alg1():
    log = []; t_all = time.time()
    for st in STAGES:
        code = ("import sys, os; sys.path.insert(0, %r); os.chdir(%r); import synth_v5 as S; S.WORK = %r; "
                "a = %r; f = getattr(S, 'stage_' + a[0]); f(*([float(a[1])] if len(a) > 1 else []))") % (CODE, CODE, A1, list(st))
        t0 = time.time(); r = subprocess.run([PY, "-B", "-c", code], capture_output=True, text=True, env=dict(os.environ, OPENBLAS_NUM_THREADS="1", V5_NPROC="5"))
        dt = time.time() - t0; open(A1 + "_".join(st) + ".log", "w").write(r.stdout + "\n--- stderr ---\n" + r.stderr[-4000:])
        log.append(dict(stage=" ".join(st), wall_s=dt, returncode=r.returncode)); print(log[-1], flush=True)
        json.dump(dict(stages=log, total_s=sum(l["wall_s"] for l in log)), open(OUT + "alg1_times.json", "w"), indent=1)
        if r.returncode != 0: print(r.stderr[-3000:]); break
    print("total", time.time() - t_all, flush=True)

# ------------------------------------------------------------------ report
def J(p): return json.load(open(p))
def stage_report():
    L0 = J(SW + "lmi0_R1.json"); LB = J(SW + "lmibis_R1.json"); VO = J(SW + "volume.json"); CG = J(SW + "cg.json"); VE = J(SW + "verify.json")
    CK = J(OUT + "check.json"); AT = J(OUT + "alg1_times.json"); SY = J(RES5 + "synth_v5.json")
    st = {s["stage"]: s["wall_s"] for s in AT["stages"]}
    # rerun reproduction check
    Zo = np.load(SW + "volume_final.npz"); rep = {}
    if os.path.exists(A1 + "volume_final.npz"):
        Zn = np.load(A1 + "volume_final.npz"); rep["P_rel_diff"] = float(np.linalg.norm(Zn["P"] - Zo["P"]) / np.linalg.norm(Zo["P"]))
        vn = J(A1 + "volume.json")["final"]; rep["alpha_rerun"] = vn["alpha"]; rep["alpha_build"] = VO["final"]["alpha"]
        if os.path.exists(A1 + "region.json"): rr = J(A1 + "region.json"); rep["c_rerun"] = rr["c"]; rep["c_build"] = J(SW + "region.json")["c"]
        if os.path.exists(A1 + "cg.json"): rep["cg_rerun"] = {k: J(A1 + "cg.json")[k] for k in ("n_solves", "n_active_vertices", "n_matrices", "total_s", "rel_frobenius_diff_vs_full_family_P")}
        rep["lmi0_rerun_solve_s"] = J(A1 + "lmi0_R1.json")["alpha0"]["time_s"]
        rep["lmibis_rerun_solves_s"] = sum(s["time_s"] for s in J(A1 + "lmibis_R1.json")["solves"])
        vv = J(A1 + "volume.json"); rep["volume_rerun_pass1_s"] = vv["pass1"]["time_s"]; rep["volume_rerun_pass2_s"] = vv["pass2"]["time_s"]
    cg_sdp_s = float(sum(l.get("solve_s", 0.0) for l in CG["log"]))
    bis = [s["time_s"] for s in LB["solves"]]
    out = {
        "machine": CK["machine"],
        "note": "one process (one core) unless stated; OPENBLAS_NUM_THREADS = 1; the Clarabel SDP solves are single threaded",
        "full-family LMI solve s": L0["alpha0"]["time_s"],
        "full-family LMI vertices": L0["n_vert"],
        "full-family vertex build s": L0["build_s"],
        "bisection s": float(sum(bis)),
        "bisection solves": len(bis),
        "bisection solve s each": bis,
        "volume SDP s": {"pass 1": VO["pass1"]["time_s"], "pass 2": VO["pass2"]["time_s"], "both passes": VO["pass1"]["time_s"] + VO["pass2"]["time_s"]},
        "volume stage s": VO["time_s"],
        "volume stage note": "volume stage = both SDPs + delta_rho, delta_P sampling + the two verified-rate bisections on the 0.5 m/s grid",
        "constraint generation SDPs": CG["n_solves"],
        "constraint generation active vertices": CG["n_active_vertices"],
        "constraint generation matrices": CG["n_matrices"],
        "constraint generation initial matrices": CG["n_init"],
        "constraint generation seconds": CG["total_s"],
        "constraint generation SDP solve seconds": cg_sdp_s,
        "constraint generation seconds note": "total_s = the 9 SDP solves + the checks on all 10240 vertices between them; SDP solve seconds = the 9 solves only",
        "relative P difference": CG["rel_frobenius_diff_vs_full_family_P"],
        "constraint generation P passes eq:Mi": {"10240": [CG["n_pass_10240"], 10240], "19456": [CG["n_pass_19456"], 19456], "verified_alpha": CG["verified_alpha"]},
        "Prop. 1 check s": {"1 m/s grid": CK["grid_1mps"]["check_s_median"], "0.5 m/s grid": CK["grid_0p5mps"]["check_s_median"], "0.1 m/s grid": CK["grid_0p1mps"]["check_s_median"]},
        "us per vertex": {"1 m/s grid": CK["grid_1mps"]["check_us_per_vertex_median"], "0.5 m/s grid": CK["grid_0p5mps"]["check_us_per_vertex_median"], "0.1 m/s grid": CK["grid_0p1mps"]["check_us_per_vertex_median"]},
        "Prop. 1 check vertices": {"1 m/s grid": CK["grid_1mps"]["n_vertices"], "0.5 m/s grid": CK["grid_0p5mps"]["n_vertices"], "0.1 m/s grid": CK["grid_0p1mps"]["n_vertices"]},
        "Prop. 1 check with vertex build s": {"1 m/s grid": CK["grid_1mps"]["check_plus_build_s"], "0.5 m/s grid": CK["grid_0p5mps"]["check_plus_build_s"], "0.1 m/s grid": CK["grid_0p1mps"]["check_plus_build_s"]},
        "Prop. 1 check note": "eq:Mi (with the remainder term, at alpha, eps, delta_P of the final P) on the 1 and 0.5 m/s grids; A'P + PA + 2 alpha P on the 0.1 m/s grid (no remainder term), as stage S4 of synth_v5.py; batched numpy eigvalsh, median of 5 repetitions; vertex build (finite-difference Jacobians) timed separately",
        "Prop. 1 check results": {k: dict(max_eig=CK[k]["max_eig"], n_violating=CK[k]["n_violating"], same_as_verify_json=CK[k]["same_as_verify_json"]) for k in ("grid_1mps", "grid_0p5mps", "grid_0p1mps")},
        "total offline s": AT["total_s"],
        "total offline covers": "Algorithm 1 lines 2 to 12 as run by synth_v5.py stages trim, lmi0 (R_u x 1), lmibis, volume, verify, region, cg, prop4, feas, cor2, post (each stage a separate process, wall clock incl. Python start-up; stages region, feas and cor2 use 5 worker processes, the SDP stages one core). Not included: identification of the model class (line 1), the report stage, and the R_u design loop above x 1 (not needed: a common P exists at x 1).",
        "total offline stage s": st,
        "rerun reproduction": rep,
        "sources": {
            "full-family LMI solve s": "results/v5/synth_v5_work/lmi0_R1.json alpha0.time_s (log lmi0_R1.log: /usr/bin/time real 93.76 s for the whole stage)",
            "bisection s": "results/v5/synth_v5_work/lmibis_R1.json solves[].time_s, sum of the 5 solves",
            "volume SDP s": "results/v5/synth_v5_work/volume.json pass1.time_s, pass2.time_s",
            "constraint generation": "results/v5/synth_v5_work/cg.json n_solves, n_active_vertices, n_matrices, total_s, log[].solve_s, rel_frobenius_diff_vs_full_family_P",
            "Prop. 1 check": "timed by code_v5/scal_v5.py check on this machine (results/v5/scal_v5_work/check.json); max eigenvalues equal results/v5/synth_v5_work/verify.json",
            "total offline s": "timed by code_v5/scal_v5.py alg1 on this machine (results/v5/scal_v5_work/alg1_times.json, logs in results/v5/scal_v5_work/alg1/)",
        },
    }
    json.dump(out, open(RES5 + "scal_v5.json", "w"), indent=1, default=float)
    f = lambda v, n=1: f"{v:.{n}f}"
    md = ["# Timings of the v5 certificate (Section 10.2, tab:scal)", "",
          f"Machine: {out['machine']['cpu']}, {out['machine']['cores']} cores, macOS ({out['machine']['os']}); Python {out['machine']['python']}, numpy {out['machine']['numpy']}, "
          f"cvxpy {out['machine']['cvxpy']}, Clarabel {out['machine']['clarabel']}; OPENBLAS_NUM_THREADS = 1. One core unless stated.", "",
          "Script: `code_v5/scal_v5.py` (check, alg1, report). Every value below is in `results/v5/scal_v5.json` with its source.", "",
          "## Table rows (tab:scal)", "",
          "| Task | LMIs / vertices | Time [s] | Source |", "|---|---|---|---|",
          f"| Full family: one SDP solve (common P at alpha = 0) | {out['full-family LMI vertices']} | {f(out['full-family LMI solve s'])} | build log (lmi0_R1.json) |",
          f"| Full family: rate bisection ({out['bisection solves']} SDP solves) | {out['full-family LMI vertices']} | {f(out['bisection s'])} | build log (lmibis_R1.json) |",
          f"| Full family: volume SDP, pass 1 / pass 2 / both | {out['full-family LMI vertices']} | {f(out['volume SDP s']['pass 1'])} / {f(out['volume SDP s']['pass 2'])} / {f(out['volume SDP s']['both passes'])} | build log (volume.json) |",
          f"| Constraint generation: {out['constraint generation SDPs']} SDPs, final working set | {out['constraint generation matrices']} matrices ({out['constraint generation initial matrices']} initial + {out['constraint generation active vertices']} active vertices) | {f(out['constraint generation seconds'], 2)} (SDP solves alone {f(out['constraint generation SDP solve seconds'], 2)}) | build log (cg.json) |",
          f"| Prop. 1 check, 1 m/s grid | {out['Prop. 1 check vertices']['1 m/s grid']} | {out['Prop. 1 check s']['1 m/s grid']:.4f} ({out['us per vertex']['1 m/s grid']:.2f} us per vertex) | timed now |",
          f"| Prop. 1 check, 0.5 m/s grid | {out['Prop. 1 check vertices']['0.5 m/s grid']} | {out['Prop. 1 check s']['0.5 m/s grid']:.4f} ({out['us per vertex']['0.5 m/s grid']:.2f} us per vertex) | timed now |",
          f"| Prop. 1 check, 0.1 m/s grid | {out['Prop. 1 check vertices']['0.1 m/s grid']} | {out['Prop. 1 check s']['0.1 m/s grid']:.4f} ({out['us per vertex']['0.1 m/s grid']:.2f} us per vertex) | timed now |",
          f"| Algorithm 1, total (lines 2 to 12) | | {f(out['total offline s'])} ({out['total offline s'] / 60:.1f} min) | timed now (end-to-end rerun) |", "",
          f"Relative difference of the constraint-generation P to the full-family P (Frobenius): {out['relative P difference']:.2e}. "
          f"The constraint-generation P passes eq:Mi on {CG['n_pass_10240']} of 10240 and {CG['n_pass_19456']} of 19456 vertices at alpha = {CG['verified_alpha']:.4f} 1/s.", "",
          "## Proposition 1 check (timed now)", "",
          "| Grid | Vertices | Vertex build [s] | Check, median of 5 [s] | us per vertex | Check + build [s] | Largest eigenvalue | Same as verify.json |", "|---|---|---|---|---|---|---|---|"]
    for k, nm in (("grid_1mps", "1 m/s (eq:Mi)"), ("grid_0p5mps", "0.5 m/s (eq:Mi)"), ("grid_0p1mps", "0.1 m/s (no remainder)")):
        c = CK[k]; md.append(f"| {nm} | {c['n_vertices']} | {c['build_s']:.2f} | {c['check_s_median']:.4f} | {c['check_us_per_vertex_median']:.2f} | {c['check_plus_build_s']:.2f} | {c['max_eig']:.5f} | {'yes' if c['same_as_verify_json'] else 'no'} |")
    md += ["", "## Algorithm 1 end to end (timed now)", "", "| Stage | Wall time [s] |", "|---|---|"]
    for s in AT["stages"]: md.append(f"| {s['stage']} | {s['wall_s']:.1f} |")
    md += [f"| total | {AT['total_s']:.1f} |", "", out["total offline covers"], ""]
    if rep:
        md += ["## Rerun against the build", "",
               f"- P of the rerun differs from the build P by {rep['P_rel_diff']:.1e} (relative Frobenius); alpha {rep['alpha_rerun']} (build {rep['alpha_build']}); c {rep.get('c_rerun')} (build {rep.get('c_build')}).",
               f"- Rerun solve times: LMI at alpha = 0 {rep['lmi0_rerun_solve_s']:.1f} s (build {out['full-family LMI solve s']:.1f} s); bisection {rep['lmibis_rerun_solves_s']:.1f} s (build {out['bisection s']:.1f} s); "
               f"volume SDPs {rep['volume_rerun_pass1_s']:.1f} and {rep['volume_rerun_pass2_s']:.1f} s (build {out['volume SDP s']['pass 1']:.1f} and {out['volume SDP s']['pass 2']:.1f} s).",
               f"- Constraint generation in the rerun: {rep.get('cg_rerun')}.", ""]
    open(RES5 + "scal_v5.md", "w").write("\n".join(md)); print("\n".join(md))

if __name__ == "__main__":
    {"check": stage_check, "alg1": stage_alg1, "report": stage_report}[sys.argv[1]]()
