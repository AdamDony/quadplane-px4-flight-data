"""Validation figure at the v5 nominal values (major revision of IFACSC-D-26-00899).
Same figure as code/fig_validation_v2.py (figures/validation_v2.pdf): model (1a), (1b), (1d), (1e) driven by the measured
pitch, on the logged time stamps of sess006, with the logged pusher command, on the two transition windows of
Section 2.6.4.  The traces of validation_v2.pdf came from code/ident_check.py at the published Table 3 values; here the
same integration (code_v5/ident/reident_lib.val_setup and model_f, the windows and wind of ident_v5.py) is run at the v5
nominal values (results/v5/ident_v5.json NOM).  The transitions are not used to fit any nominal value (rule R1), so the
errors are out of sample for the nominal model.
Check: the same integration at the published values must give the RMSE of results/ident_check.json (validation, log_pusher).
Writes only figures/v5/validation_v5.pdf and results/v5/validation_v5.json.  Single process."""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import sys, os, json
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
BASE = IFAC + ""
sys.path.insert(0, BASE + "code_v5/ident/")
import reident_lib as RL
from reident_lib import Dm
from scipy.integrate import solve_ivp
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

FIG = BASE + "figures/v5/"; OUTJ = BASE + "results/v5/validation_v5.json"; os.makedirs(FIG, exist_ok=True)
I5 = json.load(open(BASE + "results/v5/ident_v5.json")); KEYS = ["CL0", "CLa", "CD0", "k", "k_c", "k_r", "tau_c", "tau_r"]
P5 = {k: float(I5["NOM"][k]) for k in KEYS}
P_PUB = dict(json.load(open(BASE + "code_v5/ident/ident.json"))["params"])
ICHK = json.load(open(BASE + "results/ident_check.json"))["validation"]["log_pusher"]

def run_win(VS, P, name):
    """reident_lib.val_run, keeping the traces (same initial state, inputs, solver and step)."""
    tg, d, th_s, pc = VS["tg"], VS["d"], VS["th_s"], VS["pc"]; t0, t1 = VS["win"][name]; mm = (tg >= t0) & (tg <= t1)
    u = lambda t: (np.interp(t, tg, th_s), float(np.interp(t, tg, pc)), np.interp(t, tg, d["rot"]))
    x0 = [d["V"][mm][0], d["gam"][mm][0], P["k_c"] * float(np.interp(t0, tg, pc)), P["k_r"] * d["rot"][mm][0]]
    sol = solve_ivp(RL.model_f, (t0, t1), x0, t_eval=tg[mm], args=(u, P), max_step=0.02); n = int(mm.sum())
    assert sol.success and len(sol.t) == n
    eV = sol.y[0] - d["V"][mm]; eg = sol.y[1] - d["gam"][mm]
    err = dict(V_rmse=float(np.sqrt(np.mean(eV ** 2))), gamma_rmse_deg=float(np.degrees(np.sqrt(np.mean(eg ** 2)))),
               V_max_abs_err=float(np.abs(eV).max()), gamma_max_abs_err_deg=float(np.degrees(np.abs(eg).max())),
               V_range=float(np.ptp(d["V"][mm])), gamma_range_deg=float(np.degrees(np.ptp(d["gam"][mm]))),
               R2_V=float(1 - np.mean(eV ** 2) / np.var(d["V"][mm])), R2_gamma=float(1 - np.mean(eg ** 2) / np.var(d["gam"][mm])),
               window=[float(t0), float(t1)], duration_s=float(t1 - t0), n_samples=n)
    return err, dict(t=tg[mm] - t0, V=d["V"][mm], gam=d["gam"][mm], Vm=sol.y[0], gm=sol.y[1])

def main():
    tc, _ = Dm.load_all(); tl = RL.log_tops()
    sw_c, _ = RL.rotor_switches(tc["OUT0"]); sw_l, _ = RL.rotor_switches(tl["OUT0"]); m = RL.make_map(sw_c, sw_l)
    T_FW_L, T_BK_L = float(sw_l[3]), float(sw_l[4])
    WB = RL.wind_block(tl, m); W = [WB["wN"], WB["wE"]]
    VS = RL.val_setup(tl, m, W)
    out = dict(script="code_v5/fig_validation_v5.py", figure="figures/v5/validation_v5.pdf", params_v5=P5, params_published={k: P_PUB[k] for k in KEYS},
               wind=dict(wN=W[0], wE=W[1], ident_v5_wN=I5["wind"]["wN"], ident_v5_wE=I5["wind"]["wE"]),
               windows=VS["win"], rotor_events=dict(front_rotors_off=T_FW_L, back_rotors_on=T_BK_L), v5={}, published={}, check={})
    tr = {}
    for name in ("front", "back"):
        out["v5"][name], tr[name] = run_win(VS, P5, name)
        out["published"][name], _ = run_win(VS, P_PUB, name)
        out["check"][name] = dict(V_rmse_ident_check=ICHK[name]["V_rmse"], gamma_rmse_ident_check_deg=ICHK[name]["gamma_rmse"],
                                  V_abs_diff=abs(out["published"][name]["V_rmse"] - ICHK[name]["V_rmse"]),
                                  gamma_abs_diff_deg=abs(out["published"][name]["gamma_rmse_deg"] - ICHK[name]["gamma_rmse"]))
        tr[name]["t_event"] = (T_FW_L if name == "front" else T_BK_L) - VS["win"][name][0]
    out["v3_new_nominal_same_values"] = json.load(open(BASE + "results/v3/ident_v3.json"))["validation_sess006"]["new_nominal"]
    json.dump(out, open(OUTJ, "w"), indent=1, default=float)
    # ---------------------------------------------------------------- figure: the layout and style of fig_validation_v2.py
    plt.rcParams.update({"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5, "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "lines.linewidth": 1.0,
                         "pdf.fonttype": 42, "axes.grid": True, "grid.alpha": 0.3})
    fig, axs = plt.subplots(2, 2, figsize=(3.5, 3.2), sharex="col")
    for j, (name, ev) in enumerate((("front", "rotors off"), ("back", "rotors on"))):
        T = tr[name]; t = T["t"]; te = float(T["t_event"]); val = out["v5"][name]
        for i, (key, km, sc, lab, unit, rk) in enumerate((("V", "Vm", 1.0, "airspeed [m/s]", "m/s", "V_rmse"), ("gam", "gm", 180 / np.pi, "flight path $\\gamma$ [deg]", "deg", "gamma_rmse_deg"))):
            ax = axs[i, j]; ax.plot(t, T[key] * sc, "k", label="flight"); ax.plot(t, T[km] * sc, "--", color="C3", label="model, measured pitch")
            ax.axvline(te, color="C1", ls="-.", lw=0.8)
            r = val[rk]; ax.text(0.97 if (name, key) != ("back", "V") else 0.03, 0.06 if (name, key) != ("front", "gam") else 0.90, f"RMSE {r:.2f} {unit}" if key == "V" else f"RMSE {r:.1f} {unit}",
                                 transform=ax.transAxes, ha="right" if (name, key) != ("back", "V") else "left", va="bottom" if (name, key) != ("front", "gam") else "top", fontsize=6.5,
                                 bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=0.8))
            if j == 0: ax.set_ylabel(lab)
            if i == 0: ax.set_title(f"{name} transition")
            if i == 1: ax.set_xlabel("time in window [s]")
        yl = axs[0, j].get_ylim(); axs[0, j].text(te + (0.3 if name == "front" else 0.15), yl[0] + (0.42 if name == "front" else 0.32) * (yl[1] - yl[0]), ev, color="C1", fontsize=6.5, va="top", ha="left")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, ["flight", "model, measured pitch"], loc="lower center", ncol=2, bbox_to_anchor=(0.5, 0.0), handlelength=1.8, columnspacing=1.0, frameon=False)
    fig.tight_layout(rect=(0, 0.06, 1, 1), w_pad=0.6, h_pad=0.3); fig.savefig(FIG + "validation_v5.pdf")
    if len(sys.argv) > 1: fig.savefig(sys.argv[1], dpi=200)
    print(json.dumps({k: out[k] for k in ("v5", "published", "check", "wind", "rotor_events")}, indent=1, default=float))

if __name__ == "__main__":
    main()
