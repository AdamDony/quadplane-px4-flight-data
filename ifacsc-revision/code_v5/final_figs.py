"""Figures of the final evaluation (rule E8 of final_eval.py).  Writes only figures/v5/*.pdf and results/v5/final_eval_work/figs.json.
One style: 3.5 in wide (single column), 7 pt text, thin lines.  Colours: the reference categorical slots in fixed order
(blue, orange, aqua), a neutral grey for the Lyapunov-only baseline; every series also has its own line style."""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import json, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from model import *
import sim_v5 as SV
import filt_v5 as F

RES5 = IFAC + "results/v5/"; WORK = RES5 + "final_eval_work/"
FIG5 = IFAC + "figures/v5/"
BLUE, ORANGE, AQUA, GREY, INK, MUTED = "#2a78d6", "#eb6834", "#1baf7a", "#6b6b6b", "#222222", "#9a9a9a"
STY = dict(lyap=dict(color=GREY, ls="--", lw=1.0, label="Lyapunov only"), M1=dict(color=BLUE, ls="-", lw=1.1, label="M1"),
           M3=dict(color=ORANGE, ls="-.", lw=1.1, label="M3 (3 N)"))
W1 = 3.5
deg = 180 / np.pi

def style():
    plt.rcParams.update({"font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7, "legend.fontsize": 6.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                         "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                         "lines.linewidth": 1.0, "axes.grid": True, "grid.color": "#e3e3e3", "grid.linewidth": 0.4, "axes.edgecolor": "#444444",
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK, "legend.frameon": False,
                         "font.family": "serif", "mathtext.fontset": "dejavuserif", "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
                         "figure.dpi": 150, "savefig.bbox": "tight", "savefig.pad_inches": 0.02})

def panel_label(ax, s): ax.text(0.01, 0.97, s, transform=ax.transAxes, va="top", ha="left", fontsize=7, fontweight="bold")

def zero_line(ax, y=0.0, **kw): ax.axhline(y, color=kw.pop("color", INK), lw=kw.pop("lw", 0.6), ls=kw.pop("ls", ":"), zorder=1, **kw)

def lg(name, c):
    Z = np.load(WORK + "near_logs.npz"); return {k: Z[f"{name}__{c}__{k}"] for k in ("t", "x", "u", "ude", "hT", "Vc", "stage", "chg", "ls", "h4m")}

# ------------------------------------------------------------------ figure 1: nominal front and back transitions with M1
def fig_nominal(info):
    fig, axs = plt.subplots(4, 2, figsize=(W1, 4.3), sharex=True)
    thr = SV.GAINS["M1"]["lift"]["idle_threshold"]
    for j, (mode, name) in enumerate((("front", "nominal_front"), ("back", "nominal_back"))):
        L = lg(name, "M1"); t, x = L["t"], L["x"]; ref = SV.ref_of(mode)
        a = axs[0, j]; a.plot(t, [ref(tt) for tt in t], color=GREY, ls="--", lw=0.9, label=r"reference $\rho$"); a.plot(t, x[:, 0], color=BLUE, lw=1.1, label="V")
        a.set_title("front transition" if mode == "front" else "back transition")
        a = axs[1, j]; a.plot(t, x[:, 2] * deg, color=BLUE, lw=1.0, label=r"$\theta$"); a.plot(t, x[:, 1] * deg, color=ORANGE, ls="-.", lw=1.0, label=r"$\gamma$")
        a.plot(t, (x[:, 2] - x[:, 1]) * deg, color=AQUA, ls="--", lw=1.0, label=r"$\alpha$"); zero_line(a, AL_MAX * deg, color=MUTED, ls=":")
        a = axs[2, j]; a.plot(t, L["hT"][:, 5], color=BLUE, lw=1.1, label=r"$h_4$ (true)"); zero_line(a); zero_line(a, thr, color=MUTED, ls="--", lw=0.6)
        a = axs[3, j]; chg = L["chg"] > SV.CHG_TOL
        a.semilogy(t, np.maximum(L["Vc"], 1e-3), color=BLUE, lw=1.0); zero_line(a, 1.0)
        a.fill_between(t, 1e-3, 1e4, where=chg, color=BLUE, alpha=0.15, lw=0, step="mid", label="filter changes u")
        a.set_ylim(1e-2, 2e3); a.set_xlabel("t [s]")
        info[f"nominal_{mode}"] = dict(changed_ticks=int(chg.sum()), lift_min=float(L["hT"][:, 5].min()), alpha_max_deg=float(((x[:, 2] - x[:, 1]) * deg).max()),
                                       gam_min_deg=float((x[:, 1] * deg).min()), Vc_max=float(L["Vc"].max()))
    axs[0, 0].set_ylabel("airspeed [m/s]"); axs[1, 0].set_ylabel("angle [deg]"); axs[2, 0].set_ylabel(r"$h_4$ [N]"); axs[3, 0].set_ylabel(r"$\tilde x^\top P \tilde x / c$")
    axs[0, 0].legend(loc="lower right"); axs[1, 0].legend(loc="lower left", ncol=3, handlelength=1.6); axs[3, 1].legend(loc="upper right")
    for k, a in enumerate(axs.flat): panel_label(a, "(%s)" % "abcdefgh"[k])
    fig.align_ylabels(axs[:, 0]); fig.tight_layout(h_pad=0.3, w_pad=0.6); fig.savefig(FIG5 + "fe_nominal_M1.pdf"); plt.close(fig)

# ------------------------------------------------------------------ figures 2 and 3: lift loss and near-boundary case (d)
def fig_compare(name, fname, second, info):
    fig, axs = plt.subplots(2, 1, figsize=(W1, 2.9), sharex=True); rec = {}
    for c in ("lyap", "M1", "M3"):
        L = lg(name, c); t, x = L["t"], L["x"]; st = STY[c]
        axs[0].plot(t, L["hT"][:, 5], color=st["color"], ls=st["ls"], lw=st["lw"], label=st["label"])
        if second == "Tr": axs[1].plot(t, L["u"][:, 2], color=st["color"], ls=st["ls"], lw=st["lw"])
        else: axs[1].plot(t, (x[:, 2] - x[:, 1]) * deg, color=st["color"], ls=st["ls"], lw=st["lw"])
        dT = np.diff(L["u"][:, 2]); big = np.abs(dT) > 5.0; rev = int(np.sum(big[1:] & big[:-1] & (np.sign(dT[1:]) != np.sign(dT[:-1]))))
        rec[c] = dict(lift_min=float(L["hT"][:, 5].min()), lift_neg_s=float(SV.DT * np.sum(L["hT"][:, 5] < 0)), Tr_cmd_max=float(L["u"][:, 2].max()),
                      Tr_cmd_largest_tick_change=float(np.abs(dT).max()), Tr_cmd_reversals_over_5N=rev)
    for a in axs:
        if name == "e_lift_loss": a.axvspan(5.0, 7.0, color="#d9d9d9", alpha=0.5, lw=0)
    zero_line(axs[0]); axs[0].set_ylabel(r"true lift margin $h_4$ [N]"); axs[0].legend(loc="center right", ncol=1, handlelength=2.2)
    if second == "Tr": axs[1].set_ylabel(r"rotor command $T_{r,\mathrm{cmd}}$ [N]")
    else: axs[1].set_ylabel(r"angle of attack $\alpha$ [deg]"); zero_line(axs[1], AL_MAX * deg, color=MUTED)
    axs[1].set_xlabel("t [s]")
    if name == "e_lift_loss": axs[0].text(6.0, axs[0].get_ylim()[1], "lift loss", ha="center", va="top", fontsize=6.5, color=INK)
    for k, a in enumerate(axs): panel_label(a, "(%s)" % "ab"[k])
    fig.align_ylabels(axs); fig.tight_layout(h_pad=0.3); fig.savefig(FIG5 + fname); plt.close(fig); info[name] = rec

# ------------------------------------------------------------------ figure 4: feasibility map
def fig_feas(info):
    R = json.load(open(WORK + "feas.json")); fig, axs = plt.subplots(2, 1, figsize=(W1, 2.9), sharex=True, gridspec_kw=dict(height_ratios=[2.0, 1.0]))
    def pts(m):
        x = [10 ** (0.5 * (b["log10_lo"] + (b["log10_hi"] if b["log10_hi"] is not None else b["log10_lo"] + 0.5))) for b in m]
        return np.array(x), np.array([np.nan if b["frac"] is None else b["frac"] for b in m]), np.array([b["n"] for b in m])
    xa, fa, na = pts(R["map_all"]); xq, fq, nq = pts(R["map_theta_q"])
    axs[0].semilogx(xa, fa, color=BLUE, marker="o", ms=3.0, lw=1.0, label="all sampled states of S")
    axs[0].semilogx(xq, fq, color=ORANGE, marker="s", ms=3.0, ls="-.", lw=1.0, label=r"states with $|\theta| \leq \theta_q$ = %.2f deg" % R["theta_q_deg"])
    for a in axs: a.axvline(1.0, color=INK, lw=0.6, ls=":"); a.axvline(2.0, color=MUTED, lw=0.6, ls="--")
    axs[0].text(0.93, 0.62, r"$c$", fontsize=6.5, ha="right"); axs[0].text(2.15, 0.62, r"$c^*$", fontsize=6.5)
    axs[0].set_ylim(-0.03, 1.05); axs[0].set_ylabel("hard QP feasible (fraction)"); axs[0].legend(loc="lower left")
    w = 0.35
    axs[1].bar(xa / 10 ** (w * 0.25), na, width=xa * (10 ** (w * 0.5) - 1) * 0.55, color=BLUE, alpha=0.8, label="all")
    axs[1].bar(xq * 10 ** (w * 0.25), nq, width=xq * (10 ** (w * 0.5) - 1) * 0.55, color=ORANGE, alpha=0.8, label=r"$|\theta| \leq \theta_q$")
    axs[1].set_yscale("log"); axs[1].set_ylim(0.6, 4e4); axs[1].set_ylabel("states per bin"); axs[1].set_xlabel(r"level $\min_\rho \tilde x^\top P \tilde x / c$"); axs[1].legend(loc="upper left", ncol=2)
    for k, a in enumerate(axs): panel_label(a, "(%s)" % "ab"[k])
    fig.align_ylabels(axs); fig.tight_layout(h_pad=0.3); fig.savefig(FIG5 + "fe_feasibility_map.pdf"); plt.close(fig)
    info["feas"] = dict(bins_plotted=int(np.sum(np.isfinite(fa))))

# ------------------------------------------------------------------ figure 5: certified region
def ellipse(Sig2, c, n=120):
    Lc = np.linalg.cholesky(Sig2); t = np.linspace(0, 2 * np.pi, n); return np.sqrt(c) * (Lc @ np.vstack([np.cos(t), np.sin(t)]))

def fig_region(info):
    P = SV.P; Pinv = np.linalg.inv(P); c = SV.C_OP; cs = float(SV.CTRLJ["c_star"]); rhos = np.linspace(SV.V0, SV.VC, 19)
    fig, axs = plt.subplots(1, 2, figsize=(W1, 1.9))
    a = axs[0]; ig = [1, 2]; Sg = Pinv[np.ix_(ig, ig)]
    # safe set in (gamma, theta): box and theta - gamma <= alpha_max
    gg = np.linspace(GAM_MIN, GAM_MAX, 200); top = np.minimum(TH_MAX, gg + AL_MAX)
    a.fill_between(gg * deg, TH_MIN * deg, top * deg, color="#eef3fb", lw=0)
    a.plot(gg * deg, top * deg, color=INK, lw=0.6); a.plot(gg * deg, np.full_like(gg, TH_MIN) * deg, color=INK, lw=0.6)
    a.plot([GAM_MIN * deg] * 2, [TH_MIN * deg, (GAM_MIN + AL_MAX) * deg], color=INK, lw=0.6); a.plot([GAM_MAX * deg] * 2, [TH_MIN * deg, TH_MAX * deg], color=INK, lw=0.6)
    for r in rhos:
        xt = F.trim_interp(r)[0]; E = ellipse(Sg, c); Es = ellipse(Sg, cs)
        a.plot((xt[1] + Es[0]) * deg, (xt[2] + Es[1]) * deg, color=MUTED, lw=0.5, ls="--")
        a.plot((xt[1] + E[0]) * deg, (xt[2] + E[1]) * deg, color=BLUE, lw=0.7)
    a.set_xlabel(r"flight path $\gamma$ [deg]"); a.set_ylabel(r"pitch $\theta$ [deg]"); a.text(-14, 13, r"$\alpha > 5$ deg" + "\n(outside S)", fontsize=6, color=INK)
    a.plot([], [], color=BLUE, lw=0.8, label=r"$L_P(c)$"); a.plot([], [], color=MUTED, lw=0.6, ls="--", label=r"$L_P(c^*)$"); a.legend(loc="lower right", bbox_to_anchor=(1.0, 0.02), fontsize=6, handlelength=1.6, borderaxespad=0.1)
    a = axs[1]; ig = [0, 4]; Sg = Pinv[np.ix_(ig, ig)]; Vg = np.linspace(SV.V0 - 0.5, SV.VC + 0.5, 200)
    XT = np.array([F.trim_interp(r)[0] for r in np.linspace(SV.V0, SV.VC, 200)])
    al_t = np.interp(Vg, XT[:, 0], XT[:, 2] - XT[:, 1]); Lw = 0.5 * RHO * Vg ** 2 * S * (NOM["CL0"] + NOM["CLa"] * al_t)
    Tr0 = ((1 - KL) * M * G - Lw) / np.cos(al_t)
    a.fill_between(Vg, -10, Tr0, color="#fbe9e3", lw=0, label=r"$h_4 < 0$"); a.plot(Vg, Tr0, color=INK, lw=0.6)
    for r in rhos:
        xt = F.trim_interp(r)[0]; E = ellipse(Sg, c); Es = ellipse(Sg, cs)
        a.plot(xt[0] + Es[0], xt[4] + Es[1], color=MUTED, lw=0.5, ls="--"); a.plot(xt[0] + E[0], xt[4] + E[1], color=BLUE, lw=0.7)
    a.plot(XT[:, 0], XT[:, 4], color=BLUE, lw=0.5, ls=":")
    a.set_xlim(Vg[0], Vg[-1]); a.set_ylim(-5, 75); a.set_xlabel(r"airspeed $V$ [m/s]"); a.set_ylabel(r"rotor thrust $T_r$ [N]")
    a.text(6.2, 2, r"$h_4 < 0$" + "\n" + r"(trim $\alpha$, $\gamma = 0$)", fontsize=6, color=INK)
    for k, a in enumerate(axs): panel_label(a, "(%s)" % "ab"[k])
    fig.tight_layout(w_pad=0.8); fig.savefig(FIG5 + "fe_certified_region.pdf"); plt.close(fig)
    info["region"] = dict(c=c, c_star=cs, half_extent_gamma_deg=float(np.sqrt(c * Pinv[1, 1]) * deg), half_extent_theta_deg=float(np.sqrt(c * Pinv[2, 2]) * deg),
                          half_extent_V=float(np.sqrt(c * Pinv[0, 0])), half_extent_Tr=float(np.sqrt(c * Pinv[4, 4])))

# ------------------------------------------------------------------ figure 6: archive measured lift margin
def fig_archive(info):
    """(a) the paper's front hand-off (sess006): measured (accelerometer), kinematic and nominal-model margins;
    (b) share of each 10 s window with a negative margin: front and back hand-offs against 10 s level-cruise windows."""
    T = json.load(open(WORK + "archive_traces.json")); R = json.load(open(WORK + "archive.json")); H = R["handoffs"]
    fig, axs = plt.subplots(2, 1, figsize=(W1, 3.5), gridspec_kw=dict(height_ratios=[1.0, 1.0]))
    a = axs[0]; tr = [t for t in T if t["session"] == "sess006" and t["kind"] == "front"][0]; t = np.array(tr["t"])
    a.plot(t, tr["h_nom_v5"], color=GREY, ls="--", lw=1.0, label="nominal model")
    a.plot(t, tr["h_kin"], color=ORANGE, ls="-.", lw=1.0, label="kinematic (velocity)")
    a.plot(t, tr["h_meas"], color=BLUE, lw=1.0, label="measured (accelerometer)")
    zero_line(a); a.axvline(0.0, color=INK, lw=0.5, ls=":"); a.set_xlim(-3, 10); a.set_xlabel("time from rotor cut [s]  (flight of 4 Sep 2022)"); a.set_ylabel(r"$h_4$ [N]")
    a.legend(loc="upper right", fontsize=6, ncol=1)
    a = axs[1]; rng = np.random.default_rng(0)
    groups = [("front\nhand-offs", [h for h in H if h["kind"] == "front"]), ("back\nhand-offs", [h for h in H if h["kind"] == "back"])]
    cw = [w for v in R["cruise_check"].values() if v["n"] > 0 for w in [v["windows_10s"]]]
    cm = [x / 10.0 for w in cw for x in w["measured_time_neg"]]; ck = [x / 10.0 for w in cw for x in w["kinematic_time_neg"]]
    data = [(g, [h["measured"]["time_neg_s"] / (h["n_samples"] * 0.02) for h in HH], [h["kinematic_check"]["time_neg_s"] / (h["n_samples"] * 0.02) for h in HH]) for g, HH in groups]
    data.append(("level cruise\n10 s windows", cm, ck)); med = {}
    for k, (g, ym, yk) in enumerate(data):
        for off, y, col, mk, lab in ((-0.17, ym, BLUE, "o", "measured (accelerometer)"), (0.17, yk, ORANGE, "s", "kinematic (velocity)")):
            y = 100 * np.array(y); x = k + off + rng.uniform(-0.07, 0.07, len(y))
            a.scatter(x, y, s=9, marker=mk, color=col, lw=0, alpha=0.85, label=lab if k == 0 else None)
            a.plot([k + off - 0.12, k + off + 0.12], [np.median(y)] * 2, color=INK, lw=1.0); med[f"{g.split(chr(10))[0]}_{lab.split()[0]}"] = float(np.median(y))
    a.set_xticks(range(len(data))); a.set_xticklabels([d[0] for d in data]); a.set_ylabel("share of window with $h_4 < 0$ [%]"); a.set_xlim(-0.6, len(data) - 0.4)
    a.legend(loc="upper right", fontsize=6); a.grid(axis="x", visible=False)
    for k, ax in enumerate(axs): panel_label(ax, "(%s)" % "ab"[k])
    fig.tight_layout(h_pad=0.8); fig.savefig(FIG5 + "fe_archive_measured_lift.pdf"); plt.close(fig)
    info["archive"] = dict(medians_percent=med, n_cruise_windows=len(cm))

def main():
    style(); info = {}
    fig_nominal(info); fig_compare("e_lift_loss", "fe_lift_loss.pdf", "Tr", info); fig_compare("d_back_climb8", "fe_near_back_climb8.pdf", "alpha", info)
    fig_feas(info); fig_region(info); fig_archive(info)
    json.dump(info, open(WORK + "figs.json", "w"), indent=1); print(json.dumps(info, indent=1))

if __name__ == "__main__":
    main()
