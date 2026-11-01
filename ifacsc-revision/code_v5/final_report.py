"""Aggregates the stage files of final_eval.py into results/v5/final_eval.json and writes the tables of
results/v5/final_eval.md.  Every number in the report is read from final_eval.json."""
import json, os, numpy as np
import final_eval as FE
import sim_v5 as SV

RES5 = FE.RES5; WORK = FE.WORK
CTRL_NAME = dict(lyap="Lyapunov only", stock="PX4-like logic", sub="submitted rows", M1="M1", M3="M3 (3 N)")

def build():
    rows = FE.load_mc(); cells, paired = FE.aggregate_mc(rows)
    J = dict(script="code_v5/final_eval.py (+ sim_v5.py, archive_v5.py, final_figs.py, final_report.py)",
             rules=FE.__doc__, nproc_max=6,
             controller_inputs=dict(source="results/v5/controller_v5.json", c=SV.C_OP, g_hat=SV.G_HAT,
                                    lift_threshold_M1=float(SV.GAINS["M1"]["lift"]["idle_threshold"]), lift_threshold_M3=float(SV.GAINS["M3"]["lift"]["idle_threshold"]),
                                    lift_gain_M1=float(SV.GAINS["M1"]["lift"]["a1"]), lift_gain_M3=float(SV.GAINS["M3"]["lift"]["a1"]),
                                    pitch_gain_M1=float(SV.GAINS["M1"]["th_hi"]["a1"]), pitch_gains_sub=[float(SV.GSUB["th_hi"]["a1"]), float(SV.GSUB["th_lo"]["a1"])],
                                    lift_shift_M3=float(SV.SHIFT["M3"]["lift"]), c_star=float(SV.CTRLJ["c_star"])),
             monte_carlo=dict(seed=FE.SEED_MC, n_plants=FE.N_MC, n_runs=len(rows), cells=cells, paired=paired,
                              wall_s_total=float(sum(r["wall_s"] for r in rows)),
                              timing_note="QP time measured while 5 worker processes ran in parallel on an Apple M2 (8 cores)"))
    ex = {}
    for mode in ("front", "back"):
        for c in FE.FILTERS:
            R = [r for r in rows if r["mode"] == mode and r["ctrl"] == c]; s3 = lambda r: r["stage3_ticks"] > 0
            ex[f"{mode}_{c}"] = dict(pitch_down_runs=int(sum(r["viol_by_barrier"]["th_lo"] for r in R)),
                                     pitch_down_runs_with_stage3=int(sum(r["viol_by_barrier"]["th_lo"] and s3(r) for r in R)),
                                     stage3_runs=int(sum(s3(r) for r in R)), stage3_runs_with_violation=int(sum(s3(r) and r["any_viol"] for r in R)),
                                     violating_runs_without_stage3=int(sum(r["any_viol"] and not s3(r) for r in R)),
                                     lift_runs=int(sum(r["viol_by_barrier"]["lift"] for r in R)), lift_runs_with_stage3=int(sum(r["viol_by_barrier"]["lift"] and s3(r) for r in R)))
    J["monte_carlo"]["stage3_crosstab"] = ex
    for k, fn in (("corners", "corners.json"), ("near", "near.json"), ("feasibility", "feas.json"), ("archive", "archive.json"), ("figures", "figs.json")):
        if os.path.exists(WORK + fn):
            d = json.load(open(WORK + fn))
            if k == "corners": d = {kk: v for kk, v in d.items() if kk != "rows"}
            J[k] = d
    J["plant_slope"] = plant_slope()
    J["figure_files"] = sorted(f for f in os.listdir(FE.FIG5) if f.endswith(".pdf"))
    FE.jdump(J, RES5 + "final_eval.json"); return J

def plant_slope():
    """local lift slope of the simulator plant (stall blend) against the C_Lalpha interval of the model class, on a 0.01 deg grid
    of alpha in [-15, 15] deg: for the nominal polar and for the extreme C_Lalpha of the class (C_L0 at its nominal value)."""
    import itertools
    al = np.radians(np.arange(-15.0, 15.0 + 1e-9, 0.01)); lo, hi = SV.CLA_LO, SV.CLA_HI; out = dict(interval=[lo, hi], grid_deg=0.01)
    for name, cla in (("nominal", SV.NOM["CLa"]), ("CLa_low_end", lo), ("CLa_high_end", hi)):
        p = dict(SV.NOM); p["CLa"] = cla; x = lambda a: np.array([10.0, 0.0, a, 0.0, 0.0])
        sl = np.array([SV.local_slope(x(a), p) for a in al]); ins = (sl >= lo - 1e-9) & (sl <= hi + 1e-9)
        first_out_above_0 = float(np.degrees(al[(al > 0) & ~ins][0])) if ((al > 0) & ~ins).any() else None
        out[name] = dict(alpha_first_outside_above_0_deg=first_out_above_0, slope_at_0=float(sl[np.argmin(np.abs(al))]),
                         slope_at_5deg=float(sl[np.argmin(np.abs(al - np.radians(5.0)))]), min_slope_on_0_to_5deg=float(sl[(al >= 0) & (al <= np.radians(5.0))].min()))
    return out

def f(v, n=2):
    if v is None: return "n/a"
    if isinstance(v, (int, np.integer)) and not isinstance(v, bool): return str(v)
    return f"{v:.{n}f}"

def pval(p): return "1" if p >= 0.9995 else (f"{p:.3f}" if p >= 0.001 else f"{p:.1e}")

def tables(J):
    MC = J["monte_carlo"]; C, PR = MC["cells"], MC["paired"]; out = {}
    t = ["| Transition | Controller | Runs with a violation (of 500) | CP 95 % upper | McNemar p vs Lyapunov only | Worst lift margin [N] | Flight path [deg] | Pitch [deg] | Largest alpha [deg] |",
         "|---|---|---|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in FE.CTRLS:
            x = C[f"{mode}_{c}"]; p = PR.get(f"{mode}_lyap_vs_{c}")
            t.append(f"| {mode} | {CTRL_NAME[c]} | {x['runs_with_violation']} | {100 * x['cp95_upper_one_sided']:.2f} % | {'' if p is None else pval(p['mcnemar_exact_p'])} | "
                     f"{f(x['worst_lift_margin'])} | {f(x['gam_min_deg'], 1)} to {f(x['gam_max_deg'], 1)} | {f(x['theta_min_deg'], 1)} to {f(x['theta_max_deg'], 1)} | {f(x['alpha_max_deg'], 1)} |")
    out["mc"] = "\n".join(t)
    t = ["| Transition | Controller | Pitch up | Pitch down | Alpha | Flight path up | Flight path down | Lift | Largest time with h_4 < 0 [s] |", "|---|---|---|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in FE.CTRLS:
            x = C[f"{mode}_{c}"]; b = x["runs_with_violation_by_barrier"]
            t.append(f"| {mode} | {CTRL_NAME[c]} | {b['th_hi']} | {b['th_lo']} | {b['al']} | {b['gam_hi']} | {b['gam_lo']} | {b['lift']} | {f(x['lift_neg_s_max'])} |")
    out["mc_barrier"] = "\n".join(t)
    t = ["| Transition | Controller | McNemar: Lyapunov only violates, other not | other violates, Lyapunov only not | both | neither |", "|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in FE.CTRLS[1:]:
            p = PR[f"{mode}_lyap_vs_{c}"]; t.append(f"| {mode} | {CTRL_NAME[c]} | {p['lyap_only']} | {p['other_only']} | {p['both']} | {p['neither']} |")
    out["mc_pairs"] = "\n".join(t)
    t = ["| Transition | Filter | QP solved [% of ticks] | Barrier row active [%] | Input changed [%] | Runs with a change | Largest change: theta_sp [deg], T_c [N], T_r [N] | Stage-2 ticks (runs) | Stage-3 ticks (runs) | QP time mean / max [ms] |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in FE.FILTERS:
            x = C[f"{mode}_{c}"]; d = x["du_max"]
            t.append(f"| {mode} | {CTRL_NAME[c]} | {100 * x['qp_frac']:.1f} | {100 * x['barrier_active_frac']:.2f} | {100 * x['changed_frac']:.2f} | {x['runs_with_change']} | "
                     f"{f(d['theta_sp_deg'], 2)}, {f(d['Tc_N'], 2)}, {f(d['Tr_N'], 2)} | {x['stage2_ticks']} ({x['stage2_runs']}) | {x['stage3_ticks']} ({x['stage3_runs']}) | {f(x['qp_ms_mean'], 2)} / {f(x['qp_ms_max'], 1)} |")
    out["filter"] = "\n".join(t)
    t = ["| Transition | Filter | Violating runs | Stage 2 before the first violation | Local slope outside the interval before it | Hypotheses of Thm 1(b) held until the first violation | First violated barriers (runs) |",
         "|---|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in FE.FILTERS:
            x = C[f"{mode}_{c}"]; fb = "; ".join(f"{k} ({v})" for k, v in x["first_violation_barriers"].items())
            t.append(f"| {mode} | {CTRL_NAME[c]} | {x['runs_with_violation']} | {x['violating_runs_with_stage2_before']} | {x['violating_runs_with_slope_outside_before']} | {x['violating_runs_with_hypotheses_held']} | {fb} |")
    out["hyp"] = "\n".join(t)
    t = ["| Transition | Controller | Inside L_P(c): mean [%] | min [%] | max [%] | Largest level / c |", "|---|---|---|---|---|---|"]
    for mode in ("front", "back"):
        for c in FE.CTRLS:
            x = C[f"{mode}_{c}"]; t.append(f"| {mode} | {CTRL_NAME[c]} | {100 * x['inside_frac_mean']:.1f} | {100 * x['inside_frac_min']:.1f} | {100 * x['inside_frac_max']:.1f} | {x['Vc_max']:.0f} |")
    out["inside"] = "\n".join(t)
    if "near" in J:
        N = J["near"]["results"]; t = ["| Case | Lyapunov only: min h_4 [N], time below 0 [s] | M1 | M3 | Other barriers violated (Lyapunov / M1 / M3) |", "|---|---|---|---|---|"]
        for n, r in N.items():
            cell = lambda c: f"{f(r[c]['lift_min'])}, {f(r[c]['lift_neg_s'])}"
            oth = " / ".join(", ".join(r[c]["other_barriers_violated"]) or "none" for c in ("lyap", "M1", "M3"))
            t.append(f"| {n} | {cell('lyap')} | {cell('M1')} | {cell('M3')} | {oth} |")
        out["near"] = "\n".join(t)
        t = ["| Case | Controller | Largest alpha [deg] | Flight path [deg] | Pitch [deg] | QP ticks | Changed ticks | Stage-2 ticks | First violation: barriers, t [s] | Hypotheses of Thm 1(b) until then | Inside L_P(c) [%] |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
        for n, r in N.items():
            for c in ("lyap", "M1", "M3"):
                x = r[c]; fv = (", ".join(x["first_viol_barriers"]) + f", {x['t_first_viol']:.2f}") if x["any_viol"] else "none"
                hy = "" if c == "lyap" else ("yes" if x["hyp_ok_before_first_viol"] else ("no: stage 2" if x["stage2_before_first_viol"] else "no: slope"))
                t.append(f"| {n} | {CTRL_NAME[c]} | {f(x['alpha_max_deg'], 1)} | {f(x['gam_min_deg'], 1)} to {f(x['gam_max_deg'], 1)} | {f(x['theta_min_deg'], 1)} to {f(x['theta_max_deg'], 1)} | "
                         f"{x.get('qp_ticks', '')} | {x.get('chg_ticks', '')} | {x.get('stage2_ticks', '')} | {fv} | {hy} | {100 * x['inside_frac']:.1f} |")
        out["near_detail"] = "\n".join(t)
    if "feasibility" in J:
        Fz = J["feasibility"]; t = ["| log10(level / c) | States | Feasible [%] | States with abs(theta) <= theta_q | Feasible [%] |", "|---|---|---|---|---|"]
        for a, b in zip(Fz["map_all"], Fz["map_theta_q"]):
            rng = f"{a['log10_lo']:.1f} to {a['log10_hi']:.1f}" if a["log10_hi"] is not None else f"above {a['log10_lo']:.1f}"
            pc = lambda z: "n/a" if z["frac"] is None else "%.1f" % (100 * z["frac"])
            t.append(f"| {rng} | {a['n']} | {pc(a)} | {b['n']} | {pc(b)} |")
        out["feas"] = "\n".join(t)
    if "archive" in J:
        A = J["archive"]["summary"]; t = ["| Hand-offs | Margin | Negative somewhere (all) | Median / largest time below 0 [s] | Longest stretch below 0 [s] | Negative (in scope) |", "|---|---|---|---|---|---|"]
        for kind in ("front", "back"):
            for key, nm in (("measured", "measured (accelerometer)"), ("nominal_v5", "nominal model, v5"), ("nominal_submitted", "nominal model, submitted Table 3"), ("kinematic_check", "kinematic (velocity), check E7b")):
                a, s = A[kind][key]["all"], A[kind][key]["in_scope"]
                t.append(f"| {kind} | {nm} | {a['negative']} of {a['n']} | {f(a['time_neg_s_median'])} / {f(a['time_neg_s_max'])} | {f(a['longest_neg_s_max'])} | {s['negative']} of {s['n']} |")
        out["archive"] = "\n".join(t)
        H = J["archive"]["handoffs"]; t = ["| Session | Kind | t [s] | In scope | Measured min [N] | Time below 0 [s] | Longest [s] | Nominal v5 min [N] | Time below 0 [s] | 1 Hz / 5 Hz measured min [N] |", "|---|---|---|---|---|---|---|---|---|---|"]
        for h in sorted(H, key=lambda h: (h["kind"], h["session"], h["t_ref"])):
            m, n = h["measured"], h["nominal_v5"]; ck = h["measured_check"]
            t.append(f"| {h['session']} | {h['kind']} | {h['t_ref']:.1f} | {'yes' if h['in_scope'] else 'no'} | {f(m['min'], 1)} | {f(m['time_neg_s'])} | {f(m['longest_neg_s'])} | {f(n['min'], 1)} | {f(n['time_neg_s'])} | {f(ck['1Hz']['min'], 1)} / {f(ck['5Hz']['min'], 1)} |")
        out["archive_detail"] = "\n".join(t)
    return out

def main():
    J = build(); T = tables(J); FE.jdump(T, WORK + "tables.json")
    import final_md; final_md.write(J, T)                     # results/v5/final_eval.md (all tables, every number from final_eval.json)
    for k, v in T.items(): print(f"\n### {k}\n{v}")

if __name__ == "__main__":
    main()
