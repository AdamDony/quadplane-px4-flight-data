"""Data layer: load PX4 sdlog2 CSV exports, build time axes, phases, derived signals."""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import numpy as np, pandas as pd
from scipy.signal import savgol_filter
from scipy.optimize import least_squares
R = REPO + "data/telemetry/"
G = 9.81; RHO = 1.225; M = 8.0; S = 0.5

def load_all():
    gps = pd.read_csv(R + "GPS.csv")
    T = (gps.GPS_GPSTime.iloc[-1] - gps.GPS_GPSTime.iloc[0]) * 1e-6
    tops = {}
    for n in ["ATT", "ATSP", "ARSP", "AIRS", "LPOS", "GPOS", "OUT0", "RC", "BATT", "STAT"]:
        d = pd.read_csv(R + n + ".csv"); d["t"] = np.linspace(0.0, T, len(d)); tops[n] = d
    tops["GPS"] = gps; gps["t"] = np.linspace(0.0, T, len(gps))
    return tops, T

def interp(df, col, t):
    return np.interp(t, df.t.values, df[col].values)

def phases(tops):
    out = tops["OUT0"]; mot = out[[f"OUT0_Out{i}" for i in range(4)]].values
    on = mot.max(1) > 1200
    seg = np.diff(on.astype(int)); t = out.t.values
    starts = t[1:][seg == 1]; stops = t[1:][seg == -1]
    return dict(rotor_segments=list(zip(starts, stops)))

def wind_fit(tops, t0, t1):
    """Fit a constant horizontal wind (wn, we) and airspeed scale so that |v_ground - w| matches AIRS."""
    lp, ai = tops["LPOS"], tops["AIRS"]
    m = (ai.t > t0) & (ai.t < t1) & (ai.AIRS_IndSpeed > 6)
    ta = ai.t.values[m]; va = ai.AIRS_TrueSpeed.values[m]
    vn = interp(lp, "LPOS_VX", ta); ve = interp(lp, "LPOS_VY", ta); vd = interp(lp, "LPOS_VZ", ta)
    def res(p):
        wn, we = p
        return np.sqrt((vn - wn) ** 2 + (ve - we) ** 2 + vd ** 2) - va
    r = least_squares(res, [0.0, 0.0])
    rms = np.sqrt(np.mean(r.fun ** 2))
    return r.x, rms, len(ta)

def build(t_grid, tops, wind):
    """Uniform-grid state/input signals for the flight."""
    att, atsp, arsp, lp, out, ai = (tops[k] for k in ["ATT", "ATSP", "ARSP", "LPOS", "OUT0", "AIRS"])
    wn, we = wind
    th = interp(att, "ATT_Pitch", t_grid); q = interp(att, "ATT_PitchRate", t_grid)
    phi = interp(att, "ATT_Roll", t_grid)
    vn = interp(lp, "LPOS_VX", t_grid) - wn; ve = interp(lp, "LPOS_VY", t_grid) - we; vd = interp(lp, "LPOS_VZ", t_grid)
    V = np.sqrt(vn ** 2 + ve ** 2 + vd ** 2)               # air-relative speed (constant wind)
    gam = np.arctan2(-vd, np.sqrt(vn ** 2 + ve ** 2))      # air-relative flight-path angle
    z = interp(lp, "LPOS_Z", t_grid)
    qsp = interp(arsp, "ARSP_PitchRateSP", t_grid)
    thsp = interp(atsp, "ATSP_PitchSP", t_grid)
    tsp = interp(atsp, "ATSP_ThrustSP", t_grid)
    mot = np.stack([interp(out, f"OUT0_Out{i}", t_grid) for i in range(4)], 1)
    rot = np.clip((mot.mean(1) - 1150.0) / 850.0, 0, 1)   # normalised rotor throttle (0 at idle, 1 at 2000 us)
    rot_max = np.clip((mot.max(1) - 1150.0) / 850.0, 0, 1)
    rotors_on = mot.max(1) > 1200
    Vind = interp(ai, "AIRS_IndSpeed", t_grid)
    return dict(t=t_grid, th=th, q=q, phi=phi, V=V, gam=gam, z=z, qsp=qsp, thsp=thsp, tsp=tsp,
                rot=rot, rot_max=rot_max, rotors_on=rotors_on, Vind=Vind, mot=mot)

if __name__ == "__main__":
    tops, T = load_all()
    print("rotor segments:", [(round(a, 1), round(b, 1)) for a, b in phases(tops)["rotor_segments"]])
    w, rms, n = wind_fit(tops, 1165, 1405)
    print(f"wind fit on cruise: wn={w[0]:.2f} we={w[1]:.2f} m/s (|w|={np.hypot(*w):.2f}), airspeed residual rms={rms:.2f} m/s over {n} samples")
    w0, rms0, _ = wind_fit(tops, 1165, 1405) if False else (None, None, None)
    # residual without wind
    lp, ai = tops["LPOS"], tops["AIRS"]; m = (ai.t > 1165) & (ai.t < 1405) & (ai.AIRS_IndSpeed > 6)
    ta = ai.t.values[m]; gs = np.sqrt(interp(lp, "LPOS_VX", ta) ** 2 + interp(lp, "LPOS_VY", ta) ** 2 + interp(lp, "LPOS_VZ", ta) ** 2)
    print(f"  without wind: rms(gs - TAS)={np.sqrt(np.mean((gs - ai.AIRS_TrueSpeed.values[m]) ** 2)):.2f} m/s")
    tg = np.arange(1080, 1440, 1 / 50)
    d = build(tg, tops, w)
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    for name, (a, b) in {"front": (1140, 1185), "back": (1395, 1425)}.items():
        m = (tg >= a) & (tg <= b)
        fig, ax = plt.subplots(6, 1, figsize=(9, 12), sharex=True)
        ax[0].plot(tg[m], d["V"][m], label="V air (wind-corrected)"); ax[0].plot(tg[m], d["Vind"][m], "--", label="IAS (1 Hz)"); ax[0].set_ylabel("V [m/s]"); ax[0].legend()
        ax[1].plot(tg[m], np.degrees(d["th"][m]), label="pitch"); ax[1].plot(tg[m], np.degrees(d["thsp"][m]), "--", label="pitch sp"); ax[1].plot(tg[m], np.degrees(d["gam"][m]), label="gamma"); ax[1].set_ylabel("deg"); ax[1].legend()
        ax[2].plot(tg[m], np.degrees(d["q"][m]), label="q"); ax[2].plot(tg[m], np.degrees(d["qsp"][m]), "--", label="q sp"); ax[2].set_ylabel("deg/s"); ax[2].legend()
        ax[3].plot(tg[m], d["tsp"][m], label="ATSP thrust sp"); ax[3].plot(tg[m], d["rot"][m], label="rotor throttle (mean)"); ax[3].plot(tg[m], d["rot_max"][m], ":", label="rotor max"); ax[3].set_ylabel("norm."); ax[3].legend()
        ax[4].plot(tg[m], -d["z"][m]); ax[4].set_ylabel("alt [m]")
        ax[5].plot(tg[m], np.degrees(d["phi"][m])); ax[5].set_ylabel("roll [deg]"); ax[5].set_xlabel("t [s]")
        fig.suptitle(f"{name} transition"); fig.tight_layout(); fig.savefig(fIFAC + "figures/v5/diag_{name}.png", dpi=90)
    # summary numbers
    m = (tg > 1097) & (tg < 1162)
    print("hover/climb rotor throttle mean %.2f, max %.2f" % (d["rot"][m].mean(), d["rot_max"][m].max()))
    m = (tg > 1170) & (tg < 1400)
    print("cruise: V mean %.2f min %.2f max %.2f ; thrust sp mean %.2f ; pitch mean %.1f deg ; gamma mean %.1f deg; alpha=th-gam mean %.1f deg" % (d["V"][m].mean(), d["V"][m].min(), d["V"][m].max(), d["tsp"][m].mean(), np.degrees(d["th"][m].mean()), np.degrees(d["gam"][m].mean()), np.degrees((d["th"][m]-d["gam"][m]).mean())))
    print("cruise |q| max %.1f deg/s ; transition window (1155-1170) |q| max %.1f ; overall flight |q| max %.1f" % (np.degrees(np.abs(d["q"][m]).max()), np.degrees(np.abs(d["q"][(tg>1155)&(tg<1170)]).max()), np.degrees(np.abs(d["q"][(tg>1084)&(tg<1438)]).max())))
