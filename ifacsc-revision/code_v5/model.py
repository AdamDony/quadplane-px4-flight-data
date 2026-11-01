"""5-state longitudinal quadplane model with PX4 attitude-loop lag and actuator lags.
x = [V, gamma, theta, Tc, Tr],  u = [theta_sp, Tc_cmd, Tr_cmd]  (thrusts in N, angles in rad).
v5 (revision): copy of code_v4/model.py (itself a copy of code_v3/model.py).  Every parameter constant is read from
results/v5/ident_v5.json (read only): the v4 intervals with P1 and P2 (key rule_v5 of that file).
Added for Definition 1: trim_sched(V) returns the trim with theta_sp^t = theta^t / G_HAT.  G_HAT is the trim pitch
setpoint gain.  It starts at the nominal attitude-loop gain NOM['g'] (the submitted rule) and is changed only by
set_ghat(), which code_v5/synth_v5.py calls with the value fixed in the trim stage (remedy (a) of the task).
trim(V, p) keeps its old meaning: the equilibrium of the plant p (theta_sp = theta / p['g'])."""
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from _paths import IFAC, REPO, ARCH
import json, numpy as np
from scipy.optimize import brentq
G = 9.81; RHO = 1.225; M = 8.0; S = 2.0 * 0.292
IDENT_V5_PATH = IFAC + "results/v5/ident_v5.json"
IDENT_V5 = json.load(open(IDENT_V5_PATH))
NOM = {k: float(IDENT_V5["NOM"][k]) for k in ["CL0", "CLa", "CD0", "k", "k_c", "k_r", "tau_c", "tau_r", "kappa", "g", "c_th", "beta_c", "beta_r"]}
# half-widths of the aerodynamic box Theta_a (ident_v5.json)
HALF = {k: float(IDENT_V5["HALF"][k]) for k in ["CL0", "CLa", "CD0", "k"]}
# polytopic (interval) parameters: attitude-loop rate/gain, actuator rates 1/tau, thrust-map gain errors beta = k_true / k_hat
LAMC_INT = tuple(float(v) for v in IDENT_V5["LAMC_INT"]); LAMR_INT = tuple(float(v) for v in IDENT_V5["LAMR_INT"])
BETAC_INT = tuple(float(v) for v in IDENT_V5["BETAC_INT"]); BETAR_INT = tuple(float(v) for v in IDENT_V5["BETAR_INT"])
KAPPA_INT = tuple(float(v) for v in IDENT_V5["KAPPA_INT"])   # attitude-loop rate 1/tau, tau in [0.14, 2.26] s
GAIN_INT = tuple(float(v) for v in IDENT_V5["GAIN_INT"])     # attitude-loop DC gain [0.20, 1.42]
U_MIN = np.array([-np.radians(30), 0.0, 0.0]); U_MAX = np.array([np.radians(30), NOM["k_c"], NOM["k_r"]])
T_IDLE = 10.0                      # rotor idle thrust kept during the certified transition (N)
ALPHA_CAP = np.radians(0.0)        # trim angle-of-attack cap (body axes), 5 deg below the barrier
# safety bounds
QBAR = np.radians(40.0)            # commanded pitch-rate bound
TH_MIN, TH_MAX = np.radians(-15.0), np.radians(20.0)
AL_MAX = np.radians(5.0)           # angle-of-attack bound (body axes): inside the range verified unstalled in cruise
GAM_MIN, GAM_MAX = np.radians(-15.0), np.radians(15.0)
KL = 0.15                          # allowed transient lift deficit (15 % of weight)

def aero(V, al, p):
    qb = 0.5 * RHO * V ** 2; CL = p["CL0"] + p["CLa"] * al
    return qb * S * CL, qb * S * (p["CD0"] + p["k"] * CL ** 2)

def f(x, u, p):
    V, gam, th, Tc, Tr = x; thsp, Tcc, Trc = u
    al = th - gam; Vs = max(V, 1.0); L, D = aero(Vs, al, p)
    return np.array([(Tc * np.cos(al) - D - Tr * np.sin(al) - M * G * np.sin(gam)) / M,
                     (L + Tc * np.sin(al) + Tr * np.cos(al) - M * G * np.cos(gam)) / (M * Vs),
                     p["kappa"] * (p["g"] * thsp - th) + p["c_th"],
                     (p["beta_c"] * Tcc - Tc) / p["tau_c"], (p["beta_r"] * Trc - Tr) / p["tau_r"]])

def trim(V, p, gam_ref=0.0):
    """Lift-sharing trim: alpha = min(alpha_cap, alpha_wb), rotors carry the deficit (>= T_IDLE)."""
    def resid_wb(al):
        L, D = aero(V, al, p); A = np.array([[np.cos(al), -np.sin(al)], [np.sin(al), np.cos(al)]])
        Tc, Tr = np.linalg.solve(A, [D + M * G * np.sin(gam_ref), M * G * np.cos(gam_ref) - L]); return Tr - T_IDLE
    al = ALPHA_CAP
    if resid_wb(ALPHA_CAP) < 0:      # wing (plus idle rotors) would exceed weight at the cap -> reduce alpha
        al = brentq(resid_wb, np.radians(-15), ALPHA_CAP)
    L, D = aero(V, al, p); A = np.array([[np.cos(al), -np.sin(al)], [np.sin(al), np.cos(al)]])
    Tc, Tr = np.linalg.solve(A, [D + M * G * np.sin(gam_ref), M * G * np.cos(gam_ref) - L]); Tr = max(Tr, T_IDLE)
    th = al + gam_ref; thsp = (th - p["c_th"] / p["kappa"]) / p["g"]
    return np.array([V, gam_ref, th, Tc, Tr]), np.array([thsp, Tc, Tr])

G_HAT = float(NOM["g"])            # trim pitch setpoint gain of Definition 1 (theta_sp^t = theta^t / G_HAT)
def set_ghat(v):
    global G_HAT
    G_HAT = float(v)
def trim_sched(V, g_hat=None):
    """Definition 1: the trim at the nominal parameters, with theta_sp^t = theta^t / g_hat (default G_HAT)."""
    xt, ut = trim(V, NOM); ut = ut.copy(); ut[0] = xt[2] / (G_HAT if g_hat is None else g_hat); return xt, ut

def jac(x, u, p, h=1e-5):
    n, m = len(x), len(u); A = np.zeros((n, n)); B = np.zeros((n, m))
    for i in range(n):
        d = np.zeros(n); d[i] = h; A[:, i] = (f(x + d, u, p) - f(x - d, u, p)) / (2 * h)
    for i in range(m):
        d = np.zeros(m); d[i] = h; B[:, i] = (f(x, u + d, p) - f(x, u - d, p)) / (2 * h)
    return A, B

# barrier functions h_j(x) >= 0 (order-1 or order-2 in the inputs)
def barriers(x, p):
    V, gam, th, Tc, Tr = x; al = th - gam; L, D = aero(max(V, 1.0), al, p)
    return dict(th_hi=TH_MAX - th, th_lo=th - TH_MIN, al=AL_MAX - al, gam_hi=GAM_MAX - gam, gam_lo=gam - GAM_MIN,
                lift=L + Tr * np.cos(al) - (1 - KL) * M * G * np.cos(gam))
BARRIER_ORDER = dict(th_hi=1, th_lo=1, al=1, gam_hi=2, gam_lo=2, lift=1)

def grad_lift(x, p):
    V, gam, th, Tc, Tr = x; al = th - gam; Vs = max(V, 1.0); qb = 0.5 * RHO * Vs ** 2; CL = p["CL0"] + p["CLa"] * al
    dV = RHO * Vs * S * CL; dal = qb * S * p["CLa"] - Tr * np.sin(al)
    return np.array([dV, -dal + (1 - KL) * M * G * np.sin(gam), dal, 0.0, np.cos(al)])
def grad_h(x, p, name):
    e = np.eye(5)
    return {"th_hi": -e[2], "th_lo": e[2], "al": e[1] - e[2], "gam_hi": -e[1], "gam_lo": e[1]}[name] if name != "lift" else grad_lift(x, p)

def wing_borne_speed(p, al=ALPHA_CAP):
    return np.sqrt(2 * M * G / (RHO * S * (p["CL0"] + p["CLa"] * al)))

if __name__ == "__main__":
    print("nominal:", {k: round(v, 4) for k, v in NOM.items()})
    print("half-widths:", {k: round(v, 4) for k, v in HALF.items()})
    print(f"wing-borne speed at alpha_cap: {wing_borne_speed(NOM):.2f} m/s")
    for V in [6, 8, 10, 12, 13, 14, 15]:
        xt, ut = trim(V, NOM)
        print(f"V={V:4.1f}: alpha={np.degrees(xt[2]):5.2f} deg, Tc={xt[3]:6.2f} N, Tr={xt[4]:6.2f} N, theta_sp={np.degrees(ut[0]):5.2f} deg, resid={np.abs(f(xt, ut, NOM)).max():.1e}")
        A, B = jac(xt, ut, NOM); ev = np.linalg.eigvals(A)
        print("      open-loop eig:", np.round(np.sort_complex(ev), 3))
