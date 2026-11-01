"""Barrier filter pieces for the v5 rebuild (copy of code_v4/filt_v4.py; no file is written here).  Copied from code/sim2.py (barrier algebra, robust and
measured rows, rate rows, normalisation), code/gains2.py (tube sampler, aerodynamic corners), code/sim3_meas.py
(measurement model, Lemma 6, idleness check, shortfall parts) and code/feas_lib.py (feasibility LP, t*, IIS, removal,
sampler of S).  K, P, the gains and the schedule are set by set_controller(); nothing is read from code/ or results/
outside v5.  The pitch setpoint of the schedule is theta^t / g_hat (model.trim_sched)."""
import itertools, numpy as np
from scipy.linalg import sqrtm
from scipy.optimize import linprog
from model import *
import model as MD

V0, VC = 6.0, 15.0
DT = 0.02
ESC = np.array([0.1, 10.0, 30.0]); VMIN, VMAX = U_MIN / ESC, U_MAX / ESC
BNAMES = ["th_hi", "th_lo", "al", "lift", "gam_hi", "gam_lo"]
ZKEYS = ["kappa", "g", "lam_c", "beta_c", "lam_r", "beta_r"]
Z_INT = dict(kappa=KAPPA_INT, g=GAIN_INT, lam_c=tuple(LAMC_INT), beta_c=BETAC_INT, lam_r=tuple(LAMR_INT), beta_r=BETAR_INT)
def z_of(p): return np.array([p["kappa"], p["g"], 1 / p["tau_c"], p["beta_c"], 1 / p["tau_r"], p["beta_r"]])
Z_NOM = z_of(NOM)
ZUSE = dict(th_hi=["kappa", "g"], th_lo=["kappa", "g"], al=["kappa", "g"], lift=["kappa", "g", "lam_r", "beta_r"], gam_hi=ZKEYS, gam_lo=ZKEYS)
AUSE = dict(th_hi=[], th_lo=[], al=["cL"], lift=["cL", "cD", "cLa"], gam_hi=["cL", "cD", "cLa"], gam_lo=["cL", "cD", "cLa"])
LOOP_CORNERS = {nm: np.array(list(itertools.product(*[Z_INT[k] if k in ZUSE[nm] else (Z_NOM[i],) for i, k in enumerate(ZKEYS)]))) for nm in BNAMES}
A_LO = {k: NOM[k] - HALF[k] for k in HALF}; A_HI = {k: NOM[k] + HALF[k] for k in HALF}
CLA_INT = (A_LO["CLa"], A_HI["CLa"])
RATE_ARR = np.array([[kap, kap * g] for kap in KAPPA_INT for g in GAIN_INT])

# ---------------------------------------------------------------- controller state (set_controller)
CTRL = dict(K=None, P=None, Pinv=None, Psq=None, Vtab=None, XT=None, UT=None)
def set_controller(K, P):
    CTRL["K"] = np.asarray(K); CTRL["P"] = np.asarray(P); CTRL["Pinv"] = np.linalg.inv(CTRL["P"]); CTRL["Psq"] = np.real(sqrtm(CTRL["Pinv"]))
    CTRL["Vtab"] = np.linspace(V0, VC, 91); CTRL["XT"] = np.array([MD.trim_sched(V)[0] for V in CTRL["Vtab"]]); CTRL["UT"] = np.array([MD.trim_sched(V)[1] for V in CTRL["Vtab"]])
def trim_interp(rho):
    rho = np.clip(rho, V0, VC); return np.array([np.interp(rho, CTRL["Vtab"], CTRL["XT"][:, i]) for i in range(5)]), np.array([np.interp(rho, CTRL["Vtab"], CTRL["UT"][:, i]) for i in range(3)])

# ---------------------------------------------------------------- aerodynamics
def aero_nom(al, p=NOM):
    cL = p["CL0"] + p["CLa"] * np.asarray(al, float); return cL, p["CD0"] + p["k"] * cL ** 2, p["CLa"] + 0 * cL

def aero_hull(al):
    al = np.asarray(al, float)
    c = np.stack([A_LO["CL0"] + A_LO["CLa"] * al, A_LO["CL0"] + A_HI["CLa"] * al, A_HI["CL0"] + A_LO["CLa"] * al, A_HI["CL0"] + A_HI["CLa"] * al])
    cL_lo, cL_hi = c.min(0), c.max(0)
    sq_lo = np.where((cL_lo < 0) & (cL_hi > 0), 0.0, np.minimum(cL_lo ** 2, cL_hi ** 2)); sq_hi = np.maximum(cL_lo ** 2, cL_hi ** 2)
    one = np.ones_like(al)
    return (cL_lo, cL_hi), (A_LO["CD0"] + A_LO["k"] * sq_lo, A_HI["CD0"] + A_HI["k"] * sq_hi), (A_LO["CLa"] * one, A_HI["CLa"] * one)

# ---------------------------------------------------------------- barrier algebra (sim2.core, verbatim)
def core(x, u, z, a):
    V, gam, th, Tc, Tr = x; thsp, Tcc, Trc = u; kap, g, lc, bc, lr, br = z; cL, cD, cLa = a
    al = th - gam; Vs = np.maximum(V, 1.0); qS = 0.5 * RHO * Vs ** 2 * S; sa, ca = np.sin(al), np.cos(al); mV = M * Vs
    Vd = (Tc * ca - qS * cD - Tr * sa - M * G * np.sin(gam)) / M
    gd = (qS * cL + Tc * sa + Tr * ca - M * G * np.cos(gam)) / mV
    thd = kap * (g * thsp - th); Tcd = lc * (bc * Tcc - Tc); Trd = lr * (br * Trc - Tr)
    g_V = RHO * S * cL / M - gd / Vs
    g_G = (-qS * cLa - Tc * ca + Tr * sa + M * G * np.sin(gam)) / mV
    g_T = (qS * cLa + Tc * ca - Tr * sa) / mV
    gdf = g_V * Vd + g_G * gd + g_T * thd + sa / mV * Tcd + ca / mV * Trd
    h = dict(th_hi=TH_MAX - th, th_lo=th - TH_MIN, al=AL_MAX - al, gam_hi=GAM_MAX - gam, gam_lo=gam - GAM_MIN,
             lift=qS * cL + Tr * ca - (1 - KL) * M * G * np.cos(gam))
    hd = dict(th_hi=-thd, th_lo=thd, al=-thd + gd, gam_hi=-gd, gam_lo=gd,
              lift=RHO * Vs * S * cL * Vd + (qS * cLa - Tr * sa) * (thd - gd) + ca * Trd + (1 - KL) * M * G * np.sin(gam) * gd)
    return h, hd, gd, gdf

def cond_one(nm, x, u, z, a, gn):
    h, hd, gd, gdf = core(x, u, z, a)
    if gn["order"] == 1: return hd[nm] + gn["a1"] * h[nm]
    s = -1.0 if nm == "gam_hi" else 1.0; psi = hd[nm] + gn["a1"] * h[nm]
    return s * gdf + gn["a1"] * hd[nm] + gn["a2"] * psi

def psi_one(nm, x, z, a, gn):
    h, hd, _, _ = core(x, np.zeros(3), z, a); return hd[nm] + gn["a1"] * h[nm]

def _zcols(Z): return tuple(Z[..., i] for i in range(6))

def barrier_rows(x, gains, mode="meas", a_meas=None, reduce=True):
    """Rows G u <= w of the barrier conditions (sim2.barrier_rows).  mode 'meas': (cL, cD) = a_meas, cLa at its interval ends
    (Proposition 2); mode 'nom': nominal polar triple (submitted rows)."""
    al = x[2] - x[1]; cn = aero_nom(al)
    if mode == "meas": cA0, cA1 = CLA_INT
    Gs, ws, lab = [], [], []
    for nm in BNAMES:
        gn = gains[nm]; Zc = LOOP_CORNERS[nm][:, None, None, :]
        if mode == "meas":
            cla = np.array([cA0, cA1] if "cLa" in AUSE[nm] else [cn[2]])[None, :, None]; cl = [a_meas[0]]; cd = [a_meas[1]]
        else:
            cla = np.array([cn[2]])[None, :, None]; cl = [cn[0]]; cd = [cn[1]]
        LD = np.array(list(itertools.product(cl, cd)), float); a = (LD[None, None, :, 0], LD[None, None, :, 1], cla)
        z = _zcols(Zc); c0 = cond_one(nm, x, np.zeros(3), z, a, gn)
        cu = np.stack([cond_one(nm, x, np.eye(3)[j], z, a, gn) - c0 for j in range(3)], -1)
        if reduce: c0 = c0.min(axis=2); cu = cu[:, :, 0, :]
        Gs.append(-cu.reshape(-1, 3)); ws.append(c0.reshape(-1)); lab += [nm] * c0.size
    return np.vstack(Gs), np.concatenate(ws), lab

def rate_rows(x):
    th = x[2]; G1 = np.column_stack([RATE_ARR[:, 1], 0 * RATE_ARR[:, 1], 0 * RATE_ARR[:, 1]])
    return np.vstack([G1, -G1]), np.concatenate([QBAR + RATE_ARR[:, 0] * th, QBAR - RATE_ARR[:, 0] * th])

def normalise(G, w):
    nrm = np.maximum(np.linalg.norm(G * ESC, axis=1), 1e-3); return G / nrm[:, None], w / nrm

def tight_rhs(gn, m):
    return gn["a1"] * m if gn["order"] == 1 else gn["a1"] * gn["a2"] * m

def rows_meas(xh, gains, a_meas, shift=None):
    """M1/M3 rows (sim3_meas.rows_meas): measured-lift barrier rows (shifted for h_j - m_j) + rate rows, normalised."""
    Gb, wb, lab = barrier_rows(xh, gains, "meas", a_meas=a_meas); lab_a = np.array(lab)
    if shift:
        wb = wb.copy()
        for nm, s in shift.items(): wb[lab_a == nm] -= s
    Gr, wr = rate_rows(xh); Gm, hm = normalise(np.vstack([Gb, Gr]), np.concatenate([wb, wr]))
    return Gm, hm, len(wb), lab + ["rate"] * len(wr)

# ---------------------------------------------------------------- measurement model (sim3_meas)
def coeffs_from_sf(xh, f_):
    V, gam, th, Tc, Tr = xh; al = th - gam; qS = 0.5 * RHO * max(V, 1.0) ** 2 * S
    Xa, Za = M * f_[0] - Tc, M * f_[1] - Tr
    return np.array([(Xa * np.sin(al) + Za * np.cos(al)) / qS, (-Xa * np.cos(al) + Za * np.sin(al)) / qS])
def specific_force_nom(x, p):
    """specific force of the identified-polar plant p (no post-stall blend; the synthesis uses the model class only)."""
    V, gam, th, Tc, Tr = x; al = th - gam; L, D = aero(max(V, 1.0), al, p)
    return np.array([(Tc + L * np.sin(al) - D * np.cos(al)) / M, (Tr + L * np.cos(al) + D * np.sin(al)) / M])

# ---------------------------------------------------------------- tube sampler and aerodynamic corners (gains2)
def tube_samples(c, rhos, n_per, rng, interp=False):
    K, Psq = CTRL["K"], CTRL["Psq"]; xs, us, rs = [], [], []
    for rho in rhos:
        xt, ut = trim_interp(rho) if interp else MD.trim_sched(rho)
        d = rng.standard_normal((n_per, 5)); d /= np.linalg.norm(d, axis=1, keepdims=True); r = rng.uniform(0, 1, (n_per, 1)) ** 0.2; r[: n_per // 2] = 1.0
        xe = np.sqrt(c) * (r * d) @ Psq.T; xs.append(xt + xe); us.append(ut - xe @ K.T); rs.append(np.full(n_per, rho))
    return np.vstack(xs), np.vstack(us), np.concatenate(rs)
AERO8 = np.array(list(itertools.product([0, 1], [0, 1], [0, 1])))
def aero_corners(X, mode):
    al = X[:, 2] - X[:, 1]
    if mode == "nom": cn = aero_nom(al); return tuple(c[:, None, None] for c in cn)
    hl = aero_hull(al); return tuple(np.stack([hl[j][0], hl[j][1]], -1)[:, AERO8[:, j]][:, None, :] for j in range(3))
def xcols(X): return tuple(X[:, i][:, None, None] for i in range(5))
def ucols(U): return tuple(U[:, i][:, None, None] for i in range(3))
def zcols(nm): Zc = LOOP_CORNERS[nm]; return tuple(Zc[:, i][None, :, None] for i in range(6))
def rand_theta(rr):
    p = dict(NOM); p.update({k: NOM[k] + HALF[k] * rr.uniform(-1, 1) for k in HALF}); return p

# ---------------------------------------------------------------- Lemma 6 (sampled maxima, closed-form h_min)
def lemma6_sampled(X, Ud, chunk=1500):
    """sampled maxima of Lemma 6 for every family: M1 = max |hdot| (hull corners x loop corners x samples), the sampled h_min
    (nominal polar, for comparison with the closed form), and for the flight path the psi layer as a function of a1."""
    out = {}
    for nm in BNAMES:
        hmin_s, M1 = np.inf, 0.0
        for s in range(0, len(X), chunk):
            Xc, Uc = X[s:s + chunk], Ud[s:s + chunk]; a = aero_corners(Xc, "hull")
            h, hd, gd, gdf = core(xcols(Xc), ucols(Uc), zcols(nm), a); M1 = max(M1, float(np.abs(hd[nm]).max()))
            hn, _, _, _ = core(xcols(Xc), ucols(Uc), tuple(Z_NOM), aero_corners(Xc, "nom")); hmin_s = min(hmin_s, float(np.min(hn[nm])))
        out[nm] = dict(M1=M1, hmin_sampled_nominal=hmin_s)
    return out

def psi_layer(X, Ud, nm, a1, chunk=1500):
    psi_min, M2 = np.inf, 0.0
    for s in range(0, len(X), chunk):
        Xc, Uc = X[s:s + chunk], Ud[s:s + chunk]; a = aero_corners(Xc, "hull")
        h, hd, gd, gdf = core(xcols(Xc), ucols(Uc), zcols(nm), a); sg = -1.0 if nm == "gam_hi" else 1.0
        h_b = np.broadcast_to(h[nm], hd[nm].shape)
        psi = hd[nm] + a1 * h_b; dpsi = sg * gdf + a1 * hd[nm]; psi_min = min(psi_min, float(psi.min())); M2 = max(M2, float(np.abs(dpsi).max()))
    return psi_min, M2

# ---------------------------------------------------------------- idleness on the tube (sim3_meas.verify_idle_meas)
def verify_idle_meas(gains, shift, c, n=20000, seed=21, theta="nom", thr=None):
    rr = np.random.default_rng(seed); rhos = rr.uniform(V0, VC, n // 10); X, Ud, R = tube_samples(c, rhos, 10, rr, interp=True)
    fam_fail = {nm: 0 for nm in BNAMES + ["rate", "box"]}; worst = {nm: -np.inf for nm in BNAMES + ["rate"]}
    nfail = 0; nfail_ge = 0; n_ge = 0; h_fail_list = []; hmin_all = np.inf; n_lift_active = 0
    for x, u in zip(X, Ud):
        p = NOM if theta == "nom" else rand_theta(rr)
        am = aero_nom(x[2] - x[1], p)[:2]; h4 = barriers(x, p)["lift"]; hmin_all = min(hmin_all, h4)
        Gm, hm, ns, lab = rows_meas(x, gains, am, shift); res = Gm @ u - hm; lab = np.array(lab); f_any = False
        for nm in BNAMES + ["rate"]:
            r_ = res[lab == nm].max(); worst[nm] = max(worst[nm], float(r_))
            if r_ > 1e-9:
                fam_fail[nm] += 1; f_any = True
                if nm == "lift": h_fail_list.append(float(h4))
        if (U_MIN - u).max() > 0 or (u - U_MAX).max() > 0: fam_fail["box"] += 1; f_any = True
        nfail += int(f_any)
        if thr is not None and h4 >= thr: n_ge += 1; nfail_ge += int(f_any)
    return dict(n=int(len(X)), failures=int(nfail), failures_by_family=fam_fail, closest_row_by_family=worst,
                threshold=thr, samples_at_or_above_threshold=int(n_ge), failures_at_or_above_threshold=int(nfail_ge),
                largest_true_margin_with_active_lift_row=float(max(h_fail_list)) if h_fail_list else None,
                lift_row_failures=len(h_fail_list), smallest_true_margin_sampled=float(hmin_all))

# ---------------------------------------------------------------- feasibility (feas_lib)
BOX_LAB = ["box_thsp_lo", "box_Tc_lo", "box_Tr_lo", "box_thsp_hi", "box_Tc_hi", "box_Tr_hi"]
def with_box(G, w, lab):
    Gb = np.vstack([G, -np.eye(3) / ESC, np.eye(3) / ESC]); wb = np.concatenate([w, -VMIN, VMAX]); return Gb, wb, lab + BOX_LAB
def feasible(G, w, box=True):
    r = linprog(np.zeros(3), A_ub=G, b_ub=w, bounds=list(zip(U_MIN, U_MAX)) if box else [(None, None)] * 3, method="highs")
    return r.status == 0
def tstar(G, w, lab):
    lab = np.array(lab); isb = lab != "rate"
    A = np.hstack([G, -isb[:, None].astype(float)]); c = np.array([0, 0, 0, 1.0])
    r = linprog(c, A_ub=A, b_ub=w, bounds=list(zip(U_MIN, U_MAX)) + [(0, None)], method="highs")
    return float(r.x[3]) if r.status == 0 else np.nan
def iis(G, w, lab):
    Gb, wb, lb = with_box(G, w, lab); m = len(wb)
    Aeq = np.vstack([Gb.T, wb[None, :]]); beq = np.array([0, 0, 0, -1.0])
    r = linprog(np.ones(m), A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * m, method="highs-ds")
    idx = None
    if r.status == 0:
        y = r.x; idx = list(np.where(y > 1e-9 * max(1.0, y.max()))[0])
        if feasible(Gb[idx], wb[idx], box=False): idx = None
    if idx is None: idx = list(range(m))
    k = 0
    while k < len(idx):
        trial = idx[:k] + idx[k + 1:]
        if not feasible(Gb[trial], wb[trial], box=False): idx = trial
        else: k += 1
    return [lb[i] for i in idx], idx
def fam_of(l): return "box" if l.startswith("box") else l
def removal(G, w, lab):
    lab = np.array(lab); out = []
    for fm in BNAMES + ["rate"]:
        keep = lab != fm
        if feasible(G[keep], w[keep]): out.append(fm)
    if feasible(G, w, box=False): out.append("box")
    return out
def in_S(x):
    hb = barriers(x, NOM); return all(hb[nm] >= 0 for nm in BNAMES)
def psi_ok(x, gains):
    return all(psi_one(nm, x, Z_NOM, aero_nom(x[2] - x[1]), gains[nm]) >= 0 for nm in ["gam_hi", "gam_lo"])
def sample_S(n, rng, gains):
    X = []
    while len(X) < n:
        x = np.array([rng.uniform(V0, VC), rng.uniform(GAM_MIN, GAM_MAX), rng.uniform(TH_MIN, TH_MAX), rng.uniform(0, U_MAX[1]), rng.uniform(0, U_MAX[2])])
        if in_S(x) and psi_ok(x, gains): X.append(x)
    return np.array(X)

# ---------------------------------------------------------------- shortfall parts (sim3_meas.core_split / shortfall_parts_HT)
U_VERT = np.array(list(itertools.product(*zip(U_MIN, U_MAX))))
def core_split(xh, xr, u, z, a):
    V, gam, th, Tc, Tr = xh; thsp, Tcc, Trc = u; kap, g, lc, bc, lr, br = z; cL, cD, cLa = a
    al = th - gam; Vs = np.maximum(V, 1.0); qS = 0.5 * RHO * Vs ** 2 * S; sa, ca = np.sin(al), np.cos(al); mV = M * Vs
    Vd = (Tc * ca - qS * cD - Tr * sa - M * G * np.sin(gam)) / M
    gd = (qS * cL + Tc * sa + Tr * ca - M * G * np.cos(gam)) / mV
    thd = kap * (g * thsp - th); Trd = lr * (br * Trc - xr[4])
    h = qS * cL + Tr * ca - (1 - KL) * M * G * np.cos(gam)
    hd = RHO * Vs * S * cL * Vd + (qS * cLa - Tr * sa) * (thd - gd) + ca * Trd + (1 - KL) * M * G * np.sin(gam) * gd
    return h, hd

def lift_parts_meas(x, p, eps_f, e_c, e_r, rng, n_rand=4):
    """lift family: max of (h^ - h) and (hdot^ - hdot) over the loop corners, the C_Lalpha ends, the input vertices and the
    error box (16 vertices + n_rand interior points), thrust-rate terms at the true thrust states (H_T)."""
    f_ = specific_force_nom(x, p); a0 = coeffs_from_sf(x, f_); cla = np.array(CLA_INT)[None, :, None]
    uv = tuple(U_VERT[:, j][None, None, :] for j in range(3))
    Zc = LOOP_CORNERS["lift"]; z = tuple(Zc[:, i][:, None, None] for i in range(6))
    h0, hd0 = core_split(x, x, uv, z, (a0[0], a0[1], cla))
    E = [np.array(e, float) for e in itertools.product((-1, 1), repeat=4)] + [rng.uniform(-1, 1, 4) for _ in range(n_rand)]
    Dh, Dhd = -np.inf, -np.inf
    for e in E:
        xh = x.copy(); xh[3] += e[2] * e_c; xh[4] += e[3] * e_r; ah = coeffs_from_sf(xh, f_ + eps_f * e[:2])
        h1, hd1 = core_split(xh, x, uv, z, (ah[0], ah[1], cla))
        Dh = max(Dh, float(np.max(h1 - h0))); Dhd = max(Dhd, float(np.max(hd1 - hd0)))
    return Dh, Dhd

def lift_parts_nompolar(x):
    """nominal-polar lift row against the true polar: max of (h^nom - h^true) and (hdot^nom - hdot^true) over the true
    (cL, cD, cLa) at the 8 corners of the Theta_a hull at alpha, the loop corners of the lift family and the input vertices."""
    al = x[2] - x[1]; cn = aero_nom(al); hl = aero_hull(al)
    uv = tuple(U_VERT[:, j][None, None, :] for j in range(3)); Zc = LOOP_CORNERS["lift"]; z = tuple(Zc[:, i][:, None, None] for i in range(6))
    hN, hdN, _, _ = core(x, uv, z, (cn[0], cn[1], cn[2]))
    Dh, Dhd = -np.inf, -np.inf
    for b in AERO8:
        aT = (hl[0][b[0]], hl[1][b[1]], hl[2][b[2]]); hT, hdT, _, _ = core(x, uv, z, aT)
        Dh = max(Dh, float(np.max(hN["lift"] - hT["lift"]))); Dhd = max(Dhd, float(np.max(hdN["lift"] - hdT["lift"])))
    return Dh, Dhd
