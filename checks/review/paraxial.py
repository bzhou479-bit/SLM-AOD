"""Is the paraxial focusing model valid? Same pupil fields as the production 3D test (split3d.py), focused four ways:
  par2D  : paraxial Debye, 2D pupil (scan-axis field x Gaussian in y), circular 20 mm aperture  [isolates the paraxial approx]
  scal   : non-paraxial scalar Debye for an aplanatic objective (sine condition): defocus k z sqrt(1-rho^2/f^2),
           apodization 1/sqrt(cos theta); lateral kernel exp(-i k (X x + Y y)/f) is exact under the sine condition
  vecX   : Richards-Wolf vector Debye, input polarized along x (scan axis); intensity |Ex|^2+|Ey|^2+|Ez|^2
  vecY   : same, polarized along y
Production model (separable, paraxial) is 'prod'. All maps on the production grid: z +-6 zR, x +-6 w0 (0.05 steps), y = 0.
Usage: python paraxial.py  -> results in review/paraxial.json"""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', '..', 'simulations', 'lim3d'))
sys.argv = ['x']
from split3d import *
KEY = "GH_912_2.0_b20"
c, S, sim, B = getsim(KEY, False); lam = c[3]; f = S.f_obj; k = 2*np.pi/lam
wP = S.w_slm*S.M_post                     # 1/e amplitude half-width of the y pupil (6 mm)
Yg = np.linspace(-RAP, RAP, 161); dY = Yg[1]-Yg[0]
zgm = zg*S.zR; xgm = xg*S.w0

def maps(Es, X, xc, models):
    """Es: scan-axis pupil field on lab coordinate X (aperture already applied in x). Returns dict of I(z, x) at y=0."""
    m = np.abs(Es) > 1e-7*np.abs(Es).max(); E = Es[m]; Xm = X[m]
    XX, YY = np.meshgrid(Xm, Yg, indexing='ij'); R2 = XX**2+YY**2; inside = R2 <= RAP**2
    P = (E[:, None]*np.exp(-(YY/wP)**2))*inside                     # 2D pupil field
    st = np.sqrt(np.clip(R2, 0, None))/f; ct = np.sqrt(np.clip(1-st**2, 1e-12, None))
    phi = np.arctan2(YY, XX)
    Kx = np.exp(-1j*k*np.outer(Xm, xc+xgm)/f)                       # (nX, nx), exact under the sine condition
    out = {}
    for mod in models:
        if mod == 'par2D':
            comps = [P]; dz = -R2/(2*f**2)
        else:
            A = P/np.sqrt(ct); dz = ct-1
            if mod == 'scal': comps = [A]
            elif mod == 'vecX': comps = [A*(ct*np.cos(phi)**2+np.sin(phi)**2), A*(ct-1)*np.cos(phi)*np.sin(phi), -A*st*np.cos(phi)]
            elif mod == 'vecY': comps = [A*(ct-1)*np.cos(phi)*np.sin(phi), A*(ct*np.sin(phi)**2+np.cos(phi)**2), -A*st*np.sin(phi)]
        G = [np.zeros((len(zgm), len(Xm)), complex) for _ in comps]
        for j0 in range(0, len(zgm), 16):
            Ph = np.exp(1j*k*zgm[j0:j0+16, None, None]*dz[None, :, :])
            for C, Gc in zip(comps, G): Gc[j0:j0+16] = (Ph*C[None]).sum(-1)
        I = sum(np.abs(Gc@Kx)**2 for Gc in G)
        out[mod] = I
    return out

def prod_map(Es, X, xc):
    m = np.abs(Es) > 1e-7*np.abs(Es).max(); E = Es[m]; Xm = X[m]
    return np.abs((np.exp(-1j*np.pi*Xm[None, :]**2*zgm[:, None]/(lam*f**2))*E[None, :])@np.exp(-2j*np.pi*np.outer(Xm, xc+xgm)/(lam*f)))**2*Iy[:, None]

def fwhm(a, g):
    a = a/a.max(); i = np.argmax(a); h = np.where(a >= 0.5)[0]
    def cross(j0, j1): return np.interp(0.5, [a[j0], a[j1]], [g[j0], g[j1]])
    lo, hi = h[0], h[-1]
    return cross(hi+1, hi) - cross(lo-1, lo) if (lo > 0 and hi < len(a)-1) else float('nan')

def bottom(I):
    iz, ix = np.unravel_index(I.argmax(), I.shape); return float(zg[iz]), float(xg[ix])

MODELS = ['par2D', 'scal', 'vecX', 'vecY']
res = {}
# ---------- 1. ideal static trap ----------
g = sim.gauss.astype(complex); Xo = S.M_post*sim.xi; g = g*(np.abs(Xo) <= RAP)
M0 = maps(g, Xo, 0.0, MODELS); M0['prod'] = prod_map(g, Xo, 0.0)
NORM = {kk: v.max() for kk, v in M0.items()}
res['ideal'] = {kk: dict(fwhm_x_w0=fwhm(v[np.argmax(v.max(1))], xg), fwhm_z_zR=fwhm(v[:, np.argmax(v.max(0))], zg), bottom=bottom(v)) for kk, v in M0.items()}
print('ideal', json.dumps(res['ideal']), flush=True)

# ---------- pupil field of one instant, as in split3d.split_test ----------
def setup_move(T, plain=False, mode='full'):
    D = D_for(S, B, mode, T) if not plain else S.D_full(); tr = Trajectory(S.B_eff(D), T)
    if plain: fn = lambda q: np.zeros_like(q); s = 0.0; fine = False
    else:
        ph, sl = holo_tilted(S, tr, B, x); fn = holo_fn(x, ph); fine = float(np.abs(sl).max()) > 550e3
    cc, S2, sim2, B2 = getsim(KEY, fine)
    if not plain:
        C = []; A = []; V = []
        for tau in taus:
            t = tau*T; Ep = pupil_tilt(sim2, tr, t, fn, B2); I = abs(Ep)**2; F = abs(np.fft.fft(Ep))**2
            th = theta_P(S2, tr.fdev(t)); u0 = np.sin(th)/lam; vx = u0/np.sqrt(1/lam**2-u0**2)
            C.append((I*sim2.xi).sum()/I.sum()); A.append(lam*(F*sim2.u).sum()/F.sum()); V.append(vx)
        C, A, V = map(np.array, (C, A, V)); ss = np.linspace(0, S2.d, 226); s = float(ss[np.argmin([np.abs(C+q*(V+A)).max() for q in ss])])
    def field(t):
        Ep = pupil_tilt(sim2, tr, t, fn, B2); th = theta_P(S2, tr.fdev(t)); u0 = np.sin(th)/lam; vx = u0/np.sqrt(1/lam**2-u0**2)
        u0 = vx/np.sqrt(1+vx**2)/lam; kz0 = np.sqrt(1/lam**2-u0**2); kz = np.sqrt(np.maximum(1/lam**2-(sim2.u+u0)**2, 0))
        Es = np.fft.ifft(np.fft.fft(Ep)*np.exp(2j*np.pi*s*(kz-kz0+sim2.u*vx)))*(np.abs((sim2.xi+s*vx)*S2.M_post) <= RAP)
        n0 = (sim2.NP-sim2.N)//2; F = np.zeros(sim2.NP, complex); F[n0:n0+sim2.N] = Es
        Pw = np.abs(np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F))))**2; xc = (Pw*sim2.xa).sum()/Pw.sum()
        return Es, S2.M_post*(sim2.xi+s*vx), xc
    return field, s

def run_move(name, T, NS, plain=False, mode='full', taus_=None):
    field, s = setup_move(T, plain, mode)
    tt = (np.array(taus_) if taus_ is not None else np.linspace(0, 1, NS))*T
    R = {kk: [] for kk in MODELS+['prod']}; Pk = {kk: [] for kk in MODELS+['prod']}; Bt = {kk: [] for kk in MODELS+['prod']}
    for t in tt:
        Es, X, xc = field(t); M = maps(Es, X, xc, MODELS); M['prod'] = prod_map(Es, X, xc)
        for kk, v in M.items():
            R[kk].append(ratio(v)); Pk[kk].append(v.max()/NORM[kk]); Bt[kk].append(bottom(v))
    out = {kk: dict(side_lobe_max=float(max(R[kk])), peak_min=float(min(Pk[kk])), tau_worst=float(tt[int(np.argmax(R[kk]))]/T),
                    side=[float(v) for v in R[kk]], peak=[float(v) for v in Pk[kk]], bottom=Bt[kk]) for kk in R}
    res[name] = dict(T=T, s=s, **out)
    print(name, {kk: (round(v['side_lobe_max'], 3), round(v['peak_min'], 3)) for kk, v in out.items()}, flush=True)
    json.dump(res, open(os.path.join(HERE, 'paraxial.json'), 'w'), indent=1)

# ---------- 2. plain AOD at mid-move around its 3D-test limit ----------
for T in (4.6e-3, 4.75e-3, 4.87e-3, 4.93e-3, 5.1e-3):
    run_move(f'plain_{T*1e6:.0f}', T, 0, plain=True, taus_=[0.5])
# ---------- 3. corrected moves (40 instants, worst over the move) ----------
run_move('GAEA_limit_352', 352e-6, 25)
run_move('GAEA_op_387', 387.2e-6, 25)
run_move('PLUTO_limit_542', 542e-6, 25)
run_move('test_763', 763e-6, 25)
run_move('true200_108', 108e-6, 25, mode='200')
print('DONE', flush=True)
