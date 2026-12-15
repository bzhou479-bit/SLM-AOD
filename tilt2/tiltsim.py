"""SLM tilted by beta IN THE SCAN PLANE (unfolded: SLM surface z = d + x tan(beta)).
Field carried on lab planes in the co-moving frame (as aodsim model P). The hologram is applied on the
tilted surface with an exact 1D tilted-plane angular-spectrum transform (windowed direct sum).
Checks: beta = 0 reproduces aodsim model P exactly; the round trip without a hologram is exact to 1e-10."""
import numpy as np
import aodsim
from aodsim import System, Trajectory, Sim, make_hologram, holo_fn, theta_P, S_mj

def hit(d, vx, beta):
    xh = d*vx/(1-vx*np.tan(beta)); return xh, d+xh*np.tan(beta)

def pupil_tilt(sim, traj, t, phiS, beta, fast=True):
    LAM = aodsim.LAM; s = sim.s
    X = sim.xi/s.M_pre; fd = traj.fdev(t)
    phi = -(traj.Phi(t-X/s.va)-traj.Phi(t)) - 2*np.pi*fd*X/s.va
    E = sim.gauss*np.exp(1j*phi); th = theta_P(s, fd)
    k0 = 1/LAM; u0 = np.sin(th)/LAM; kz0 = np.sqrt(k0**2-u0**2); vx = u0/kz0
    u = sim.u; kz = np.sqrt(np.maximum(k0**2-(u+u0)**2, 0))
    xh, zh = hit(s.d, vx, beta)
    H = np.exp(2j*np.pi*zh*(kz-kz0+u*vx))
    sgn = np.exp(-2j*np.pi*u*sim.xi[0])
    A = np.fft.fft(E)*H*sgn                         # spectrum, centered convention
    cb, sb = np.cos(beta), np.sin(beta)
    q = (u+u0)*cb + kz*sb - (u0*cb+kz0*sb)
    a = cb - sb*vx                                  # dq/du at u=0
    g2 = q - a*u
    dq = cb - (u+u0)/np.maximum(kz, 1e-30)*sb
    sgrid = sim.xi/a
    if fast:
        # windowed direct transform: keep spectral / spatial samples above 1e-10 of the peak amplitude
        kA = np.nonzero(np.abs(A) > 1e-10*np.abs(A).max())[0]
        Ez = np.fft.ifft(A*np.conj(sgn))
        jE = np.nonzero(np.convolve((np.abs(Ez) > 1e-10*np.abs(Ez).max()).astype(float), np.ones(201), 'same') > 0)[0]
        M = np.exp(2j*np.pi*np.outer(sgrid[jE], q[kA]))
        El = np.zeros(sim.N, complex); El[jE] = (M@A[kA])/sim.N
        El = El*np.exp(1j*phiS(xh/cb + sgrid))
        jM = np.nonzero(np.abs(El) > 1e-10*np.abs(El).max())[0]
        F0 = np.abs(np.fft.fft(El)); kM = np.nonzero(np.convolve((F0 > 1e-10*F0.max()).astype(float), np.ones(129), 'same') > 0)[0]
        M2 = np.exp(-2j*np.pi*np.outer(q[kM], sgrid[jM]))
        A2 = np.zeros(sim.N, complex); A2[kM] = (dq[kM]/a)*(M2@El[jM])
    else:
        M = np.exp(2j*np.pi*np.outer(sgrid, q))
        El = (M@A)/sim.N
        El = El*np.exp(1j*phiS(xh/cb + sgrid))
        A2 = (dq/a)*(M.conj().T@El)
    return np.fft.ifft(A2*np.conj(sgn)*np.conj(H))

def run_tilt(sim, traj, phiS, beta, taus, fast=True):
    out = []
    for tau in taus:
        Ep = pupil_tilt(sim, traj, tau*traj.T, phiS, beta, fast)
        Ip, zp, xp, Iz = sim._focus(Ep); out.append((tau, zp/sim.s.zR, Ip/sim.I_ideal, xp))
    return np.array(out)

def holo_tilted(S, traj, beta, Sx, ntau=4001):
    """Drift-corrected hologram for the tilted SLM, in SLM pixel coordinate Sx (along the surface).
    Local curvature 2pi/(lam (F_P - z_hit)) at the hit point, times a^2 with a = cos(beta) - sin(beta) tan(theta):
    a point at distance s along the surface from the hit point meets the beam at transverse offset a*s."""
    LAM = aodsim.LAM
    t = np.linspace(0, traj.T, ntau); th = theta_P(S, traj.fdev(t)); u0 = np.sin(th)/LAM
    vx = u0/np.sqrt(1/LAM**2-u0**2); xh, zh = hit(S.d, vx, beta); al = traj.alpha(t)
    with np.errstate(divide="ignore"): FP = S.M_pre**2*S.va**2/(LAM*np.maximum(al, 1e-30))
    a = np.cos(beta)-np.sin(beta)*vx                 # beam footprint coordinate per unit SLM coordinate
    c = np.where(al <= 1e-30, 0, (2*np.pi/LAM)/(FP-zh))*a**2
    Sh = xh/np.cos(beta); o = np.argsort(Sh); cS = np.interp(Sx, Sh[o], c[o], left=0, right=0)
    dx = Sx[1]-Sx[0]; i0 = np.argmin(abs(Sx))
    sl = np.concatenate([[0], np.cumsum(.5*(cS[1:]+cS[:-1])*dx)]); sl -= sl[i0]
    ph = np.concatenate([[0], np.cumsum(.5*(sl[1:]+sl[:-1])*dx)]); ph -= ph[i0]
    return ph, sl

def mk(w, lam=1.06e-6, dslm=1.5e-3):
    """Fixed design: beam fills 80% of AOD aperture (6 mm AA, 12 mm G&H), 12 mm at the objective pupil,
    d chosen so the full 30 MHz band sweeps +-6.14 mm on the SLM."""
    aodsim.LAM = lam
    va, A, Daod = (650, 7.5e-3, 6e-3) if w == "AA" else (705, 15e-3, 12e-3)
    Mp = dslm/Daod; Mpost = 12e-3/dslm
    th = lam*30e6/(2*va*Mp)
    return System(w, va=va, A=A, B_full=30e6, M_pre=Mp, M_post=Mpost, d=6.14e-3/np.tan(th), w_slm=dslm/2)
