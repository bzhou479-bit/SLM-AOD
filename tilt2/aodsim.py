"""1D diffraction simulator for SLM-corrected AOD tweezer transport (Option A).

Coordinates: xi = pupil / SLM-plane coordinate (SLM scale, m). AOD coordinate X = xi / M_pre.
Model 'R' (report model): pupil = Gaussian * exp(i[phi_AOD + phi_A(x_c + xi)]), no drift.
Model 'P' (physical):    pivot plane P --(drift d)--> SLM (phi_A) --(drift -d)--> pupil conjugate,
                          exact angular-spectrum propagation in the frame co-moving with the beam.
Focus: paraxial Fresnel/Debye through objective f_obj with pupil coordinate X = M_post * xi.
"""
import numpy as np
from dataclasses import dataclass, field

LAM = 0.912e-6


@dataclass
class System:
    name: str
    va: float          # acoustic velocity (m/s)
    A: float           # AOD active aperture (m)
    B_full: float      # usable RF bandwidth at 1064 nm (Hz)
    M_pre: float       # AOD -> P lateral magnification
    M_post: float      # P -> objective pupil magnification
    d: float           # drift P -> SLM (m)
    f_obj: float = 14.36e-3
    w_slm: float = 1.0e-3   # 1/e amplitude half-width at P/SLM
    clip: bool = False       # hard AOD aperture clip

    @property
    def NA(self):
        return self.w_slm * self.M_post / self.f_obj

    @property
    def w0(self):
        return LAM / (np.pi * self.NA)

    @property
    def zR(self):
        return np.pi * self.w0**2 / LAM

    def B_eff(self, D):
        return D * self.va * self.M_pre * self.M_post / (LAM * self.f_obj)

    def D_full(self):
        return LAM * self.B_full * self.f_obj / (self.va * self.M_pre * self.M_post)


def S_mj(tau):
    tau = np.clip(tau, 0, 1)
    return 10 * tau**3 - 15 * tau**4 + 6 * tau**5


def S_int(tau):
    """integral of S_mj from 0 to tau (tau may exceed [0,1]; S=0 before, 1 after)."""
    t = np.clip(tau, 0, 1)
    I = 2.5 * t**4 - 3 * t**5 + t**6
    return I + np.where(tau > 1, tau - 1, 0.0)


class Trajectory:
    """RF frequency f(t) - fc = B (S(t/T) - 1/2) [+ optional perturbation df(tau)]."""

    def __init__(self, B, T, df_coeffs=None, Nf=0):
        self.B, self.T = B, T
        self.c = np.zeros(2 * Nf) if df_coeffs is None else np.asarray(df_coeffs)
        self.Nf = len(self.c) // 2

    def _pert(self, tau, deriv=0, integ=False):
        # df(tau) = sum_k sin^2(pi tau) [a_k sin(k pi tau) + b_k cos(k pi tau)], k=1..Nf  (Hz)
        if self.Nf == 0:
            return np.zeros_like(tau)
        tt = np.clip(tau, 0, 1)
        if integ:
            # numeric cumulative integral on fine grid, interpolated
            g = np.linspace(0, 1, 4001)
            v = self._pert(g)
            cum = np.concatenate([[0], np.cumsum(0.5 * (v[1:] + v[:-1]) * np.diff(g))])
            return np.interp(tt, g, cum) + np.where(tau > 1, 0.0, 0.0)
        out = np.zeros_like(tt)
        s2 = np.sin(np.pi * tt) ** 2
        for k in range(1, self.Nf + 1):
            a, b = self.c[2 * (k - 1)], self.c[2 * (k - 1) + 1]
            out = out + s2 * (a * np.sin(k * np.pi * tt) + b * np.cos(k * np.pi * tt))
        return out

    def fdev(self, t):
        tau = t / self.T
        return self.B * (S_mj(tau) - 0.5) + self._pert(tau)

    def Phi(self, s):
        """2*pi * integral_0^s (f - fc) ds'  (handles s<0 and s>T)."""
        tau = s / self.T
        base = self.B * self.T * (S_int(tau) - 0.5 * tau)
        base = np.where(tau < 0, -0.5 * self.B * s, base)
        pert = self.T * self._pert(tau, integ=True)
        return 2 * np.pi * (base + pert)

    def alpha(self, t, h=None):
        h = h or self.T * 1e-5
        return (self.fdev(t + h) - self.fdev(t - h)) / (2 * h)


def theta_P(sys, fdev):
    return LAM * fdev / (sys.va * sys.M_pre)


def make_hologram(sys, traj, x, mode="A", ntau=4001):
    """Option A static hologram on grid x (SLM coords).
    mode 'A': phi'' = +2 pi alpha / (M^2 va^2)   (report, curvature at P)
    mode 'Aprop': phi'' = (2 pi/lam) / (F_P - d),  F_P = M^2 va^2 /(lam alpha)  (curvature at SLM)
    BC: phi(0)=phi'(0)=0."""
    t = np.linspace(0, traj.T, ntau)
    xc = sys.d * np.tan(theta_P(sys, traj.fdev(t)))
    al = traj.alpha(t)
    if mode == "A":
        curv = 2 * np.pi * al / (sys.M_pre**2 * sys.va**2)
    else:
        with np.errstate(divide="ignore"):
            FP = sys.M_pre**2 * sys.va**2 / (LAM * np.maximum(al, 1e-30))
        curv = (2 * np.pi / LAM) / (FP - sys.d)
        curv = np.where(al <= 1e-30, 0.0, curv)
    order = np.argsort(xc)
    c_of_x = np.interp(x, xc[order], curv[order], left=0.0, right=0.0)
    dx = x[1] - x[0]
    i0 = np.argmin(np.abs(x))
    slope = np.concatenate([[0], np.cumsum(0.5 * (c_of_x[1:] + c_of_x[:-1]) * dx)])
    slope -= slope[i0]
    phi = np.concatenate([[0], np.cumsum(0.5 * (slope[1:] + slope[:-1]) * dx)])
    phi -= phi[i0]
    return phi, slope, c_of_x


class Sim:
    def __init__(self, sys, N=2048, dx=4e-6, pad=8, zspan=12, nz=121):
        self.s = sys
        self.N, self.dx = N, dx
        self.xi = (np.arange(N) - N // 2) * dx
        self.u = np.fft.fftfreq(N, dx)
        self.pad = pad
        self.z = np.linspace(-zspan, zspan, nz) * sys.zR
        NP = N * pad
        self.NP = NP
        # pupil coordinate at objective
        Xo = sys.M_post * self.xi
        self.defocus = np.exp(-1j * np.pi * Xo[None, :] ** 2 * self.z[:, None] / (LAM * sys.f_obj**2))
        ua = np.fft.fftshift(np.fft.fftfreq(NP, sys.M_post * dx))
        self.xa = ua * LAM * sys.f_obj
        self.gauss = np.exp(-(self.xi / sys.w_slm) ** 2)
        if sys.clip:
            self.gauss = self.gauss * (np.abs(self.xi) <= sys.A * sys.M_pre / 2)
        self.I_ideal = self._focus(self.gauss)[0]

    def _focus(self, Ep):
        F = np.zeros((len(self.z), self.NP), complex)
        n0 = (self.NP - self.N) // 2
        F[:, n0:n0 + self.N] = Ep[None, :] * self.defocus
        Ef = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F, axes=1), axis=1), axes=1)
        I = np.abs(Ef) ** 2
        k = np.unravel_index(np.argmax(I), I.shape)
        iz, ix = k
        # parabolic refinement in z and x
        def para(a, i, grid):
            if 0 < i < len(a) - 1:
                y0, y1, y2 = a[i - 1], a[i], a[i + 1]
                den = y0 - 2 * y1 + y2
                dlt = 0.5 * (y0 - y2) / den if den != 0 else 0
                return grid[i] + dlt * (grid[1] - grid[0]), y1 - 0.25 * (y0 - y2) * dlt
            return grid[i], a[i]
        zp, Ipz = para(I[:, ix], iz, self.z)
        xp, Ipx = para(I[iz, :], ix, self.xa)
        if getattr(self, 'refine', False):
            # second pass: fine z grid around the coarse peak, column window around ix
            dz = self.z[1] - self.z[0]
            zf = np.linspace(self.z[iz] - 2 * dz, self.z[iz] + 2 * dz, 41)
            Xo = self.s.M_post * self.xi
            dfz = np.exp(-1j * np.pi * Xo[None, :] ** 2 * zf[:, None] / (LAM * self.s.f_obj**2))
            F2 = np.zeros((len(zf), self.NP), complex)
            n0 = (self.NP - self.N) // 2
            F2[:, n0:n0 + self.N] = Ep[None, :] * dfz
            E2 = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(F2, axes=1), axis=1), axes=1)
            I2 = np.abs(E2) ** 2
            k2 = np.unravel_index(np.argmax(I2), I2.shape)
            zp, Ipz = para(I2[:, k2[1]], k2[0], zf)
            xp, Ipx = para(I2[k2[0], :], k2[1], self.xa)
        return max(Ipz, Ipx), zp, xp, I[:, ix]

    def pupil(self, traj, t, phiA_fn, model):
        s = self.s
        X = self.xi / s.M_pre
        fd = traj.fdev(t)
        # exact AOD phase with commanded tilt removed
        phi = -(traj.Phi(t - X / s.va) - traj.Phi(t)) - 2 * np.pi * fd * X / s.va
        E = self.gauss * np.exp(1j * phi)
        th = np.arctan(theta_P(s, fd)) if False else theta_P(s, fd)
        if model == "R":
            xc = s.d * np.tan(th)
            return E * np.exp(1j * phiA_fn(xc + self.xi))
        # model P: exact ASM in co-moving frame
        k0 = 1 / LAM
        u0 = np.sin(th) / LAM
        kz0 = np.sqrt(k0**2 - u0**2)
        kz = np.sqrt(np.maximum(k0**2 - (self.u + u0) ** 2, 0))
        vx = u0 / kz0  # tan(theta)
        H = np.exp(2j * np.pi * s.d * (kz - kz0 + self.u * vx))
        xc = s.d * vx
        Es = np.fft.ifft(np.fft.fft(E) * H)
        Es = Es * np.exp(1j * phiA_fn(xc + self.xi))
        Ep = np.fft.ifft(np.fft.fft(Es) * np.conj(H))
        return Ep

    def run(self, traj, phiA_fn, model, taus):
        out = []
        for tau in taus:
            Ep = self.pupil(traj, tau * traj.T, phiA_fn, model)
            Ip, zp, xp, Iz = self._focus(Ep)
            # count axial lobes above 30% of max
            a = Iz / Iz.max()
            pk = [i for i in range(1, len(a) - 1) if a[i] > a[i - 1] and a[i] >= a[i + 1] and a[i] > 0.3]
            # merge peaks not separated by a dip below 0.9*min(peak) -> use simple separation criterion
            lobes = 0
            last = None
            for i in pk:
                if last is None:
                    lobes += 1; last = i; continue
                dip = a[last:i + 1].min()
                if dip < 0.9 * min(a[last], a[i]):
                    lobes += 1
                last = i if a[i] > a[last] else last
            out.append((tau, zp / self.s.zR, Ip / self.I_ideal, xp, lobes))
        return np.array(out)


def holo_fn(x, phi):
    return lambda q: np.interp(q, x, phi)
