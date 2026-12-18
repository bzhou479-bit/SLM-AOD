## Numerical methods, step by step

<i>How each quantity on the project pages is computed: what is discretized, which algorithm is used, the grid and step sizes, and how the result was checked. Values are for the setup model (G&H 4085, 2 mm SLM beam, SLM at 20°, 912 nm) unless noted. File names refer to the GitHub repository.</i>

### 1 · RF trajectory and the exact AOD phase

- <b>RF trajectory.</b> Min-jerk $f(t) - f_c = B[S(\tau) - \tfrac12]$ with $S = 10\tau^3 - 15\tau^4 + 6\tau^5$; the phase integral $\Phi(t) = 2\pi\int_0^t (f - f_c)\,dt'$ is taken in closed form ($2.5\tau^4 - 3\tau^5 + \tau^6$), continued as a constant frequency before and after the move. The RF designed for a min-jerk atom (step 11) is tabulated on 401 points in τ and represented by a cubic spline; $\Phi$ uses the spline's analytic antiderivative and α = df/dt its analytic derivative, so no finite differences enter the AOD phase.
- <b>AOD phase, no Taylor expansion.</b> The sound at crystal position $X$ was launched $X/v_a$ earlier, so the imprinted phase is $\varphi(X,t) = -[\Phi(t - X/v_a) - \Phi(t)] - 2\pi\Delta f(t)\,X/v_a$ (the last term removes the commanded tilt; the beam's direction is carried separately as the carrier angle θ). This contains the cylindrical lens (∝ α), coma (∝ dα/dt) and all higher orders exactly, including the 17 µs acoustic transit across the 12 mm beam.
- <b>Input beam.</b> Gaussian, 1/e² diameter 12 mm in the AOD, written at the pivot plane P on the SLM scale (2 mm). No hard clip at the 15 mm aperture, except in the "AOD clip" checks.

### 2 · Static hologram

- <b>Time → position map.</b> On 4001 time samples, the chief ray leaves P at $\theta(t) = \lambda\Delta f(t)/(v_aM_{pre})$ and hits the tilted SLM at $x_h = d\tan\theta/(1 - \tan\theta\tan\beta)$, $z_h = d + x_h\tan\beta$; pixel coordinate along the surface $S_h = x_h/\cos\beta$.
- <b>Required curvature at that moment.</b> $\varphi''(S_h) = a^2\cdot 2\pi/[\lambda(F_P - z_h)]$, with $F_P = M_{pre}^2v_a^2/(\lambda\alpha)$ the AOD lens at P, $F_P - z_h$ its value after the local drift, and $a = \cos\beta - \sin\beta\tan\theta$ the stretch from the transverse to the surface coordinate. Zero where α = 0.
- <b>Re-indexing and integration.</b> Because the move is monotonic, $\varphi''$ is re-indexed by $S_h$ (linear interpolation onto a 2 µm grid over ±9 mm; zero outside the sweep) and integrated twice with the trapezoid rule, with $\varphi(0) = \varphi'(0) = 0$ at the panel center. Outside the sweep the slope stays constant: this is the endpoint prism that shifts the move ends.
- <b>On the SLM.</b> The phase is applied continuous (unwrapped, unpixelated). Pixels and fringing enter only through the efficiency (step 7) and the Nyquist check (step 8); a pixelated, LC-smoothed check is in SLM selection 8.4.

### 3 · Propagation P → tilted SLM → back

- <b>Grid.</b> One transverse axis (the scan axis), N = 4096 samples at 4 µm (16 mm window) at the plane P. When the hologram slope exceeds 550 rad/mm the run switches to N = 8192 at 2 µm, because steeper slopes alias on the 4 µm grid (checked: both grids give the same side lobe and peak at 629 rad/mm).
- <b>Co-moving angular spectrum.</b> The field is propagated in a frame that follows the beam: with carrier $u_0 = \sin\theta/\lambda$, the kernel $H(u) = \exp\{2\pi i z[k_z(u+u_0) - k_{z0} + u\tan\theta]\}$ is the exact (non-paraxial) angular-spectrum propagator with the common phase and the lateral walk-off $z\tan\theta$ removed, so the 2 mm beam stays centered while it sweeps 15 mm across the SLM. FFT-based, one forward and one inverse transform per propagation.
- <b>Onto the tilted surface.</b> The field is first propagated to the lab plane through the hit point ($z = z_h$). On the tilted surface each plane-wave component $u$ has the phase rate $q(u) = (u+u_0)\cos\beta + k_z\sin\beta - q_0$ along the surface coordinate $s$. The surface field $E(s_j) = \sum_u A(u)e^{2\pi i q(u)s_j}$ is a non-uniform DFT, evaluated as a direct matrix sum on samples $s_j = \xi_j/a$. Only spectrum and field samples above $10^{-10}$ of their maxima are kept (windowed sum). The hologram $\varphi(S_h + s)$ multiplies $E(s)$, the inverse sum (with the Jacobian $q'(u)/a$) returns to the plane, and $H^*$ propagates back to the plane conjugate to P.
- <b>Checks.</b> At β = 0 it reproduces the flat-SLM model to all printed digits. A round trip without hologram returns the input to $10^{-10}$. The windowed sum agrees with the full matrix transform to $10^{-10}$.

### 4 · Relay to the objective and the choice of P\*

- <b>Ideal T2.</b> T2 is treated as a perfect ×6 imaging system of the plane P\*, a distance s from P toward the SLM: the field is propagated from P by s with the same co-moving kernel. The back-aperture coordinate is the lab coordinate $X = M_{post}(\xi + s\tan\theta)$, i.e. it includes the residual beam walk. The 20 mm entrance pupil is a hard aperture $|X| \le 10$ mm. (Real-lens effects are added in step 13.)
- <b>Choosing s.</b> For each of 41 instants the beam's position $C(\tau)$ (power centroid at P) and direction (carrier $\tan\theta$ plus the spectral centroid $\lambda\langle u\rangle$) give its position at the plane s as $C + s(\tan\theta + \lambda\langle u\rangle)$. s is the value on a 226-point grid from 0 to d (0.23 mm steps) that minimizes the largest walk over the move (minimax). This is P\* for that hologram.

### 5 · The 3D trap at the atoms

- <b>Scan axis (x–z).</b> Paraxial Debye–Fresnel focusing through a thin objective (f = 14.36 mm), evaluated as an explicit DFT matrix product rather than an FFT, so the output grid can be chosen freely:

$$
J_x(z,x) = \Big|\sum_{X} E(X)\,e^{-i\pi X^2 z/(\lambda f^2)}\,e^{-2\pi i X x/(\lambda f)}\Big|^2
$$

on 241 × 241 points: z over ±6 $z_R$ and x over ±6 $w_0$, both in 0.05 steps. Pupil samples below $10^{-7}$ of the maximum are dropped. The x window is centered on the spot's power centroid, found from an 8× zero-padded FFT of the same pupil field.
- <b>Static axis (y).</b> The Y tone is static and the hologram is 1D, so the y pupil is an ideal Gaussian. Its on-axis intensity factor $1/\sqrt{1 + (z/z_R)^2}$ multiplies $J_x$: $I_{3D}(x, y{=}0, z) = J_x(z,x)/\sqrt{1+(z/z_R)^2}$. This separable form is exact for a rectangular aperture. For the real circular aperture it was checked against the full 2D pupil (Y-line code, step 12): peaks 0.427 / 0.434 and side lobes 0.138 / 0.138 at the same instants.
- <b>Normalization.</b> The same calculation for the undeflected input Gaussian gives the ideal static trap $J_0$; "peak" and "depth" are $\max I_{3D}/\max J_0$ at the same laser power.
- <b>Time sampling.</b> 160 instants uniform in t over the move (120 in the tolerance runs, 100 in the real-lens runs).

### 6 · Deciding whether the trap is split

- <b>Local maxima.</b> 3 × 3 maximum filter on the 241 × 241 map, keeping maxima above 5% of the peak and away from the window edge.
- <b>Saddle between two maxima.</b> For each of the five largest secondary maxima, the level c at which it stops being connected to the main maximum is found by bisection (30 steps): label the 8-connected components of the set $\{I \ge c\}$ and test whether both maxima carry the same label. That c is the saddle (the barrier between the two wells).
- <b>Rule.</b> A secondary maximum counts if its dip below it, (maximum − saddle), is ≥ 1% of the main peak; shallower dips are aperture ripple. The "side lobe" is the largest counted secondary maximum over the main. The trap is split if it reaches 0.5 at any instant, and missing if the peak falls below 0.2 of ideal. Verdicts do not change for dip thresholds of 0.5–2%.
- <b>Plain-AOD calibration.</b> The same test on the AOD alone, by bisection in T between 4.5 and 5.0 ms (3 steps): split at 4.87 ms, single at 4.93 ms. That corresponds to a scan-axis line-focus offset of 2.59 $z_R$. Other designs' plain limits follow from the closed form scaled to this offset, and were spot-checked at ±5% of the predicted T.

### 7 · SLM efficiency at the move ends

- <b>Local model.</b> Efron's fringing model on the pixel coordinate: $\eta(S) = [1 - \Delta X\,|\varphi'(S)|/2\pi]^2$, i.e. $(1 - \Delta X/\Lambda)^2$ with the local period $\Lambda = 2\pi/|\varphi'|$, clipped to [0, 1], on a 1 µm grid along the surface.
- <b>ΔX.</b> Flyback width (10 µm PLUTO-2.1 assumed; 4 µm GAEA-2.1 design value) plus the LC walk-off at the local angle of incidence β + θ(S): two passes through the LC layer (n = 1.6), scaled from 0.6 µm at 10°.
- <b>Beam average.</b> At each of 41 instants η(S) is averaged over the beam's intensity footprint, a Gaussian of 1/e² half-width $w_{SLM}\cos\theta/\cos(\beta+\theta)$ along the surface, centered on the hit point. The rule uses the minimum over the move (≥ 0.2; the move ends set it).
- <b>Check.</b> A pixel staircase smoothed by an LC kernel calibrated to the same ΔX reproduces the Efron η within 0.015 for ΔX = 10–14 µm at 2–12 pixels per period.

### 8 · Pixel Nyquist limit

The largest hologram slope along the surface must satisfy $|\varphi'|_{max} \le \pi/p$: 393 rad/mm (8 µm) and 840 rad/mm (3.74 µm).

### 9 · Speed limits

- <b>SLM rules (7, 8).</b> Starting at 3× a reference time, T is lowered in 10% steps until the rule fails, then refined by 25 geometric bisection steps.
- <b>Trap rule (6).</b> The 3D test is run at the SLM limits and at a ladder of shorter and longer times (bisection where it changes). The trap limit is the shortest tested T above which nothing fails. When the neighbor fails by depth only, the T where the peak crosses 0.2 is interpolated in log–log.
- <b>Practical limit.</b> The slowest of the three. Operating points run 10% slower (1.1 × T).
- <b>True atom distance.</b> AOD sweep plus the two endpoint shifts from the hologram's edge slopes, $\Delta x = (\varphi'_{max} - \varphi'_{min})\lambda f_{obj}/(2\pi M_{post})$. This is scaled by 1.03, an empirical factor matched to the simulated endpoint spot positions, with which it agrees within ≈3% at the limits. For true 200 µm moves the AOD sweep is found by bisection (30 steps) so that sweep + shifts = 200 µm, at every T.

### 10 · Tolerances

One error at a time, hologram fixed to the nominal design. The errors are the L3 position (s), hologram registration on the SLM (the hologram function shifted), and drift d (the SLM moved). Each is stepped outward in growing steps, each sign separately, until the 3D test fails. The tolerance is the last passing step. Each step is a full 3D trap test with 120 instants.

### 11 · RF shaped for a min-jerk atom

- <b>Atom position from the field.</b> At each of 121 instants the trap position is $x = f_{obj}(\tan\theta + \lambda\langle u\rangle)/M_{post}$, where ⟨u⟩ is the spectral centroid of the pupil field (its mean direction).
- <b>Fixed-point iteration.</b> The hologram depends on the whole chirp profile, so the map x = G(f) is recomputed every pass: RF f\_k(t) → hologram\_k → simulated G\_k(f), a monotonic cubic spline → new RF $f_{k+1}(t) = G_k^{-1}(X_{mj}(t))$ by inverting the spline on 4001 points. The first two steps are damped (50% mixing). It stops after 8 passes or when the largest deviation from min-jerk is below 2 nm, typically 6 passes to 0.01–0.04 µm.
- <b>Smooth form.</b> The result is fitted as min-jerk + $\sin^2(\pi\tau)\sum_{k=1}^{10}a_k\sin(k\pi\tau)$ (residual ≤ 0.1 µm). This form is what the hologram, the limits and the AWG use.

### 12 · Static Y line (many rows)

- <b>2D pupil.</b> Here the full 2D pupil is used: the scan-axis field $E_x(X,t)$ from steps 1–4 times a Gaussian in the y pupil coordinate η, centered at the row's offset $D_y$, inside the circular 20 mm aperture. η is sampled on 161 points. The circle is handled by grouping the X samples into 0.25 mm bins of |X| and truncating the η sum at $\sqrt{R^2 - X^2}$ for each bin.
- <b>Trap.</b> 3D intensity on z × y × x = 61 × 51 × 51 points (±6 $z_R$, ±5 $w_0$), with the same split test and depth as steps 5–6 per row.
- <b>Field lens.</b> The trap depends on the row only through $D_y$, so the field-lens variants are interpolated in $D_y$ from the per-row results.

### 13 · Real relay lenses (review 4.3c)

- <b>Ray trace.</b> Exact 3D ray trace through spherical surfaces: ray–sphere intersection and vector Snell's law. Glass indices from the Sellmeier formulas (N-LAK22, N-SF6HT) at 912 nm; Thorlabs catalog radii for the AC508-100-B (flint thickness assumed 2 mm); L4 is the same form scaled ×6.
- <b>Stop.</b> The stop is at the paraxial front focal plane (P\*), found by bisection on the exit angle of a near-axis chief ray.
- <b>Per field angle.</b> For each chief-ray angle (0–0.25 rad, 26 points) the code records three things. First, the chief ray's landing point on the objective pupil (the pupil aberration). Second, the tangential and sagittal best foci: a 41-ray fan across the 2 mm beam in each plane is traced, and the focus is the plane of minimum rms spread, searched on a 20 001-plane grid. Third, both foci are converted to the atoms with the longitudinal magnification $(f_{obj}/f_4)^2$.
- <b>In the 3D test.</b> Per instant the tables shift the pupil coordinate by the landing error, add the x focus shift as an extra defocus phase on the scan-axis pupil, and move the static-axis focus by the y shift in $1/\sqrt{1+((z-\Delta z_y)/z_R)^2}$. s is re-optimized with the lens walk included.

### 14 · Atom dynamics (heating and loss)

- <b>Potential maps.</b> The 2D (x, z) intensity of the moving trap (steps 1–5) on 101 × 81 points over ±5 $z_R$ × ±4 $w_0$ (±7 × ±7 for the wide-window check). One map every max(1.5 µs, T/500) from 20 µs before to 20 µs after the move. Each map is in the frame of the spot's centroid and multiplied by the static-axis factor. It is normalized to the waiting trap's peak, so the waiting depth $U_w$ is fixed, as if the RF power were set to restore it.
- <b>Equations of motion.</b> Classical Cs atom in that moving frame: $\ddot{\mathbf r} = -\nabla V/m - \ddot x_{frame}\,\hat x$. The fictitious force uses the AOD sweep's acceleration (analytic for min-jerk; spline second derivative for the designed RF) plus the centroid's acceleration (spline). The potential between grid points is a bicubic spline per map, linear in time between maps.
- <b>Integrator.</b> Classical RK4 with a 20 ns step. The atom starts at rest at the bottom of the waiting trap, found by a BFGS minimum search on the spline. The run continues for a 150 µs hold after the move.
- <b>Readout.</b> Energy above the final trap bottom, $E = \tfrac12 m v^2 + U_w[J_{max} - J(\mathbf r)]$. The atom counts as lost if it leaves the map window (0.2 grid units margin). This is scanned over $U_w$ = 0.3–3 mK in 0.02 mK steps, and the worst value over a depth range is reported, because the heating is resonant in depth.
- <b>Trap shape.</b> Waiting-trap frequencies come from the eigenvalues of the finite-difference Hessian at the bottom, relative to an ideal Gaussian trap of the same depth. The trap-bottom path comes from a Nelder–Mead minimum search on each map.
- <b>Checks.</b> A static potential gives 0.0 µK. Halving the step changes nothing. The wide window gives the same loss thresholds.

### 15 · SLM vendor data (binary gratings, SLM page 8.6a)

- <b>Model.</b> Binary 0 / φ(g) pattern with N-pixel period, sampled at 32 points per pixel and smoothed by a periodic Gaussian LC kernel (circular convolution by FFT, including the kernel's periodic images). The zeroth order is $q + (1-q)|\langle e^{i\varphi}\rangle|^2$, where q is the unmodulated light, adding in power. The LUT φ(g) is cubic in g.
- <b>Fit.</b> Non-linear least squares (trust region, scipy <code>least_squares</code>) of all five periods at once, using every third digitized point, with six free parameters (σ, q, scale, three LUT coefficients). Uncertainties come from the Jacobian covariance.
- <b>Flyback width.</b> ΔX is the Efron width that gives the same blazed first-order efficiency as the fitted kernel, computed on a 0.01 µm grid: 3.1 µm when matched at a 40-pixel period, 3.4–3.6 µm when matched at 2–4 pixel periods.
