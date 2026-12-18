"""Quick start: evaluate one move of the 912 nm setup (G&H AODF 4085, 2 mm SLM beam, SLM at 20 deg, full 30 MHz band).
Usage:  python run_example.py [T_us]      (default 763 us, the test move; ~1 min on one core)
Prints the worst focus shift, minimum depth, endpoint SLM efficiency, P* offset, pupil walk and true atom distance."""
import os, sys
ROOT = os.path.dirname(os.path.abspath(__file__))
T_us = float(sys.argv[1]) if len(sys.argv) > 1 else 763.0
sys.argv = ['x']
os.chdir(os.path.join(ROOT,'core','audit'))
__file__ = os.path.join(ROOT,'core','audit', 'prac.py')          # so prac.py finds the core folder
exec(open('prac.py').read().split("out={}")[0])

S, sim, B = build(CFG["GH_912_2.0_b20"]); effT.B = B
D = S.D_full(); T = T_us * 1e-6
v_plain = 2 * S.zR * S.M_pre * S.M_post * S.va / (1.875 * S.f_obj)
print(f"d = {S.d*1e3:.1f} mm, w0 = {S.w0*1e6:.3f} um, zR = {S.zR*1e6:.3f} um, AOD sweep = {D*1e6:.0f} um")
print(f"plain-AOD limit (2 zR, closed form): {v_plain:.3f} m/s")
m = met(S, sim, B, D, T)
print(f"T = {T_us:.0f} us: worst |z| = {m['z']:.2f} zR, min depth = {m['Imin']:.2f}, endpoint eta = {m['eta']:.2f}, "
      f"max slope = {m['slope']:.0f} rad/mm")
print(f"P* offset s = {m['s']*1e3:.1f} mm (first T2 lens {47.5+m['s']*1e3:.1f} mm from the SLM), walk = {m['walk']*1e3:.2f} mm")
print(f"true atom distance = {m['Dtrue']*1e6:.0f} um, average speed = {m['Dtrue']/T:.3f} m/s, passes: {not m['fails']} {m['fails']}")
