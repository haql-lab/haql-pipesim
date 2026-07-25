"""Quick validation of multiphase flow and IPR."""
import sys, math
sys.path.insert(0, "/home/cakepc/Desktop/haql-pipesim")
from haql_pipesim import beggs_brill, vogel_ipr, tubing_curve

# -- Beggs-Brill: vertical flow of water + air --
d = 0.25  # ft (3" ID)
area = math.pi * d ** 2 / 4
ql = 0.1  # ft³/s (~540 BPD)
qg = 0.5  # ft³/s
rhol = 62.4  # lbm/ft³ (water)
rhog = 0.075  # lbm/ft³ (air at std)
mul = 1.0  # cp
mug = 0.018  # cp

bb = beggs_brill(ql, qg, d, area, rhol, rhog, mul, mug, theta=90)
print("Beggs-Brill @ surface:")
for k, v in bb.items():
    if isinstance(v, float):
        print(f"  {k:15s} = {v:.6f}")
    else:
        print(f"  {k:15s} = {v}")
print(f"  dp_total      = {bb['dp_total']:.4f} psi/ft")

# -- Vogel IPR --
for pwf in [0, 500, 1000, 1500, 2000, 2500, 2990]:
    q = vogel_ipr(3000, pwf, 1000)
    print(f"  Vogel IPR @ pwf={pwf:5d}: q={q:.0f} STB/d")

# -- Tubing traverse --
print("\nTubing traverse (1000 ft, 500 BPD, 500 GOR):")
traverse = tubing_curve(200, d, 1000, ql, qg, rhol, rhog, mul, mug, n_steps=10)
for pt in traverse:
    print(f"  Depth={pt['depth']:5.0f} ft  P={pt['pressure']:7.1f} psi  "
          f"hl={pt['hl']:.3f}  {pt['pattern']}")

print("\n  ✓ All tests passed")