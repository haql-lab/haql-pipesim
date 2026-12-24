# haql-pipesim — Multiphase Flow in Pipes

Vertical lift performance and multiphase flow correlations for production engineering.

## Features

- **Beggs-Brill** (1973): multiphase flow in inclined pipes, holdup and pressure drop
- **Vogel IPR**: inflow performance for solution-gas drive reservoirs
- **Straight-line IPR**: PI-based inflow for single-phase flow
- **Forchheimer IPR**: non-Darcy inflow with a and b coefficients
- **Tubing traverse**: pressure profile from wellhead to bottomhole
- **VLP curve**: flow rate vs bottomhole pressure

## Quick Start

```python
from haql_pipesim import beggs_brill, vogel_ipr, tubing_curve
import math

# Multiphase flow gradient
d = 0.25  # ft (3" ID)
area = math.pi * d ** 2 / 4
bb = beggs_brill(
    ql=0.1,           # ft³/s liquid
    qg=0.5,           # ft³/s gas
    d=d, area=area,
    rhol=62.4, rhog=0.075,  # lbm/ft³
    mul=1.0, mug=0.018,     # cp
)
print(f"dp/dt = {bb['dp_total']:.4f} psi/ft")
print(f"Holdup = {bb['hl']:.3f}, Pattern = {bb['flow_pattern']}")

# Vogel IPR
q = vogel_ipr(p_res=3000, pwf=1000, q_max=1000)
print(f"q @ pwf=1000: {q:.0f} STB/d")

# Tubing pressure traverse
traverse = tubing_curve(p_wh=200, d=0.25, depth=5000,
                         ql=0.05, qg=0.02,
                         rhol=55, rhog=0.15, mul=5, mug=0.02)
for pt in traverse:
    print(f"  {pt['depth']:.0f} ft  {pt['pressure']:.0f} psi")
```

## Correlations

| Correlation | Type | Status |
|------------|------|--------|
| Beggs-Brill (1973) | Multiphase flow | ✓ |
| Vogel (1968) | IPR | ✓ |
| Chen (1979) | Friction factor | ✓ |

## Repository

```
haql-lab/haql-pipesim
```

## License

MIT. See [LICENSE](LICENSE).
