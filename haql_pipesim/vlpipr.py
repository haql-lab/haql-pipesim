"""VLP (Vertical Lift Performance) and IPR (Inflow Performance Relationship) curves."""
import math


def vogel_ipr(p_res: float, pwf: float, q_max: float) -> float:
    """Vogel's IPR for solution-gas drive reservoirs.

    Args:
        p_res: Reservoir pressure (psia)
        pwf: Flowing bottomhole pressure (psia)
        q_max: Absolute open flow (AOF), STB/d at pwf=0

    Returns: Flow rate at given pwf (STB/d)
    """
    if pwf >= p_res:
        return 0.0
    ratio = pwf / p_res
    return q_max * (1 - 0.2 * ratio - 0.8 * ratio ** 2)


def straight_line_ipr(p_res: float, pwf: float, pi: float) -> float:
    """Straight-line IPR for single-phase flow (PI method).

    q = PI * (p_res - pwf)
    """
    if pwf >= p_res:
        return 0.0
    return pi * (p_res - pwf)


def forchheimer_ipr(p_res: float, pwf: float, a: float, b: float) -> float:
    """Forchheimer IPR (non-Darcy). a*p_res^2 - a*pwf^2 = a*q + b*q^2.

    Simplified: p_res^2 - pwf^2 = a*q + b*q^2
    """
    if pwf >= p_res:
        return 0.0
    delta = a ** 2 + 4 * b * (p_res ** 2 - pwf ** 2)
    if delta < 0:
        return 0.0
    return (-a + math.sqrt(delta)) / (2 * b)


def tubing_curve(p_wh: float, d: float, depth: float,
                 ql: float, qg: float, rhol: float, rhog: float,
                 mul: float, mug: float, n_steps: int = 20) -> list[dict]:
    """Compute tubing pressure traverse using Beggs-Brill.

    Starts from wellhead, steps down to bottomhole.
    Returns list of pressure/depth points.
    """
    from .multiphase import beggs_brill, dp_gravity, dp_friction

    area = math.pi * d ** 2 / 4
    dz = depth / n_steps

    results = []
    p = p_wh
    z = 0.0

    for _ in range(n_steps):
        # Estimate fluid properties at current P, T
        bb = beggs_brill(ql, qg, d, area, rhol, rhog, mul, mug, theta=90)

        # Pressure change over dz
        dp = bb["dp_total"] * dz
        p += dp
        z += dz

        results.append({"depth": z, "pressure": p, "hl": bb["hl"],
                        "pattern": bb["flow_pattern"],
                        "dp_total": bb["dp_total"]})

    return results


def vlp_curve(p_wh: float, d: float, depth: float,
              rhol: float, rhog: float, mul: float, mug: float,
              wct: float = 0.0, gor: float = 500,
              rates: list[float] = None) -> dict[float, float]:
    """Generate VLP curve: flow rate → bottomhole pressure.

    Returns dict of {rate: pwf}.
    """
    if rates is None:
        rates = [100, 200, 500, 1000, 2000, 3000, 5000]

    vlp = {}
    area = math.pi * d ** 2 / 4

    for q_liq in rates:
        ql_bpd = q_liq * (1 - wct)  # oil rate
        qw_bpd = q_liq * wct  # water rate
        # ql_ft3s = ql_bpd * 5.615 / 86400
        ql_ft3s = ql_bpd * 6.498e-5  # bbl/d to ft³/s
        qg_scf = q_liq * gor  # SCF/d
        # qg at in-situ: use Bg estimation
        bg = 0.00504 * 0.9 * 580 / 1500  # ~0.00175 RB/SCF
        qg_res_ft3d = qg_scf * bg * 5.615
        qg_ft3s = qg_res_ft3d / 86400

        traverse = tubing_curve(p_wh, d, depth, ql_ft3s, qg_ft3s,
                                rhol, rhog, mul, mug)
        if traverse:
            vlp[q_liq] = traverse[-1]["pressure"]

    return vlp