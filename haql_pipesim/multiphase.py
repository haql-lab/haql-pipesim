"""Multiphase flow correlations for vertical/inclined pipes."""
import math

G = 32.174  # ft/s²
GC = 32.174  # lbm·ft/(lbf·s²)


def no_slip_holdup(ql: float, qg: float, area: float) -> float:
    """No-slip liquid holdup (dimensionless)."""
    usl = ql / area
    usg = qg / area
    um = usl + usg
    return usl / um if um > 0 else 1.0


def mixture_density(rhol: float, rhog: float, hl: float) -> float:
    """Mixture density (lbm/ft³)."""
    return rhol * hl + rhog * (1 - hl)


def mixture_viscosity(mul: float, mug: float, hl: float) -> float:
    """Mixture viscosity (cp)."""
    return mul * hl + mug * (1 - hl)


def reynolds_mixture(rho_m: float, um: float, mu_m: float, d: float) -> float:
    """Mixture Reynolds number."""
    return 1488 * rho_m * um * d / mu_m


def friction_factor(re: float, eps: float = 0.00015) -> float:
    """Darcy friction factor via Chen (1979) explicit correlation."""
    if re <= 0:
        return 0.02
    if re < 2000:
        return 64 / re
    a = eps / (3.7065 * d())  
    # need d passed — use inner version
    return _friction_turbulent(re, eps)


def _friction_turbulent(re: float, eps: float, d: float = 1.0) -> float:
    """Darcy friction factor via Chen (1979) explicit correlation."""
    if re <= 2100:
        return 64 / re
    rr = eps / d
    A = rr / 3.7065 - 5.0452 / re * math.log10(rr ** 1.1098 / 2.8257 + 7.149 / re ** 0.8981)
    logA = math.log10(abs(A)) if A > 0 else -10
    return 1 / (4 * logA * logA) if logA != 0 else 0.02


def dp_gravity(rho_m: float, theta: float = 90.0) -> float:
    """Gravitational pressure gradient (psi/ft).

    theta: pipe inclination from horizontal (degrees), 90 = vertical
    """
    return rho_m * math.sin(math.radians(theta)) / (144 * GC / G)


def dp_friction(f: float, rho_m: float, um: float, d: float) -> float:
    """Frictional pressure gradient (psi/ft)."""
    return f * rho_m * um ** 2 / (2 * GC * d * 144)


def dp_accel(rho_m: float, um: float, dv: float) -> float:
    """Acceleration pressure gradient (psi/ft). Simplified."""
    return rho_m * um * dv / (GC * 144)


def _beggs_brill_holdup(hl_no: float, nfr: float, nvl: float,
                        theta: float, d: float) -> tuple[float, str]:
    """Beggs-Brill liquid holdup and flow pattern.

    Returns (hl_theta, pattern_name).
    """
    # Flow regime boundaries
    l1 = 316 * nvl ** 0.302
    l2 = 0.0009252 * nvl ** (-2.4684)
    l3 = 0.10 * nfr ** (-1.4516)
    l4 = 0.5 * nfr ** (-6.738)

    if nfr < l1:
        if nfr < l2:
            pattern = "segregated"
        else:
            pattern = "transition"
    else:
        if nfr < l3:
            pattern = "intermittent"
        elif nfr < l4:
            pattern = "transition"
        else:
            pattern = "distributed"

    # Horizontal holdup
    hl0 = _bb_horizontal_holdup(hl_no, nfr, nvl, pattern)

    # Inclination correction
    if pattern == "transition":
        hl0s = _bb_horizontal_holdup(hl_no, nfr, nvl, "segregated")
        hl0i = _bb_horizontal_holdup(hl_no, nfr, nvl, "intermittent")
        a = (l3 - nfr) / (l3 - l2)
        hl0 = a * hl0s + (1 - a) * hl0i

    theta_rad = math.radians(abs(theta))
    # C factor
    ln_C = (-0.0523 + 3.182 * math.log(hl_no)
            - 0.8725 * (math.log(hl_no)) ** 2
            + 0.01853 * (math.log(hl_no)) ** 4)

    c_factor = math.exp(ln_C) if ln_C < 10 else 0

    # Inclination coefficient
    psi = 1 + c_factor * (math.sin(1.8 * theta_rad)
                          - 0.333 * math.sin(1.8 * theta_rad) ** 3)

    hl_theta = max(hl0 * psi, 0.001)
    hl_theta = min(hl_theta, 1.0)

    return hl_theta, pattern


def _bb_horizontal_holdup(hl_no: float, nfr: float, nvl: float,
                          pattern: str) -> float:
    """Beggs-Brill horizontal holdup."""
    if pattern == "segregated":
        return 0.98 * hl_no ** 0.4846 / nfr ** 0.0868
    elif pattern == "intermittent":
        return 0.845 * hl_no ** 0.5351 / nfr ** 0.0173
    elif pattern == "distributed":
        return 1.065 * hl_no ** 0.5829 / nfr ** 0.0609
    return hl_no


def _nfr(usl: float, usg: float, d: float) -> float:
    """Froude number for Beggs-Brill."""
    um = usl + usg
    return um ** 2 / (G * d)


def _nvl(usl: float, rhol: float, sigma: float = 30) -> float:
    """Liquid velocity number."""
    return usl * (rhol / (G * sigma / GC ** 2)) ** 0.25


def beggs_brill(ql: float, qg: float, d: float, area: float,
                rhol: float, rhog: float, mul: float, mug: float,
                theta: float = 90.0, sigma: float = 30.0,
                eps: float = 0.00015) -> dict:
    """Beggs-Brill multiphase pressure gradient.

    Args:
        ql: Liquid flow rate (ft³/s)
        qg: Gas flow rate (ft³/s)
        d: Pipe inner diameter (ft)
        area: Pipe cross-section (ft²)
        rhol: Liquid density (lbm/ft³)
        rhog: Gas density (lbm/ft³)
        mul: Liquid viscosity (cp)
        mug: Gas viscosity (cp)
        theta: Pipe inclination from horizontal (deg, 90=vertical)
        sigma: Interfacial tension (dyne/cm)
        eps: Pipe roughness (ft)

    Returns dict with gradients and holdup.
    """
    usl = ql / area
    usg = qg / area
    um = usl + usg
    hl_no = usl / (usl + usg)

    nfr_val = _nfr(usl, usg, d)
    nvl_val = _nvl(usl, rhol, sigma)

    hl_theta, pattern = _beggs_brill_holdup(hl_no, nfr_val, nvl_val, theta, d)

    rho_m = mixture_density(rhol, rhog, hl_theta)
    mu_m = mixture_viscosity(mul, mug, hl_theta)
    re = reynolds_mixture(rho_m, um, mu_m, d)
    ff = _friction_turbulent(re, eps, d)

    dp_g = dp_gravity(rho_m, theta)
    dp_f = dp_friction(ff, rho_m, um, d)

    return {
        "usl": usl, "usg": usg, "um": um,
        "hl_no_slip": hl_no, "hl": hl_theta,
        "flow_pattern": pattern,
        "rho_m": rho_m, "mu_m": mu_m,
        "re": re, "f": ff,
        "dp_gravity": dp_g,
        "dp_friction": dp_f,
        "dp_total": dp_g + dp_f,
    }