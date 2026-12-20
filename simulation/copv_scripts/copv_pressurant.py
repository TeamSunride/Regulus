"""
COPV pressurant sizing: how much nitrogen do the tanks need, and how big must the COPV be?

Sunride feed subteam, Nov 2026.

TWO WAYS TO RUN IT (no default values for these inputs - you always type them):
  1. Size from propellant MASSES:  ox mass, fuel mass, ox tank p, fuel tank p, COPV p, burn time
  2. Burn breakdown from FLOW RATES: ox kg/s, fuel kg/s, burn time, ox tank p, fuel tank p, COPV p
     (masses = flow x burn time; prints a detailed second-by-second breakdown incl. N2 flow rates)
Everything else is in SETTINGS below. Check those first: they change the answer.

THE MODEL
---------
1. Propellant leaves each tank at a constant rate. Its volume must be refilled with N2 while the
   regulators hold each tank at a constant pressure.
2. N2 needed (k method, same as the Hand Calculation Guide), with k_ox / k_fuel from SETTINGS:
       m_N2 = k_ox * rho_N2(p_ox, T_ullage) * V_ox + k_fuel * rho_N2(p_fuel, T_ullage) * V_fuel
   Optional (k_from_model=True): k is worked out instead from a cold-gas + dissolution model:
   * gas throttles through each regulator at constant enthalpy (Joule-Thomson cooling) and mixes
     with the tank gas at constant pressure; it may lose heat to colder propellant but never gains
     heat from the walls -> slightly conservative
   * ox-tank gas treated as pure N2 (nitrous vapour's share of the pressure ignored) -> conservative
   * N2 dissolving into the nitrous (Peng-Robinson N2/N2O equilibrium + interface diffusion)
3. The COPV empties isentropically (no heat from the bottle wall), so its gas cools as it empties.
4. The COPV must still be at p_min at burnout so the regulators keep control:
       p_min = reg_ratio x (tank p + line_dp)     or     tank p + line_dp + reg_dp
   using the higher-pressure tank. The smallest COPV that ends exactly at p_min is the answer.

NOT modelled: heat from the COPV wall, slow regulator response / pressure spikes at start-up.

Properties: CoolProp if installed, otherwise built-in Peng-Robinson (N2) and ESDU 91022 fits (N2O).
RocketCEA isn't needed here: propellant masses / flows are inputs (use CEA upstream to get them).

USAGE
-----
  python copv_pressurant.py                       # asks you (menu: masses or flow rates)
  python copv_pressurant.py --m-ox 16 --m-fuel 6.4 --p-ox 50 --p-fuel 50 --p-copv 300 --burn 8
  python copv_pressurant.py --mdot-ox 2.0 --mdot-fuel 0.8 --burn 8 --p-ox 50 --p-fuel 50 --p-copv 300
  options:  --volume 10           check this COPV volume [L] instead of sizing
            --dt 0.5              timeline step [s]
            --set T_ox=-20 reg_ratio=1.5    change SETTINGS for this run only
            --csv  --plot  --graphs         save timeline CSV / blowdown plot / the four sweep graphs
"""
import argparse
import os
import bisect
import math

# Save outputs (CSV, graphs) next to this script, whichever folder it is run from
HERE = os.path.dirname(os.path.abspath(__file__))

# =============================================================================
# SETTINGS  (edit here, or override for one run with --set name=value)
# =============================================================================
SETTINGS = dict(
    # --- Margins on the N2 mass: m_N2 = k x rho_N2(tank p, T_ullage) x propellant volume ---
    #   optimised (lower bound)             : k_ox 1.25, k_fuel 1.05  - needs test evidence
    #   realistic (best estimate)           : k_ox 1.30, k_fuel 1.25
    #   conservative (cold-gas model, ~)    : k_ox 1.42, k_fuel 1.41  - or set k_from_model=True
    k_ox=1.3,             # ox tank: gas cooling against cold nitrous + N2 dissolving
    k_fuel=1.25,           # fuel tank: gas cooling (IPA absorbs very little N2)
    k_from_model=False,    # False: use k_ox / k_fuel above. True: ignore them and work k out from the
                           # cold-gas + dissolution model (conservative; also shows tank gas temperatures)

    # --- Temperatures [C] ---
    T_copv=20.0,           # COPV gas at fill, after it has settled (fast fills heat the gas up)
    T_ox=10,            # nitrous loading temperature -> liquid density, boiling check, gas cooling
    T_fuel=20.0,           # IPA temperature -> fuel density (if rho_fuel is None) and gas cooling
    T_ullage=20.0,         # reference gas temperature for the k method 
    rho_fuel=None,         # IPA density [kg/m3]; None = pure IPA at T_fuel (785 at 20 C). Set it for
                           # IPA/water or additive blends.

    # --- Regulators ---
    regulators=2,          # 2 = one per tank; 1 = one regulator, both tanks at the higher pressure
    reg_ratio=1.3,        # p_min = reg_ratio x regulator outlet pressure (mechanical: ~1.75-2) ...
    reg_dp=None,           # ... OR p_min = outlet + reg_dp [bar] if set (E-Reg: ~15-20) - overrides ratio
    line_dp=0.0,           # pressure lost in the pressurant line regulator -> tank at full flow [bar]
                           # (a long or thin pressurant line can starve a tank: account for it here)

    # --- Pre-pressurisation (tanks pressurised from the COPV before launch) ---
    ullage_ox_L=0.0,       # starting ullage (gas space) in the ox tank [L]
    ullage_fuel_L=0.0,     # starting ullage in the fuel tank [L]
    copv_topped_up=True,   # True: COPV refilled after pressurising tanks. False: that gas is lost

    # --- N2 dissolving into the nitrous (only used when k_from_model=True; small effect) ---
    ox_tank_id_mm=150.0,   # ox tank inner diameter [mm] -> liquid surface area
    hold_s=120.0,          # time from the last COPV top-up to ignition [s] (tanks pressurised)
    diff_coeff=1.5e-8,     # N2 diffusion coefficient in liquid N2O [m2/s] (Wilke-Chang estimate)
    mix_factor=10.0,       # how much faster N2 absorbs during the burn than in a still tank
                           # (gas jet + sloshing). Assumed; result is capped at full saturation.
    kij=0.0,               # N2/N2O Peng-Robinson interaction parameter (0 = CoolProp's default)
)

K = 273.15
R_U = 8.314462618          # J/(mol K)
M_N2 = 0.0280134           # kg/mol
M_N2O = 0.0440128          # kg/mol
R_N2 = R_U / M_N2          # 296.8 J/(kg K)
GAMMA_N2 = 1.4
CHOKE_RATIO = ((GAMMA_N2 + 1) / 2) ** (GAMMA_N2 / (GAMMA_N2 - 1))   # ~1.89


# =============================================================================
# Small helpers
# =============================================================================
class Lin:
    """Linear interpolation y(x) on ascending x (clamped at the ends)."""

    def __init__(self, xs, ys):
        self.x, self.y = list(xs), list(ys)

    def __call__(self, x):
        xs, ys = self.x, self.y
        if x <= xs[0]:
            return ys[0]
        if x >= xs[-1]:
            return ys[-1]
        i = bisect.bisect_right(xs, x)
        f = (x - xs[i-1]) / (xs[i] - xs[i-1])
        return ys[i-1] + f * (ys[i] - ys[i-1])


def bisect_root(f, lo, hi, n=80):
    """Root of an increasing function f between lo and hi."""
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def ipa_density(T_C):
    """Pure isopropanol, ~ -30 to 50 C [kg/m3]."""
    return 785.5 - 0.86 * (T_C - 20.0)


# =============================================================================
# Nitrous properties: CoolProp if available, else ESDU 91022 fits
# =============================================================================
class N2OProps:
    Tc = 309.57

    def __init__(self):
        try:
            from CoolProp.CoolProp import PropsSI
            PropsSI('P', 'T', 280.0, 'Q', 0, 'NitrousOxide')
            self.P, self.name = PropsSI, "CoolProp"
        except Exception:
            self.P, self.name = None, "ESDU 91022 fit"

    def p_sat(self, T_C):
        """Vapour pressure [bar]."""
        if self.P:
            return self.P('P', 'T', T_C + K, 'Q', 0, 'NitrousOxide') / 1e5
        Tr = (T_C + K) / self.Tc
        x = 1 - Tr
        b = (-6.71893, 1.35966, -1.3779, -4.051)
        return 72.51 * math.exp((b[0]*x + b[1]*x**1.5 + b[2]*x**2.5 + b[3]*x**5) / Tr)

    def T_sat(self, p_bar):
        """Boiling temperature at p_bar [C]."""
        return bisect_root(lambda T: self.p_sat(T) - p_bar, -90.0, self.Tc - K - 0.01, 60)

    def rho_liquid(self, T_C, p_bar):
        """Liquid density [kg/m3]: compressed liquid (CoolProp) or saturated liquid (fit)."""
        if self.P:
            if p_bar > self.p_sat(T_C) + 0.05:
                return self.P('D', 'P', p_bar*1e5, 'T', T_C + K, 'NitrousOxide')
            return self.P('D', 'T', T_C + K, 'Q', 0, 'NitrousOxide')
        x = 1 - (T_C + K) / self.Tc
        b = (1.72328, -0.83950, 0.51060, -0.10412)
        return 452.0 * math.exp(b[0]*x**(1/3) + b[1]*x**(2/3) + b[2]*x + b[3]*x**(4/3))


# =============================================================================
# Nitrogen properties. Per kg: rho [kg/m3], s [J/(kg K)], h [J/kg]; P [Pa], T [K]
# =============================================================================
class PengRobinsonN2:
    name = "Peng-Robinson (built-in)"
    Tc, Pc, w = 126.192, 33.958e5, 0.0372
    Cv = 20.8                         # ideal-gas molar Cv [J/(mol K)], ~constant 100-350 K
    r2 = math.sqrt(2)

    def __init__(self):
        self.ac = 0.45724 * R_U**2 * self.Tc**2 / self.Pc
        self.b = 0.07780 * R_U * self.Tc / self.Pc
        self.k = 0.37464 + 1.54226*self.w - 0.26992*self.w**2

    def _a(self, T):
        return self.ac * (1 + self.k*(1 - math.sqrt(T/self.Tc)))**2

    def _dadT(self, T):
        return -self.ac * (1 + self.k*(1 - math.sqrt(T/self.Tc))) * self.k / math.sqrt(T*self.Tc)

    def _P_Tv(self, T, v):            # v = molar volume [m3/mol]
        b = self.b
        return R_U*T/(v - b) - self._a(T)/(v*v + 2*b*v - b*b)

    def _log_term(self, v):
        b, r2 = self.b, self.r2
        return math.log((v + (1+r2)*b) / (v + (1-r2)*b))

    def rho(self, P, T):
        """Gas/supercritical root of the PR cubic (Newton from above)."""
        A = self._a(T) * P / (R_U*T)**2
        B = self.b * P / (R_U*T)
        c2, c1, c0 = -(1 - B), A - 3*B*B - 2*B, -(A*B - B*B - B**3)
        Z = max(1.0, B) + 1.0
        for _ in range(80):
            f = ((Z + c2)*Z + c1)*Z + c0
            d = (3*Z + 2*c2)*Z + c1
            dZ = f / d
            Z -= dZ
            if abs(dZ) < 1e-13:
                break
        return P * M_N2 / (Z * R_U * T)

    def s(self, rho, T):
        v = M_N2 / rho
        return (self.Cv*math.log(T) + R_U*math.log(v - self.b)
                + self._dadT(T)/(2*self.r2*self.b) * self._log_term(v)) / M_N2

    def h(self, rho, T):
        v = M_N2 / rho
        u_res = (T*self._dadT(T) - self._a(T)) / (2*self.r2*self.b) * self._log_term(v)
        return (self.Cv*T + u_res + self._P_Tv(T, v)*v) / M_N2

    def state_rho_s(self, rho, s):    # -> (P, T)
        T = bisect_root(lambda T: self.s(rho, T) - s, 40.0, 700.0, 70)
        return self._P_Tv(T, M_N2/rho), T


class CoolPropN2:
    name = "CoolProp"

    def __init__(self):
        from CoolProp.CoolProp import PropsSI
        self.P = PropsSI
        self.P('D', 'P', 1e5, 'T', 300.0, 'Nitrogen')

    def rho(self, P, T):
        return self.P('D', 'P', P, 'T', T, 'Nitrogen')

    def s(self, rho, T):
        return self.P('S', 'D', rho, 'T', T, 'Nitrogen')

    def h(self, rho, T):
        return self.P('H', 'D', rho, 'T', T, 'Nitrogen')

    def state_rho_s(self, rho, s):
        return (self.P('P', 'D', rho, 'S', s, 'Nitrogen'),
                self.P('T', 'D', rho, 'S', s, 'Nitrogen'))


def get_gas():
    try:
        return CoolPropN2()
    except Exception:
        return PengRobinsonN2()


def Z_of(P, rho, T):
    """Compressibility factor Z = P / (rho R T)."""
    return P / (rho * R_N2 * T)


# =============================================================================
# Property tables (fast lookups for the time-marching model)
# =============================================================================
T_TABLE_LO, T_TABLE_HI = 130.0, 360.0      # K; below ~130 K N2 can liquefy at tank pressures


class TankGas:
    """N2 at one fixed tank pressure: h <-> T <-> rho."""

    def __init__(self, gas, p_Pa):
        self.p = p_Pa
        Ts = [T_TABLE_LO + 0.5*i for i in range(int((T_TABLE_HI - T_TABLE_LO) / 0.5) + 1)]
        rhos = [gas.rho(p_Pa, T) for T in Ts]
        hs = [gas.h(r, T) for r, T in zip(rhos, Ts)]
        self.h_min = hs[0]
        self.T_of_h = Lin(hs, Ts)
        self.rho_of_h = Lin(hs, rhos)
        self.h_of_T = Lin(Ts, hs)
        self.rho_of_T = Lin(Ts, rhos)


class Isentrope:
    """COPV gas expanding from density rho_start at entropy s0: rho -> (P, T, h)."""

    def __init__(self, gas, rho_start, s0, n=320):
        self.s0 = s0
        rhos, Ps, Ts, hs = [], [], [], []
        for i in range(n + 1):
            rho = rho_start * (0.004 ** (i / n))             # rho_start down to 0.4 %
            try:
                P, T = gas.state_rho_s(rho, s0)
                h = gas.h(rho, T)
            except Exception:
                break
            rhos.append(rho); Ps.append(P); Ts.append(T); hs.append(h)
        rhos.reverse(); Ps.reverse(); Ts.reverse(); hs.reverse()
        self.rho_lo = rhos[0]
        self.P = Lin(rhos, Ps)
        self.T = Lin(rhos, Ts)
        self.h = Lin(rhos, hs)
        self.rho_of_P = Lin(Ps, rhos)


# =============================================================================
# N2 dissolving in nitrous
# =============================================================================
PR_COMP = dict(N2=(126.192, 33.958e5, 0.0372), N2O=(309.52, 72.45e5, 0.1613))


def _pr_ab(Tc, Pc, w, T):
    k = 0.37464 + 1.54226*w - 0.26992*w*w
    a = 0.45724 * R_U**2 * Tc**2 / Pc * (1 + k*(1 - math.sqrt(T/Tc)))**2
    return a, 0.07780 * R_U * Tc / Pc


def _cubic_roots(c2, c1, c0):
    """Real roots of Z^3 + c2 Z^2 + c1 Z + c0."""
    q = (3*c1 - c2*c2) / 9
    r = (9*c2*c1 - 27*c0 - 2*c2**3) / 54
    d = q**3 + r*r
    if d > 0:
        s = math.copysign(abs(r + math.sqrt(d)) ** (1/3), r + math.sqrt(d))
        t = math.copysign(abs(r - math.sqrt(d)) ** (1/3), r - math.sqrt(d))
        return [s + t - c2/3]
    th = math.acos(max(-1.0, min(1.0, r / math.sqrt(-q**3))))
    m = 2*math.sqrt(-q)
    return [m*math.cos((th + 2*math.pi*k)/3) - c2/3 for k in range(3)]


def _ln_phi(x, T, P, phase, kij):
    """Peng-Robinson fugacity coefficients (ln) of [N2, N2O] in a mixture."""
    ab = [_pr_ab(*PR_COMP['N2'], T), _pr_ab(*PR_COMP['N2O'], T)]
    a = [ab[0][0], ab[1][0]]
    b = [ab[0][1], ab[1][1]]
    aij = [[math.sqrt(a[i]*a[j]) * (1 - (kij if i != j else 0)) for j in range(2)] for i in range(2)]
    am = sum(x[i]*x[j]*aij[i][j] for i in range(2) for j in range(2))
    bm = x[0]*b[0] + x[1]*b[1]
    A, B = am*P/(R_U*T)**2, bm*P/(R_U*T)
    roots = [z for z in _cubic_roots(-(1 - B), A - 3*B*B - 2*B, -(A*B - B*B - B**3)) if z > B]
    Z = min(roots) if phase == 'L' else max(roots)
    r2 = math.sqrt(2)
    L = math.log((Z + (1 + r2)*B) / (Z + (1 - r2)*B))
    return [b[i]/bm*(Z - 1) - math.log(Z - B)
            - A/(2*r2*B) * (2*sum(x[j]*aij[i][j] for j in range(2))/am - b[i]/bm) * L for i in range(2)]


def n2_n2o_equilibrium(p_bar, T_C, kij=0.0):
    """Saturated N2 mole fraction in liquid nitrous (x) and in the gas (y). None if no two phases."""
    T, P = T_C + K, p_bar * 1e5
    Kv = [Pc/P * math.exp(5.373*(1 + w)*(1 - Tc/T)) for Tc, Pc, w in (PR_COMP['N2'], PR_COMP['N2O'])]
    x1 = y1 = None
    for _ in range(300):
        if abs(Kv[0] - Kv[1]) < 1e-12:
            return None
        x1 = (1 - Kv[1]) / (Kv[0] - Kv[1])
        y1 = Kv[0] * x1
        if not (0 < x1 < 1 and 0 < y1 < 1):
            return None
        lL = _ln_phi([x1, 1 - x1], T, P, 'L', kij)
        lV = _ln_phi([y1, 1 - y1], T, P, 'V', kij)
        new = [math.exp(lL[i] - lV[i]) for i in range(2)]
        if max(abs(new[i] - Kv[i]) for i in range(2)) < 1e-11:
            Kv = new
            break
        Kv = new
    if abs(Kv[0] - 1) < 1e-4 and abs(Kv[1] - 1) < 1e-4:   # trivial solution (liquid = gas)
        return None
    return x1, y1


def dissolution(inp, p_ox, rho_ox):
    """N2 absorbed by the nitrous between the last COPV top-up and burnout [kg] (+ details).

    Penetration (diffusion) theory at the liquid surface:  m = 2 A c* sqrt(D t / pi)
    with the burn sped up by mix_factor, capped at the whole liquid becoming saturated.
    """
    eq = n2_n2o_equilibrium(p_ox, inp['T_ox'], inp['kij'])
    if eq is None:
        return dict(m=0.0, note="no N2/N2O equilibrium found (check nitrous state)")
    x, y = eq
    c_star = x/(1 - x) * rho_ox / M_N2O * M_N2                  # kg N2 per m3 of liquid
    m_sat = x/(1 - x) * inp['m_ox'] / M_N2O * M_N2              # whole charge saturated
    A = math.pi/4 * (inp['ox_tank_id_mm']/1e3)**2
    D = inp['diff_coeff']
    m_hold = 2*A*c_star*math.sqrt(D*inp['hold_s']/math.pi)
    m_burn = 2*A*c_star*math.sqrt(D*inp['burn']/math.pi) * inp['mix_factor']
    m = min(m_hold + m_burn, m_sat)
    return dict(m=m, m_hold=m_hold, m_burn=m_burn, m_sat=m_sat, x=x, y=y, c_star=c_star,
                capped=m >= m_sat)


# =============================================================================
# Setting up a case
# =============================================================================
def check_inputs(inp):
    """Catch impossible or suspicious inputs early, with a plain message."""
    for key in ('m_ox', 'm_fuel', 'p_ox', 'p_fuel', 'p_copv', 'burn'):
        if inp[key] is None or inp[key] <= 0:
            raise ValueError(f"{key} must be a positive number.")
    for key in ('k_ox', 'k_fuel'):
        if inp[key] < 1.0:
            raise ValueError(f"{key} = {inp[key]} is below 1 - a margin can't remove gas.")
    if inp['regulators'] not in (1, 2):
        raise ValueError("regulators must be 1 or 2.")
    if inp['reg_dp'] is None and inp['reg_ratio'] < 1.0:
        raise ValueError("reg_ratio must be at least 1.")
    if inp['T_ox'] + K >= N2OProps.Tc:
        raise ValueError("T_ox is above nitrous's critical temperature (36.4 C).")
    if inp['T_copv'] < -40 or inp['T_copv'] > 80:
        raise ValueError("T_copv looks wrong (expected -40 to 80 C).")


def setup(inp, gas=None, n2o=None):
    """Everything about a case that doesn't depend on the COPV volume."""
    check_inputs(inp)
    gas = gas or get_gas()
    n2o = n2o or N2OProps()
    if inp['regulators'] == 1:
        p_ox = p_fuel = max(inp['p_ox'], inp['p_fuel'])
    else:
        p_ox, p_fuel = inp['p_ox'], inp['p_fuel']
    rho_ox = n2o.rho_liquid(inp['T_ox'], p_ox)
    rho_fuel = inp['rho_fuel'] if inp['rho_fuel'] is not None else ipa_density(inp['T_fuel'])

    rule = (lambda p: p + inp['reg_dp']) if inp['reg_dp'] is not None else (lambda p: inp['reg_ratio'] * p)
    p_min = max(rule(p_ox + inp['line_dp']), rule(p_fuel + inp['line_dp']))
    if inp['p_copv'] <= p_min:
        raise ValueError(f"COPV pressure {inp['p_copv']:g} bar is not above the {p_min:.1f} bar the "
                         f"regulators need at burnout - raise COPV pressure or lower tank pressures.")

    T_ref = inp['T_ullage'] + K
    T0 = inp['T_copv'] + K
    c = dict(inp=inp, gas=gas, n2o=n2o, p_ox=p_ox, p_fuel=p_fuel, rho_ox=rho_ox, rho_fuel=rho_fuel,
             V_ox=inp['m_ox']/rho_ox, V_fuel=inp['m_fuel']/rho_fuel, p_min=p_min, T0=T0,
             rho_fill=gas.rho(inp['p_copv']*1e5, T0))
    c['tank'] = [TankGas(gas, p_ox*1e5), TankGas(gas, p_fuel*1e5)]
    c['V_prop'] = [c['V_ox'], c['V_fuel']]
    c['V_ull'] = [inp['ullage_ox_L']/1e3, inp['ullage_fuel_L']/1e3]
    c['T_liq'] = [inp['T_ox'] + K, inp['T_fuel'] + K]
    c['rho_ref'] = [gas.rho(p_ox*1e5, T_ref), gas.rho(p_fuel*1e5, T_ref)]
    c['k_set'] = [inp['k_ox'], inp['k_fuel']]
    c['m_k'] = [c['k_set'][j] * c['rho_ref'][j] * c['V_prop'][j] for j in (0, 1)]
    # Pre-pressurisation gas: k method, or (model) gas settled to the propellant temperature
    if inp['k_from_model']:
        c['m_pre'] = [c['tank'][j].rho_of_T(c['T_liq'][j]) * c['V_ull'][j] for j in (0, 1)]
    else:
        c['m_pre'] = [c['k_set'][j] * c['rho_ref'][j] * c['V_ull'][j] for j in (0, 1)]
    c['m_pre_lost'] = 0.0 if inp['copv_topped_up'] else sum(c['m_pre'])
    c['diss'] = dissolution(inp, p_ox, rho_ox)
    c['_isen'] = {}
    return c


def copv_start(c, V):
    """(rho, Isentrope) of the COPV at ignition, or None if pre-pressurisation empties it."""
    rho_s = c['rho_fill'] - c['m_pre_lost'] / V
    if rho_s <= 0.01 * c['rho_fill']:
        return None
    key = round(rho_s, 4)
    if key not in c['_isen']:
        if len(c['_isen']) > 60:
            c['_isen'].clear()
        s0 = c['gas'].s(rho_s, c['T0'])
        c['_isen'][key] = Isentrope(c['gas'], rho_s, s0)
    return rho_s, c['_isen'][key]


# =============================================================================
# The burn: time-marching cold-gas model
# =============================================================================
def march(c, V, n=120, record=False):
    """Simulate the burn for a COPV of volume V [m3].

    k_from_model False: each tank gets exactly its k-method N2 (k x rho_ref x volume), evenly over
                        the burn. Tank gas temperatures aren't modelled (k covers them).
    k_from_model True : each tank gets what the cold-gas mixing model says it needs, plus the
                        N2 that dissolves into the nitrous.
    Returns dict(P_end, m_tank=[ox, fuel] N2 into each tank during the burn, rows=[...] if record).
    """
    inp = c['inp']
    model = inp['k_from_model']
    st = copv_start(c, V)
    if st is None:
        return dict(P_end=0.0, m_tank=[0.0, 0.0], rows=[], failed="pre-pressurisation empties the COPV")
    rho_s, isen = st
    burn = inp['burn']
    dV = [c['V_prop'][j] / n for j in (0, 1)]
    tanks = c['tank']
    h_cap = [tanks[j].h_of_T(c['T_liq'][j]) for j in (0, 1)]
    mu0 = list(c['m_pre'])
    mu, hu, Vu = list(mu0), list(h_cap), list(c['V_ull'])
    d_diss = c['diss']['m'] / n if model else 0.0
    mC = rho_s * V
    m_at_pmin = isen.rho_of_P(c['p_min']*1e5) * V
    usable0 = mC - m_at_pmin
    cold_clamp = False
    nan = float('nan')
    rows = []

    def row(i, dm_step):
        rho = mC / V
        P, T, h = isen.P(rho), isen.T(rho), isen.h(rho)
        f = i / n
        Tu = [tanks[j].T_of_h(hu[j]) - K if (model and mu[j] > 0) else nan for j in (0, 1)]
        Treg = [tanks[j].T_of_h(h) - K if P > tanks[j].p else nan for j in (0, 1)]
        dt = burn / n
        rows.append(dict(
            t=burn*f, f=f, ox_left=inp['m_ox']*(1-f), fuel_left=inp['m_fuel']*(1-f),
            ull_ox=Vu[0]*1e3, ull_fuel=Vu[1]*1e3, n2_ox=mu[0], n2_fuel=mu[1],
            n2_diss=c['diss']['m']*f if model else 0.0,
            m_used=rho_s*V - mC, m_copv=mC, rho=rho, P=P/1e5, T=T - K, Z=Z_of(P, rho, T),
            dp=P/1e5 - c['p_min'], usable=max(0.0, (mC - m_at_pmin) / usable0 * 100) if usable0 > 0 else 0.0,
            Tu_ox=Tu[0], Tu_fuel=Tu[1], Treg_ox=Treg[0], Treg_fuel=Treg[1],
            mdot_ox=dm_step[0]/dt*1e3, mdot_fuel=dm_step[1]/dt*1e3,
            ratio_ox=P/1e5/(c['p_ox'] + inp['line_dp']), ratio_fuel=P/1e5/(c['p_fuel'] + inp['line_dp'])))

    if record:
        row(0, (0.0, 0.0))
    for i in range(1, n + 1):
        if not model:
            dm = [c['m_k'][j] / n for j in (0, 1)]
            new = [(mu[j] + dm[j], hu[j], Vu[j] + dV[j]) for j in (0, 1)]
            dm_tot = dm[0] + dm[1]
        else:
            h_in = isen.h(mC / V)                     # incoming gas enthalpy, then mid-step correction
            for _pass in range(2):
                dm = [0.0, 0.0]
                new = []
                for j in (0, 1):
                    Vn = Vu[j] + dV[j]
                    tk = tanks[j]
                    d = tk.rho_of_h(min(h_in, h_cap[j])) * dV[j]
                    hn = hu[j]
                    for _ in range(6):
                        hn = (mu[j]*hu[j] + d*h_in) / (mu[j] + d)
                        hn = min(hn, h_cap[j])                   # can lose heat to cold propellant only
                        d_new = max(tk.rho_of_h(hn) * Vn - mu[j], 1e-12)
                        if abs(d_new - d) < 1e-10:
                            d = d_new
                            break
                        d = d_new
                    if hn < tk.h_min:
                        cold_clamp = True
                    dm[j] = d
                    new.append((mu[j] + d, hn, Vn))
                dm_tot = dm[0] + dm[1] + d_diss
                if _pass == 0:
                    h_in = isen.h(max(mC - 0.5*dm_tot, 1e-9) / V)
        for j in (0, 1):
            mu[j], hu[j], Vu[j] = new[j]
        mC -= dm_tot
        if mC / V <= isen.rho_lo:
            return dict(P_end=0.0, m_tank=[mu[j] - mu0[j] for j in (0, 1)], rows=rows,
                        failed="COPV empty before burnout", cold_clamp=cold_clamp)
        if record:
            row(i, dm)
    T_end = [tanks[j].T_of_h(hu[j]) - K if model else nan for j in (0, 1)]
    return dict(P_end=isen.P(mC / V) / 1e5, m_tank=[mu[j] - mu0[j] for j in (0, 1)], rows=rows,
                T_ull_end=T_end, cold_clamp=cold_clamp)


def solve_volume(f_end, p_min, V_guess):
    """Smallest V [m3] whose burnout COPV pressure f_end(V) reaches p_min."""
    lo, hi = 0.3 * V_guess, 3.0 * V_guess
    while f_end(hi) < p_min:
        hi *= 2
        if hi > 5.0:
            raise ValueError("Needs more than 5000 L of COPV - check the inputs.")
    while f_end(lo) >= p_min and lo > 1e-6:
        lo *= 0.5
    for _ in range(40):
        mid = math.sqrt(lo * hi)
        if f_end(mid) >= p_min:
            hi = mid
        else:
            lo = mid
        if hi / lo < 1 + 1e-6:
            break
    return hi


def size(c, n=120, volume_L=None):
    """Size the COPV with the k values in SETTINGS (or the cold-gas model if k_from_model)."""
    p_min = c['p_min']
    guess = (c['m_k'][0] + c['m_k'][1] + c['m_pre_lost']) / max(c['rho_fill'] * 0.3, 1e-6)
    V_req = solve_volume(lambda V: march(c, V, n=n)['P_end'], p_min, guess)
    mp = march(c, V_req, n=n)
    m_total = [mp['m_tank'][0] + (c['diss']['m'] if c['inp']['k_from_model'] else 0.0), mp['m_tank'][1]]
    k_used = [m_total[j] / (c['rho_ref'][j] * c['V_prop'][j]) for j in (0, 1)]
    V = V_req if volume_L is None else volume_L / 1e3
    st = copv_start(c, V)
    if st is None:
        raise ValueError("Pre-pressurisation alone empties this COPV.")
    rho_start, isen = st
    rho_min = isen.rho_of_P(p_min * 1e5)
    return dict(V_req=V_req, V=V, k_used=k_used, m_total=m_total, rho_start=rho_start, rho_min=rho_min,
                T_min=isen.T(rho_min) - K, P_start=isen.P(rho_start)/1e5, T_start=isen.T(rho_start) - K,
                m_load=c['rho_fill'] * V, T_ull_end=mp['T_ull_end'], cold_clamp=mp['cold_clamp'])


def time_to_pmin(rows):
    """Time the COPV crosses p_min (linear between rows), or None if it lasts the burn."""
    for a, b in zip(rows, rows[1:]):
        if a['dp'] >= 0 > b['dp']:
            return a['t'] + (b['t'] - a['t']) * a['dp'] / (a['dp'] - b['dp'])
    return None


def sample(rows, dt, burn):
    """Rows at t = 0, dt, 2dt, ... and burnout (linear interpolation)."""
    times = [i*dt for i in range(int(math.floor(burn/dt + 1e-9)) + 1)]
    if burn - times[-1] > 1e-9:
        times.append(burn)
    ts = [r['t'] for r in rows]
    out = []
    for t in times:
        i = min(max(bisect.bisect_left(ts, t - 1e-12), 1), len(rows) - 1)
        a, b = rows[i-1], rows[i]
        f = 0.0 if b['t'] == a['t'] else (t - a['t']) / (b['t'] - a['t'])
        out.append({k: (a[k] + f*(b[k] - a[k])) if isinstance(a[k], float) else a[k] for k in a} | {'t': t})
    return out


# =============================================================================
# Output
# =============================================================================
LINE = "-" * 104


def print_settings(inp):
    keys = ["k_ox", "k_fuel", "k_from_model", "T_copv", "T_ox", "T_fuel", "T_ullage", "rho_fuel", "regulators",
            "reg_ratio", "reg_dp", "line_dp", "ullage_ox_L", "ullage_fuel_L", "copv_topped_up",
            "ox_tank_id_mm", "hold_s", "diff_coeff", "mix_factor", "kij"]
    txt = ", ".join(f"{k}={inp[k]}" for k in keys)
    print("SETTINGS: " + txt)


def report(c, r, rows_fine, dt, checked=False, flows=False):
    inp, n2o, gas = c['inp'], c['n2o'], c['gas']
    burn = inp['burn']
    print(f"\nProperties: N2 {gas.name}, N2O {n2o.name}")
    print(LINE)
    print_settings(inp)
    print(LINE)
    print("INPUTS")
    print(f"  Oxidiser (N2O) : {inp['m_ox']:.3f} kg at {inp['T_ox']:g} C -> {c['rho_ox']:.1f} kg/m3, "
          f"{c['V_ox']*1e3:.2f} L, {inp['m_ox']/burn:.3f} kg/s ({c['V_ox']/burn*1e3:.3f} L/s)")
    print(f"  Fuel (IPA)     : {inp['m_fuel']:.3f} kg at {inp['T_fuel']:g} C -> {c['rho_fuel']:.1f} kg/m3, "
          f"{c['V_fuel']*1e3:.2f} L, {inp['m_fuel']/burn:.3f} kg/s ({c['V_fuel']/burn*1e3:.3f} L/s)")
    reg = "one per tank" if inp['regulators'] == 2 else "one shared (both tanks at the higher pressure)"
    print(f"  Tank pressures : ox {c['p_ox']:g} bar / fuel {c['p_fuel']:g} bar  ({reg})")
    print(f"  COPV fill      : {inp['p_copv']:g} bar at {inp['T_copv']:g} C;  burn {burn:g} s")
    rule = (f"outlet + {inp['reg_dp']:g} bar" if inp['reg_dp'] is not None else f"{inp['reg_ratio']:g} x outlet")
    lt = f" (outlet = tank + {inp['line_dp']:g} bar line loss)" if inp['line_dp'] else ""
    print(f"  Regulator rule : p_min = {rule}{lt} = {c['p_min']:.1f} bar")
    if sum(c['V_ull']) > 0:
        print(f"  Pre-pressure   : starting ullage ox {inp['ullage_ox_L']:g} L / fuel {inp['ullage_fuel_L']:g} L, "
              f"{sum(c['m_pre']):.3f} kg N2; COPV "
              f"{'topped up afterwards' if inp['copv_topped_up'] else 'NOT topped up (gas lost from budget)'}")
    psat = n2o.p_sat(inp['T_ox'])
    sub = c['p_ox'] - psat
    if sub <= 0:
        print(f"  !! Nitrous vapour pressure at {inp['T_ox']:g} C is {psat:.1f} bar, above the ox tank pressure:"
              f" it self-pressurises and boils in the lines. Chill it or raise p_ox.")
    elif sub < 5:
        print(f"  !  Only {sub:.1f} bar above nitrous vapour pressure ({psat:.1f} bar): it boils if it warms "
              f"to {n2o.T_sat(c['p_ox']):.1f} C.")
    else:
        print(f"  Nitrous        : {sub:.1f} bar above its vapour pressure ({psat:.1f} bar); boils above "
              f"{n2o.T_sat(c['p_ox']):.1f} C at this tank pressure - OK")

    print(LINE)
    print("N2 NEEDED IN THE TANKS                       ox tank      fuel tank")
    print(f"  N2 density at {inp['T_ullage']:g} C (reference)     {c['rho_ref'][0]:8.2f}       {c['rho_ref'][1]:8.2f}   kg/m3"
          f"   (Z {Z_of(c['p_ox']*1e5, c['rho_ref'][0], inp['T_ullage']+K):.3f} / "
          f"{Z_of(c['p_fuel']*1e5, c['rho_ref'][1], inp['T_ullage']+K):.3f})")
    model = inp['k_from_model']
    src = "from cold-gas model" if model else "from SETTINGS"
    print(f"  k ({src}){'':<{24 - len(src)}}       {r['k_used'][0]:8.3f}       {r['k_used'][1]:8.3f}")
    print(f"  N2 into tank during the burn           {r['m_total'][0]:8.3f}       {r['m_total'][1]:8.3f}   kg"
          f"   (total {sum(r['m_total']):.3f} kg)")
    if model:
        d = c['diss']
        print(f"  ullage gas temperature at burnout      {r['T_ull_end'][0]:8.1f}       {r['T_ull_end'][1]:8.1f}   C")
        if isinstance(d.get('x'), float):
            print(f"  of which dissolved in the nitrous      {d['m']:8.3f}            -   kg  (saturation "
                  f"{d['x']*100:.2f} mol%; full saturation would be {d['m_sat']:.3f} kg)")
        else:
            print(f"  Dissolving: {d.get('note', '')}")
    if r['cold_clamp']:
        print("  !  Tank gas fell below 130 K in the model (near liquefaction) - result is unreliable.")

    print(LINE)
    print("COPV")
    print(f"  Fill density rho_0            : {c['rho_fill']:.1f} kg/m3 (Z {Z_of(inp['p_copv']*1e5, c['rho_fill'], c['T0']):.3f})")
    if c['m_pre_lost'] > 0:
        print(f"  At ignition (after pre-press) : {r['P_start']:.1f} bar, {r['T_start']:.0f} C, {r['rho_start']:.1f} kg/m3")
    print(f"  Minimum pressure p_min        : {c['p_min']:.1f} bar")
    print(f"  Left at p_min (rho_min)       : {r['rho_min']:.1f} kg/m3, gas at {r['T_min']:.0f} C")
    print(f"  Usable per litre              : {r['rho_start'] - r['rho_min']:.1f} g/L")
    print(LINE)
    print(f"  REQUIRED COPV VOLUME : {r['V_req']*1e3:6.2f} L   N2 loaded {c['rho_fill']*r['V_req']:.3f} kg, "
          f"used {sum(r['m_total']):.3f} kg")
    print(LINE)
    t_pmin = time_to_pmin(rows_fine)
    if checked:
        margin = (r['V'] / r['V_req'] - 1) * 100
        status = ("OK - lasts the burn" if t_pmin is None
                  else f"TOO SMALL - reaches p_min at {t_pmin:.2f} s of {burn:g} s")
        print(f"  Checked volume {r['V']*1e3:.2f} L: margin {margin:+.0f}% on volume, "
              f"N2 loaded {r['m_load']:.3f} kg  ->  {status}")
        print(LINE)

    rows = sample(rows_fine, dt, burn)
    sized = f"{r['V']*1e3:.2f} L COPV"
    print(f"TIMELINE - propellant and tanks ({sized})")
    gh1 = f" {'ox gas':>7} {'fuel gas':>8}" if model else ""
    gh2 = f" {'T (C)':>7} {'T (C)':>8}" if model else ""
    print(f"{'t':>6} {'N2O left':>9} {'IPA left':>9} {'ox ull.':>8} {'fuel ull':>9} {'N2 ox':>7} {'N2 fuel':>8}"
          f"{gh1} {'N2 used':>8}")
    print(f"{'(s)':>6} {'(kg)':>9} {'(kg)':>9} {'(L)':>8} {'(L)':>9} {'(kg)':>7} {'(kg)':>8}{gh2} {'(kg)':>8}")
    for w in rows:
        g = f" {w['Tu_ox']:7.1f} {w['Tu_fuel']:8.1f}" if model else ""
        print(f"{w['t']:6.2f} {w['ox_left']:9.3f} {w['fuel_left']:9.3f} {w['ull_ox']:8.2f} {w['ull_fuel']:9.2f}"
              f" {w['n2_ox']:7.3f} {w['n2_fuel']:8.3f}{g} {w['m_used']:8.3f}")
    print()
    print(f"TIMELINE - COPV and regulators ({sized})")
    print(f"{'t':>6} {'N2 in':>7} {'density':>8} {'pressure':>9} {'gas T':>7} {'Z':>6} {'above':>7}"
          f" {'usable':>7} {'reg-out':>8} {'reg-out':>8}")
    print(f"{'(s)':>6} {'COPV kg':>7} {'kg/m3':>8} {'(bar)':>9} {'(C)':>7} {'':>6} {'p_min':>7}"
          f" {'left %':>7} {'T ox C':>8} {'T fuel C':>8}")
    for w in rows:
        flag = "  <- below p_min" if w['dp'] < -1e-3 else ""
        print(f"{w['t']:6.2f} {w['m_copv']:7.3f} {w['rho']:8.1f} {w['P']:9.1f} {w['T']:7.1f} {w['Z']:6.3f}"
              f" {w['dp']:7.1f} {w['usable']:7.0f} {w['Treg_ox']:8.1f} {w['Treg_fuel']:8.1f}{flag}")
    if flows:
        print()
        print(f"TIMELINE - flows through the regulators ({sized})")
        print(f"{'t':>6} {'N2 flow':>8} {'N2 flow':>8} {'N2 vol.':>8} {'N2 vol.':>8} {'COPV/out':>9} {'COPV/out':>9}"
              f" {'choked':>7} {'choked':>7}")
        print(f"{'(s)':>6} {'ox g/s':>8} {'fuel g/s':>8} {'ox L/s':>8} {'fuel L/s':>8} {'ox':>9} {'fuel':>9}"
              f" {'ox':>7} {'fuel':>7}")
        Lps = [c['V_ox']/burn*1e3, c['V_fuel']/burn*1e3]
        for w in rows:
            if w['t'] == 0:
                continue
            ch = ["yes" if w[k] > CHOKE_RATIO else "no" for k in ('ratio_ox', 'ratio_fuel')]
            print(f"{w['t']:6.2f} {w['mdot_ox']:8.1f} {w['mdot_fuel']:8.1f} {Lps[0]:8.3f} {Lps[1]:8.3f}"
                  f" {w['ratio_ox']:9.2f} {w['ratio_fuel']:9.2f} {ch[0]:>7} {ch[1]:>7}")
        print(f"  (N2 vol. = tank volume the gas must fill per second = propellant volume flow; COPV/out = "
              f"COPV pressure / regulator outlet;\n   choked = ratio above {CHOKE_RATIO:.2f}, flow set by COPV "
              f"pressure alone. Use these with regulator Cv data.)")
    print("  (above p_min = margin before the regulators lose control; usable left = share of the gas above")
    print("   p_min still in the bottle; reg-out T = gas just after each regulator (seals/sensors must survive)"
          + (";\n   ox/fuel gas T = ullage gas in each tank from the cold-gas model)" if model else ")"))
    print(LINE)


def save_csv(rows, path="copv_timeline.csv"):
    path = os.path.join(HERE, path)
    import csv
    cols = [("t", "t_s"), ("ox_left", "N2O_left_kg"), ("fuel_left", "IPA_left_kg"), ("ull_ox", "ox_ullage_L"),
            ("ull_fuel", "fuel_ullage_L"), ("n2_ox", "N2_in_ox_tank_kg"), ("n2_fuel", "N2_in_fuel_tank_kg"),
            ("n2_diss", "N2_dissolved_kg"), ("Tu_ox", "ox_ullage_T_C"), ("Tu_fuel", "fuel_ullage_T_C"),
            ("m_used", "N2_used_kg"), ("m_copv", "N2_in_COPV_kg"), ("rho", "COPV_density_kg_m3"),
            ("P", "COPV_pressure_bar"), ("T", "COPV_temp_C"), ("Z", "COPV_Z"), ("dp", "above_pmin_bar"),
            ("usable", "usable_left_pct"), ("Treg_ox", "reg_out_T_ox_C"), ("Treg_fuel", "reg_out_T_fuel_C"),
            ("mdot_ox", "N2_flow_ox_g_s"), ("mdot_fuel", "N2_flow_fuel_g_s"),
            ("ratio_ox", "COPV_over_outlet_ox"), ("ratio_fuel", "COPV_over_outlet_fuel")]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([h for _, h in cols])
        for r in rows:
            w.writerow([f"{r[k]:.6g}" for k, _ in cols])
    print(f"Timeline saved to {path}")


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    return plt


def plot_blowdown(c, r, rows, path="copv_blowdown.png"):
    path = os.path.join(HERE, path)
    plt = _plt()
    inp = c['inp']
    t = [w['t'] for w in rows]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    a1.plot(t, [w['P'] for w in rows], color="#1f5fa8", lw=2, label="COPV pressure")
    a1.axhline(c['p_min'], color="#1f5fa8", ls="--", lw=1, label="p_min")
    a1.set_ylabel("Pressure (bar)")
    a1.set_ylim(bottom=0)
    a1.legend(frameon=False, fontsize=9)
    a1.grid(alpha=0.3)
    a2.plot(t, [w['T'] for w in rows], color="#c4572a", lw=2, label="COPV gas")
    a2.plot(t, [w['Treg_ox'] for w in rows], color="#c4572a", ls=":", label="After ox regulator")
    if inp['k_from_model']:
        a2.plot(t, [w['Tu_ox'] for w in rows], color="#2a8c6e", lw=2, label="Ox tank ullage gas")
        a2.plot(t, [w['Tu_fuel'] for w in rows], color="#7a5cc4", lw=2, label="Fuel tank ullage gas")
    a2.set_xlabel("Time from ignition (s)")
    a2.set_ylabel("Temperature (C)")
    a2.legend(frameon=False, fontsize=9)
    a2.grid(alpha=0.3)
    fig.suptitle(f"COPV blowdown: {r['V']*1e3:.2f} L at {inp['p_copv']:g} bar, tanks "
                 f"{c['p_ox']:g}/{c['p_fuel']:g} bar", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Plot saved to {path}")


def _sweep(inp, changes, n=60):
    """Required volume [L] for each dict of setting changes; NaN where impossible."""
    gas, n2o = get_gas(), N2OProps()
    out = []
    for ch in changes:
        try:
            c = setup(dict(inp, **ch), gas, n2o)
            r = size(c, n=n)
            out.append(r['V_req']*1e3)
        except ValueError:
            out.append(float('nan'))
    return out


def _graph(x, ys, xlabel, title, path):
    path = os.path.join(HERE, path)
    plt = _plt()
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(x, ys, color="#1f5fa8", lw=2.2, marker="o", ms=3.5)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Required COPV volume (L)")
    ax.set_ylim(bottom=0)
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Graph saved to {path}")


def graphs(inp):
    """The four sweep graphs: nitrous temperature, tank pressure, regulator ratio, starting ullage."""
    n2o = N2OProps()
    kk = "k from model" if inp['k_from_model'] else f"k {inp['k_ox']:g}/{inp['k_fuel']:g}"
    base = (f"{inp['m_ox']:g} kg N2O + {inp['m_fuel']:g} kg IPA, COPV {inp['p_copv']:g} bar, "
            f"{inp['burn']:g} s, {kk}")

    # 1. Nitrous temperature, -40 C up to 0.5 bar below boiling at the ox tank pressure
    p_ox = max(inp['p_ox'], inp['p_fuel']) if inp['regulators'] == 1 else inp['p_ox']
    T_top = min(n2o.T_sat(p_ox - 0.5), 30.0)
    Ts = [-40.0 + 2.5*i for i in range(int((T_top + 40.0) / 2.5) + 1)]
    if T_top - Ts[-1] > 0.3:
        Ts.append(round(T_top, 1))
    print(f"\nGraph 1/4: COPV volume vs nitrous temperature ({len(Ts)} points)...")
    ys = _sweep(inp, [dict(T_ox=T) for T in Ts])
    for T, y in zip(Ts, ys):
        print(f"  T_ox {T:6.1f} C : {y:6.2f} L")
    _graph(Ts, ys, "Nitrous loading temperature (C)",
           f"COPV volume vs nitrous temperature  [{base}, tanks {inp['p_ox']:g}/{inp['p_fuel']:g} bar]",
           "copv_vs_nitrous_temperature.png")

    # 2. Tank pressure 70 -> 30 bar (ox), fuel keeps the offset you entered
    off = inp['p_fuel'] - inp['p_ox']
    ps = [30.0 + 2.5*i for i in range(17)]
    p_boil = n2o.p_sat(inp['T_ox'])
    print(f"\nGraph 2/4: COPV volume vs tank pressure, fuel = ox {off:+g} bar ({len(ps)} points)...")
    changes = [dict(p_ox=p, p_fuel=p + off) for p in ps]
    ys = _sweep(inp, changes)
    ys = [y if p > p_boil + 0.5 else float('nan') for p, y in zip(ps, ys)]
    for p, y in zip(ps, ys):
        note = "  (nitrous boils at this pressure)" if p <= p_boil + 0.5 else ""
        print(f"  ox {p:5.1f} / fuel {p + off:5.1f} bar : {y:6.2f} L{note}")
    _graph(ps, ys, f"Ox tank pressure (bar)   [fuel = ox {off:+g} bar]",
           f"COPV volume vs tank pressure  [{base}, N2O at {inp['T_ox']:g} C]",
           "copv_vs_tank_pressure.png")

    # 3. Regulator ratio 1.00 -> 1.75
    rs = [round(1.0 + 0.05*i, 2) for i in range(16)]
    print(f"\nGraph 3/4: COPV volume vs regulator ratio r ({len(rs)} points)...")
    ys = _sweep(inp, [dict(reg_ratio=r, reg_dp=None) for r in rs])
    for rr, y in zip(rs, ys):
        print(f"  r {rr:4.2f} : {y:6.2f} L")
    _graph(rs, ys, "Regulator ratio r = p_min / regulator outlet pressure",
           f"COPV volume vs regulator ratio  [{base}, tanks {inp['p_ox']:g}/{inp['p_fuel']:g} bar]",
           "copv_vs_regulator_ratio.png")

    # 4. Starting ullage 0 -> 20% of each tank's volume, COPV not topped up vs topped up
    ullage_graph(inp, base)


def ullage_graph(inp, base, fracs=None):
    """COPV volume vs starting ullage (same % of tank volume in both tanks), not topped up vs topped up.

    Tank volume = propellant volume + ullage, so ullage V_ull = f / (1 - f) x V_prop for a fraction f.
    Not topped up: the pre-press gas (k x rho_ref x V_ull per tank) leaves the COPV before ignition.
    Note: the ox ullage is counted as pure N2, but nitrous vapour already supplies part of the pressure,
    so the not-topped-up line is on the safe (large) side for the ox tank.
    """
    fracs = fracs or [0.01 * i for i in range(21)]
    c0 = setup(dict(inp, ullage_ox_L=0.0, ullage_fuel_L=0.0))
    Vp = [v * 1e3 for v in c0['V_prop']]                       # propellant volumes [L]
    ull = [(f / (1 - f) * Vp[0], f / (1 - f) * Vp[1]) for f in fracs]
    print(f"\nGraph 4/4: COPV volume vs starting ullage, same % in both tanks ({len(fracs)} points x 2)...")
    ys_off = _sweep(inp, [dict(ullage_ox_L=uo, ullage_fuel_L=uf, copv_topped_up=False) for uo, uf in ull])
    ys_on = _sweep(inp, [dict(ullage_ox_L=uo, ullage_fuel_L=uf, copv_topped_up=True) for uo, uf in ull])
    # straight-line fit of the not-topped-up case against total ullage [L]
    pts = [(uo + uf, y) for (uo, uf), y in zip(ull, ys_off) if y == y]
    n = len(pts)
    if n >= 2:
        sx, sy = sum(x for x, _ in pts), sum(y for _, y in pts)
        sxx, sxy = sum(x * x for x, _ in pts), sum(x * y for x, y in pts)
        slope = (n * sxy - sx * sy) / (n * sxx - sx * sx)
        icpt = (sy - slope * sx) / n
    else:
        slope = icpt = float('nan')
    print(f"  {'ullage':>7} {'ox':>7} {'fuel':>7} {'total':>7} {'not topped up':>14} {'topped up':>10}")
    print(f"  {'% tank':>7} {'L':>7} {'L':>7} {'L':>7} {'L':>14} {'L':>10}")
    for f, (uo, uf), a, b in zip(fracs, ull, ys_off, ys_on):
        print(f"  {f*100:7.0f} {uo:7.2f} {uf:7.2f} {uo+uf:7.2f} {a:14.2f} {b:10.2f}")
    print(f"  Relation (not topped up): COPV = {icpt:.2f} L + {slope:.3f} x (ox + fuel starting ullage, L)")
    print(f"  i.e. each extra litre of starting ullage needs about {slope:.2f} L more COPV. Topped up: no change.")
    print("  Ox ullage counted as pure N2 (nitrous vapour pressure ignored), so this is on the safe side.")

    plt = _plt()
    fig, ax = plt.subplots(figsize=(8, 5))
    xs = [f * 100 for f in fracs]
    ax.plot(xs, ys_off, color="#1f5fa8", lw=2.2, marker="o", ms=3.5)
    ax.plot(xs, ys_on, color="#8a8a8a", lw=1.8, ls="--")
    good = [(x, y) for x, y in zip(xs, ys_off) if y == y]
    if good:
        ax.annotate("COPV not topped up", good[-1], xytext=(-8, -24), textcoords="offset points",
                    ha="right", fontsize=9, color="#1f5fa8")
    good = [(x, y) for x, y in zip(xs, ys_on) if y == y]
    if good:
        ax.annotate("topped up (no change)", good[-1], xytext=(-8, -14), textcoords="offset points",
                    ha="right", fontsize=9, color="#555555")
    ax.text(0.02, 0.96, f"Not topped up: COPV = {icpt:.2f} L + {slope:.3f} x total starting ullage (L)\n"
            f"Ullage at 10%: ox {ull[10][0]:.2f} L, fuel {ull[10][1]:.2f} L" if len(ull) > 10 else "",
            transform=ax.transAxes, va="top", fontsize=8.5, color="#333333")
    ax.set_xlabel("Starting ullage (% of each tank's volume, same in both tanks)")
    ax.set_ylabel("Required COPV volume (L)")
    top = max([y for y in ys_off + ys_on if y == y] or [1.0])
    ax.set_ylim(0, top * 1.15)
    ax.set_title(f"COPV volume vs starting ullage  [{base}, tanks {inp['p_ox']:g}/{inp['p_fuel']:g} bar]",
                 fontsize=10)
    ax.grid(alpha=0.3)
    fig.text(0.99, 0.005, "ox ullage counted as pure N2 (nitrous vapour ignored): safe side",
             ha="right", va="bottom", fontsize=7, color="#8a8a8a")
    fig.tight_layout()
    path = os.path.join(HERE, "copv_vs_ullage.png")
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print(f"Graph saved to {path}")
    return dict(fracs=fracs, ullage_L=ull, V_not_topped=ys_off, V_topped=ys_on, slope=slope, intercept=icpt)


# =============================================================================
# Running it
# =============================================================================
def run(inp, volume_L=None, dt=None, do_csv=False, do_plot=False, do_graphs=False, flows=False):
    try:
        c = setup(inp)
        n = max(120, int(math.ceil(inp['burn'] / 0.05)))
        print("\nSizing...", end="", flush=True)
        r = size(c, n=n, volume_L=volume_L)
        print(" done")
        m = march(c, r['V'], n=n, record=True)
    except ValueError as e:
        print(f"\n{e}")
        return None
    dt = dt or (0.5 if (flows or inp['burn'] < 4) else 1.0)
    report(c, r, m['rows'], dt, checked=volume_L is not None, flows=flows)
    if m.get('failed'):
        print(f"  !! {m['failed']}")
    if do_csv:
        save_csv(m['rows'])
    if do_plot:
        plot_blowdown(c, r, m['rows'])
    if do_graphs:
        graphs(inp)
    return c, r, m


def parse_setting(txt):
    """'T_ox=-20' -> ('T_ox', -20.0) with type checks against SETTINGS."""
    if "=" not in txt:
        raise ValueError(f"'{txt}' should look like name=value")
    k, v = (s.strip() for s in txt.split("=", 1))
    if k not in SETTINGS:
        raise ValueError(f"'{k}' is not a setting. Settings: {', '.join(SETTINGS)}")
    if v.lower() == "none":
        return k, None
    if isinstance(SETTINGS[k], bool):
        if v.lower() in ("true", "1", "yes", "y"):
            return k, True
        if v.lower() in ("false", "0", "no", "n"):
            return k, False
        raise ValueError(f"{k} must be True or False")
    val = float(v)
    return k, int(val) if k == "regulators" else val


def ask(label, allow_blank=False):
    while True:
        txt = input(f"{label}: ").strip()
        if allow_blank and not txt:
            return None
        try:
            val = float(txt)
            if val > 0:
                return val
        except ValueError:
            pass
        print("  Please enter a positive number" + (" (or press Enter to skip)." if allow_blank else "."))


def interactive():
    print("COPV sizing (N2). Settings come from SETTINGS at the top of the file.\n")
    print("  1 = size the COPV from propellant MASSES")
    print("  2 = burn breakdown from MASS FLOW RATES")
    mode = ""
    while mode not in ("1", "2"):
        mode = input("Choose 1 or 2: ").strip()
    inp = dict(SETTINGS)
    if mode == "1":
        inp['m_ox'] = ask("Oxidiser (N2O) mass expelled (kg)")
        inp['m_fuel'] = ask("Fuel (IPA) mass expelled (kg)")
        inp['p_ox'] = ask("Ox tank pressure (bar)")
        inp['p_fuel'] = ask("Fuel tank pressure (bar)")
        inp['p_copv'] = ask("COPV fill pressure (bar)")
        inp['burn'] = ask("Burn time (s)")
    else:
        mdot_ox = ask("Oxidiser (N2O) mass flow rate (kg/s)")
        mdot_fuel = ask("Fuel (IPA) mass flow rate (kg/s)")
        inp['burn'] = ask("Burn time (s)")
        inp['p_ox'] = ask("Ox tank pressure (bar)")
        inp['p_fuel'] = ask("Fuel tank pressure (bar)")
        inp['p_copv'] = ask("COPV fill pressure (bar)")
        inp['m_ox'], inp['m_fuel'] = mdot_ox * inp['burn'], mdot_fuel * inp['burn']
    while True:
        txt = input("Change settings for this run? e.g. T_ox=-10 reg_ratio=1.5 (Enter = keep): ").strip()
        if not txt:
            break
        try:
            for part in txt.split():
                k, v = parse_setting(part)
                inp[k] = v
            break
        except ValueError as e:
            print(f"  {e}")
    vol = ask("Check a specific COPV volume in L (Enter = just size it)", allow_blank=True)
    yes = lambda q: input(q).strip().lower() == "y"
    do_csv = yes("Save the full timeline to copv_timeline.csv? [y/N]: ")
    do_plot = yes("Save a blowdown plot? [y/N]: ")
    do_graphs = yes("Make the four graphs (nitrous T, tank pressure, regulator ratio, ullage)? [y/N]: ")
    run(inp, volume_L=vol, do_csv=do_csv, do_plot=do_plot, do_graphs=do_graphs, flows=(mode == "2"))


def main():
    import sys
    if len(sys.argv) == 1:                        # no options (e.g. VS Code's Run button): ask
        interactive()
        return
    ap = argparse.ArgumentParser(description="COPV N2 pressurant sizing. Other settings: SETTINGS in the file.")
    ap.add_argument("--m-ox", type=float, help="oxidiser (N2O) mass expelled [kg]")
    ap.add_argument("--m-fuel", type=float, help="fuel (IPA) mass expelled [kg]")
    ap.add_argument("--mdot-ox", type=float, help="oxidiser mass flow [kg/s] (flow-rate mode)")
    ap.add_argument("--mdot-fuel", type=float, help="fuel mass flow [kg/s] (flow-rate mode)")
    ap.add_argument("--p-ox", type=float, required=True, help="ox tank pressure [bar]")
    ap.add_argument("--p-fuel", type=float, required=True, help="fuel tank pressure [bar]")
    ap.add_argument("--p-copv", type=float, required=True, help="COPV fill pressure [bar]")
    ap.add_argument("--burn", type=float, required=True, help="burn time [s]")
    ap.add_argument("--volume", type=float, default=None, help="check this COPV volume [L] instead of sizing")
    ap.add_argument("--dt", type=float, default=None, help="timeline step [s]")
    ap.add_argument("--set", nargs="*", default=[], metavar="NAME=VALUE", help="override SETTINGS for this run")
    ap.add_argument("--csv", action="store_true", help="save the full timeline to copv_timeline.csv")
    ap.add_argument("--plot", action="store_true", help="save a blowdown plot")
    ap.add_argument("--graphs", action="store_true", help="save the four sweep graphs")
    a = ap.parse_args()
    flows = a.mdot_ox is not None or a.mdot_fuel is not None
    if flows:
        if a.mdot_ox is None or a.mdot_fuel is None or a.m_ox is not None or a.m_fuel is not None:
            ap.error("flow-rate mode needs --mdot-ox and --mdot-fuel (and no --m-ox/--m-fuel)")
        m_ox, m_fuel = a.mdot_ox * a.burn, a.mdot_fuel * a.burn
    else:
        if a.m_ox is None or a.m_fuel is None:
            ap.error("give --m-ox and --m-fuel, or --mdot-ox and --mdot-fuel")
        m_ox, m_fuel = a.m_ox, a.m_fuel
    inp = dict(SETTINGS, m_ox=m_ox, m_fuel=m_fuel, p_ox=a.p_ox, p_fuel=a.p_fuel, p_copv=a.p_copv, burn=a.burn)
    try:
        for s in a.set:
            k, v = parse_setting(s)
            inp[k] = v
    except ValueError as e:
        ap.error(str(e))
    run(inp, volume_L=a.volume, dt=a.dt, do_csv=a.csv, do_plot=a.plot, do_graphs=a.graphs, flows=flows)


if __name__ == "__main__":
    main()
