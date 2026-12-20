"""
COPV burn simulator: what happens to the tank pressures during the burn for a COPV of a given size?

Sunride feed subteam, Dec 2026. Companion to copv_pressurant.py (the sizing script).
Spec: copv_blowdown_spec.md. Every equation is explained in "How the COPV burn simulator works" (PDF).

YOU TYPE 7 NUMBERS (no defaults):
    ox set pressure, fuel set pressure, COPV fill pressure, COPV volume, burn time,
    design ox flow, design fuel flow
Everything else is in SETTINGS below. Pc_bar and thrust_N (your engine's design point) must be set
there, or the script asks for them.

WHAT IT DOES, STEP BY STEP
 1. Design point: propellant densities and volume flows; propellant loaded = design flow x burn time;
    one flow resistance (CdA) per side back-calculated from tank pressure, chamber pressure and flow
    (Dyer two-phase model for nitrous, or a cavitating venturi); p_min for each regulator.
 2. Quick estimate: usable COPV gas / gas the tanks need per second = how long the tanks can be held
    at constant pressure.
 3. Calibration:
    * heat transfer between tank gas and propellant (hA) tuned so a fully regulated design burn uses
      exactly k x rho_N2(p, T_ullage) x V_prop of nitrogen (same as the sizing script);
    * the E-Reg's fully-open area: the opening that passes the peak gas demand with the COPV at p_min.
 4. Time loop (every dt seconds):
      COPV state (isentropic) -> engine (solve chamber pressure and flows together) ->
      each E-Reg (regulating, or wide open with orifice flow) -> each tank (mass + energy -> p, T) ->
      nitrous boiling floor -> update propellant, ullage, COPV.
    Runs until a tank is empty.
 5. Summary, warnings, tables, graphs (incl. nitrogen mass flow into each tank), CSV.

MAIN ASSUMPTIONS (see the PDF for why)
 * COPV empties isentropically (no heat from its wall); regulator is isenthalpic (Joule-Thomson).
 * One gas node per tank; the ox ullage counts as pure N2 until bulk boiling (boiling floor).
 * All lines, valves, regen channels and injector on each side are lumped into one resistance.
 * c* constant (or from rocketCEA as the mixture ratio shifts, if installed).
 * No E-Reg start-up spike or controller dynamics; no water hammer; fixed line_dp.
 * regulators=1: both tanks at the higher set pressure; the single valve is treated as two parallel
   halves sized for each tank's demand.

USAGE
  python copv_blowdown.py                              # asks you
  python copv_blowdown.py --p-ox 50 --p-fuel 50 --p-copv 300 --volume 9 --burn 8 --mdot-ox 2.0
         --mdot-fuel 0.8 --set Pc_bar=30 thrust_N=5000 T_ox=2.5
  options: --set name=value ...   change SETTINGS for this run only
           --csv  --plots         save the timeline CSV / the four graphs (pressures, temperatures,
                                  engine, nitrogen mass flow into each tank)
           --every 0.25           print a row every 0.25 s
"""
import argparse
import bisect
import math
import os

# Save outputs (CSV, graphs) next to this script, whichever folder it is run from
HERE = os.path.dirname(os.path.abspath(__file__))

# =============================================================================
# SETTINGS  (edit here, or override for one run with --set name=value)
# =============================================================================
SETTINGS = dict(
    # --- Engine design point (REQUIRED: your engine's numbers at the set tank pressures) ---
    Pc_bar=None,           # design chamber pressure [bar]
    thrust_N=None,         # design thrust [N]
    nozzle_exit_mm=None,   # nozzle exit diameter [mm]; None = thrust simply proportional to Pc
    p_amb_bar=1.01325,     # outside air pressure [bar] (pad)
    ox_device="injector",  # "injector" (lines + injector, Dyer model) or "venturi" (cavitating venturi)
    fuel_device="injector",
    use_cea=True,          # update c* with mixture ratio using rocketCEA if installed (else c* constant)
    cea_ox="N2O",          # rocketCEA propellant names
    cea_fuel="Isopropanol",

    # --- Nitrogen margins (same meaning as the sizing script) ---
    k_ox=1.25,             # N2 used / N2 at (set pressure, T_ullage) to fill the ox volume
    k_fuel=1.05,

    # --- Temperatures [C] ---
    T_copv=20.0,           # COPV gas at fill, settled
    T_ox=-20.0,            # nitrous loading temperature
    T_fuel=20.0,           # IPA temperature
    T_ullage=20.0,         # reference temperature in the k definition (keep 20)
    rho_fuel=None,         # IPA density [kg/m3]; None = pure IPA at T_fuel

    # --- Regulators (E-Regs) ---
    regulators=2,          # 2 = one per tank; 1 = one shared (both tanks at the higher set pressure)
    reg_dp=15.0,           # p_min = set pressure + line_dp + reg_dp [bar] (E-Reg ~15-20) ...
    reg_ratio=1.75,        # ... or, if reg_dp is None: p_min = reg_ratio x (set pressure + line_dp)
    line_dp=0.0,           # pressure lost in the line regulator -> tank [bar], fixed

    # --- Pre-pressurisation and ullage ---
    prepress="topped_up",  # "topped_up": tanks at set pressure, COPV refilled afterwards
                           # "not_topped_up": tanks at set pressure, COPV lost that gas
                           # "none": tanks start at self-pressure (ox = vapour pressure, fuel = 1 bar)
    ullage_ox_L=None,      # starting gas space in the ox tank [L]; None = 10% of tank volume
    ullage_fuel_L=None,    # same for fuel

    # --- Checks and numerics ---
    chug_limit=0.15,       # warn if (tank pressure - Pc) / Pc falls below this (lumped drop)
    boil_margin_bar=5.0,   # warn if the ox tank gets this close to nitrous vapour pressure
    dt=0.01,               # time step [s]
)
STRING_SETTINGS = ("prepress", "ox_device", "fuel_device", "cea_ox", "cea_fuel")

# -----------------------------------------------------------------------------
# EXAMPLE (the "example rocket" in the PDF; not a real design):
#   --p-ox 50 --p-fuel 50 --p-copv 300 --volume 9 --burn 8 --mdot-ox 2.0 --mdot-fuel 0.8
#   --set Pc_bar=30 thrust_N=5000 T_ox=2.5 nozzle_exit_mm=90 ullage_ox_L=1.8 ullage_fuel_L=0.7
#   The sizing script asks for 10.26 L here, so 9 L shows the sag.
# -----------------------------------------------------------------------------

K = 273.15
R_U = 8.314462618
M_N2 = 0.0280134
R_N2 = R_U / M_N2           # 296.8 J/(kg K)
GAMMA = 1.4
CP_N2, CV_N2 = 1040.0, 743.0  # only used to shape the heat-transfer relaxation (hA is fitted anyway)
NAN = float("nan")


# =============================================================================
# Helpers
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


def bisect_root(f, lo, hi, n=60):
    """Root of an increasing function f between lo and hi."""
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def ipa_density(T_C):
    return 785.5 - 0.86 * (T_C - 20.0)


# =============================================================================
# Nitrogen properties (CoolProp if installed, else Peng-Robinson). SI units, per kg.
# =============================================================================
class PengRobinsonN2:
    name = "Peng-Robinson (built-in)"
    Tc, Pc, w = 126.192, 33.958e5, 0.0372
    Cv = 20.8
    r2 = math.sqrt(2)

    def __init__(self):
        self.ac = 0.45724 * R_U**2 * self.Tc**2 / self.Pc
        self.b = 0.07780 * R_U * self.Tc / self.Pc
        self.k = 0.37464 + 1.54226*self.w - 0.26992*self.w**2

    def _a(self, T):
        return self.ac * (1 + self.k*(1 - math.sqrt(T/self.Tc)))**2

    def _dadT(self, T):
        return -self.ac * (1 + self.k*(1 - math.sqrt(T/self.Tc))) * self.k / math.sqrt(T*self.Tc)

    def _log_term(self, v):
        b, r2 = self.b, self.r2
        return math.log((v + (1+r2)*b) / (v + (1-r2)*b))

    def P(self, rho, T):
        v, b = M_N2 / rho, self.b
        return R_U*T/(v - b) - self._a(T)/(v*v + 2*b*v - b*b)

    def rho(self, P, T):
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

    def u(self, rho, T):
        v = M_N2 / rho
        return (self.Cv*T + (T*self._dadT(T) - self._a(T)) / (2*self.r2*self.b) * self._log_term(v)) / M_N2

    def h(self, rho, T):
        return self.u(rho, T) + self.P(rho, T) / rho

    def T_from_rho_s(self, rho, s):
        return bisect_root(lambda T: self.s(rho, T) - s, 40.0, 700.0, 70)

    def T_from_rho_u(self, rho, u):
        return bisect_root(lambda T: self.u(rho, T) - u, 40.0, 700.0, 60)


class CoolPropN2:
    name = "CoolProp"

    def __init__(self):
        from CoolProp.CoolProp import PropsSI
        self.PS = PropsSI
        PropsSI('D', 'P', 1e5, 'T', 300.0, 'Nitrogen')

    def P(self, rho, T):
        return self.PS('P', 'D', rho, 'T', T, 'Nitrogen')

    def rho(self, P, T):
        return self.PS('D', 'P', P, 'T', T, 'Nitrogen')

    def s(self, rho, T):
        return self.PS('S', 'D', rho, 'T', T, 'Nitrogen')

    def u(self, rho, T):
        return self.PS('U', 'D', rho, 'T', T, 'Nitrogen')

    def h(self, rho, T):
        return self.PS('H', 'D', rho, 'T', T, 'Nitrogen')

    def T_from_rho_s(self, rho, s):
        return self.PS('T', 'D', rho, 'S', s, 'Nitrogen')

    def T_from_rho_u(self, rho, u):
        return self.PS('T', 'D', rho, 'U', u, 'Nitrogen')


def get_gas():
    try:
        return CoolPropN2()
    except Exception:
        return PengRobinsonN2()


class Isentrope:
    """COPV gas expanding from (rho_start, T_start) at constant entropy: rho -> P, T, h, u."""

    def __init__(self, gas, rho_start, T_start, n=400):
        s0 = gas.s(rho_start, T_start)
        rows = []
        for i in range(n + 1):
            rho = rho_start * (0.004 ** (i / n))
            try:
                T = gas.T_from_rho_s(rho, s0)
                P = gas.P(rho, T)
                h = gas.h(rho, T)
            except Exception:
                break
            rows.append((rho, P, T, h, h - P / rho))
        rows.reverse()
        rhos = [r[0] for r in rows]
        self.rho_lo, self.rho_hi = rhos[0], rhos[-1]
        self.P = Lin(rhos, [r[1] for r in rows])
        self.T = Lin(rhos, [r[2] for r in rows])
        self.h = Lin(rhos, [r[3] for r in rows])
        self.u = Lin(rhos, [r[4] for r in rows])
        self.rho_of_P = Lin([r[1] for r in rows], rhos)


class TankTable:
    """N2 at one fixed pressure: h <-> T <-> rho (fast look-ups while a tank is regulated)."""

    def __init__(self, gas, p_Pa, T_lo=110.0, T_hi=380.0):
        self.p = p_Pa
        Ts = [T_lo + 0.5*i for i in range(int((T_hi - T_lo) / 0.5) + 1)]
        rhos = [gas.rho(p_Pa, T) for T in Ts]
        hs = [gas.h(r, T) for r, T in zip(rhos, Ts)]
        self.T_lo = T_lo
        self.T_of_h = Lin(hs, Ts)
        self.rho_of_h = Lin(hs, rhos)
        self.h_of_T = Lin(Ts, hs)
        self.rho_of_T = Lin(Ts, rhos)


# =============================================================================
# Nitrous oxide saturation properties (ESDU 91022 fits; CoolProp for liquid density if installed)
# =============================================================================
class N2O:
    Tc, Pc, rhoc = 309.57, 72.51e5, 452.0

    def __init__(self):
        try:
            from CoolProp.CoolProp import PropsSI
            PropsSI('P', 'T', 280.0, 'Q', 0, 'NitrousOxide')
            self.PS, self.name = PropsSI, "CoolProp (density) + ESDU 91022"
        except Exception:
            self.PS, self.name = None, "ESDU 91022 fits"
        Ts = [200.0 + 0.1*i for i in range(int((self.Tc - 0.5 - 200.0) / 0.1) + 1)]
        ps = [self._psat(T) for T in Ts]
        hl = [self._hl(T) for T in Ts]
        hv = [self._hv(T) for T in Ts]
        rl = [self._rhol(T) for T in Ts]
        rv = [self._rhov(T) for T in Ts]
        # saturated-liquid entropy from ds = (dh - dp/rho) / T along the saturation line
        sl = [0.0]
        for i in range(1, len(Ts)):
            dT = Ts[i] - Ts[i-1]
            Tm = 0.5 * (Ts[i] + Ts[i-1])
            dh = hl[i] - hl[i-1]
            dp = ps[i] - ps[i-1]
            sl.append(sl[-1] + (dh - dp / (0.5*(rl[i] + rl[i-1]))) / Tm)
        sv = [s + (b - a) / T for s, a, b, T in zip(sl, hl, hv, Ts)]
        self.p_sat = Lin(Ts, ps)          # Pa
        self.T_sat = Lin(ps, Ts)          # K
        self.h_l, self.h_v = Lin(Ts, hl), Lin(Ts, hv)
        self.rho_l, self.rho_v = Lin(Ts, rl), Lin(Ts, rv)
        self.s_l, self.s_v = Lin(Ts, sl), Lin(Ts, sv)
        self.T_lo, self.T_hi = Ts[0], Ts[-1]

    def _psat(self, T):
        Tr = T / self.Tc
        b, e = (-6.71893, 1.35966, -1.3779, -4.051), (1.0, 1.5, 2.5, 5.0)
        return self.Pc * math.exp(sum(bi*(1 - Tr)**ei for bi, ei in zip(b, e)) / Tr)

    def _rhol(self, T):
        Tr = T / self.Tc
        b, e = (1.72328, -0.8395, 0.5106, -0.10412), (1/3, 2/3, 1.0, 4/3)
        return self.rhoc * math.exp(sum(bi*(1 - Tr)**ei for bi, ei in zip(b, e)))

    def _rhov(self, T):
        Tr = T / self.Tc
        b, e = (-1.009, -6.28792, 7.50332, -7.90463, 0.629427), (1/3, 2/3, 1.0, 4/3, 5/3)
        return self.rhoc * math.exp(sum(bi*(1/Tr - 1)**ei for bi, ei in zip(b, e)))

    def _hl(self, T):
        Tr = T / self.Tc
        b, e = (-200.0, 116.043, -917.225, 794.779, -589.587), (0, 1/3, 2/3, 1, 4/3)
        return 1e3 * sum(bi*(1 - Tr)**ei for bi, ei in zip(b, e))

    def _hv(self, T):
        Tr = T / self.Tc
        b, e = (-200.0, 440.055, -459.701, 434.081, -485.338), (0, 1/3, 2/3, 1, 4/3)
        return 1e3 * sum(bi*(1 - Tr)**ei for bi, ei in zip(b, e))

    def rho_liquid(self, T, p):
        """Liquid density [kg/m3] (compressed liquid with CoolProp, else saturated)."""
        if self.PS and p > self.p_sat(T) + 5e3:
            return self.PS('D', 'P', p, 'T', T, 'NitrousOxide')
        return self.rho_l(T)

    def cp_l(self, T):
        return (self.h_l(T + 0.5) - self.h_l(T - 0.5)) / 1.0

    def hfg(self, T):
        return self.h_v(T) - self.h_l(T)

    def hem_curve(self, P1, T1):
        """Effective HEM mass flux (Cd = 1) vs downstream pressure, for an inlet at (P1, T1).

        The HEM flow chokes, so below the choke pressure the flux stays at its maximum:
        G_eff(P2) = max of G(p) for p between P2 and the vapour pressure.
        """
        Pv = self.p_sat(T1)
        rl = self.rho_l(T1)
        h1 = self.h_l(T1) + max(P1 - Pv, 0.0) / rl
        s1 = self.s_l(T1)
        p_lo = 0.5e5
        n = 36
        ps, gs = [], []
        for i in range(n + 1):
            p = Pv - (Pv - p_lo) * i / n
            T2 = self.T_sat(p)
            sl, sv = self.s_l(T2), self.s_v(T2)
            x = min(max((s1 - sl) / (sv - sl), 0.0), 1.0)
            h2 = self.h_l(T2) + x * self.hfg(T2)
            r2 = 1.0 / (x / self.rho_v(T2) + (1 - x) / self.rho_l(T2))
            ps.append(p)
            gs.append(r2 * math.sqrt(max(2.0 * (h1 - h2), 0.0)))
        best, run = [], 0.0
        for g in gs:                       # from the vapour pressure downwards: running maximum
            run = max(run, g)
            best.append(run)
        ps.reverse()
        best.reverse()
        return Lin(ps, best), Pv, rl

    def dyer_flux(self, P1, T1, P2, hem=None):
        """Mass flux per unit CdA [kg/(s m2)] through an orifice, Dyer et al. (2007) blend."""
        if P1 <= P2:
            return 0.0
        if hem is None:
            hem = self.hem_curve(P1, T1)
        G_hem, Pv, rl = hem
        G_spi = math.sqrt(2.0 * rl * (P1 - P2))
        if Pv <= P2:
            return G_spi
        kap = math.sqrt((P1 - P2) / (Pv - P2))
        return kap / (1 + kap) * G_spi + 1 / (1 + kap) * G_hem(P2)


# =============================================================================
# Gas flow through the E-Reg (compressible orifice, real upstream state, gamma = 1.4)
# =============================================================================
CRIT = (2 / (GAMMA + 1)) ** (GAMMA / (GAMMA - 1))       # p/p0 below this: choked (0.528)


def orifice_flux(P0, T0, p):
    """Mass flow per unit CdA [kg/(s m2)] from P0, T0 to p."""
    if P0 <= p:
        return 0.0
    r = p / P0
    if r <= CRIT:
        return P0 * math.sqrt(GAMMA / (R_N2 * T0)) * (2 / (GAMMA + 1)) ** ((GAMMA + 1) / (2 * (GAMMA - 1)))
    return P0 * math.sqrt(2 * GAMMA / ((GAMMA - 1) * R_N2 * T0) * (r ** (2 / GAMMA) - r ** ((GAMMA + 1) / GAMMA)))


# =============================================================================
# Engine: flows and chamber pressure
# =============================================================================
VENTURI_RECOVERY = 0.85     # a cavitating venturi keeps cavitating while downstream < 85% of inlet


def venturi_factor(p_in, p_out):
    """1 while the venturi cavitates; falls smoothly to 0 once the outlet passes 85% of the inlet."""
    lim = VENTURI_RECOVERY * p_in
    if p_out <= lim:
        return 1.0
    return math.sqrt(max(p_in - p_out, 0.0) / (p_in - lim))


class Engine:
    def __init__(self, c):
        inp, n2o = c['inp'], c['n2o']
        self.n2o = n2o
        self.inp = inp
        self.rho_ox, self.rho_f = c['rho_ox'], c['rho_fuel']
        self.Pc_d = inp['Pc_bar'] * 1e5
        self.F_d = inp['thrust_N']
        self.mdot_d = inp['mdot_ox'] + inp['mdot_fuel']
        self.OF_d = inp['mdot_ox'] / inp['mdot_fuel']
        pa = inp['p_amb_bar'] * 1e5
        self.paAe = pa * math.pi / 4 * (inp['nozzle_exit_mm'] / 1e3) ** 2 if inp['nozzle_exit_mm'] else 0.0
        p_ox, p_f, T_ox = c['p_ox'] * 1e5, c['p_fuel'] * 1e5, inp['T_ox'] + K
        if p_ox <= self.Pc_d or p_f <= self.Pc_d:
            raise ValueError("Tank pressures must be above the design chamber pressure.")
        self.ox_venturi = inp['ox_device'] == "venturi"
        self.f_venturi = inp['fuel_device'] == "venturi"
        if self.ox_venturi:
            self.CdA_ox = inp['mdot_ox'] / math.sqrt(2 * self.rho_ox * (p_ox - n2o.p_sat(T_ox)))
        else:
            self.CdA_ox = inp['mdot_ox'] / n2o.dyer_flux(p_ox, T_ox, self.Pc_d)
        if self.f_venturi:
            self.CdA_f = inp['mdot_fuel'] / math.sqrt(2 * self.rho_f * p_f)
        else:
            self.CdA_f = inp['mdot_fuel'] / math.sqrt(2 * self.rho_f * (p_f - self.Pc_d))
        # c* as the mixture ratio shifts
        self.cea, self.cea_note, self._cache = None, "c* constant (rocketCEA off)", {}
        if inp['use_cea']:
            try:
                from rocketcea.cea_obj import CEA_Obj
                self.cea = CEA_Obj(oxName=inp['cea_ox'], fuelName=inp['cea_fuel'])
                self.cstar_d = self.cea.get_Cstar(Pc=inp['Pc_bar'] * 14.5038, MR=self.OF_d)
                self.cea_note = f"c* from rocketCEA ({inp['cea_ox']}/{inp['cea_fuel']})"
            except Exception as e:
                self.cea = None
                self.cea_note = f"c* constant (rocketCEA not available: {type(e).__name__})"

    def cstar_ratio(self, OF, Pc):
        if self.cea is None or not (0.3 < OF < 15) or Pc < 2e5:
            return 1.0
        key = (round(OF, 2), round(Pc / 1e5))
        if key not in self._cache:
            try:
                self._cache[key] = self.cea.get_Cstar(Pc=key[1] * 14.5038, MR=key[0]) / self.cstar_d
            except Exception:
                self._cache[key] = 1.0
        return self._cache[key]

    def flows(self, p_ox, p_f, T_l, Pc, hem):
        n2o = self.n2o
        if self.ox_venturi:
            mo = self.CdA_ox * math.sqrt(2 * self.rho_ox * max(p_ox - n2o.p_sat(T_l), 0.0)) * venturi_factor(p_ox, Pc)
        else:
            mo = self.CdA_ox * n2o.dyer_flux(p_ox, T_l, Pc, hem)
        if self.f_venturi:
            mf = self.CdA_f * math.sqrt(2 * self.rho_f * max(p_f, 0.0)) * venturi_factor(p_f, Pc)
        else:
            mf = self.CdA_f * math.sqrt(2 * self.rho_f * max(p_f - Pc, 0.0))
        return mo, mf

    def solve(self, p_ox, p_f, T_l):
        """Chamber pressure where flow in (which depends on Pc) gives back the same Pc (bisection)."""
        hem = None if self.ox_venturi else self.n2o.hem_curve(p_ox, T_l)

        def resid(Pc):
            mo, mf = self.flows(p_ox, p_f, T_l, Pc, hem)
            OF = mo / mf if mf > 0 else 99.0
            return self.Pc_d * (mo + mf) / self.mdot_d * self.cstar_ratio(OF, Pc) - Pc

        hi = max(p_ox, p_f)
        if resid(0.0) <= 0:
            Pc = 0.0
        else:
            lo = 0.0
            for _ in range(45):
                mid = 0.5 * (lo + hi)
                if resid(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            Pc = 0.5 * (lo + hi)
        mo, mf = self.flows(p_ox, p_f, T_l, Pc, hem)
        return Pc, mo, mf

    def thrust(self, Pc):
        return max((self.F_d + self.paAe) * Pc / self.Pc_d - self.paAe, 0.0)


# =============================================================================
# One tank's gas space (ullage)
# =============================================================================
class Tank:
    def __init__(self, name, gas, p_set_Pa, T_s, hA, sink, table):
        self.name, self.gas = name, gas
        self.p_set = p_set_Pa
        self.table = table                               # TankTable at the set pressure
        self.T_s, self.hA, self.sink = T_s, hA, sink     # surroundings T [K], heat transfer [W/K], loss [kg/s]
        self.m = self.U = self.V = self.p = self.T = 0.0
        self.V_vap = self.m_vap = 0.0                    # nitrous vapour from bulk boiling (ox only)
        self.regulating = True
        self.cold = False

    @property
    def V_n2(self):
        return self.V - self.V_vap

    def fill(self, V, p, T):
        """Ullage V [m3] of N2 at p [Pa], T [K]."""
        self.V, self.p, self.T = V, p, T
        rho = self.gas.rho(p, T)
        self.m = rho * V
        self.U = self.m * self.gas.u(rho, T)
        self.regulating = abs(p - self.p_set) < 1e3

    def h(self):
        return (self.U + self.p * self.V_n2) / self.m

    def try_regulated(self, dt, dV, h_in):
        """Gas needed to hold the set pressure this step (constant-pressure tables). -> (dm, state)."""
        tb = self.table
        m, h = self.m, self.h()
        V2 = self.V_n2 + dV
        loss = self.sink * dt
        dm = tb.rho_of_h(min(h, h_in)) * dV + loss
        st = None
        for _ in range(30):
            m_mix = m + dm
            h_mix = (m * h + dm * h_in) / m_mix
            T_mix = tb.T_of_h(h_mix)
            m_end = m_mix - loss
            f = math.exp(-self.hA * dt / (max(m_end, 1e-9) * CP_N2))
            T_new = self.T_s + (T_mix - self.T_s) * f
            h_new = tb.h_of_T(T_new)
            dm_new = tb.rho_of_h(h_new) * V2 - m + loss
            st = dict(m=m_end, h=h_new, T=T_new, V_n2=V2, Q=m_end * (h_new - h_mix), loss_h=h_mix)
            if abs(dm_new - dm) < 1e-10:
                dm = dm_new
                break
            dm = 0.5 * (dm + dm_new) if _ > 10 else dm_new
        if st['T'] < tb.T_lo + 1:
            self.cold = True
        return dm, st

    def apply_regulated(self, st, dm):
        self.m = st['m']
        self.p = self.p_set
        self.T = st['T']
        self.U = st['m'] * st['h'] - self.p_set * st['V_n2']
        self.V += st['V_n2'] - self.V_n2
        return st['Q'], self.p_set * 0.0      # (heat, extra) bookkeeping handled by caller

    def try_general(self, dt, dV, dm, h_in):
        """Free (unregulated) step: mass + energy -> new p, T. Returns a state dict (not applied)."""
        g = self.gas
        loss = self.sink * dt
        V2 = self.V_n2 + dV
        m2 = self.m + dm - loss
        h_gas = self.h() if self.m > 0 else h_in
        p_avg = self.p
        for _ in range(2):                  # predictor-corrector on the p dV work
            U_a = self.U + dm * h_in - p_avg * dV - loss * h_gas
            rho2 = m2 / V2
            T_a = g.T_from_rho_u(rho2, U_a / m2)
            p_a = g.P(rho2, T_a)
            p_avg = 0.5 * (self.p + p_a)
        f = math.exp(-self.hA * dt / (m2 * CV_N2))
        T_new = self.T_s + (T_a - self.T_s) * f
        u_new = g.u(rho2, T_new)
        return dict(m=m2, U=m2 * u_new, T=T_new, p=g.P(rho2, T_new), V_n2=V2,
                    Q=m2 * u_new - U_a, W=p_avg * dV, loss_h=h_gas)

    def apply_general(self, st):
        self.V += st['V_n2'] - self.V_n2
        self.m, self.U, self.T, self.p = st['m'], st['U'], st['T'], st['p']
        if self.T < 120:
            self.cold = True


# =============================================================================
# Setting up a case
# =============================================================================
def check_inputs(inp):
    for k in ('p_ox', 'p_fuel', 'p_copv', 'V_L', 'burn', 'mdot_ox', 'mdot_fuel'):
        if inp.get(k) is None or inp[k] <= 0:
            raise ValueError(f"{k} must be a positive number.")
    if not inp['Pc_bar'] or not inp['thrust_N']:
        raise ValueError("Set Pc_bar and thrust_N (your engine's design point) in SETTINGS or with --set.")
    if inp['prepress'] not in ("topped_up", "not_topped_up", "none"):
        raise ValueError("prepress must be topped_up, not_topped_up or none.")
    for k in ('ox_device', 'fuel_device'):
        if inp[k] not in ("injector", "venturi"):
            raise ValueError(f"{k} must be injector or venturi.")
    if inp['regulators'] not in (1, 2):
        raise ValueError("regulators must be 1 or 2.")
    for k in ('k_ox', 'k_fuel'):
        if inp[k] < 1.0:
            raise ValueError(f"{k} below 1 can't be right (it would remove gas).")
    if inp['T_ox'] + K >= N2O.Tc - 1:
        raise ValueError("T_ox is too close to nitrous's critical temperature (36.4 C).")


def setup(inp, gas=None, n2o=None):
    check_inputs(inp)
    gas = gas or get_gas()
    n2o = n2o or N2O()
    if inp['regulators'] == 1:
        p_ox = p_fuel = max(inp['p_ox'], inp['p_fuel'])
    else:
        p_ox, p_fuel = inp['p_ox'], inp['p_fuel']
    T_ox, T_f = inp['T_ox'] + K, inp['T_fuel'] + K
    if n2o.p_sat(T_ox) >= p_ox * 1e5:
        raise ValueError(f"Nitrous at {inp['T_ox']:g} C has a vapour pressure of {n2o.p_sat(T_ox)/1e5:.1f} bar, "
                         f"above the {p_ox:g} bar ox set pressure: chill it or raise the set pressure.")
    rho_ox = n2o.rho_liquid(T_ox, p_ox * 1e5)
    rho_f = inp['rho_fuel'] if inp['rho_fuel'] is not None else ipa_density(inp['T_fuel'])
    burn = inp['burn']
    c = dict(inp=inp, gas=gas, n2o=n2o, p_ox=p_ox, p_fuel=p_fuel, rho_ox=rho_ox, rho_fuel=rho_f,
             m_ox=inp['mdot_ox'] * burn, m_fuel=inp['mdot_fuel'] * burn)
    c['V_prop'] = [c['m_ox'] / rho_ox, c['m_fuel'] / rho_f]
    c['Q_d'] = [inp['mdot_ox'] / rho_ox, inp['mdot_fuel'] / rho_f]
    c['p_set'] = [p_ox * 1e5, p_fuel * 1e5]
    c['T_s'] = [T_ox, T_f]
    ull = [inp['ullage_ox_L'], inp['ullage_fuel_L']]
    c['V_ull'] = [(u / 1e3 if u is not None else c['V_prop'][j] / 9.0) for j, u in enumerate(ull)]
    rule = (lambda p: p + inp['reg_dp']) if inp['reg_dp'] is not None else (lambda p: inp['reg_ratio'] * p)
    c['p_min'] = [rule(p + inp['line_dp']) * 1e5 for p in (p_ox, p_fuel)]
    if inp['p_copv'] * 1e5 <= max(c['p_min']):
        raise ValueError(f"COPV fill {inp['p_copv']:g} bar is not above p_min {max(c['p_min'])/1e5:.1f} bar.")
    T_ref = inp['T_ullage'] + K
    c['rho_ref'] = [gas.rho(c['p_set'][j], T_ref) for j in (0, 1)]
    c['k'] = [inp['k_ox'], inp['k_fuel']]
    c['m_k'] = [c['k'][j] * c['rho_ref'][j] * c['V_prop'][j] for j in (0, 1)]
    c['demand_k'] = [c['k'][j] * c['rho_ref'][j] * c['Q_d'][j] for j in (0, 1)]   # kg/s, average
    c['T0'] = inp['T_copv'] + K
    c['rho_fill'] = gas.rho(inp['p_copv'] * 1e5, c['T0'])
    c['isen_full'] = Isentrope(gas, c['rho_fill'], c['T0'])
    c['rho_min'] = c['isen_full'].rho_of_P(max(c['p_min']))
    # Pre-press gas taken from the COPV if it isn't topped up (k method, as in the sizing script)
    c['m_pre'] = sum(c['k'][j] * c['rho_ref'][j] * c['V_ull'][j] for j in (0, 1))
    # Volume the sizing script would ask for (k method, COPV topped up): V = gas needed / usable per m3
    c['V_ref'] = sum(c['m_k']) / (c['rho_fill'] - c['rho_min'])
    c['engine'] = Engine(dict(c, inp=dict(inp, mdot_ox=inp['mdot_ox'], mdot_fuel=inp['mdot_fuel'])))
    return c


# =============================================================================
# Calibration: hA per tank (matches k) and the E-Reg's fully-open area
# =============================================================================
def regulated_burn(c, hA, sink, V=None, n=200):
    """Design burn with both tanks perfectly regulated (no valve limit). -> N2 in, peak demand, T_end."""
    gas, inp = c['gas'], c['inp']
    V = V or c['V_ref']
    isen = c['isen_full']
    mC = c['rho_fill'] * V
    dt = inp['burn'] / n
    tanks = []
    for j in (0, 1):
        tk = Tank("", gas, c['p_set'][j], c['T_s'][j], hA[j], sink[j], c['tables'][j])
        tk.fill(c['V_ull'][j], c['p_set'][j], c['T_s'][j])
        tanks.append(tk)
    used, peak = [0.0, 0.0], [0.0, 0.0]
    for _ in range(n):
        rho = mC / V
        h_in = isen.h(rho)
        dms = []
        for j, tk in enumerate(tanks):
            dm, st = tk.try_regulated(dt, c['Q_d'][j] * dt, h_in)
            dm = max(dm, 0.0)
            tk.apply_regulated(st, dm)
            dms.append(dm)
            used[j] += dm
            peak[j] = max(peak[j], dm / dt)
        mC -= sum(dms)
    return used, peak, [tk.T for tk in tanks]


def calibrate(c):
    """Find hA (and a dissolving sink if needed) per tank so a regulated burn uses k x rho_ref x V_prop."""
    target = c['m_k']
    hA, sink = [0.0, 0.0], [0.0, 0.0]
    info = {}
    def bound(h):
        # reference k with the COPV re-sized for that case (as the sizing script quotes it)
        V = c['V_ref']
        for _ in range(5):
            used, _, Tend = regulated_burn(c, [h, h], [0.0, 0.0], V=V)
            V = sum(used) / (c['rho_fill'] - c['rho_min'])
        return [used[j] / (c['rho_ref'][j] * c['V_prop'][j]) for j in (0, 1)], Tend
    info['k_adiabatic'], Tend0 = bound(0.0)
    info['k_warmed'], _ = bound(1e6)
    info['T_end_adiabatic'] = [T - K for T in Tend0]
    notes = []
    for _pass in range(2):                       # tanks share the COPV, so iterate
        for j in (0, 1):
            def used_with(x, j=j):
                h = list(hA); h[j] = x
                return regulated_burn(c, h, sink)[0][j]
            u_ad = used_with(0.0)
            if target[j] >= u_ad:
                hA[j] = 0.0
                sink[j] = (target[j] - u_ad) / c['inp']['burn']
                continue
            sink[j] = 0.0
            u_hi = used_with(1e6)
            if target[j] <= u_hi:
                hA[j] = 1e6
                continue
            lo, hi = -3.0, 6.0                   # log10(hA), hA from 0.001 to 1e6 W/K
            for _ in range(26):
                mid = 0.5 * (lo + hi)
                if used_with(10 ** mid) > target[j]:
                    lo = mid
                else:
                    hi = mid
            hA[j] = 10 ** (0.5 * (lo + hi))
    c['sink'] = sink
    for j, nm in ((0, "ox"), (1, "fuel")):
        k = c['k'][j]
        if c['sink'][j] > 0:
            notes.append(f"k_{nm} {k:.3f} is above what no heat transfer gives: the extra is "
                         f"treated as N2 lost into the liquid (dissolving), hA = 0.")
        elif hA[j] >= 1e6:
            notes.append(f"k_{nm} {k:.3f} is below the fully-warmed limit {info['k_warmed'][j]:.3f} - physically "
                         f"impossible here; gas held at the propellant temperature instead.")
    used, peak, Tend = regulated_burn(c, hA, sink)
    info['k_check'] = [used[j] / (c['rho_ref'][j] * c['V_prop'][j]) for j in (0, 1)]
    info['peak_demand'] = peak
    info['T_end_regulated'] = [T - K for T in Tend]
    # E-Reg fully-open area. The opening needed at any moment = demand / (flow per unit area at the current
    # COPV state). While regulated the COPV never drops below p_min, so the largest opening ever needed is
    # at most peak demand / flow at p_min - and the demand peaks at the end of the burn, where the COPV
    # reaches p_min, so the two are equal.
    isen = c['isen_full']
    CdA = []
    for j in (0, 1):
        rho = isen.rho_of_P(c['p_min'][j])
        f = orifice_flux(c['p_min'][j], isen.T(rho), c['p_set'][j] + c['inp']['line_dp'] * 1e5)
        CdA.append(peak[j] / f)
    c['hA'], c['sink'], c['CdA_reg'], c['cal'], c['cal_notes'] = hA, sink, CdA, info, notes
    return c


# =============================================================================
# The burn
# =============================================================================
def simulate(c, V=None, dt=None, t_max_factor=4.0):
    """Time-march the burn for a COPV of volume V [m3]. Returns rows (one per step) and a summary."""
    inp, gas, n2o, eng = c['inp'], c['gas'], c['n2o'], c['engine']
    V = V if V is not None else inp['V_L'] / 1e3
    dt = dt or inp['dt']
    line = inp['line_dp'] * 1e5
    mode = inp['prepress']

    # --- COPV at ignition ---
    m_lost = c['m_pre'] if mode == "not_topped_up" else 0.0
    rho_s = c['rho_fill'] - m_lost / V
    if rho_s <= 0.05 * c['rho_fill']:
        raise ValueError("Pre-pressurising the tanks empties this COPV.")
    isen = c['isen_full'] if m_lost == 0 else Isentrope(gas, rho_s, c['T0'])
    mC0 = mC = rho_s * V

    # --- Tanks at ignition ---
    tanks = []
    for j, nm in ((0, "ox"), (1, "fuel")):
        tk = Tank(nm, gas, c['p_set'][j], c['T_s'][j], c['hA'][j], c['sink'][j], c['tables'][j])
        if mode == "none":
            p0 = n2o.p_sat(c['T_s'][0]) if j == 0 else 1.01325e5    # ox: vapour, counted as N2
            tk.fill(c['V_ull'][j], p0, c['T_s'][j])
        else:
            tk.fill(c['V_ull'][j], c['p_set'][j], c['T_s'][j])
        tanks.append(tk)
    m_liq = [c['m_ox'], c['m_fuel']]
    T_l = c['T_s'][0]
    E0 = mC * isen.u(mC / V) + sum(tk.U for tk in tanks)
    N0 = mC + sum(tk.m for tk in tanks)
    W = Qh = lost_m = lost_E = floor_E = 0.0
    t, rows = 0.0, []
    t_lost = [None, None]
    t_up = [0.0 if tk.regulating else None for tk in tanks]     # when each tank first reached set pressure
    floor_on = False
    burn = inp['burn']

    while t < t_max_factor * burn:
        rho = mC / V
        if rho <= isen.rho_lo * 1.001:
            break
        P_C, T_C, h_C = isen.P(rho), isen.T(rho), isen.h(rho)
        Pc, mo, mf = eng.solve(tanks[0].p, tanks[1].p, T_l)
        mdot = [mo, mf]
        step = dt
        for j in (0, 1):
            if mdot[j] > 0:
                step = min(step, m_liq[j] / mdot[j])
        dV = [mdot[j] / (c['rho_ox'] if j == 0 else c['rho_fuel']) * step for j in (0, 1)]
        dms, state = [0.0, 0.0], ["", ""]
        for j, tk in enumerate(tanks):
            cap = c['CdA_reg'][j] * orifice_flux(P_C, T_C, tk.p + line) * step
            # Gas can't flow uphill, and one step mustn't overshoot equal pressures (that makes the flow chatter
            # once the COPV is down to tank pressure). Linearised: moving dm lowers the COPV by a_C*dm and raises
            # the tank by a_t*dm, so at most (P_C - p_tank) / (a_C + a_t) can move; take half (both tanks draw).
            P_down = tk.p + line
            if P_down >= P_C:
                cap = 0.0
            else:
                d = 1e-3 * rho
                a_C = (isen.P(rho + d) - isen.P(rho - d)) / (2 * d) / V
                rho_t = tk.m / max(tk.V_n2, 1e-9)
                a_t = GAMMA * tk.p / max(rho_t, 1e-9) / max(tk.V_n2, 1e-9)
                cap = min(cap, 0.5 * (P_C - P_down) / (a_C + a_t))
            if tk.regulating:
                dm, st = tk.try_regulated(step, dV[j], h_C)
                if 0.0 <= dm <= cap * (1 + 1e-9):
                    Q, _ = tk.apply_regulated(st, dm)
                    Qh += Q
                    W += tk.p_set * dV[j]
                    lost_m += tk.sink * step
                    lost_E += tk.sink * step * st['loss_h']
                    dms[j], state[j] = dm, "reg"
                    continue
                if dm > cap:                                   # valve can't keep up: wide open
                    dm = cap
                    tk.regulating = False
                    if t_lost[j] is None:
                        t_lost[j] = t
                else:                                          # tank above set: valve shut
                    dm = 0.0
            else:
                dm = cap
            st = tk.try_general(step, dV[j], dm, h_C)
            if not tk.regulating and st['p'] > tk.p_set:      # recovering (start-up fill): land on set
                lo, hi = 0.0, dm
                for _ in range(40):
                    mid = 0.5 * (lo + hi)
                    if tk.try_general(step, dV[j], mid, h_C)['p'] > tk.p_set:
                        hi = mid
                    else:
                        lo = mid
                dm = lo
                st = tk.try_general(step, dV[j], dm, h_C)
                tk.regulating = True
                if t_up[j] is None:
                    t_up[j] = t + step
            tk.apply_general(st)
            Qh += st['Q']
            W += st['W']
            lost_m += tk.sink * step
            lost_E += tk.sink * step * st['loss_h']
            dms[j] = dm
            if t_up[j] is None or t_up[j] > t + 1e-12:          # still filling at start-up (or landed this step)
                state[j] = "fill"
            else:
                state[j] = "reg" if tk.regulating else "open"
        mC -= dms[0] + dms[1]

        # --- nitrous boiling floor (ox tank) ---
        tk = tanks[0]
        Pv = n2o.p_sat(T_l)
        if tk.p < Pv - 1.0:
            floor_on = True
            U_before = tk.U
            V_n2_new = tk.m / gas.rho(Pv, tk.T)               # N2 squeezed (at its temperature) to Pv
            V_vap_new = tk.V - V_n2_new
            m_vap_new = n2o.rho_v(T_l) * V_vap_new
            dmv = m_vap_new - tk.m_vap
            if dmv > 0:
                m_liq[0] -= dmv
                tk.V += dmv / c['rho_ox']                     # liquid that boiled frees its volume
                T_l -= n2o.hfg(T_l) * dmv / (max(m_liq[0], 1e-6) * n2o.cp_l(T_l))
                tk.m_vap = m_vap_new
            tk.V_vap = tk.V - V_n2_new
            tk.p = Pv
            tk.U = tk.m * gas.u(tk.m / tk.V_n2, tk.T)
            floor_E += tk.U - U_before

        for j in (0, 1):
            m_liq[j] = max(m_liq[j] - mdot[j] * step, 0.0)
        tanks[0].T_s = T_l                                     # tank gas swaps heat with the liquid
        t += step
        F = eng.thrust(Pc)
        rows.append(dict(
            t=t, P_C=P_C / 1e5, T_C=T_C - K, m_C=mC, h_C=h_C,
            p_ox=tanks[0].p / 1e5, p_fuel=tanks[1].p / 1e5,
            drop_ox=(c['p_set'][0] - tanks[0].p) / 1e5, drop_fuel=(c['p_set'][1] - tanks[1].p) / 1e5,
            Tu_ox=tanks[0].T - K, Tu_fuel=tanks[1].T - K, T_l=T_l - K, p_sat=n2o.p_sat(T_l) / 1e5,
            mdot_ox=mo, mdot_fuel=mf, OF=mo / mf if mf > 0 else NAN, Pc=Pc / 1e5, F=F,
            chug_ox=(tanks[0].p - Pc) / Pc if Pc > 0 else NAN, chug_fuel=(tanks[1].p - Pc) / Pc if Pc > 0 else NAN,
            n2_ox=dms[0] / step, n2_fuel=dms[1] / step, state_ox=state[0], state_fuel=state[1],
            ox_left=m_liq[0], fuel_left=m_liq[1], ull_ox=tanks[0].V * 1e3, ull_fuel=tanks[1].V * 1e3))
        if m_liq[0] <= 1e-9 or m_liq[1] <= 1e-9:
            break

    E_end = mC * isen.u(mC / V) + sum(tk.U for tk in tanks)
    N_end = mC + sum(tk.m for tk in tanks) + lost_m
    summary = dict(
        V=V, rows=rows, t_end=t, t_lost=t_lost, t_up=t_up, floor_on=floor_on, mC0=mC0, P_C0=isen.P(rho_s) / 1e5,
        cold=any(tk.cold for tk in tanks),
        empty=("ox" if m_liq[0] <= 1e-9 else "fuel" if m_liq[1] <= 1e-9 else "none (COPV ran out)"),
        left=m_liq,
        mass_err=(N_end - N0) / N0,
        energy_err=(E_end - (E0 - W + Qh - lost_E + floor_E)) / max(abs(E0), 1.0),
        impulse=sum(r['F'] * (r['t'] - (rows[i-1]['t'] if i else 0.0)) for i, r in enumerate(rows)),
    )
    return summary


# =============================================================================
# Output
# =============================================================================
LINE = "-" * 112


def quick_estimate(c, V):
    """Step 2: how long the tanks can be held at constant pressure (k method)."""
    rho_s = c['rho_fill'] - (c['m_pre'] / V if c['inp']['prepress'] == "not_topped_up" else 0.0)
    isen = c['isen_full'] if rho_s == c['rho_fill'] else Isentrope(c['gas'], rho_s, c['T0'])
    usable = (rho_s - isen.rho_of_P(max(c['p_min']))) * V
    rate = sum(c['demand_k'])
    return usable, rate, usable / rate


def T_after_reg(gas, h, p):
    """Temperature of COPV gas after throttling to p (same enthalpy)."""
    try:
        return bisect_root(lambda T: gas.h(gas.rho(p, T), T) - h, 90.0, 400.0, 40) - K
    except Exception:
        return NAN


def sample_rows(rows, every):
    out, nxt = [], 0.0
    for r in rows:
        if r['t'] + 1e-9 >= nxt:
            out.append(r)
            nxt += every
    if rows and out[-1] is not rows[-1]:
        out.append(rows[-1])
    return out


def report(c, s, every=0.5):
    inp, gas, eng = c['inp'], c['gas'], c['engine']
    V = s['V']
    burn = inp['burn']
    cal = c['cal']
    print(f"\nProperties: N2 {gas.name}; N2O {c['n2o'].name}; {eng.cea_note}")
    print(LINE)
    print("DESIGN POINT")
    print(f"  Tanks          : ox {c['p_ox']:g} bar / fuel {c['p_fuel']:g} bar "
          f"({'one E-Reg per tank' if inp['regulators'] == 2 else 'one shared E-Reg'}); "
          f"line_dp {inp['line_dp']:g} bar")
    print(f"  Propellant     : N2O {c['m_ox']:.2f} kg at {inp['T_ox']:g} C ({c['rho_ox']:.1f} kg/m3, "
          f"{c['Q_d'][0]*1e3:.3f} L/s); IPA {c['m_fuel']:.2f} kg ({c['rho_fuel']:.1f} kg/m3, {c['Q_d'][1]*1e3:.3f} L/s)")
    print(f"  Engine         : Pc {inp['Pc_bar']:g} bar, thrust {inp['thrust_N']:g} N, O/F {eng.OF_d:.2f}; "
          f"resistances CdA ox {eng.CdA_ox*1e6:.2f} mm2 ({inp['ox_device']}), fuel {eng.CdA_f*1e6:.2f} mm2 "
          f"({inp['fuel_device']})")
    print(f"  Ullage at start: ox {c['V_ull'][0]*1e3:.2f} L, fuel {c['V_ull'][1]*1e3:.2f} L; pre-press: {inp['prepress']}")
    print(f"  COPV           : {V*1e3:.2f} L at {inp['p_copv']:g} bar, {inp['T_copv']:g} C "
          f"({c['rho_fill']:.1f} kg/m3, {c['rho_fill']*V:.3f} kg N2)"
          + (f"; after pre-press {s['P_C0']:.1f} bar" if inp['prepress'] == "not_topped_up" else ""))
    print(f"  p_min          : ox {c['p_min'][0]/1e5:.1f} bar, fuel {c['p_min'][1]/1e5:.1f} bar")
    print(LINE)
    usable, rate, t_hold = quick_estimate(c, V)
    print("QUICK ESTIMATE (k method)")
    print(f"  Usable gas above p_min {usable:.3f} kg / tanks need {rate:.4f} kg/s "
          f"(ox {c['demand_k'][0]:.4f}, fuel {c['demand_k'][1]:.4f})  ->  constant pressure for about "
          f"{t_hold:.2f} s of {burn:g} s")
    print(f"  The sizing script (same k, reg rule, topped up) would ask for {c['V_ref']*1e3:.2f} L.")
    print(LINE)
    print("CALIBRATION")
    print(f"  Heat transfer hA (tuned so regulated N2 use = k): ox {c['hA'][0]:.3g} W/K, fuel {c['hA'][1]:.3g} W/K"
          f"   [k check: {cal['k_check'][0]:.3f} / {cal['k_check'][1]:.3f}]")
    print(f"  For reference (COPV re-sized for each case): k with no heat swapped {cal['k_adiabatic'][0]:.3f} / "
          f"{cal['k_adiabatic'][1]:.3f} (tank gas ends near {cal['T_end_adiabatic'][0]:.0f} C); gas fully warmed to "
          f"the propellant {cal['k_warmed'][0]:.3f} / {cal['k_warmed'][1]:.3f}")
    if any(c['sink']):
        print(f"  N2 lost into the liquid: ox {c['sink'][0]*1e3:.2f} g/s, fuel {c['sink'][1]*1e3:.2f} g/s")
    for n in c['cal_notes']:
        print(f"  !  {n}")
    print(f"  E-Reg fully-open area = largest opening the regulated burn needs (peak N2 demand "
          f"{cal['peak_demand'][0]*1e3:.1f} / {cal['peak_demand'][1]*1e3:.1f} g/s with the COPV at p_min): "
          f"ox {c['CdA_reg'][0]*1e6:.2f} mm2, fuel {c['CdA_reg'][1]*1e6:.2f} mm2")
    print(LINE)

    rows = sample_rows(s['rows'], every)
    print(f"TIMELINE - COPV, regulators and tanks ({V*1e3:.2f} L COPV)   [reg = holding set pressure, "
          f"open = valve wide open]")
    print(f"{'t':>6} {'COPV':>7} {'COPV':>6} {'after':>6} {'ox':>6} {'below':>6} {'fuel':>6} {'below':>6}"
          f" {'ox gas':>7} {'fuel gas':>8} {'N2O':>6} {'N2O':>6} {'N2 ox':>6} {'N2 fuel':>7} {'state':>9}")
    print(f"{'(s)':>6} {'bar':>7} {'T C':>6} {'reg C':>6} {'bar':>6} {'set':>6} {'bar':>6} {'set':>6}"
          f" {'T C':>7} {'T C':>8} {'T C':>6} {'psat':>6} {'g/s':>6} {'g/s':>7} {'ox/fuel':>9}")
    for r in rows:
        Tr = T_after_reg(gas, r['h_C'], r['p_ox'] * 1e5)
        print(f"{r['t']:6.2f} {r['P_C']:7.1f} {r['T_C']:6.1f} {Tr:6.1f} {r['p_ox']:6.2f} {r['drop_ox']:6.2f}"
              f" {r['p_fuel']:6.2f} {r['drop_fuel']:6.2f} {r['Tu_ox']:7.1f} {r['Tu_fuel']:8.1f} {r['T_l']:6.1f}"
              f" {r['p_sat']:6.1f} {r['n2_ox']*1e3:6.1f} {r['n2_fuel']*1e3:7.1f} {r['state_ox']+'/'+r['state_fuel']:>9}")
    print()
    print("TIMELINE - engine")
    print(f"{'t':>6} {'ox flow':>8} {'fuel flow':>9} {'O/F':>5} {'Pc':>6} {'thrust':>7} {'dp/Pc':>6} {'dp/Pc':>6}"
          f" {'N2O left':>8} {'IPA left':>8} {'ox ull.':>7} {'fuel ull':>8}")
    print(f"{'(s)':>6} {'kg/s':>8} {'kg/s':>9} {'':>5} {'bar':>6} {'N':>7} {'ox':>6} {'fuel':>6}"
          f" {'kg':>8} {'kg':>8} {'L':>7} {'L':>8}")
    for r in rows:
        print(f"{r['t']:6.2f} {r['mdot_ox']:8.3f} {r['mdot_fuel']:9.3f} {r['OF']:5.2f} {r['Pc']:6.2f} {r['F']:7.0f}"
              f" {r['chug_ox']:6.2f} {r['chug_fuel']:6.2f} {r['ox_left']:8.3f} {r['fuel_left']:8.3f}"
              f" {r['ull_ox']:7.2f} {r['ull_fuel']:8.2f}")
    print(LINE)

    # --- summary ---
    R_all = s['rows']
    t_up = max((x if x is not None else s['t_end']) for x in s['t_up'])
    R = [r for r in R_all if r['t'] >= t_up - 1e-9] or R_all[-1:]
    print("SUMMARY")
    if t_up > 0:
        ups = ", ".join(f"{nm} {'never' if x is None else f'{x:.2f} s'}" for nm, x in zip(("ox", "fuel"), s['t_up']))
        print(f"  Start-up   : tanks reached set pressure at {ups} (figures below are after start-up;")
        print(f"               lowest thrust during start-up {min(r['F'] for r in R_all):.0f} N)")
    for j, nm, key in ((0, "Ox  ", "p_ox"), (1, "Fuel", "p_fuel")):
        pset = c['p_set'][j] / 1e5
        pmin = min(r[key] for r in R)
        tl = s['t_lost'][j]
        if tl is None:
            print(f"  {nm} tank : held at {pset:g} bar for the whole burn" + (" (after start-up)" if t_up > 0 else ""))
        else:
            when = f"lost regulation at {tl:.2f} s"
            print(f"  {nm} tank : {when}; lowest {pmin:.2f} bar = {pset - pmin:.2f} bar "
                  f"({(pset - pmin) / pset * 100:.1f}%) below set")
    I_d = inp['thrust_N'] * burn
    print(f"  Burn       : {s['t_end']:.2f} s (planned {burn:g} s); ended because {s['empty']} tank emptied"
          if s['empty'] in ("ox", "fuel") else f"  Burn       : stopped at {s['t_end']:.2f} s ({s['empty']})")
    print(f"  Left over  : N2O {s['left'][0]:.3f} kg, IPA {s['left'][1]:.3f} kg")
    print(f"  Impulse    : {s['impulse']:.0f} N s vs design {I_d:.0f} N s ({(s['impulse']/I_d - 1)*100:+.1f}%)")
    OFs = [r['OF'] for r in R if r['OF'] == r['OF']]
    print(f"  Pc / thrust: lowest {min(r['Pc'] for r in R):.2f} bar / {min(r['F'] for r in R):.0f} N; "
          f"O/F from {min(OFs):.2f} to {max(OFs):.2f}")
    for j, nm, key in ((0, "ox", 'n2_ox'), (1, "fuel", 'n2_fuel')):
        st = n2_flow_stats(R, key, 'state_' + nm, c['demand_k'][j])
        print(f"  N2 {nm:<4} flow: k average {st['k_avg']*1e3:.1f} g/s. While regulated: {st['first']*1e3:.1f} g/s at start, "
              f"lowest {st['low']*1e3:.1f} at {st['t_low']:.2f} s, {st['last']*1e3:.1f} at {st['t_last']:.2f} s; "
              f"peak {st['peak']*1e3:.1f} g/s at {st['t_peak']:.2f} s"
              + (f". Last 0.1 s before burnout: {st['end']*1e3:.1f} g/s on average (valve wide open)" if st['opened'] else ""))
    print(f"  COPV end   : {R[-1]['P_C']:.1f} bar, {R[-1]['T_C']:.1f} C, {R[-1]['m_C']:.3f} kg left")
    print(f"  Checks     : N2 mass balance error {s['mass_err']*100:.3f}%, energy balance error "
          f"{s['energy_err']*100:.3f}%")
    warn = []
    if s['floor_on']:
        warn.append("Ox tank reached the nitrous vapour pressure: bulk boiling held it up (boiling floor).")
    marg = min(r['p_ox'] - r['p_sat'] for r in R)
    if marg < inp['boil_margin_bar']:
        warn.append(f"Ox tank came within {marg:.1f} bar of nitrous vapour pressure: expect boiling in the feed "
                    f"line / two-phase flow at the injector.")
    chs = [min(r['chug_ox'], r['chug_fuel']) for r in R if r['Pc'] > 0 and r['mdot_fuel'] > 0 and r['mdot_ox'] > 0]
    ch = min(chs) if chs else NAN
    if ch < inp['chug_limit']:
        warn.append(f"Lumped pressure drop fell to {ch*100:.0f}% of Pc (limit {inp['chug_limit']*100:.0f}%): "
                    f"chugging risk.")
    for dev, key, nm in ((inp['ox_device'], 'p_ox', "ox"), (inp['fuel_device'], 'p_fuel', "fuel")):
        if dev == "venturi" and any(r['Pc'] > VENTURI_RECOVERY * r[key] for r in R):
            warn.append(f"The {nm} venturi stopped cavitating (Pc above {VENTURI_RECOVERY*100:.0f}% of tank pressure): "
                        f"its flow then depends on Pc.")
    Tmin = min(T_after_reg(gas, r['h_C'], r['p_ox'] * 1e5) for r in sample_rows(R_all, 0.5))
    warn.append(f"Coldest gas after the regulators: about {Tmin:.0f} C (check seals and sensors).")
    if s['cold']:
        warn.append("Tank gas got below ~120 K in the model (near liquefaction): results unreliable there.")
    for w in warn:
        print(f"  !  {w}")
    print("  Notes: start-up spike, controller dynamics and water hammer are not modelled; hA is tuned while")
    print("         regulated and assumed unchanged during the sag (check with cold-flow data).")
    print(LINE)


def smooth(R, key, window=0.1):
    """Centred moving average over `window` seconds (removes step-to-step chatter when the boiling floor
    holds the ox tank and the COPV is within a fraction of a bar of it). The window shrinks symmetrically
    at the ends so the curve doesn't hook at ignition or burnout."""
    t = [r['t'] for r in R]
    v = [r[key] for r in R]
    out = []
    for i, ti in enumerate(t):
        hw = min(window / 2, ti - t[0], t[-1] - ti)
        lo = bisect.bisect_left(t, ti - hw - 1e-12)
        hi = bisect.bisect_right(t, ti + hw + 1e-12)
        out.append(sum(v[lo:hi]) / (hi - lo))
    return out


def n2_flow_stats(R, key, skey, k_avg):
    """Nitrogen mass flow into one tank: values while regulated (after start-up) and at burnout."""
    reg = [r for r in R if r[skey] == "reg"] or R
    pk = max(reg, key=lambda r: r[key])
    lo = min(reg, key=lambda r: r[key])
    end = [r[key] for r in R if r['t'] >= R[-1]['t'] - 0.1]       # last 0.1 s, averaged
    return dict(k_avg=k_avg, first=reg[0][key], t_first=reg[0]['t'], last=reg[-1][key], t_last=reg[-1]['t'],
                peak=pk[key], t_peak=pk['t'], low=lo[key], t_low=lo['t'], end=sum(end) / len(end),
                opened=R[-1][skey] == "open")


def save_csv(s, path="blowdown_timeline.csv"):
    import csv
    keys = [k for k in s['rows'][0].keys() if k not in ('h_C',)]
    path = os.path.join(HERE, path)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in s['rows']:
            w.writerow([r[k] if isinstance(r[k], str) else f"{r[k]:.6g}" for k in keys])
    print(f"Timeline saved to {path}")


def make_plots(c, s, prefix="blowdown"):
    name = prefix
    prefix = os.path.join(HERE, prefix)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    BLUE, ORANGE, AQUA, GREY, TXT = "#257de0", "#f47230", "#00b894", "#8a8a8a", "#333333"
    plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True,
                         'grid.color': '#e6e6e6', 'legend.frameon': False, 'font.size': 9})
    R, inp = s['rows'], c['inp']
    t = [r['t'] for r in R]
    burn = inp['burn']
    title = (f"{s['V']*1e3:.2f} L COPV at {inp['p_copv']:g} bar, tanks {c['p_ox']:g}/{c['p_fuel']:g} bar, "
             f"planned burn {burn:g} s")

    def mark(ax):
        ax.axvline(burn, color=GREY, ls=":", lw=1)
        for j, col in ((0, BLUE), (1, ORANGE)):
            if s['t_lost'][j] is not None:
                ax.axvline(s['t_lost'][j], color=col, ls="--", lw=0.8)

    # 1. pressures (two panels: COPV and tanks have very different scales)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    a1.plot(t, [r['P_C'] for r in R], color=BLUE, lw=2, label="COPV")
    a1.axhline(max(c['p_min']) / 1e5, color=GREY, ls="--", lw=1, label="p_min")
    a1.set_ylabel("COPV pressure (bar)"); a1.set_ylim(bottom=0); a1.legend(fontsize=8); mark(a1)
    a2.plot(t, [r['p_ox'] for r in R], color=BLUE, lw=2, label="ox tank")
    a2.plot(t, [r['p_fuel'] for r in R], color=ORANGE, lw=2, label="fuel tank")
    a2.plot(t, [r['p_sat'] for r in R], color=AQUA, lw=1.5, ls="-.", label="nitrous vapour pressure")
    a2.plot(t, [r['Pc'] for r in R], color=GREY, lw=1.5, label="chamber pressure")
    a2.set_ylabel("Pressure (bar)"); a2.set_xlabel("Time from ignition (s)"); a2.set_ylim(bottom=0)
    a2.legend(fontsize=8, loc="lower left"); mark(a2)
    fig.suptitle("Pressures  [" + title + "]\ndotted line = planned burn end, dashed = regulation lost", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{prefix}_pressures.png", dpi=150); plt.close(fig)

    # 2. temperatures
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(t, [r['T_C'] for r in R], color=BLUE, lw=2, label="COPV gas")
    ax.plot(t, [r['Tu_ox'] for r in R], color=AQUA, lw=2, label="ox tank gas")
    ax.plot(t, [r['Tu_fuel'] for r in R], color=ORANGE, lw=2, label="fuel tank gas")
    ax.plot(t, [r['T_l'] for r in R], color=GREY, lw=1.5, ls="-.", label="nitrous liquid")
    ax.set_xlabel("Time from ignition (s)"); ax.set_ylabel("Temperature (C)"); ax.legend(fontsize=8); mark(ax)
    ax.set_title("Temperatures  [" + title + "]", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{prefix}_temperatures.png", dpi=150); plt.close(fig)

    # 3. engine (three panels: different units)
    fig, (a1, a2, a3) = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
    a1.plot(t, [r['mdot_ox'] for r in R], color=BLUE, lw=2, label="ox")
    a1.plot(t, [r['mdot_fuel'] for r in R], color=ORANGE, lw=2, label="fuel")
    a1.set_ylabel("Flow (kg/s)"); a1.set_ylim(bottom=0); a1.legend(fontsize=8); mark(a1)
    a2.plot(t, [r['Pc'] for r in R], color=BLUE, lw=2)
    a2.set_ylabel("Chamber pressure (bar)"); a2.set_ylim(bottom=0); mark(a2)
    a3.plot(t, [r['F'] for r in R], color=BLUE, lw=2)
    a3.set_ylabel("Thrust (N)"); a3.set_ylim(bottom=0); a3.set_xlabel("Time from ignition (s)"); mark(a3)
    fig.suptitle("Engine  [" + title + "]\ndotted line = planned burn end, dashed = regulation lost", fontsize=10)
    fig.tight_layout(); fig.savefig(f"{prefix}_engine.png", dpi=150); plt.close(fig)

    # 4. nitrogen mass flow into each tank (two panels, same unit; each tank on its own scale)
    fig, axes = plt.subplots(2, 1, figsize=(8, 6.4), sharex=True)
    for ax, j, nm, key, col in ((axes[0], 0, "ox", 'n2_ox', BLUE), (axes[1], 1, "fuel", 'n2_fuel', ORANGE)):
        Rp = [r for r in R if r['state_' + nm] != "fill"]   # leave out the start-up fill (huge, brief)
        if not Rp:
            continue
        sm = smooth(Rp, key)                               # smoothing only where the valve is wide open
        ys = [(v if r['state_' + nm] == "open" else r[key]) * 1e3 for r, v in zip(Rp, sm)]
        ax.plot([r['t'] for r in Rp], ys, color=col, lw=2, label=f"{nm} tank")
        kav = c['demand_k'][j] * 1e3
        ax.axhline(kav, color=GREY, ls="--", lw=1)
        ax.text(0.30, kav, f" k average {kav:.1f} g/s", color=GREY, fontsize=8, va="bottom", ha="left",
                transform=ax.get_yaxis_transform())
        st = n2_flow_stats(Rp, key, 'state_' + nm, c['demand_k'][j])
        ax.plot([st['t_peak']], [st['peak'] * 1e3], "o", color=col, ms=7, mec="white", mew=1.5)
        early = st['t_peak'] < 0.25 * burn
        ax.annotate(f"peak {st['peak']*1e3:.1f} g/s" + (" (start-up: warm starting\nullage gas cools and shrinks)"
                                                      if early else ""),
                    (st['t_peak'], st['peak'] * 1e3), xytext=(10, 4) if early else (-10, 6),
                    textcoords="offset points", ha="left" if early else "right", fontsize=8, color=TXT)
        ax.set_ylabel(f"N2 into {nm} tank (g/s)")
        ax.set_ylim(0, max(r[key] for r in Rp) * 1e3 * 1.18)
        mark(ax)
    axes[1].set_xlabel("Time from ignition (s)")
    fig.suptitle("Nitrogen mass flow into each tank  [" + title + "]\nrises while regulated (gas arrives colder), "
                 "falls once the valve is wide open (dashed); dotted = planned burn end", fontsize=10)
    fig.text(0.99, 0.005, "wide-open phase shown as a 0.1 s moving average", ha="right", va="bottom", fontsize=7,
             color=GREY)
    fig.tight_layout(); fig.savefig(f"{prefix}_n2_flow.png", dpi=150); plt.close(fig)
    print(f"Graphs saved in {HERE}: {name}_pressures.png, {name}_temperatures.png, {name}_engine.png, "
          f"{name}_n2_flow.png")


# =============================================================================
# Running it
# =============================================================================
def prepare(inp):
    c = setup(inp)
    c['tables'] = [TankTable(c['gas'], c['p_set'][j]) for j in (0, 1)]
    calibrate(c)
    return c


def run(inp, every=0.5, do_csv=False, do_plots=False):
    try:
        print("\nSetting up and calibrating...", end="", flush=True)
        c = prepare(inp)
        print(" simulating...", end="", flush=True)
        s = simulate(c)
        print(" done")
    except ValueError as e:
        print(f"\n{e}")
        return None
    report(c, s, every)
    if do_csv:
        save_csv(s)
    if do_plots:
        make_plots(c, s)
    return c, s


def parse_setting(txt):
    if "=" not in txt:
        raise ValueError(f"'{txt}' should look like name=value")
    k, v = (x.strip() for x in txt.split("=", 1))
    if k not in SETTINGS:
        raise ValueError(f"'{k}' is not a setting. Settings: {', '.join(SETTINGS)}")
    if k in STRING_SETTINGS:
        return k, v
    if v.lower() == "none":
        return k, None
    if isinstance(SETTINGS[k], bool):
        return k, v.lower() in ("true", "1", "yes", "y")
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
        print("  Please enter a positive number.")


def interactive():
    print("COPV burn simulator (N2, E-Regs). Settings come from SETTINGS at the top of the file.\n")
    inp = dict(SETTINGS)
    inp['p_ox'] = ask("Ox tank set pressure (bar)")
    inp['p_fuel'] = ask("Fuel tank set pressure (bar)")
    inp['p_copv'] = ask("COPV fill pressure (bar)")
    inp['V_L'] = ask("COPV volume (L)")
    inp['burn'] = ask("Planned burn time (s)")
    inp['mdot_ox'] = ask("Design ox flow (kg/s)")
    inp['mdot_fuel'] = ask("Design fuel flow (kg/s)")
    if not inp['Pc_bar']:
        inp['Pc_bar'] = ask("Design chamber pressure (bar)  [set Pc_bar in SETTINGS to skip this]")
    if not inp['thrust_N']:
        inp['thrust_N'] = ask("Design thrust (N)  [set thrust_N in SETTINGS to skip this]")
    while True:
        txt = input("Change settings for this run? e.g. T_ox=2.5 prepress=none (Enter = keep): ").strip()
        if not txt:
            break
        try:
            for part in txt.split():
                k, v = parse_setting(part)
                inp[k] = v
            break
        except ValueError as e:
            print(f"  {e}")
    yes = lambda q: input(q).strip().lower() == "y"
    do_csv = yes("Save the full timeline to blowdown_timeline.csv? [y/N]: ")
    do_plots = yes("Save the four graphs (pressures, temperatures, engine, nitrogen flow)? [y/N]: ")
    run(inp, do_csv=do_csv, do_plots=do_plots)


def main():
    import sys
    if len(sys.argv) == 1:
        interactive()
        return
    ap = argparse.ArgumentParser(description="COPV burn simulator. Other settings: SETTINGS in the file.")
    ap.add_argument("--p-ox", type=float, required=True, help="ox tank set pressure [bar]")
    ap.add_argument("--p-fuel", type=float, required=True, help="fuel tank set pressure [bar]")
    ap.add_argument("--p-copv", type=float, required=True, help="COPV fill pressure [bar]")
    ap.add_argument("--volume", type=float, required=True, help="COPV volume [L]")
    ap.add_argument("--burn", type=float, required=True, help="planned burn time [s]")
    ap.add_argument("--mdot-ox", type=float, required=True, help="design ox flow [kg/s]")
    ap.add_argument("--mdot-fuel", type=float, required=True, help="design fuel flow [kg/s]")
    ap.add_argument("--set", nargs="*", default=[], metavar="NAME=VALUE", help="override SETTINGS for this run")
    ap.add_argument("--every", type=float, default=0.5, help="print a timeline row every ... s")
    ap.add_argument("--csv", action="store_true", help="save blowdown_timeline.csv")
    ap.add_argument("--plots", action="store_true", help="save the four graphs")
    a = ap.parse_args()
    inp = dict(SETTINGS, p_ox=a.p_ox, p_fuel=a.p_fuel, p_copv=a.p_copv, V_L=a.volume, burn=a.burn,
               mdot_ox=a.mdot_ox, mdot_fuel=a.mdot_fuel)
    try:
        for x in a.set:
            k, v = parse_setting(x)
            inp[k] = v
    except ValueError as e:
        ap.error(str(e))
    run(inp, every=a.every, do_csv=a.csv, do_plots=a.plots)


if __name__ == "__main__":
    main()
