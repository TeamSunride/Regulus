# COPV pressurant scripts

Two Python scripts for sizing the nitrogen COPV of a regulated N₂O/IPA feed system, and for
checking what happens during the burn if the COPV is smaller than it should be.
Sunride feed subteam, University of Sheffield.

| Script | Question it answers |
|---|---|
| `copv_pressurant.py` | How much nitrogen do the tanks need, and how big must the COPV be? |
| `copv_blowdown.py` | For a COPV of a given size, how do the tank pressures, temperatures, flows, chamber pressure and thrust change through the burn? |

Run the sizing script first. Then put its answer, or the bottle you can actually get, into the
burn simulator.

---

## Requirements

- Python 3.8 or newer
- `matplotlib`, only for the graphs (`pip install matplotlib`)
- Optional:
  - `CoolProp` for property data. Without it the scripts use built-in Peng-Robinson for nitrogen and ESDU 91022 fits for nitrous; the two agree to within about 1%.
  - `rocketcea`, so the burn simulator can update c* as the mixture ratio shifts. Without it c* is held constant.

No other packages are needed.

---

## Quick start

Both scripts ask for their main inputs if you run them with no options (this also works with VS
Code's Run button):

```bash
python3 copv_pressurant.py
python3 copv_blowdown.py
```

Or give everything on the command line:

```bash
# Size the COPV from flow rates (2.0 kg/s N2O, 0.8 kg/s IPA, 8 s, tanks at 50 bar, COPV at 300 bar)
python3 copv_pressurant.py --mdot-ox 2.0 --mdot-fuel 0.8 --burn 8 --p-ox 50 --p-fuel 50 --p-copv 300

# ... or from propellant masses
python3 copv_pressurant.py --m-ox 16 --m-fuel 6.4 --p-ox 50 --p-fuel 50 --p-copv 300 --burn 8

# Simulate the burn with a 9 L COPV
python3 copv_blowdown.py --p-ox 50 --p-fuel 50 --p-copv 300 --volume 9 --burn 8 \
    --mdot-ox 2.0 --mdot-fuel 0.8 \
    --set Pc_bar=30 thrust_N=5000 T_ox=2.5 nozzle_exit_mm=90 ullage_ox_L=1.8 ullage_fuel_L=0.7
```

Useful options (both scripts):

| Option | What it does |
|---|---|
| `--set name=value ...` | Change any entry in `SETTINGS` for this run only (e.g. `--set T_ox=-10 reg_dp=20`) |
| `--csv` | Save the full timeline as a CSV |
| `--plot` / `--plots` | Save the graphs |
| `--graphs` | Sizing script: four sweep graphs (COPV volume vs nitrous temperature, tank pressure, regulator ratio, starting ullage) |
| `--volume L` | Sizing script: check a given COPV volume instead of sizing one |
| `--every 0.25` | Burn simulator: print a timeline row every 0.25 s |

Outputs (CSV, PNG) are saved next to the script, whichever folder you run it from.

**Check `SETTINGS` at the top of each file before trusting a result.** The temperatures, the k
margins and the regulator settings change the answer a lot.

---

## copv_pressurant.py (sizing)

**Method**

1. The liquid leaving each tank has to be replaced with nitrogen while the regulators hold the
   tanks at constant pressure.
2. Nitrogen needed per tank: `m = k × ρ_N2(tank pressure, 20 °C) × propellant volume`.
   The margin `k` covers gas cooling in the tank and nitrogen dissolving into the nitrous.
   Alternatively, `k_from_model=True` works `k` out from a cold-gas and dissolution model, which is
   conservative.
3. The COPV empties isentropically (no heat from the bottle wall), using **real-gas** nitrogen.
   At 300 bar it holds about 9% less than the ideal-gas law says, and its gas cools to about
   −80 °C as it empties.
4. The COPV must still be at `p_min` at burnout so the regulator keeps control:
   - E-Reg: `p_min = tank pressure + reg_dp` (about 15–20 bar)
   - Mechanical regulator: `p_min = reg_ratio × tank pressure` (about 1.75–2)

   The answer is the smallest COPV that ends exactly at `p_min`.

**Choosing k** (it's the biggest uncertainty; a cold-flow test is the way to pin it down):

| | k_ox | k_fuel |
|---|---|---|
| Optimistic (lower bound) | 1.25 | 1.05 |
| Reasonable | 1.30 | 1.25 |
| Conservative | 1.42 | 1.41 |

**Main settings:** `k_ox`, `k_fuel`, `T_copv`, `T_ox`, `T_fuel`, `regulators` (1 or 2), `reg_dp` or
`reg_ratio`, `line_dp`, `ullage_ox_L`, `ullage_fuel_L`, and `copv_topped_up` (whether the COPV is
refilled after the tanks are pressurised).

**Prints:** the nitrogen needed per tank, the required COPV volume, the COPV state at burnout, and
second-by-second timelines. In flow-rate mode the timelines include the nitrogen flow through each
regulator.

---

## copv_blowdown.py (burn simulator)

Takes the seven main inputs (tank set pressures, COPV fill pressure, COPV volume, burn time, design
flows) and the engine design point (`Pc_bar`, `thrust_N` in `SETTINGS` or `--set`).

**Each time step (0.01 s):**

1. COPV state from the real-gas isentrope.
2. Engine:
   - chamber pressure and both flows solved together;
   - nitrous through a Dyer two-phase model, or a cavitating venturi;
   - IPA through an incompressible orifice;
   - thrust from Pc and the nozzle exit area.
3. Each E-Reg either holds its tank at set pressure, or, once the COPV can't keep up, sits wide open
   with choked or unchoked orifice flow. Its fully-open area is sized from the peak nitrogen demand
   with the COPV at `p_min`.
4. Each tank's gas: mass and energy balance with real-gas nitrogen, plus heat exchange with the
   propellant. The heat transfer (hA) is tuned so a regulated burn uses the same nitrogen as the
   sizing script's k.
5. Nitrous boiling floor: the ox tank can't fall below the nitrous vapour pressure.

It runs until a tank empties.

**Pre-pressurisation** (`prepress`): `topped_up`, `not_topped_up` or `none`.

**Prints and plots:**
- a design-point summary
- a quick constant-pressure estimate
- the calibration values (hA, E-Reg area)
- timelines
- a summary: when regulation is lost, the lowest tank pressures, impulse, lowest thrust, nitrogen flow, and warnings (chugging margin, nitrous boiling, cold gas)

The four graphs are pressures, temperatures, engine, and nitrogen mass flow into each tank.

**Example (9 L COPV where the sizing method asks for 10.26 L with k = 1.25/1.05):**
- Regulation is lost at 7.01 s.
- The ox tank sags to 47.95 bar.
- Thrust drops to 4,812 N.
- Total impulse changes by only −0.1%.

An undersized COPV costs peak thrust far more than total impulse.

**Checks it passes:**
- nitrogen mass balance to about 1e-8;
- energy balance to within 0.1%;
- results unchanged (within 0.02%) when the time step is halved or doubled;
- a sized COPV holds the tanks for the whole burn and ends at `p_min`.

---

## Assumptions and limits (both scripts)

- No heat from the COPV wall (slightly conservative).
- The ox-tank gas is treated as pure nitrogen. Nitrous vapour's share of the pressure is ignored, which is conservative for sizing.
- The regulator is ideal until it runs out of pressure: no start-up spike, controller dynamics or droop. For the control side, see the Simulink E-Reg model.
- Lines, valves, cooling channels and the injector on each side are lumped into one resistance, and `line_dp` is fixed.
- k is the main uncertainty. Treat results as a design estimate until a cold-flow test measures k for our tanks.

---

## Files

```
copv_pressurant.py   sizing
copv_blowdown.py     burn simulator
README.md            this file
.gitignore           keeps generated graphs, CSVs and Python caches out of the repo
```
