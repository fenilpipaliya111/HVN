"""Vanillin electrolysis Bayesian optimisation, feed 0.5 M (single file, scikit-optimize).

Python 3.10+. Install dependencies once:

    python -m pip install asyncua numpy matplotlib "scikit-optimize>=0.10.2,<0.11"

Preview:  python vanillin_0p5M.py
Operate:  python vanillin_0p5M.py --live
Stop:     python vanillin_0p5M.py --stop
Re-plot:  python vanillin_0p5M.py --plot bo_history_0p5M_<timestamp>.csv   (no hardware)

What the optimiser searches
  * flow rate Q of both pumps (log scale, calibrated pump range) and
  * the applied charge, from 0 up to 2 F per mol vanillin fed.
The current follows from them:   I = charge * F * c0 * Q.
The power supply is limited to I_MAX (20 A), so at high flow the largest reachable charge is
below 2 F/mol (the optimiser searches the fraction 0...1 of the largest reachable charge, so
every point it proposes can be run as it is).

Faradaic efficiency (FE) is calculated for every experiment and every spectrum:
    FE = conversion * E_PER_MOLECULE / charge
It is an apparent FE of vanillin consumption: it assumes E_PER_MOLECULE electrons per vanillin
consumed and uses the SET current and the SET flow (the power supply tag is a setpoint, not a
measured current). FE is left blank for charges below FE_MIN_CHARGE, where it is meaningless.

Objective (maximised, 'weighted'): W_CONVERSION * X + W_PRODUCTIVITY * P / P_ref + W_FE * FE
  P = consumed vanillin in mmol/h, P_ref = the largest productivity this setup can reach
  (current-limited at 100 % FE, or full conversion at the largest flow, whichever is smaller),
  so both terms run from 0 to 1 and the weights mean the same at every feed concentration.

Plots (PNG, folder bo_plots_0p5M_<timestamp>, refreshed after every accepted experiment):
    01 conversion / productivity / FE per experiment    06 model surface (GP fit)
    02 objective and best so far                        07 transients of every experiment
    03 search map (flow, charge, reachable region)      08 spectra overlay
    04 conversion vs charge                             09 FE vs charge and vs flow
    05 productivity vs conversion
A plotting problem never stops the campaign; it is only logged as a warning.

Both pumps and PSU enable are commanded concurrently, without ramp waits. Spectra log immediately;
only post-flush steady spectra train BO. Productivity is vanillin consumed, not product yield.
Review FEED_CONC_M, SPECTRA_FOLDER and OPC_URL before live use.
"""
import argparse
import asyncio
import copy
import csv
import importlib.util
import logging
import os
import time
import warnings
from bisect import bisect_right
from datetime import datetime
from math import isfinite
from pathlib import Path

import numpy as np
from asyncua import Client, ua
from sklearn.exceptions import ConvergenceWarning
from skopt import Optimizer
from skopt.space import Real

# =================== EXPERIMENT / BO SETTINGS ===================
DRY_RUN = True
RUN_TAG = '0p5M'                       # part of every output file name
ELECTRODE_AREA_CM2 = 100.0
I_MIN, I_MAX = (0.0, 20.0)             # A; the charge starts at 0, so the current starts at 0
J_MIN, J_MAX = (1000 * I_MIN / ELECTRODE_AREA_CM2, 1000 * I_MAX / ELECTRODE_AREA_CM2)
Q_MIN, Q_MAX = (2.8666666666666667, 98.47333333333334)
CHARGE_MIN, CHARGE_MAX = (0.0, 2.0)    # applied charge, F per mol vanillin fed
FEED_CONC_M = 0.5                      # starting/feed vanillin concentration, mol/L
NAOH_CONC_M = 1.5
E_PER_MOLECULE = 1                     # electrons per vanillin consumed (used for FE)
FE_MIN_CHARGE = 0.02                   # below this charge FE is not calculated
C_FLOOR_M = 0.0005
TOO_CONCENTRATED_MEANS_ZERO = False    # True only for the 1 M feed (unreacted edge sits at the calibration limit)
OBJECTIVE = 'weighted'
CONVERSION_TARGET = 0.95
W_PENALTY = 5.0
W_CONVERSION = 0.5
W_PRODUCTIVITY = 0.5
W_FE = 0.0                             # > 0 also rewards faradaic efficiency (both objectives)
N_INITIAL = 6
N_ITER = 14
EI_XI = 0.01
RANDOM_SEED = 1
RESUME_CSV = None
MAX_TOTAL_H = 14.0
CATHODE_VOLUME_ML = 70.0
FIRST_EXPERIMENT_VOLUMES = 1.5
LATER_EXPERIMENT_VOLUMES = 2.5
MEASURE_SPECTRA = 15
STEADY_TOL_X = 0.02
MAX_MEASURE_S = 600
MAX_FAILED_IN_A_ROW = 3
PUMP_TOL_RPM = 0.3
PUMP_FAULT_S = 30
POLL_S = 2.0
SPECTRA_FOLDER = 'C:\\Users\\fen36728\\Desktop\\UV VIS'
SPECTRA_GLOB = 'OnlineUVVisHVN*.txt'
OUTPUT_FOLDER = Path(__file__).resolve().parent

# =================== PLOT SETTINGS ===================
PLOTS = True            # save PNG plots (needs: python -m pip install matplotlib)
PLOT_DPI = 150

# =================== OPC AND PUMP CALIBRATION ===================
OPC_URL = 'opc.tcp://localhost:57888'
PREFIX = 'Hitec_OPC_DA20_Server->HVN:'
PUMP1_SET, PUMP1_ACT = ('PUMP1.W1', 'PUMP1.X1')
PUMP2_SET, PUMP2_ACT = ('PUMP2.W1', 'PUMP2.X1')
PSU_ON, PSU_SET = ('POWERSUPPLY.ON', 'POWERSUPPLY.W2')
ANODE_K = 0.5071118969420833
CATHODE_RPM = (10.0, 50.0, 100.0, 150.0, 200.0, 250.0, 300.0)
CATHODE_FLOW = (2.8666666666666667, 14.373333333333335, 26.073333333333334, 44.20666666666667, 60.67666666666667, 77.57, 98.47333333333334)
PUMP_CAL = {'cathode': {'rpm_min': 10.0, 'rpm_max': 300.0}, 'anode': {'rpm_min': 5.0, 'rpm_max': 300.0}}

# =================== UV-VIS SETTINGS ===================
METHOD = 'crossing'
LEVEL = 0.75
BAND = 0.05
CLUSTER_NM = 2.0
MAX_CROSSINGS = 6
WL_MIN_NM = 357.0
WL_MAX_NM = 435.0
SMOOTH_POINTS = 5
MIN_BAND_POINTS = 3
MAX_SPAN_NM = 10.0
CAL_A0 = 430.03839
CAL_B = 19.12081
CAL_LOW_NM = 399.0
CAL_HIGH_NM = 431.0
FLOOR_NM = 357.0

# =================== CONNECTION / DERIVED VALUES ===================
RECONNECT_TIMEOUT_S = 60
RECONNECT_WAIT_S = 5.0
log = logging.getLogger('run')
FARADAY = 96485.33
K_AMP = FARADAY * (FEED_CONC_M or 0) / 60000.0     # A per (mL/min * F/mol)
HIST_HEADER = ['time_iso', 'iteration', 'phase', 'Q_mL_min', 'charge_fraction', 'charge_F_mol', 'I_A',
               'conversion', 'conversion_std', 'steady', 'n_spectra', 'productivity_mmol_h',
               'productivity_mmol_h_cm2', 'current_density_mA_cm2', 'faradaic_eff', 'faradaic_eff_std',
               'target_met', 'objective']
SPEC_HEADER = ['time_iso', 'iteration', 'file', 'status', 'edge_nm', 'concentration_M', 'conversion',
               'phase', 'Q_mL_min', 'I_A', 'charge_F_mol', 'faradaic_eff']
warnings.filterwarnings("ignore", category=ConvergenceWarning)


# =================== PUMP / OPC FUNCTIONS ===================
def interpolate(x, xs, ys):
    i = max(0, min(len(xs) - 2, bisect_right(xs, x) - 1))
    return ys[i] + (x - xs[i]) * (ys[i + 1] - ys[i]) / (xs[i + 1] - xs[i])


def node(client, tag):
    return client.get_node(f'ns=3;s={PREFIX}{tag}')


async def opc_read(client, tag):
    dv = await node(client, tag).read_data_value()
    if not dv.StatusCode.is_good():
        raise RuntimeError(f'{tag}: bad status {dv.StatusCode.name}')
    return dv.Value.Value


async def opc_write(client, tag, value):
    n = node(client, tag)
    vtype = await n.read_data_type_as_variant_type()
    if vtype == ua.VariantType.Boolean:
        value = bool(value)
    elif vtype in (ua.VariantType.Float, ua.VariantType.Double):
        value = float(value)
    else:
        if float(value) != int(value):
            raise ValueError(f'{tag} requires integer commands; configure pump resolution before running')
        value = int(value)
    await n.write_value(ua.DataValue(ua.Variant(value, vtype)))


def flow_to_rpm(flow, pump):
    flow = float(flow)
    c = PUMP_CAL[pump]
    if not isfinite(flow) or flow <= 0:
        raise ValueError('flow must be finite and positive')
    rpm = flow / ANODE_K if pump == 'anode' else interpolate(flow, CATHODE_FLOW, CATHODE_RPM)
    if not c['rpm_min'] - 1e-09 <= rpm <= c['rpm_max'] + 1e-09:
        raise ValueError(f'{pump}: {flow} mL/min outside measured calibration')
    return min(c['rpm_max'], max(c['rpm_min'], rpm))


def rpm_to_flow(rpm, pump):
    rpm = float(rpm)
    if not isfinite(rpm):
        raise ValueError('RPM must be finite')
    if rpm == 0:
        return 0.0
    if pump == 'anode':
        return ANODE_K * rpm
    return interpolate(rpm, CATHODE_RPM, CATHODE_FLOW)


# =================== COMMUNICATION / START / STOP ===================
class ConnectionLost(Exception):
    pass


def setup_logging(stamp):
    log.setLevel(logging.INFO)
    if log.handlers:
        return
    fmt = logging.Formatter('%(asctime)s %(levelname)s %(message)s')
    fh = logging.FileHandler(OUTPUT_FOLDER / f'run_{RUN_TAG}_{stamp}.log', encoding='utf-8')
    sh = logging.StreamHandler()
    for h in (fh, sh):
        h.setFormatter(fmt)
        log.addHandler(h)


def keep_awake(on):
    """Stop Windows from going to sleep while the script runs."""
    if os.name != 'nt':
        return
    try:
        import ctypes
        es_continuous, es_system_required = (2147483648, 1)
        flags = es_continuous | (es_system_required if on else 0)
        ctypes.windll.kernel32.SetThreadExecutionState(flags)
    except Exception as e:
        log.warning('could not change sleep setting: %r', e)


class Link:
    """OPC UA connection that reconnects by itself after short interruptions."""

    def __init__(self):
        self.client = None
        self.gen = 0
        self._lock = asyncio.Lock()

    async def connect(self):
        client = Client(OPC_URL, timeout=60)
        await client.connect()
        self.client = client

    async def close(self):
        if self.client is not None:
            try:
                await self.client.disconnect()
            except Exception:
                pass

    async def _reconnect(self, gen):
        async with self._lock:
            if self.gen != gen:
                return
            try:
                if self.client is not None:
                    await self.client.disconnect()
            except Exception:
                pass
            try:
                await self.connect()
                self.gen += 1
                log.info('OPC connection re-established')
            except Exception as e:
                log.warning('reconnect failed: %r', e)

    async def _call(self, fn, tag, *extra, timeout_s=None):
        deadline = time.monotonic() + (RECONNECT_TIMEOUT_S if timeout_s is None else timeout_s)
        while True:
            gen = self.gen
            try:
                return await fn(self.client, tag, *extra)
            except asyncio.CancelledError:
                raise
            except Exception as e:
                log.warning('OPC call on %s failed: %r', tag, e)
                if time.monotonic() >= deadline:
                    raise ConnectionLost(f'{tag}: {e!r}') from e
                await asyncio.sleep(RECONNECT_WAIT_S)
                await self._reconnect(gen)

    async def read(self, tag, timeout_s=None):
        return await self._call(opc_read, tag, timeout_s=timeout_s)

    async def write(self, tag, value, timeout_s=None):
        return await self._call(opc_write, tag, value, timeout_s=timeout_s)


async def safe_shutdown(link, reason, normal=False):
    """Power supply off first, then both pumps. Every step is tried."""
    (log.info if normal else log.error)('SHUTDOWN: %s', reason)
    if link.client is None:
        log.error('no OPC connection was ever made, nothing to switch off')
        return False
    complete = True
    for tag, val in ((PSU_ON, 0), (PSU_SET, 0), (PUMP1_SET, 0), (PUMP2_SET, 0)):
        try:
            await link.write(tag, val, timeout_s=60)
            log.info('shutdown: %s = %s', tag, val)
        except Exception as e:
            complete = False
            log.error('COULD NOT WRITE %s = %s: %r', tag, val, e)
    return complete


async def start_together(link, rpm1, rpm2, current):
    if not 0.0 <= current <= I_MAX + 1e-9:
        raise ValueError(f'Current must stay within 0-{I_MAX} A')
    await link.write(PSU_SET, current)
    tasks = [asyncio.create_task(link.write(tag, value)) for tag, value in ((PUMP1_SET, rpm1), (PUMP2_SET, rpm2), (PSU_ON, 1))]
    try:
        await asyncio.gather(*tasks)
    finally:
        for task in tasks:
            if not task.done():
                task.cancel()
        await asyncio.gather(*tasks, return_exceptions=True)


# =================== UV-VIS ANALYSIS ===================
def load_txt(path):
    """Return (wavelengths, absorbances) from a two-column text file."""
    wl, ab = ([], [])
    with open(path, 'r', errors='ignore') as f:
        for line in f:
            parts = line.replace(',', '.').split()
            if len(parts) < 2:
                continue
            try:
                x = float(parts[0])
                y = float(parts[1])
            except ValueError:
                continue
            wl.append(x)
            ab.append(y)
    if len(wl) > 1 and wl[0] > wl[-1]:
        wl.reverse()
        ab.reverse()
    return (wl, ab)


def smooth(y, n):
    """Centered moving average (shorter window at the ends)."""
    if n <= 1:
        return list(y)
    half = n // 2
    prefix = [0.0]
    for v in y:
        prefix.append(prefix[-1] + v)
    out = []
    size = len(y)
    for i in range(size):
        lo = max(0, i - half)
        hi = min(size, i + half + 1)
        out.append((prefix[hi] - prefix[lo]) / (hi - lo))
    return out


def find_edge(wl, ab):
    """Return (edge_wavelength_nm or None, status, n_points, span_nm)."""
    idx = [i for i, w in enumerate(wl) if WL_MIN_NM <= w <= WL_MAX_NM]
    if len(idx) < 20:
        return (None, 'no_data', 0, 0.0)
    w = [wl[i] for i in idx]
    a = smooth([ab[i] for i in idx], SMOOTH_POINTS)
    lo, hi = (LEVEL - BAND, LEVEL + BAND)
    if a[-1] >= lo:
        return (None, 'too_concentrated', 0, 0.0)
    j = len(a) - 1
    while j >= 0 and a[j] < lo:
        j -= 1
    if j < 0:
        return (None, 'no_edge', 0, 0.0)
    pts = []
    while j >= 0 and a[j] <= hi:
        pts.append((w[j], a[j]))
        j -= 1
    n = len(pts)
    if n < MIN_BAND_POINTS:
        return (None, 'no_clear_edge', n, 0.0)
    span = max((p[0] for p in pts)) - min((p[0] for p in pts))
    if span > MAX_SPAN_NM:
        return (None, 'no_clear_edge', n, span)
    ma = sum((p[1] for p in pts)) / n
    mw = sum((p[0] for p in pts)) / n
    sxx = sum(((p[1] - ma) ** 2 for p in pts))
    sxy = sum(((p[1] - ma) * (p[0] - mw) for p in pts))
    if sxx < 1e-09:
        return (None, 'no_clear_edge', n, span)
    m = sxy / sxx
    if m >= 0:
        return (None, 'no_clear_edge', n, span)
    edge = mw + m * (LEVEL - ma)
    wmin = min((p[0] for p in pts))
    wmax = max((p[0] for p in pts))
    if not wmin - 1.0 <= edge <= wmax + 1.0:
        return (None, 'no_clear_edge', n, span)
    return (edge, 'ok', n, span)


def find_edge_crossing(wl, ab):
    """Interpolated crossing of A = LEVEL on the falling edge.

    Scans from the red end towards shorter wavelengths, interpolates the wavelength
    between the two points that straddle LEVEL, and averages crossings that lie
    within CLUSTER_NM of the first one (noise wiggles on the same edge).
    Returns (edge_wavelength_nm or None, status, n_crossings_used, spread_nm).
    """
    idx = [i for i, w in enumerate(wl) if WL_MIN_NM <= w <= WL_MAX_NM]
    if len(idx) < 20:
        return (None, 'no_data', 0, 0.0)
    w = [wl[i] for i in idx]
    a = smooth([ab[i] for i in idx], SMOOTH_POINTS)
    if a[-1] >= LEVEL:
        return (None, 'too_concentrated', 0, 0.0)
    crossings = []
    for i in range(len(a) - 1, 0, -1):
        if a[i] < LEVEL <= a[i - 1]:
            x = w[i - 1] + (LEVEL - a[i - 1]) * (w[i] - w[i - 1]) / (a[i] - a[i - 1])
            crossings.append(x)
    if not crossings:
        return (None, 'no_edge', 0, 0.0)
    first = crossings[0]
    if len([x for x in crossings if first - x <= MAX_SPAN_NM]) > MAX_CROSSINGS:
        return (None, 'no_clear_edge', len(crossings), 0.0)
    cluster = [x for x in crossings if first - x <= CLUSTER_NM]
    edge = sum(cluster) / len(cluster)
    return (edge, 'ok', len(cluster), max(cluster) - min(cluster))


def conc_from_wavelength(wavelength_nm):
    """Concentration in mol/L from the edge wavelength (A = 0.75 calibration)."""
    return 10 ** ((wavelength_nm - CAL_A0) / CAL_B)


def analyse(wl, ab, feed_conc_m=None):
    """Full analysis of one spectrum. Returns a dict.

    status:
      calibrated        edge inside the calibrated range (about 0.02 - 1 M)
      extrapolated      edge between FLOOR_NM and CAL_LOW_NM: same equation, but
                        outside your standards, treat as a trend only
      too_concentrated  edge beyond about 431 nm / still absorbing at the red end
      at_floor          edge below FLOOR_NM: not resolved any more
      no_clear_edge, no_edge, no_data   no usable edge in this spectrum
    """
    finder = find_edge_crossing if METHOD == 'crossing' else find_edge
    edge, status, n, span = finder(wl, ab)
    in_range = [v for w, v in zip(wl, smooth(ab, SMOOTH_POINTS)) if WL_MIN_NM <= w <= WL_MAX_NM]
    result = {'wavelength_nm': edge, 'conc_M': None, 'conversion': None, 'status': status, 'n_points': n, 'span_nm': span, 'max_abs': max(in_range) if in_range else None}
    if edge is None:
        return result
    if edge > CAL_HIGH_NM:
        result['status'] = 'too_concentrated'
        return result
    if edge < FLOOR_NM:
        result['status'] = 'at_floor'
        return result
    conc = conc_from_wavelength(edge)
    result['conc_M'] = conc
    result['status'] = 'calibrated' if edge >= CAL_LOW_NM else 'extrapolated'
    if feed_conc_m:
        result['conversion'] = 1.0 - conc / feed_conc_m
    return result


# =================== SEARCH SPACE, FE AND OBJECTIVE ===================
def current_for(q, charge):
    return charge * K_AMP * q


def charge_for(q, current):
    return current / (K_AMP * q)


def charge_cap(q):
    """Largest charge reachable at flow q: CHARGE_MAX, or less once the current limit I_MAX is hit."""
    return min(CHARGE_MAX, I_MAX / (K_AMP * q))


def point_from_search(q, fraction):
    """Search point (flow, fraction 0..1 of the reachable charge) -> (charge F/mol, current A)."""
    fraction = min(max(float(fraction), 0.0), 1.0)
    charge = CHARGE_MIN + fraction * (charge_cap(q) - CHARGE_MIN)
    current = min(current_for(q, charge), I_MAX)       # rounding must never exceed the limit
    return charge_for(q, current), current             # charge stays consistent with the current set


def fraction_of(q, charge):
    cap = charge_cap(q)
    return min(max((charge - CHARGE_MIN) / (cap - CHARGE_MIN), 0.0), 1.0)


def faradaic_efficiency(x, x_std, charge):
    """Apparent FE of vanillin consumption: X * n / charge (None if the charge is too small)."""
    if charge is None or charge < FE_MIN_CHARGE or x is None:
        return None, None
    return x * E_PER_MOLECULE / charge, (None if x_std is None else x_std * E_PER_MOLECULE / charge)


def pump_flow_limits():
    lo = max((rpm_to_flow(PUMP_CAL[p]['rpm_min'], p) for p in ('cathode', 'anode')))
    hi = min((rpm_to_flow(PUMP_CAL[p]['rpm_max'], p) for p in ('cathode', 'anode')))
    return (lo, hi)


def flow_limits():
    lo, hi = pump_flow_limits()
    return (max(Q_MIN, lo), min(Q_MAX, hi))


def p_reference():
    """Largest productivity this setup can reach (mmol/h): current-limited at 100 % FE,
    or full conversion at the largest flow, whichever is smaller."""
    p_current = I_MAX * 3.6e6 / (FARADAY * E_PER_MOLECULE)
    p_flow = FEED_CONC_M * flow_limits()[1] * 60.0
    return min(p_current, p_flow)


def create_optimizer(q_lo, q_hi):
    """scikit-optimize minimises; tell it negative experimental scores.

    Dimension 1: flow (log scale, because the range is 34-fold).
    Dimension 2: fraction (0..1) of the largest charge reachable at that flow.
    """
    return Optimizer(
        dimensions=[
            Real(q_lo, q_hi, prior="log-uniform", name="flow_mL_min"),
            Real(0.0, 1.0, name="charge_fraction"),
        ],
        base_estimator="GP",
        n_initial_points=N_INITIAL,
        initial_point_generator="lhs",
        acq_func="EI",
        acq_optimizer="sampling",
        acq_func_kwargs={"xi": EI_XI},
        acq_optimizer_kwargs={"n_points": 20000},
        random_state=RANDOM_SEED,
    )


class Spectra:
    def __init__(self, folder, pattern):
        self.folder, self.pattern = (Path(folder), pattern)
        self.seen, self.tries = (set(), {})

    def poll(self, since):
        out = []
        for p in self.folder.glob(self.pattern):
            if p.name in self.seen:
                continue
            try:
                mt = p.stat().st_mtime
            except OSError:
                continue
            if mt < since:
                self.seen.add(p.name)
                continue
            if time.time() - mt < 0.5:
                continue
            try:
                wl, ab = load_txt(p)
            except OSError:
                continue
            if len(wl) != 2048 or not np.isfinite(wl).all() or (not np.isfinite(ab).all()) or (not np.all(np.diff(wl) > 0)):
                self.tries[p.name] = self.tries.get(p.name, 0) + 1
                if self.tries[p.name] == 5:
                    log.warning('still incomplete/invalid %s: %d lines; will retry', p.name, len(wl))
                continue
            self.seen.add(p.name)
            out.append((mt, p.name, analyse(wl, ab, None)))
        return sorted(out, key=lambda r: r[0])


def conversion_of(res):
    """Conversion from one analysed spectrum, or None if the spectrum is unusable."""
    st = res['status']
    if st in ('calibrated', 'extrapolated') and res['conc_M'] is not None:
        c = max(res['conc_M'], C_FLOOR_M)
        return min(max(1.0 - c / FEED_CONC_M, 0.0), 1.0)
    if st == 'too_concentrated' and TOO_CONCENTRATED_MEANS_ZERO:
        return 0.0     # the solution is as concentrated as the feed: nothing converted
    return None


def mean(x):
    return sum(x) / len(x)


def std(x):
    m = mean(x)
    return (sum(((v - m) ** 2 for v in x)) / max(1, len(x) - 1)) ** 0.5


class PumpFault(Exception):
    pass


async def check_pumps(link, rpm1, rpm2, bad):
    r1 = float(await link.read(PUMP1_ACT))
    r2 = float(await link.read(PUMP2_ACT))
    if not bool(await link.read(PSU_ON)):
        raise PumpFault('Power supply switched off unexpectedly')
    now = time.time()
    if abs(r1 - rpm1) <= PUMP_TOL_RPM and abs(r2 - rpm2) <= PUMP_TOL_RPM:
        bad['since'] = None
        return
    if bad['since'] is None:
        bad['since'] = now
        log.warning('pump outside tolerance: cathode %.2f (target %.2f), anode %.2f (target %.2f)', r1, rpm1, r2, rpm2)
    elif now - bad['since'] >= PUMP_FAULT_S:
        raise PumpFault(f'cathode {r1:.2f} rpm (target {rpm1}), anode {r2:.2f} rpm (target {rpm2})')


async def apply_setpoints(link, rpm1, rpm2, current, state):
    await start_together(link, rpm1, rpm2, current)
    state['psu_on'], state['I'] = (True, current)


def flush_seconds(q, first_experiment):
    volumes = FIRST_EXPERIMENT_VOLUMES if first_experiment else LATER_EXPERIMENT_VOLUMES
    return volumes * CATHODE_VOLUME_ML / q * 60.0


async def run_experiment(link, spectra, q, charge, current, state, spec_writer, it):
    rpm1, rpm2 = (flow_to_rpm(q, 'cathode'), flow_to_rpm(q, 'anode'))
    bad = {'since': None}
    t_change = time.time()
    first_experiment = not state['psu_on']
    await apply_setpoints(link, rpm1, rpm2, current, state)
    flush_s = flush_seconds(q, first_experiment)
    t_measure = time.time() + flush_s
    deadline = t_measure + MAX_MEASURE_S
    log.info('experiment %d: Q %.5f mL/min, I %.5f A, charge %.5f F/mol; flush %.1f s', it, q, current, charge, flush_s)
    records = []
    while time.time() < deadline:
        await check_pumps(link, rpm1, rpm2, bad)
        for mt, name, res in spectra.poll(since=t_change):
            x = conversion_of(res)
            eligible = mt >= t_measure
            fe_i, _ = faradaic_efficiency(x, None, charge)
            spec_writer.writerow([datetime.now().astimezone().isoformat(), it, name, res['status'], res['wavelength_nm'], res['conc_M'], x, 'measurement' if eligible else 'flushing', q, current, charge, fe_i])
            if eligible and x is not None:
                records.append((mt, x, name, res))
        if len(records) >= MEASURE_SPECTRA:
            xs = [r[1] for r in records[-MEASURE_SPECTRA:]]
            if std(xs) <= STEADY_TOL_X:
                x_mean, x_std = (mean(xs), std(xs))
                prod = x_mean * FEED_CONC_M * q * 60.0
                p_ref = p_reference()
                fe, fe_std = faradaic_efficiency(x_mean, x_std, charge)
                fe_term = W_FE * (0.0 if fe is None else min(max(fe, 0.0), 1.0))
                if OBJECTIVE == 'weighted':
                    j = W_CONVERSION * x_mean + W_PRODUCTIVITY * prod / p_ref + fe_term
                else:
                    j = prod / p_ref - W_PENALTY * max(0.0, CONVERSION_TARGET - x_mean) + fe_term
                return {'X': x_mean, 'X_std': x_std, 'steady': True, 'n': len(xs), 'P': prod, 'FE': fe, 'FE_std': fe_std,
                        'J': j, 't_start': t_change, 'target_met': x_mean >= CONVERSION_TARGET,
                        'last_name': records[-1][2], 'last_edge': records[-1][3]['wavelength_nm']}
        await asyncio.sleep(POLL_S)
    log.warning('experiment %d rejected: insufficient steady usable spectra', it)
    return None


def load_history(path):
    """Earlier observations: ([flow, charge_fraction], objective)."""
    pts = []
    with open(path, newline='') as f:
        for row in csv.DictReader(f):
            pts.append(([float(row['Q_mL_min']), float(row['charge_fraction'])], float(row['objective'])))
    return pts


# =================== PLOTS ===================
class SpecWriter:
    """Writes the per-spectrum CSV and keeps the rows in memory for plotting."""

    def __init__(self, fh):
        self.fh = fh
        self.rows = []

    def writerow(self, row):
        csv.writer(self.fh).writerow(row)
        self.fh.flush()
        try:
            self.rows.append(_spec_row_from_list(row))
        except Exception:
            pass


def _num(v):
    try:
        if v is None or v == '':
            return None
        f = float(v)
        return f if isfinite(f) else None
    except (TypeError, ValueError):
        return None


def _spec_row_from_list(row):
    """[time_iso, it, file, status, edge, conc, conversion, phase, Q, I, charge, fe] -> dict"""
    return {'time': datetime.fromisoformat(str(row[0])), 'it': int(row[1]), 'file': str(row[2]),
            'status': str(row[3]), 'edge': _num(row[4]), 'conc': _num(row[5]), 'X': _num(row[6]),
            'phase': str(row[7]), 'Q': _num(row[8]), 'I': _num(row[9]), 'charge': _num(row[10]),
            'FE': _num(row[11]) if len(row) > 11 else None}


def matplotlib_available():
    return importlib.util.find_spec('matplotlib') is not None


def _fit_surface(history):
    """GP fit (log flow, charge fraction) -> objective for the surface plot. Returns predict(Q, u) or None."""
    if len(history) < 4:
        return None
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
    q_lo, q_hi = flow_limits()
    lq0, lq1 = np.log10(q_lo), np.log10(q_hi)

    def scale(q, u):
        return np.column_stack([(np.log10(np.ravel(q)) - lq0) / (lq1 - lq0), np.ravel(u)])

    x = scale([r['Q'] for r in history], [r['u'] for r in history])
    y = np.array([r['J'] for r in history])
    kernel = (ConstantKernel(1.0, (1e-2, 1e2)) * Matern(length_scale=[0.5, 0.5], length_scale_bounds=(0.05, 10.0), nu=2.5)
              + WhiteKernel(1e-3, (1e-6, 1e-1)))
    gp = GaussianProcessRegressor(kernel=kernel, normalize_y=True, n_restarts_optimizer=3, random_state=RANDOM_SEED)
    gp.fit(x, y)

    def predict(q, u):
        mu, sd = gp.predict(scale(q, u), return_std=True)
        return mu.reshape(np.shape(q)), sd.reshape(np.shape(q))
    return predict


def make_plots(history, spec_rows, last_spectra, out_dir):
    """Save all plots into out_dir. Each plot is independent; a failure only skips that plot."""
    if not history and not spec_rows:
        return []
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    saved = []
    colors = {'initial': '#7a7a7a', 'bayes': '#1f77b4'}

    def save(fig, name):
        fig.tight_layout()
        path = out_dir / f'{name}.png'
        fig.savefig(path, dpi=PLOT_DPI)
        plt.close(fig)
        saved.append(path)

    def attempt(name, fn):
        try:
            fn()
        except Exception as e:
            plt.close('all')
            log.warning('plot %s skipped: %r', name, e)

    h = sorted(history, key=lambda r: r['it'])
    it = [r['it'] for r in h]
    q_lo, q_hi = flow_limits()
    qline = np.geomspace(q_lo, q_hi, 200)
    cap_line = np.minimum(CHARGE_MAX, I_MAX / (K_AMP * qline))
    pcol = [colors.get(r['phase'], 'k') for r in h]

    def p01():
        fig, ax = plt.subplots(3, 1, figsize=(8, 8.5), sharex=True)
        ax[0].plot(it, [100 * r['X'] for r in h], '-', color='lightgray', zorder=1)
        ax[0].errorbar(it, [100 * r['X'] for r in h], yerr=[100 * r['X_std'] for r in h], fmt='none', ecolor='lightgray', zorder=1)
        ax[0].scatter(it, [100 * r['X'] for r in h], c=pcol, zorder=2)
        ax[0].axhline(100 * CONVERSION_TARGET, ls='--', color='tab:red', label=f'target {100 * CONVERSION_TARGET:.0f} %')
        ax[0].set_ylabel('conversion / %')
        ax[0].legend(loc='lower right')
        ax[0].set_title('grey = start points, blue = optimiser-chosen')
        ax[1].plot(it, [r['P'] for r in h], '-', color='lightgray', zorder=1)
        ax[1].scatter(it, [r['P'] for r in h], c=pcol, zorder=2)
        ax[1].set_ylabel('consumed vanillin / mmol h$^{-1}$')
        fe = [(r['it'], r['FE'], r.get('FE_std'), c) for r, c in zip(h, pcol) if r.get('FE') is not None]
        if fe:
            ax[2].errorbar([f[0] for f in fe], [100 * f[1] for f in fe], yerr=[100 * (f[2] or 0) for f in fe], fmt='none', ecolor='lightgray')
            ax[2].scatter([f[0] for f in fe], [100 * f[1] for f in fe], c=[f[3] for f in fe], zorder=2)
        ax[2].axhline(100, ls=':', color='gray')
        ax[2].set_ylabel('faradaic efficiency / %')
        ax[2].set_xlabel('experiment')
        save(fig, '01_conversion_productivity_FE')

    def p02():
        fig, ax = plt.subplots(figsize=(8, 4.5))
        j = [r['J'] for r in h]
        best = np.maximum.accumulate(j)
        ax.scatter(it, j, c=pcol, label='objective', zorder=2)
        ax.step(it, best, where='post', color='tab:green', label='best so far')
        ax.set_xlabel('experiment')
        ax.set_ylabel('objective (higher is better)')
        ax.legend(loc='lower right')
        save(fig, '02_objective_convergence')

    def p03():
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.fill_between(qline, cap_line, CHARGE_MAX * 1.08, color='lightgray', alpha=0.6, label=f'not reachable ({I_MAX:.0f} A limit)')
        ax.plot(qline, cap_line, 'k-', lw=0.8)
        ax.axhline(1.0, color='goldenrod', ls=':', lw=1, label='1 F/mol')
        sc = ax.scatter([r['Q'] for r in h], [r['charge'] for r in h], c=[r['J'] for r in h], cmap='viridis', s=70, edgecolor='k', zorder=3)
        for r in h:
            ax.annotate(str(r['it']), (r['Q'], r['charge']), textcoords='offset points', xytext=(5, 5), fontsize=8)
        b = max(h, key=lambda r: r['J'])
        ax.scatter([b['Q']], [b['charge']], marker='*', s=300, facecolor='none', edgecolor='red', linewidth=1.5, zorder=4, label='best')
        ax.set_xscale('log')
        ax.set_xlim(q_lo, q_hi)
        ax.set_ylim(-0.03, CHARGE_MAX * 1.08)
        ax.set_xlabel('flow / mL min$^{-1}$')
        ax.set_ylabel('applied charge / F mol$^{-1}$')
        fig.colorbar(sc, label='objective')
        ax.legend(loc='upper right')
        save(fig, '03_search_map')

    def p04():
        fig, ax = plt.subplots(figsize=(8, 5))
        sc = ax.scatter([r['charge'] for r in h], [100 * r['X'] for r in h], c=[r['Q'] for r in h], cmap='plasma', s=70, edgecolor='k', norm=matplotlib.colors.LogNorm())
        for r in h:
            ax.annotate(str(r['it']), (r['charge'], 100 * r['X']), textcoords='offset points', xytext=(5, 4), fontsize=8)
        cg = np.linspace(0, CHARGE_MAX * 1.05, 100)
        ax.plot(cg, np.minimum(100, 100 * cg / E_PER_MOLECULE), '--', color='gray', label=f'100 % faradaic efficiency ({E_PER_MOLECULE} e$^-$)')
        ax.axhline(100 * CONVERSION_TARGET, ls='--', color='tab:red', lw=0.8)
        ax.set_xlabel('applied charge / F mol$^{-1}$')
        ax.set_ylabel('conversion / %')
        ax.set_ylim(-3, 105)
        fig.colorbar(sc, label='flow / mL min$^{-1}$')
        ax.legend(loc='lower right')
        save(fig, '04_conversion_vs_charge')

    def p05():
        fig, ax = plt.subplots(figsize=(8, 5))
        sc = ax.scatter([100 * r['X'] for r in h], [r['P'] for r in h], c=[r['Q'] for r in h], cmap='plasma', s=70, edgecolor='k', norm=matplotlib.colors.LogNorm())
        for r in h:
            ax.annotate(str(r['it']), (100 * r['X'], r['P']), textcoords='offset points', xytext=(5, 4), fontsize=8)
        ax.axvline(100 * CONVERSION_TARGET, ls='--', color='tab:red', label=f'target {100 * CONVERSION_TARGET:.0f} %')
        ax.set_xlabel('conversion / %')
        ax.set_ylabel('consumed vanillin / mmol h$^{-1}$')
        fig.colorbar(sc, label='flow / mL min$^{-1}$')
        ax.legend(loc='upper left')
        save(fig, '05_productivity_vs_conversion')

    def p06():
        predict = _fit_surface(h)
        if predict is None:
            return
        qg = np.geomspace(q_lo, q_hi, 140)
        ug = np.linspace(0, 1, 100)
        gq, gu = np.meshgrid(qg, ug)
        gc = CHARGE_MIN + gu * (np.minimum(CHARGE_MAX, I_MAX / (K_AMP * gq)) - CHARGE_MIN)
        mu, sd = predict(gq, gu)
        fig, ax = plt.subplots(1, 2, figsize=(13, 5.5), sharey=True)
        for a, z, title, cmap in ((ax[0], mu, 'predicted objective (GP mean)', 'viridis'), (ax[1], sd, 'uncertainty (GP std)', 'magma')):
            cs = a.contourf(gq, gc, z, levels=20, cmap=cmap)
            fig.colorbar(cs, ax=a)
            a.scatter([r['Q'] for r in h], [r['charge'] for r in h], c='white', edgecolor='k', s=40)
            a.set_xscale('log')
            a.set_xlim(q_lo, q_hi)
            a.set_ylim(-0.03, CHARGE_MAX * 1.05)
            a.set_xlabel('flow / mL min$^{-1}$')
            a.set_title(title)
        ax[0].set_ylabel('applied charge / F mol$^{-1}$')
        fig.suptitle('GP fitted to the measured points; only the reachable region is shown')
        save(fig, '06_model_surface')

    def p07():
        rows = [r for r in spec_rows if r['X'] is not None]
        its = sorted({r['it'] for r in rows})
        if not its:
            return
        ncols = min(4, len(its))
        nrows = int(np.ceil(len(its) / ncols))
        fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 2.8 * nrows), squeeze=False, sharey=True)
        for a in axes.ravel():
            a.set_visible(False)
        for k, i in enumerate(its):
            a = axes.ravel()[k]
            a.set_visible(True)
            rr = sorted((r for r in rows if r['it'] == i), key=lambda r: r['time'])
            t0 = rr[0]['time']
            t = [(r['time'] - t0).total_seconds() / 60 for r in rr]
            fl = [r['phase'] != 'measurement' for r in rr]
            a.scatter([x for x, f in zip(t, fl) if f], [100 * r['X'] for r, f in zip(rr, fl) if f], s=8, color='lightgray')
            a.scatter([x for x, f in zip(t, fl) if not f], [100 * r['X'] for r, f in zip(rr, fl) if not f], s=8, color='tab:blue')
            a.axhline(100 * CONVERSION_TARGET, ls='--', color='tab:red', lw=0.6)
            title = f'exp {i}'
            if rr[0]['Q'] is not None and rr[0]['charge'] is not None:
                title += f": {rr[0]['Q']:.1f} mL/min, {rr[0]['charge']:.2f} F/mol"
            a.set_title(title, fontsize=9)
            a.set_ylim(-3, 105)
            if k % ncols == 0:
                a.set_ylabel('conversion / %')
            a.set_xlabel('min since first spectrum', fontsize=8)
        fig.suptitle('grey = flushing (not used), blue = measurement (used)')
        save(fig, '07_transients')

    def p08():
        items = sorted(last_spectra.items())
        if not items:
            return
        fig, ax = plt.subplots(figsize=(9, 5.5))
        cmap = plt.get_cmap('viridis')
        for i, (wl, ab, x, edge) in items:
            ax.plot(wl, ab, color=cmap(min(max(x, 0), 1)), lw=0.8, alpha=0.9)
            if edge is not None:
                ax.plot([edge], [LEVEL], 'o', color=cmap(min(max(x, 0), 1)), ms=3)
        ax.axhline(LEVEL, ls='--', color='tab:red', lw=0.8, label=f'A = {LEVEL}')
        ax.axvspan(WL_MIN_NM, WL_MAX_NM, color='gold', alpha=0.1, label='analysed range')
        ax.set_xlim(300, 440)
        ax.set_xlabel('wavelength / nm')
        ax.set_ylabel('absorbance')
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=matplotlib.colors.Normalize(0, 100))
        fig.colorbar(sm, ax=ax, label='conversion / %')
        ax.legend(loc='upper right')
        save(fig, '08_spectra_overlay')

    def p09():
        fe = [r for r in h if r.get('FE') is not None]
        if not fe:
            return
        fig = plt.figure(figsize=(13, 4.8))
        gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.04])
        ax = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])]
        cax = fig.add_subplot(gs[0, 2])
        for a, key, label, log_x in ((ax[0], 'charge', 'applied charge / F mol$^{-1}$', False), (ax[1], 'Q', 'flow / mL min$^{-1}$', True)):
            a.errorbar([r[key] for r in fe], [100 * r['FE'] for r in fe], yerr=[100 * (r.get('FE_std') or 0) for r in fe], fmt='none', ecolor='lightgray')
            sc = a.scatter([r[key] for r in fe], [100 * r['FE'] for r in fe], c=[100 * r['X'] for r in fe], cmap='viridis', s=70, edgecolor='k', vmin=0, vmax=100, zorder=3)
            for r in fe:
                a.annotate(str(r['it']), (r[key], 100 * r['FE']), textcoords='offset points', xytext=(5, 4), fontsize=8)
            a.axhline(100, ls=':', color='gray')
            if log_x:
                a.set_xscale('log')
            a.set_xlabel(label)
            a.set_ylabel('faradaic efficiency / %')
        fig.colorbar(sc, cax=cax, label='conversion / %')
        fig.suptitle('apparent FE of vanillin consumption (set current and set flow; error bars = spectral scatter only)')
        save(fig, '09_faradaic_efficiency')

    if h:
        for name, fn in (('01', p01), ('02', p02), ('03', p03), ('04', p04), ('05', p05), ('06', p06), ('09', p09)):
            attempt(name, fn)
    attempt('07', p07)
    attempt('08', p08)
    return saved


class PlotWorker:
    """Draws plots in a background thread so pumps keep being watched; skips an update if busy."""

    def __init__(self, out_dir):
        self.out_dir = out_dir
        self.future = None
        self.disabled = False

    def submit(self, history, spec_rows, last_spectra):
        if self.disabled or (self.future is not None and not self.future.done()):
            return
        snap = (copy.deepcopy(history), list(spec_rows), dict(last_spectra))
        self.future = asyncio.get_running_loop().run_in_executor(None, self._run, *snap)

    def _run(self, h, s, l):
        try:
            make_plots(h, s, l, self.out_dir)
        except Exception as e:
            log.warning('plotting failed: %r', e)

    async def finish(self, timeout=120):
        if self.future is not None:
            try:
                await asyncio.wait_for(asyncio.shield(self.future), timeout)
            except Exception:
                pass


def _history_from_csv(path):
    out = []
    with open(path, newline='') as f:
        for row in csv.DictReader(f):
            out.append({'it': int(row['iteration']), 'phase': row['phase'], 'Q': float(row['Q_mL_min']),
                        'u': float(row['charge_fraction']), 'I': float(row['I_A']), 'charge': float(row['charge_F_mol']),
                        'X': float(row['conversion']), 'X_std': float(row['conversion_std']),
                        'P': float(row['productivity_mmol_h']), 'FE': _num(row.get('faradaic_eff')),
                        'FE_std': _num(row.get('faradaic_eff_std')), 'J': float(row['objective']),
                        'target_met': row['target_met'] == 'True'})
    return out


def _spec_rows_from_csv(path):
    out = []
    with open(path, newline='') as f:
        rd = csv.reader(f)
        next(rd, None)
        for row in rd:
            try:
                out.append(_spec_row_from_list(row))
            except Exception:
                continue
    return out


def plot_from_csv(paths):
    """Re-draw all plots from saved CSV files (no hardware, no OPC)."""
    setup_logging(datetime.now().strftime('%Y%m%d_%H%M%S'))
    if not matplotlib_available():
        raise SystemExit('matplotlib is not installed: python -m pip install matplotlib')
    hist_path = Path(paths[0])
    spec_path = Path(paths[1]) if len(paths) > 1 else hist_path.with_name(hist_path.name.replace('bo_history_', 'bo_spectra_'))
    history = _history_from_csv(hist_path)
    spec_rows = _spec_rows_from_csv(spec_path) if spec_path.exists() and spec_path != hist_path else []
    last_spectra = {}
    for h in history:                       # last spectrum of each experiment, if the file is still there
        rr = [r for r in spec_rows if r['it'] == h['it'] and r['phase'] == 'measurement' and r['X'] is not None]
        if not rr:
            continue
        last = sorted(rr, key=lambda r: r['time'])[-1]
        p = Path(SPECTRA_FOLDER) / last['file']
        if p.exists():
            wl, ab = load_txt(p)
            last_spectra[h['it']] = (wl, ab, h['X'], last['edge'])
    out_dir = hist_path.with_name(hist_path.stem.replace('bo_history_', 'bo_plots_'))
    saved = make_plots(history, spec_rows, last_spectra, out_dir)
    log.info('%d plots saved in %s', len(saved), out_dir)


# =================== CAMPAIGN ===================
async def run():
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    setup_logging(stamp)
    if not np.isfinite(FEED_CONC_M) or FEED_CONC_M <= 0:
        raise ValueError('set FEED_CONC_M (vanillin feed concentration, mol/L)')
    if not DRY_RUN and (not Path(SPECTRA_FOLDER).is_dir()):
        raise FileNotFoundError(f'SPECTRA_FOLDER does not exist: {SPECTRA_FOLDER}')
    if not (0 <= I_MIN < I_MAX <= 20):
        raise ValueError('Current bounds must remain inside 0-20 A')
    if not (0 <= CHARGE_MIN < CHARGE_MAX):
        raise ValueError('Invalid charge bounds')
    if OBJECTIVE not in ('weighted', 'constrained'):
        raise ValueError('Unknown objective')
    if MEASURE_SPECTRA < 2 or FIRST_EXPERIMENT_VOLUMES < 1 or LATER_EXPERIMENT_VOLUMES < 1 or (CATHODE_VOLUME_ML <= 0):
        raise ValueError('Invalid measurement/flush settings')
    q_lo, q_hi = flow_limits()
    if q_lo >= q_hi:
        raise ValueError('no flow rate satisfies the pump limits')
    p_lo, p_hi = pump_flow_limits()
    log.info('Feed %.2f M vanillin, NaOH %.2f M (both fixed); electrode %.0f cm2', FEED_CONC_M, NAOH_CONC_M, ELECTRODE_AREA_CM2)
    log.info('Pump calibrations allow %.2f - %.2f mL/min (cathode and anode)', p_lo, p_hi)
    log.info('Current limit %.1f A = %.0f mA/cm2; charge 1 F/mol at 1 mL/min = %.3f A', I_MAX, J_MAX, K_AMP)
    log.info('Search: Q %.2f-%.2f mL/min (log scale); charge %.1f-%.1f F/mol, capped by the current limit', q_lo, q_hi, CHARGE_MIN, CHARGE_MAX)
    for qq in (q_lo, 5.0, 10.0, 20.0, 50.0, q_hi):
        if q_lo <= qq <= q_hi:
            log.info('  at %6.2f mL/min the reachable charge is 0 - %.3f F/mol (%.1f A at the top)', qq, charge_cap(qq), current_for(qq, charge_cap(qq)))
    log.info('Productivity reference P_ref = %.1f mmol/h; FE = conversion x %d / charge (blank below %.2f F/mol)', p_reference(), E_PER_MOLECULE, FE_MIN_CHARGE)
    opt = create_optimizer(q_lo, q_hi)
    done = 0
    if RESUME_CSV:
        for x, y in load_history(RESUME_CSV):
            x = [min(max(x[0], q_lo), q_hi), min(max(x[1], 0.0), 1.0)]
            if not np.isfinite(y):
                raise ValueError('Resume history has invalid observations')
            opt.tell(x, -y)  # skopt minimises; CSV stores maximisation scores.
            done += 1
        log.info('resumed with %d earlier experiments from %s', done, RESUME_CSV)
    total = N_INITIAL + N_ITER
    log.info('Plan: %d experiments (%d start points, then %d chosen by the optimiser)', total, N_INITIAL, N_ITER)
    log.info("Optimiser: skopt.Optimizer, GP, expected improvement; initial design LHS")
    if PLOTS and not matplotlib_available():
        log.warning('matplotlib is not installed: no plots will be made (python -m pip install matplotlib)')
    if DRY_RUN:
        q, frac = opt.ask()
        ch, cur = point_from_search(q, frac)
        log.info("First proposed condition: Q %.5f mL/min, charge %.5f F/mol, I %.5f A", q, ch, cur)
        log.info('DRY RUN: nothing was started.')
        return
    hist_path = OUTPUT_FOLDER / f'bo_history_{RUN_TAG}_{stamp}.csv'
    spec_path = OUTPUT_FOLDER / f'bo_spectra_{RUN_TAG}_{stamp}.csv'
    plot_dir = OUTPUT_FOLDER / f'bo_plots_{RUN_TAG}_{stamp}'
    hist_f = open(hist_path, 'w', newline='')
    spec_f = open(spec_path, 'w', newline='')
    hist_w = csv.writer(hist_f)
    spec_w = SpecWriter(spec_f)
    hist_w.writerow(HIST_HEADER)
    spec_w.writerow(SPEC_HEADER)
    log.info('History: %s', hist_path)
    plotter = PlotWorker(plot_dir) if (PLOTS and matplotlib_available()) else None
    if plotter is not None:
        log.info('Plots: %s (refreshed after every accepted experiment)', plot_dir)
    history, last_spectra = ([], {})
    link = Link()
    spectra = Spectra(SPECTRA_FOLDER, SPECTRA_GLOB)
    state = {'psu_on': False, 'I': 0.0}
    reason, normal = ('finished', False)
    campaign_mono = time.monotonic()
    failed = 0
    keep_awake(True)
    try:
        await link.connect()
        if float(await link.read(PSU_ON)) != 0 or abs(float(await link.read(PUMP1_ACT))) > 0.05 or abs(float(await link.read(PUMP2_ACT))) > 0.05:
            raise RuntimeError(f'power supply is on or a pump is running - stop it first (python {Path(__file__).name} --stop)')
        for it in range(done + 1, total + 1):
            if time.monotonic() - campaign_mono >= MAX_TOTAL_H * 3600:
                reason, normal = ('maximum campaign time reached', True)
                break
            phase = 'initial' if it <= N_INITIAL else 'bayes'
            q, frac = map(float, opt.ask())
            ch, current = point_from_search(q, frac)
            remaining = MAX_TOTAL_H * 3600 - (time.monotonic() - campaign_mono)
            try:
                res = await asyncio.wait_for(run_experiment(link, spectra, q, ch, current, state, spec_w, it), remaining)
            except asyncio.TimeoutError:
                reason, normal = ('maximum campaign time reached', True)
                break
            spec_f.flush()
            if res is None:
                failed += 1
                if failed >= MAX_FAILED_IN_A_ROW:
                    raise RuntimeError(f'{failed} experiments in a row without usable spectra - is OceanView saving?')
                continue
            failed = 0
            opt.tell([q, frac], -res['J'])  # Minimise the negative score.
            fe, fe_std = res['FE'], res['FE_std']
            hist_w.writerow([datetime.now().isoformat(timespec='seconds'), it, phase, round(q, 3), round(frac, 4), round(ch, 4), round(current, 3),
                             round(res['X'], 4), round(res['X_std'], 4), res['steady'], res['n'], round(res['P'], 3),
                             round(res['P'] / ELECTRODE_AREA_CM2, 5), round(1000.0 * current / ELECTRODE_AREA_CM2, 1),
                             '' if fe is None else round(fe, 4), '' if fe_std is None else round(fe_std, 4),
                             res['target_met'], round(res['J'], 4)])
            hist_f.flush()
            log.info('experiment %d done: conversion %.1f %% (target %.0f %%: %s), productivity %.2f mmol/h consumed vanillin, FE %s, objective %.3f',
                     it, 100 * res['X'], 100 * CONVERSION_TARGET, 'met' if res['target_met'] else 'NOT met', res['P'],
                     'n/a (charge too small)' if fe is None else f"{100 * fe:.0f} % (+/- {100 * (fe_std or 0):.0f})", res['J'])
            if fe is not None and fe > 1.05:
                log.warning('experiment %d: FE above 100 %% - check flow calibration, set current and UV-Vis conversion', it)
            history.append({'it': it, 'phase': phase, 'Q': q, 'u': frac, 'I': current, 'charge': ch, 'X': res['X'], 'X_std': res['X_std'],
                            'P': res['P'], 'FE': fe, 'FE_std': fe_std, 'J': res['J'], 'target_met': res['target_met']})
            try:
                wl_, ab_ = load_txt(Path(SPECTRA_FOLDER) / res['last_name'])
                last_spectra[it] = (wl_, ab_, res['X'], res['last_edge'])
            except Exception:
                pass
            if plotter is not None:
                plotter.submit(history, spec_w.rows, last_spectra)
        else:
            reason, normal = ('all experiments finished', True)
    except asyncio.CancelledError:
        reason = 'interrupted (Ctrl+C)'
        raise
    except Exception as e:
        reason = f'error: {e!r}'
        log.exception('campaign stopped by an error')
        raise
    finally:
        await safe_shutdown(link, reason, normal)
        await link.close()
        hist_f.close()
        spec_f.close()
        keep_awake(False)
        if plotter is not None:          # final plots only after the equipment is switched off
            try:
                await plotter.finish()
                saved = make_plots(history, spec_w.rows, last_spectra, plot_dir)
                log.info('%d final plots saved in %s', len(saved), plot_dir)
            except BaseException as e:
                log.warning('final plots skipped: %r', e)
    if history:
        b = max(history, key=lambda r: r['J'])
        fe_txt = 'n/a' if b['FE'] is None else f"{100 * b['FE']:.0f} %"
        log.info('BEST MEASURED Q %.3f mL/min, charge %.3f F/mol, I %.3f A: conversion %.1f %%, FE %s, productivity %.1f mmol/h, objective %.4f',
                 b['Q'], b['charge'], b['I'], 100 * b['X'], fe_txt, b['P'], b['J'])


async def stop_equipment():
    """Connect, request PSU off/current zero and stop both pumps."""
    setup_logging(datetime.now().strftime("%Y%m%d_%H%M%S"))
    link = Link()
    try:
        await link.connect()
        complete = await safe_shutdown(link, "manual stop requested", normal=True)
        if not complete:
            raise RuntimeError("Shutdown incomplete; inspect the log and equipment")
    finally:
        await link.close()


def main():
    global DRY_RUN
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--live", action="store_true", help="operate the setup")
    mode.add_argument("--stop", action="store_true", help="request PSU off and both pumps stopped")
    mode.add_argument("--plot", nargs="+", metavar="CSV",
                      help="re-draw plots from bo_history_<tag>_<timestamp>.csv (and the matching bo_spectra file); no hardware")
    args = parser.parse_args()
    DRY_RUN = not args.live
    try:
        if args.plot:
            plot_from_csv(args.plot)
        else:
            asyncio.run(stop_equipment() if args.stop else run())
    except KeyboardInterrupt:
        print("Interrupted; shutdown was requested. Check equipment/log for completion.")


if __name__ == "__main__":
    main()
