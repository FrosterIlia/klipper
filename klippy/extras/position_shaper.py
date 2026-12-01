# Position-aware input shaping using a measured resonance map.
#
# Requires the kin_shaper.c patch (input_shaper_set_shaper_map) and its
# declaration in klippy/chelper/__init__.py. The map is handed to Klipper's
# C step generation once; after that the shaper is blended continuously by
# head position for every step, with no flush and no stop.
#
# The regular [input_shaper] stays the on/off switch: the map is only used
# for an axis while that axis' shaper is enabled (shaper_freq_x/y > 0).
# MAP_RESONANCES, SET_INPUT_SHAPER SHAPER_FREQ_X=0 etc. therefore keep
# working, and with the map cleared the regular shaper is used as before.
#
# Install: klippy/extras/position_shaper.py, then in printer.cfg:
#
#   [position_shaper]
#   map_file: ~/resonance_data/resonance_map_latest.json
#   mode: continuous      # continuous | zones
#   zone_band: 40         # mm, zones mode only: width of the blend at
#                         # each zone boundary
#   autoload: True        # load map_file at startup if it exists
#
# Written against Klipper master (late 2025, motion_queuing era).
from __future__ import annotations

import json
import logging
import os

import chelper
from . import shaper_defs

REQUIRED_KEYS = ('x', 'y', 'freq_x', 'zeta_x', 'freq_y', 'zeta_y')
GRID_TOL = 0.5     # mm; points closer than this share a grid row/column
MAX_NODES = 256    # must match SHAPER_MAP_MAX_NODES in kin_shaper.c


class MapError(Exception):
    pass


def load_map(path):
    """Read and check a map file. Returns ({'x': type, 'y': type}, points).
    Each axis takes shaper_type_x / shaper_type_y, falling back to the
    single shaper_type of older maps."""
    with open(path) as f:
        doc = json.load(f)
    shaper_types = {}
    for axis in ('x', 'y'):
        st = doc.get('shaper_type_' + axis, doc.get('shaper_type'))
        if not isinstance(st, str):
            raise MapError(f"map needs 'shaper_type_{axis}' (or "
                           f"'shaper_type')")
        shaper_types[axis] = st.lower()
    points = doc.get('points')
    if not points:
        raise MapError("map needs a non-empty 'points'")
    for i, p in enumerate(points):
        missing = [k for k in REQUIRED_KEYS if k not in p]
        if missing:
            raise MapError(f"point {i} is missing {missing}")
        if p['freq_x'] <= 0. or p['freq_y'] <= 0.:
            raise MapError(f"point {i} has a non-positive frequency")
        if not (0. < p['zeta_x'] < 1. and 0. < p['zeta_y'] < 1.):
            raise MapError(f"point {i} has damping outside (0, 1)")
    return shaper_types, points


def _cluster(values, tol):
    """Group sorted values that are within tol of each other; return the
    mean of each group."""
    groups = []
    for v in sorted(values):
        if groups and v - groups[-1][-1] <= tol:
            groups[-1].append(v)
        else:
            groups.append([v])
    return [sum(g) / len(g) for g in groups]


def _spacing(coords, axis):
    if len(coords) < 2:
        return 0.
    steps = [b - a for a, b in zip(coords, coords[1:])]
    if max(steps) - min(steps) > GRID_TOL:
        raise MapError(f"{axis} grid lines are not evenly spaced: "
                       f"{['%.2f' % c for c in coords]}")
    return (coords[-1] - coords[0]) / (len(coords) - 1)


def build_grid(points):
    """Put points (in any order, e.g. ScanGrid's snake order) into a full,
    evenly spaced rectangular grid.

    Returns (x0, dx, nx, y0, dy, ny, ordered) where ordered[iy*nx + ix] is
    the point at column ix, row iy, counted from the minimum corner.
    """
    xs = _cluster([p['x'] for p in points], GRID_TOL)
    ys = _cluster([p['y'] for p in points], GRID_TOL)
    nx, ny = len(xs), len(ys)
    if nx * ny != len(points):
        raise MapError(f"{len(points)} points don't form a full grid "
                       f"({nx} columns x {ny} rows found)")
    if nx * ny > MAX_NODES:
        raise MapError(f"{nx * ny} points; the C map holds {MAX_NODES}")
    dx = _spacing(xs, 'X')
    dy = _spacing(ys, 'Y')

    def index(v, coords):
        best = min(range(len(coords)), key=lambda i: abs(coords[i] - v))
        if abs(coords[best] - v) > GRID_TOL:
            raise MapError(f"point at {v:.2f} is off the grid")
        return best

    ordered = [None] * (nx * ny)
    for p in points:
        k = index(p['y'], ys) * nx + index(p['x'], xs)
        if ordered[k] is not None:
            raise MapError(f"two points at ({p['x']:.1f}, {p['y']:.1f})")
        ordered[k] = p
    return xs[0], dx, nx, ys[0], dy, ny, ordered


def node_pulses(shaper_type, ordered, axis):
    """Flattened pulse arrays for one axis, node by node, plus the pulse
    count per node (the same for every node of one shaper type)."""
    cfg = shaper_defs.get_shaper_cfg(shaper_type)
    if cfg is None:
        raise MapError(f"unknown shaper type '{shaper_type}'")
    all_a, all_t, n = [], [], None
    for p in ordered:
        freq, zeta = p['freq_' + axis], p['zeta_' + axis]
        if zeta > cfg.max_damping_ratio:
            raise MapError(f"damping {zeta:.3f} at ({p['x']:.1f}, "
                           f"{p['y']:.1f}) is too high for {shaper_type}")
        res = shaper_defs.init_shaper(shaper_type, freq, zeta,
                                      error=MapError)
        if res is None:
            raise MapError(f"could not build {shaper_type} shaper")
        a, t = res
        if n is None:
            n = len(a)
        elif len(a) != n:
            raise MapError("node shapers have different pulse counts")
        all_a.extend(a)
        all_t.extend(t)
    return n, all_a, all_t


class PositionShaper:
    def __init__(self, config):
        self.printer = config.get_printer()
        self.map_file = os.path.expanduser(config.get(
            'map_file', '~/resonance_data/resonance_map_latest.json'))
        self.mode = config.getchoice(
            'mode', {'continuous': 'continuous', 'zones': 'zones'},
            'continuous')
        self.zone_band = config.getfloat('zone_band', 40., above=0.)
        self.autoload = config.getboolean('autoload', True)
        self.loaded = None   # summary of the map currently in C

        self.printer.register_event_handler('klippy:ready',
                                            self._handle_ready)
        gcode = self.printer.lookup_object('gcode')
        gcode.register_command(
            'POSITION_SHAPER_LOAD', self.cmd_LOAD,
            desc="Load a resonance map into the shaper "
                 "[FILE=] [MODE=continuous|zones] [ZONE_BAND=mm]")
        gcode.register_command(
            'POSITION_SHAPER_CLEAR', self.cmd_CLEAR,
            desc="Remove the map; the regular input shaper is used")
        gcode.register_command(
            'POSITION_SHAPER_STATUS', self.cmd_STATUS,
            desc="Show the loaded resonance map")

    # --- talking to the C helper ---------------------------------------

    def _shaper_sks(self):
        input_shaper = self.printer.lookup_object('input_shaper', None)
        if input_shaper is None:
            raise MapError("[position_shaper] requires [input_shaper]")
        sks = list(getattr(input_shaper,
                           'input_shaper_stepper_kinematics', []))
        if not sks:
            raise MapError("[input_shaper] has not set up any steppers")
        return sks

    def _ffi(self):
        ffi_main, ffi_lib = chelper.get_ffi()
        try:
            return ffi_lib.input_shaper_set_shaper_map
        except AttributeError:
            raise MapError("Klipper's C helper is missing "
                           "input_shaper_set_shaper_map; apply the "
                           "kin_shaper.c patch and the chelper declaration")

    def _send(self, per_axis):
        """per_axis: {'x': args or None, 'y': args or None}. Flushes step
        generation, then loads (or clears, None) the map on every shaper
        stepper. All-or-nothing: on failure every map is cleared."""
        set_map = self._ffi()
        sks = self._shaper_sks()
        toolhead = self.printer.lookup_object('toolhead')
        toolhead.flush_step_generation()
        clear = (0, 0, 0., 0., 0., 0., 0., 0., 0, [], [])
        failed = None
        for sk in sks:
            for axis in ('x', 'y'):
                args = per_axis.get(axis) or clear
                if set_map(sk, axis.encode(), *args) != 0:
                    failed = axis
                    break
            if failed:
                break
        if failed:
            for sk in sks:
                for axis in ('x', 'y'):
                    set_map(sk, axis.encode(), *clear)
        motion_queuing = self.printer.lookup_object('motion_queuing', None)
        if motion_queuing is not None:
            # The map can widen the step-generation window
            motion_queuing.check_step_generation_scan_windows()
        if failed:
            raise MapError(f"C helper rejected the {failed.upper()} map; "
                           f"no map is loaded")

    # --- loading ---------------------------------------------------------

    def _load(self, path, mode, zone_band):
        shaper_types, points = load_map(path)
        x0, dx, nx, y0, dy, ny, ordered = build_grid(points)
        band = zone_band if mode == 'zones' else 0.
        per_axis = {}
        for axis in ('x', 'y'):
            n, a, t = node_pulses(shaper_types[axis], ordered, axis)
            per_axis[axis] = (nx, ny, x0, dx, y0, dy, band, band, n, a, t)
        self._send(per_axis)
        self.loaded = {
            'file': path, 'shaper_types': shaper_types, 'mode': mode,
            'zone_band': band, 'nx': nx, 'ny': ny, 'x0': x0, 'dx': dx,
            'y0': y0, 'dy': dy, 'points': ordered}

    def _handle_ready(self):
        if not self.autoload:
            return
        if not os.path.exists(self.map_file):
            logging.info("position_shaper: no map at %s yet", self.map_file)
            return
        try:
            self._load(self.map_file, self.mode, self.zone_band)
            logging.info("position_shaper: loaded %s", self.map_file)
        except (OSError, ValueError, MapError) as e:
            logging.warning("position_shaper: could not load %s: %s",
                            self.map_file, e)

    # --- commands --------------------------------------------------------

    def cmd_LOAD(self, gcmd):
        path = os.path.expanduser(gcmd.get('FILE', self.map_file))
        mode = gcmd.get('MODE', self.mode).lower()
        if mode not in ('continuous', 'zones'):
            raise gcmd.error("MODE must be continuous or zones")
        zone_band = gcmd.get_float('ZONE_BAND', self.zone_band, above=0.)
        try:
            self._load(path, mode, zone_band)
        except (OSError, ValueError, MapError) as e:
            raise gcmd.error(f"position_shaper: {e}")
        self.map_file, self.mode, self.zone_band = path, mode, zone_band
        self._report(gcmd)

    def cmd_CLEAR(self, gcmd):
        try:
            self._send({'x': None, 'y': None})
        except MapError as e:
            raise gcmd.error(f"position_shaper: {e}")
        self.loaded = None
        gcmd.respond_info("position_shaper: map cleared, using the "
                          "regular input shaper")

    def cmd_STATUS(self, gcmd):
        self._report(gcmd)

    def _report(self, gcmd):
        if self.loaded is None:
            gcmd.respond_info("position_shaper: no map loaded")
            return
        m = self.loaded
        mode = m['mode'] if m['mode'] == 'continuous' else \
            f"zones, {m['zone_band']:.0f} mm band"
        lines = [f"position_shaper: {m['nx']}x{m['ny']} map ({mode}) "
                 f"from {m['file']}",
                 f"  grid X {m['x0']:.1f} + {m['dx']:.1f}*i, "
                 f"Y {m['y0']:.1f} + {m['dy']:.1f}*j"]
        for axis in ('x', 'y'):
            f = [p['freq_' + axis] for p in m['points']]
            lines.append(f"  {axis.upper()}: {m['shaper_types'][axis]} "
                         f"{min(f):.1f}-{max(f):.1f} Hz")
        input_shaper = self.printer.lookup_object('input_shaper', None)
        if input_shaper is not None:
            off = [s.axis.upper() for s in input_shaper.get_shapers()[:2]
                   if not s.is_enabled()]
            if off:
                lines.append(f"  note: input shaper is off for "
                             f"{'/'.join(off)}, so the map is not used "
                             f"there (set shaper_freq_{off[0].lower()} > 0)")
        gcmd.respond_info("\n".join(lines))


def load_config(config):
    return PositionShaper(config)
