#!/usr/bin/env python
"""plot_star_fsm_trace: FSM trace plots for a coroSchedulerFSM DRM

Produces the four finite-state-machine plots of EXOSIMS/SurveySimDev/trace.py,
but from written mission products rather than a live simulation:

  fsm-trace.png        per-star state history across observations (+ obs dots)
  fsm-strip.png        per-year temporal strip of det/char observations
  fsm-machine.png      annotated state-machine diagram + guard-condition table
  fsm-transitions.png  full machine + per-star visited-state/transition diagrams

Usage:

  plot_star_fsm_trace.py [-o OUTPATH] [--layout L] [--faint NODES] [--all-stars] DRM

where:

  DRM        a coroSchedulerFSM DRM pickle, e.g. sims/FOO/drm/SEED.pkl
  -o OUTPATH output file pattern with two %s slots (name, ext);
             default ./plot-%s.%s
  --layout   FSM node layout: rows (default; no deps), depth or kk (need networkx)
  --faint    comma-separated state names to de-emphasize in machine diagrams
  --all-stars  per-star transition grid shows every observed star (default:
               only stars that reached orbit determination or beyond)

Two data sources are used:
  (1) the DRM pickle named on the command line, and
  (2) the run's outspec, found as reduce-outspec.json one directory above the
      DRM file (i.e. sims/FOO/reduce-outspec.json), which carries the FSM spec
      (state_transitions / state_initial / state_properties) and missionLife.

The DRM records, per observation, the observed star's post-trigger FSM state;
per-star state trajectories are reconstructed from that, and final (terminal)
states are obtained by applying the spec's end_mission transitions. Only stars
that were observed at least once appear in the plots.

Does not import EXOSIMS (guard-condition docstrings are taken from a builtin
table, optionally enriched from EXOSIMS if it happens to be importable).

Patterned after util/plot-star-obs-trace.py (Michael Turmon, JPL).
"""

import os
import sys
import re
import json
import time
import random
import argparse
import warnings
import colorsys
from collections import Counter, deque

import six.moves.cPickle as pickle
import numpy as np

import matplotlib as mpl

mpl.use("Agg")  # not interactive: don't use X backend
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import ListedColormap
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

########################################
###
###  Static data
###
########################################

SAVEFIG_OPTS = dict(dpi=300, bbox_inches="tight")

# unpickling python2/numpy pickles within python3 requires this
PICKLE_ARGS = {} if sys.version_info.major < 3 else {"encoding": "latin1"}

YEAR = 365.25

_FAINT_COLOR = "#999999"
_FAINT_LW = 0.8
_SUCCESS_COLOR = "#2ca02c"
_FAIL_COLOR = "#d62728"
_PARTIAL_COLOR = "#ffd000"  # parallel char: some, but not all, bands succeeded
_ADVANCE_COLOR = "#cccccc"
# General-astrophysics (GA) fill: successive GA blocks alternate between a faint
# and a more-saturated orange so adjacent blocks are visually distinguishable.
_GA_COLOR_FAINT = "#fdd0a2"
_GA_COLOR_SAT = "#e6550d"

# Fallback guard-condition descriptions (mirror StarInfo docstrings in
# EXOSIMS/SurveySimulation/coroSchedulerFSM.py). Used for fsm-machine.png so the
# script need not import EXOSIMS.
GUARD_DOCS = {
    "det_exists": "True if at least one detection has succeeded.",
    "det_exhausted": "True if the blind-search attempt budget is spent.",
    "orbit_exhausted": "True if too many orbit-determination attempts have failed.",
    "has_orbit_count": "True if enough successful detections exist for an orbit.",
    "has_orbit_span": "True if the detection time span meets the orbit criterion.",
    "char_exists": "True if characterization has succeeded at least once.",
    "char_exhausted": "True if the characterization attempt budget is spent.",
    "char_finished": "True if a full spectrum has already been obtained in mode.",
}


def guard_doc(name):
    r"""Return a one-line description of a guard-condition name."""
    if name in GUARD_DOCS:
        return GUARD_DOCS[name]
    m = re.match(r"^char_exists_mode(\d+)$", name)
    if m:
        return "True if characterization in mode %s has succeeded." % m.group(1)
    return ""


def _dot_color(obs):
    r"""Marker color for an observation: success, partial success, or fail."""
    if obs["success"]:
        return _SUCCESS_COLOR
    return _PARTIAL_COLOR if obs["partial"] else _FAIL_COLOR


def _dot_legend(DRM):
    r"""Return (color, label) pairs for the marker legend.

    Partial success arises only in parallel chars, so is listed only if present."""
    entries = [(_SUCCESS_COLOR, "Success"), (_FAIL_COLOR, "Fail")]
    if any(obs["partial"] for obs in DRM):
        entries.insert(1, (_PARTIAL_COLOR, "Partial (some bands)"))
    return entries


def strip_units(x):
    r"""Strip astropy units from x (returns x.value if present)."""
    return x.value if hasattr(x, "value") else x


########################################
###
###  FSM metadata (layout/colors/labels), copied from SurveySimDev/trace.py
###
########################################


class FSMInfo:
    """Pre-processed FSM metadata derived from a specs dict.

    Derives states, transitions, layout positions, colors, labels, and
    abbreviations from specs['state_transitions'] and specs['state_initial'].
    """

    _MAIN_COLORS = [
        "#9ecae1", "#3182bd", "#74c476", "#9e9ac8", "#fc8d59",
        "#e7969c", "#fdae6b", "#c7e9c0",
    ]
    _TERM_COLORS = ["#a1d99b", "#fec44f", "#969696", "#c6dbef", "#bcbddc"]

    def __init__(self, specs):
        self.initial = specs["state_initial"].get("*") or next(
            iter(specs["state_initial"].values())
        )
        self.transitions_full = self._normalize_transitions(specs["state_transitions"])
        self.all_transitions = [(t["src"], t["dst"]) for t in self.transitions_full]
        self.states = self._ordered_states()
        self.state_pos = self._auto_pos()
        self.state_colors = self._auto_colors()
        self.full_label = {s: self._auto_label(s) for s in self.states}
        self.abbrev = self._make_abbrev()
        self.edge_rad = self._auto_edge_rad()
        self.success_state = self._top_row_term
        _srcs = {t["src"] for t in self.transitions_full}
        self.terminal_states = frozenset(s for s in self.states if s not in _srcs)
        if "state_properties" in specs:
            self.faint_states = frozenset(
                s
                for s in self.terminal_states
                if (specs["state_properties"].get(s) or {}).get("success", 0) == 0
            )
        else:
            self.faint_states = frozenset()

    def _normalize_transitions(self, raw):
        result = []
        for t in raw:
            sources = t["source"] if isinstance(t["source"], list) else [t["source"]]
            conds = t.get("conditions", [])
            if isinstance(conds, str):
                conds = [conds]
            unlesses = t.get("unless", [])
            if isinstance(unlesses, str):
                unlesses = [unlesses]
            for src in sources:
                result.append(
                    {
                        "src": src,
                        "dst": t["dest"],
                        "trigger": t["trigger"],
                        "conditions": list(conds),
                        "unless": list(unlesses),
                    }
                )
        return result

    def _ordered_states(self):
        all_states, srcs = set(), set()
        for t in self.transitions_full:
            all_states.update([t["src"], t["dst"]])
            srcs.add(t["src"])
        terminal = all_states - srcs
        non_terminal = srcs

        ordered, seen = [], set()
        if self.initial in non_terminal:
            queue = deque([self.initial])
            seen.add(self.initial)
            while queue:
                s = queue.popleft()
                ordered.append(s)
                for t in self.transitions_full:
                    if (
                        t["src"] == s
                        and t["dst"] in non_terminal
                        and t["dst"] not in seen
                    ):
                        seen.add(t["dst"])
                        queue.append(t["dst"])
        for s in sorted(non_terminal - seen):
            ordered.append(s)

        last_nt = ordered[-1] if ordered else None
        self._top_row_term = None
        if last_nt:
            for s in sorted(terminal):
                nt_preds = {
                    t["src"]
                    for t in self.transitions_full
                    if t["dst"] == s and t["src"] in non_terminal
                }
                if nt_preds == {last_nt}:
                    self._top_row_term = s
                    break
        if self._top_row_term:
            ordered.append(self._top_row_term)

        self._n_top_row = len(ordered)
        ordered.extend(
            sorted(terminal - ({self._top_row_term} if self._top_row_term else set()))
        )
        return ordered

    def _auto_pos(self):
        pos = {}
        for i, s in enumerate(self.states[: self._n_top_row]):
            pos[s] = (float(i), 1.2)
        bottom = self.states[self._n_top_row :]
        raw_x = {}
        for s in bottom:
            pred_xs = [
                pos[p][0]
                for p in {
                    t["src"]
                    for t in self.transitions_full
                    if t["dst"] == s and t["src"] in pos
                }
            ]
            raw_x[s] = sum(pred_xs) / len(pred_xs) if pred_xs else 0.0
        if len(bottom) > 1:
            order = sorted(bottom, key=lambda s: raw_x[s])
            xs = [raw_x[s] for s in order]
            for i in range(1, len(xs)):
                xs[i] = max(xs[i], xs[i - 1] + 1.0)
            orig_cx = sum(raw_x[s] for s in order) / len(order)
            shift = orig_cx - sum(xs) / len(xs)
            for s, x in zip(order, xs):
                raw_x[s] = x + shift
        for s in bottom:
            pos[s] = (raw_x[s], 0.0)
        return pos

    def _auto_colors(self):
        colors = {}
        top_row = self.states[: self._n_top_row]
        colors[top_row[0]] = "#f5f5f5"
        for i, s in enumerate(top_row[1:], 1):
            colors[s] = (
                "#006d2c"
                if s == self._top_row_term
                else self._MAIN_COLORS[(i - 1) % len(self._MAIN_COLORS)]
            )
        bottom = self.states[self._n_top_row :]
        for i, s in enumerate(sorted(bottom, key=lambda s: -self.state_pos[s][0])):
            colors[s] = self._TERM_COLORS[i % len(self._TERM_COLORS)]
        return colors

    @staticmethod
    def _auto_label(s):
        parts = s.split("_")
        if len(parts) == 1:
            return s
        return "\n".join(p.upper() if len(p) <= 3 else p for p in parts)

    @staticmethod
    def _make_abbrev_char(text):
        match = re.match(r"^char_?(.*)$", text)
        return match.group(1) if match else text

    def _make_abbrev(self):
        raw = {}
        for s in self.states:
            stem = self._make_abbrev_char(s)
            raw[s] = stem[:3]
        count = {}
        for ab in raw.values():
            count[ab] = count.get(ab, 0) + 1
        seen, abbrev = {}, {}
        for s in self.states:
            ab = raw[s]
            if count[ab] > 1:
                n = seen.get(ab, 0)
                seen[ab] = n + 1
                abbrev[s] = ab[:2] + str(n)
            else:
                abbrev[s] = ab
        return abbrev

    def _auto_edge_rad(self):
        rads = {}
        for src, dst in self.all_transitions:
            x0, y0 = self.state_pos[src]
            x1, y1 = self.state_pos[dst]
            rads[(src, dst)] = 0.25 if y0 == y1 and abs(x1 - x0) > 1.05 else 0.0
        return rads


def _multipartite_pos(G, initial):
    r"""Longest-path-depth layers from initial; return multipartite positions."""
    import networkx as nx

    depths = {n: -1 for n in G.nodes()}
    depths[initial] = 0
    for node in nx.topological_sort(G):
        if depths[node] < 0:
            continue
        for succ in G.successors(node):
            if depths[node] + 1 > depths[succ]:
                depths[succ] = depths[node] + 1
    max_d = max(depths.values())
    for node in G.nodes():
        G.nodes[node]["layer"] = depths[node] if depths[node] >= 0 else max_d + 1
    return nx.multipartite_layout(G, subset_key="layer", align="vertical")


def _apply_nx_layout(fsm_info, layout):
    r"""Replace fsm_info.state_pos/edge_rad with a NetworkX-computed layout."""
    import networkx as nx

    G = nx.DiGraph()
    for t in fsm_info.transitions_full:
        G.add_edge(t["src"], t["dst"])

    if layout == "depth":
        raw_pos = _multipartite_pos(G, fsm_info.initial)
        layer_counts = {}
        for node in G.nodes():
            ly = G.nodes[node]["layer"]
            layer_counts[ly] = layer_counts.get(ly, 0) + 1
        n_max = max(layer_counts.values())
        y_target = max(1.2, (n_max - 1) * 1.2)
    else:
        raw_pos = nx.kamada_kawai_layout(G)
        y_target = 1.2

    xs = [p[0] for p in raw_pos.values()]
    ys = [p[1] for p in raw_pos.values()]
    x_rng = max(xs) - min(xs) or 1.0
    y_rng = max(ys) - min(ys) or 1.0
    n_top = fsm_info._n_top_row
    x_scale = (n_top - 1) / x_rng if n_top > 1 else 1.0
    y_scale = y_target / y_rng
    fsm_info.state_pos = {
        s: (
            (raw_pos[s][0] - min(xs)) * x_scale,
            (raw_pos[s][1] - min(ys)) * y_scale,
        )
        for s in raw_pos
    }
    all_pairs = set(fsm_info.all_transitions)
    fsm_info.edge_rad = {
        (src, dst): (0.25 if (dst, src) in all_pairs else 0.0)
        for src, dst in all_pairs
    }


########################################
###
###  Simulation container reconstructed from DRM + outspec
###
########################################


class _StateProps:
    r"""Minimal stand-in for trace.py's StateProps (carries .success)."""

    def __init__(self, success=0):
        self.success = int(success)


class _Star:
    r"""Minimal per-star stand-in carrying the final FSM state."""

    def __init__(self, state):
        self.state = state


class _SimUniverse:
    r"""Minimal SimulatedUniverse stand-in (n_star and per-star earth proxy)."""

    def __init__(self, n_star, earths):
        self.n_star = n_star
        self.earths = earths


class SimulationRun(object):
    r"""Reconstruct a survey-like object from a DRM and its outspec.

    Exposes the attributes the trace plotters expect: SimulatedUniverse
    (n_star/earths over observed stars), DRM (normalized observations),
    state_history, stars[i].state, state_props, scenario, and _specs.
    """

    def __init__(self, drmfile):
        # --- load DRM ---
        try:
            with open(drmfile, "rb") as f:
                DRM = pickle.load(f, **PICKLE_ARGS)
        except Exception:
            sys.stderr.write('Failed to open DRM file "%s"\n' % drmfile)
            raise

        # --- load SPC if present (deduced path: drm/SEED.pkl -> spc/SEED.spc) ---
        # carries star names (spc["Name"][sInd]); missing SPC is non-fatal
        self.star_names = None
        spc_path = drmfile.replace("pkl", "spc").replace("/drm/", "/spc/")
        if os.path.isfile(spc_path):
            try:
                with open(spc_path, "rb") as f:
                    self.star_names = pickle.load(f, **PICKLE_ARGS).get("Name")
            except Exception:
                sys.stderr.write('Failed to load SPC file "%s", continuing.\n' % spc_path)
        else:
            sys.stderr.write("No .spc file at %s, continuing.\n" % spc_path)

        # --- load outspec (one directory above the DRM file) ---
        specdir = os.path.join(os.path.dirname(drmfile), "..")
        specs = None
        for name in ("reduce-outspec.json", "reduce_outspec.json"):
            cand = os.path.join(specdir, name)
            if os.path.isfile(cand):
                with open(cand) as f:
                    specs = json.load(f)
                break
        if specs is None:
            sys.stderr.write(
                "Fatal: no reduce-outspec.json found above %s\n" % drmfile
            )
            sys.exit(1)
        self._specs_raw = specs

        if "state_transitions" not in specs:
            sys.stderr.write(
                f"Note: non-FSM scheduler ({specs['modules']['SurveySimulation']}).\n"
                )
            sys.stderr.write(f"Skipping FSM plots.\n")
            sys.exit(0)
            

        # missionLife in the outspec is in YEARS; trace plotters want days
        self._specs = dict(specs)
        self._specs["missionLife"] = float(specs.get("missionLife", 1.0)) * YEAR

        # --- observation-window overheads (see plot-timeline.py get_obs_times) ---
        # A det/char observation occupies ohTime + settlingTime + intTime*timeMultiplier;
        # only intTime is in the DRM. The applied ohTime is the starlight-suppression-
        # system value (NOT the stale top-level outspec['ohTime']); settlingTime and the
        # detection mode's timeMultiplier come from the outspec. These let us reconstruct
        # full telescope-busy windows, and hence the GA (Astro) complement.
        sss = specs.get("starlightSuppressionSystems") or [{}]
        self.oh_time = float(sss[0].get("ohTime", 0.2))
        self.settling = float(specs.get("settlingTime", 1.0))
        det_modes = [
            m
            for m in specs.get("observingModes", [])
            if m.get("detectionMode", False) or m.get("detection", False)
        ]
        det_mode = (
            det_modes[0] if det_modes else (specs.get("observingModes") or [{}])[0]
        )
        self.time_mult = float(det_mode.get("timeMultiplier", 1.0))

        # scenario name: the sim directory (parent of drm/), else DRM stem
        scen = os.path.basename(os.path.normpath(specdir))
        self.scenario = scen or os.path.splitext(os.path.basename(drmfile))[0]
        self.name = os.path.splitext(os.path.basename(drmfile))[0]

        # ensemble number = RNG seed, the integer stem of the DRM file
        # (drm/SEED.pkl). None if the stem is not a plain integer.
        self.seed = int(self.name) if re.fullmatch(r"\d+", self.name) else None

        # --- observed stars -> contiguous row indices ---
        sInds = sorted({obs["star_ind"] for obs in DRM})
        self.row_of = {s: i for i, s in enumerate(sInds)}
        self.row_labels = sInds  # row index -> original star index
        n_star = len(sInds)

        # --- normalize observations into the toy trace.py shape ---
        # toy obs keys: mode (None/-1/m), star_num (row), success, t, int_time
        # added key: partial (parallel char where only some bands succeeded)
        ndrm = []
        planet_count = np.zeros(n_star, dtype=int)
        for obs in DRM:
            row = self.row_of[obs["star_ind"]]
            kind = obs.get("mode")
            if kind == "det":
                status = np.asarray(obs.get("det_status", []))
                success = bool(np.any(status > 0))
                partial = False
                int_time = strip_units(obs.get("det_time", 0.0))
                mode = -1
            else:  # characterization
                # one char_info per band; status = 1 is a full spectrum
                infos = obs.get("char_info") or [{}]
                status = np.asarray(infos[0].get("char_status", []))
                band_ok = [
                    bool(np.any(np.asarray(c.get("char_status", [])) > 0))
                    for c in infos
                ]
                times = [strip_units(c.get("char_time", 0.0)) for c in infos]
                if obs.get("char_parallel"):
                    # bands observed simultaneously: the longest one counts
                    success = all(band_ok)
                    partial = any(band_ok) and not success
                    int_time = max(times)
                else:
                    success = band_ok[0]
                    partial = False
                    int_time = sum(times)
                mode = obs.get("mode_index", 0)
            planet_count[row] = max(planet_count[row], len(status))
            # full telescope-busy window: overheads + extraTime added to intTime
            # (a char with int_time == 0 is a "miss" -- no window)
            int_time = float(int_time)
            obs_len = (
                int_time * self.time_mult + self.oh_time + self.settling
                if int_time > 0
                else 0.0
            )
            ndrm.append(
                {
                    "mode": mode,
                    "star_num": row,
                    "success": success,
                    "partial": partial,
                    "t": float(strip_units(obs["arrival_time"])),
                    "int_time": int_time,
                    "obs_len": obs_len,
                    "state": obs.get("state"),
                }
            )
        self.drm = DRM
        self.DRM = ndrm

        # --- reconstruct per-star state history (observed stars only) ---
        initial = specs["state_initial"].get("*") or next(
            iter(specs["state_initial"].values())
        )
        cur = [initial] * n_star
        history = [list(cur)]  # column 0: all-initial
        for obs in ndrm:
            cur[obs["star_num"]] = obs["state"]
            history.append(list(cur))

        # --- final states: apply spec end_mission transitions to last state ---
        em = []
        for t in specs["state_transitions"]:
            if t["trigger"] == "end_mission":
                srcs = t["source"] if isinstance(t["source"], list) else [t["source"]]
                em.append((set(srcs), t["dest"]))

        def apply_end_mission(state):
            for srcs, dst in em:
                if state in srcs:
                    return dst
            return state

        final = [apply_end_mission(s) for s in cur]
        history.append(list(final))  # final post-mission column
        self.state_history = history
        self.stars = [_Star(s) for s in final]

        # --- state properties (success flag per state) ---
        sp = specs.get("state_properties", {})
        self.state_props = {}
        for s in set(self.states_in(history)):
            self.state_props[s] = _StateProps((sp.get(s) or {}).get("success", 0))

        # --- universe stand-in (earth proxy = observed planet count) ---
        self.SimulatedUniverse = _SimUniverse(n_star, planet_count)

    @staticmethod
    def states_in(history):
        out = set()
        for col in history:
            out.update(col)
        return out

    def scenario_label(self):
        r"""Return the "Scenario: ..." title line, with ensemble seed if known."""
        s = f"Scenario: {self.scenario}"
        if self.seed is not None:
            s += f"   Ensemble: {self.seed}"
        return s


########################################
###
###  Plotters (adapted from SurveySimDev/trace.py)
###
########################################


def _draw_fsm(ax, fsm_info, visited, taken, fontsize=7, shrink=8, mini=False,
              faint=frozenset(), sublabels=None, clip_boxes=False):
    r"""Draw a state-machine diagram; visited/taken control fill & arrow weight.

    If sublabels is a {state: text} mapping, each node shows that text (already
    including any parentheses) on a second line below the state label.

    With clip_boxes, arrows are clipped to the node boxes (via patchA/patchB) so
    each arrowhead lands at the box edge instead of being swallowed by a wide box
    (a fixed point-shrink from the box center cannot clear multi-line boxes).
    """
    lw = 1.5 if mini else 2.0
    # nodes first, so (with clip_boxes) arrows can be clipped to their boxes
    node_txt = {}
    for state, (x, y) in fsm_info.state_pos.items():
        label = fsm_info.abbrev[state] if mini else fsm_info.full_label[state]
        if sublabels is not None:
            label = f"{label}\n{sublabels.get(state, '')}"
        is_visited = state in visited
        is_faint = state in faint
        is_terminal = state in fsm_info.terminal_states
        node_txt[state] = ax.text(
            x, y, label,
            ha="center", va="center", fontsize=fontsize, zorder=4,
            color=_FAINT_COLOR if is_faint else "black",
            bbox=dict(
                boxstyle="round,pad=0.3",
                facecolor="white"
                if is_faint
                else (fsm_info.state_colors[state] if is_visited else "white"),
                edgecolor=_FAINT_COLOR
                if is_faint
                else ("#333" if is_visited else "#bbb"),
                linewidth=_FAINT_LW
                if is_faint
                else (2.2 if is_terminal else (1.2 if is_visited else 0.5)),
            ),
        )
    xs = [p[0] for p in fsm_info.state_pos.values()]
    ys = [p[1] for p in fsm_info.state_pos.values()]
    ax.set_xlim(min(xs) - 0.6, max(xs) + 1.5)
    ax.set_ylim(min(ys) - 0.6, max(ys) + 1.2)
    ax.axis("off")

    # realize the text bbox patches so arrows can clip to their true extents
    bbox_patch = {}
    if clip_boxes:
        ax.figure.canvas.draw()
        bbox_patch = {s: t.get_bbox_patch() for s, t in node_txt.items()}

    for src, dst in fsm_info.all_transitions:
        x0, y0 = fsm_info.state_pos[src]
        x1, y1 = fsm_info.state_pos[dst]
        is_taken = (src, dst) in taken
        is_faint = dst in faint
        s = max(2, shrink // 2) if x0 == x1 else shrink
        if is_faint:
            color, edge_lw = _FAINT_COLOR, _FAINT_LW
        else:
            color = "#111111" if is_taken else "#ddd"
            edge_lw = lw if is_taken else 0.7
        ap = dict(arrowstyle="->", color=color, lw=edge_lw, shrinkA=s, shrinkB=s)
        if clip_boxes:
            # clip arrows to the node boxes (head lands at the box edge) and
            # enlarge the head so it reads at this figure scale
            ap["patchA"] = bbox_patch[src]
            ap["patchB"] = bbox_patch[dst]
            ap["shrinkA"] = ap["shrinkB"] = 2
            # filled, elongated but slim head that reads well at box edges
            ap["arrowstyle"] = "-|>,head_length=0.5,head_width=0.11"
            ap["mutation_scale"] = 40
        rad = fsm_info.edge_rad[(src, dst)]
        if rad:
            ap["connectionstyle"] = f"arc3,rad={rad}"
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=ap, zorder=1)


def _edge_label(t):
    s = t["trigger"]
    parts = list(t["conditions"]) + ["not " + c for c in t["unless"]]
    if parts:
        s += "\n[" + ", ".join(parts) + "]"
    return s


def _star_visits(sim, star_idx):
    r"""Return (visited_states, taken_transitions) for one star row."""
    seq = [sim.state_history[k][star_idx] for k in range(len(sim.state_history))]
    visited = set(seq)
    taken = {(a, b) for a, b in zip(seq, seq[1:]) if a != b}
    return visited, taken


def _transition_counts(sim):
    r"""Count taken (src, dst) transitions summed over all observed stars.

    Each star's reconstructed state history contributes one count per
    consecutive state change (including the terminal end_mission step), so the
    result is the number of times each transition fired across the whole DRM.
    """
    counts = Counter()
    for i in range(sim.SimulatedUniverse.n_star):
        seq = [sim.state_history[k][i] for k in range(len(sim.state_history))]
        for a, b in zip(seq, seq[1:]):
            if a != b:
                counts[(a, b)] += 1
    return counts


def make_trace_plot(sim, fsm_info, save_path, faint=frozenset()):
    r"""Per-star state history across observations, with success/fail dots."""
    n_star = sim.SimulatedUniverse.n_star
    DRM = sim.DRM
    n_obs = len(DRM)
    if n_obs == 0 or n_star == 0:
        print("No observations recorded; skipping trace plot.")
        return

    n_hist = len(sim.state_history)
    state_idx = {s: i for i, s in enumerate(fsm_info.states)}
    num_matrix = np.array(
        [
            [state_idx[sim.state_history[k][i]] for k in range(n_hist)]
            for i in range(n_star)
        ],
        dtype=float,
    )
    cmap = ListedColormap(
        [
            _FAINT_COLOR if s in faint else fsm_info.state_colors[s]
            for s in fsm_info.states
        ]
    )

    fig_w = max(14, n_obs * 0.08)
    fig_h = max(5, n_star * 0.28)
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = GridSpec(1, 2, width_ratios=[20, 1], wspace=0.04,
                  left=0.10, right=0.97, top=0.87, bottom=0.10)
    ax_main = fig.add_subplot(gs[0])
    ax_side = fig.add_subplot(gs[1])

    ax_main.imshow(num_matrix, aspect="auto", cmap=cmap, vmin=-0.5,
                   vmax=len(fsm_info.states) - 0.5, origin="upper",
                   interpolation="nearest")

    # markers for specific (time,star) observations
    for k, obs in enumerate(DRM):
        if obs["mode"] is None:
            ax_main.axvline(k, color="#888888", linewidth=0.6, linestyle=":",
                            alpha=0.7, zorder=2)
        else:
            color = _dot_color(obs)
            ax_main.plot(k, obs["star_num"], "o", color=color, markersize=12,
                         markeredgewidth=0.3, markeredgecolor="white", zorder=3)

    earths = sim.SimulatedUniverse.earths

    # y-axis labels: star name from SPC (fall back to star index if absent)
    def _y_label(i):
        sInd = sim.row_labels[i]
        if sim.star_names is not None:
            return f"{sim.star_names[sInd]}"
        return f"{sInd}"

    ax_main.set_yticks(range(n_star))
    ax_main.set_yticklabels(
        [_y_label(i) for i in range(n_star)],
        fontsize=min(7, max(3, int(560 / max(n_star, 1)))),
    )
    ax_main.set_ylabel("Star name")

    x_step = max(1, n_obs // 10)
    ax_main.set_xticks(range(0, n_obs, x_step))
    ax_main.set_xlabel("Observation number")

    n_ticks = min(8, n_obs)
    tick_idx = np.linspace(0, n_obs - 1, n_ticks, dtype=int)
    ax2 = ax_main.twiny()
    ax2.set_xlim(ax_main.get_xlim())
    ax2.set_xticks(tick_idx)
    ax2.set_xticklabels([f"{DRM[k]['t'] / YEAR:.1f}" for k in tick_idx], fontsize=7)
    ax2.set_xlabel("Mission time (yr)", fontsize=9)

    ax_main.set_title(
        "\n".join(("Survey Simulation: Observing History",
                   sim.scenario_label())),
        fontweight="bold", pad=22,
    )
    ax_main.set_yticks([y - 0.5 for y in range(n_star + 1)], minor=True)
    ax_main.grid(axis="y", which="minor", color="white", linewidth=0.5, alpha=0.6)

    state_patches = [
        mpatches.Patch(
            facecolor=_FAINT_COLOR if s in faint else fsm_info.state_colors[s],
            edgecolor="#888", linewidth=0.5, label=s.replace("_", " "))
        for s in fsm_info.states
    ]
    dot_handles = [
        plt.Line2D([0], [0], marker="o", linestyle="none",
                   markerfacecolor=color, markeredgecolor="white",
                   markeredgewidth=0.3, markersize=5, label=label)
        for color, label in _dot_legend(DRM)
    ]
    ax_main.legend(handles=state_patches + dot_handles, loc="lower left",
                   fontsize=7, ncol=2, framealpha=0.8, edgecolor="#ccc")

    # right-hand plot panel count summary
    # (this is a bit less info-dense than the original trace plot)
    for i in range(n_star):
        n = int(earths[i])
        final = sim.stars[i].state
        success_val = sim.state_props[final].success
        if n > 0:
            sat = min(0.4 + 0.3 * (n - 1), 1.0)
            val = max(0.5, 0.9 - 0.2 * (n - 1))
            color = colorsys.hsv_to_rgb(1 / 3, sat, val)
            ax_side.add_patch(
                mpatches.Rectangle((0, i - 0.5), 1, 1, facecolor=color,
                                   edgecolor="none")
            )
        if success_val == 1:
            ax_side.plot(0.5, i, "+", color="#006400", markersize=9,
                         markeredgewidth=2.5, zorder=4)
        elif n > 0:
            if success_val == 0:
                ax_side.plot(0.5, i, "x", color="red", markersize=7,
                             markeredgewidth=1.5, zorder=4)
            elif success_val == -1:
                ax_side.plot(0.5, i, "+", color="black", markersize=9,
                             markeredgewidth=2.5, zorder=4)
    ax_side.set_xlim(0, 1)
    ax_side.set_ylim(n_star - 0.5, -0.5)
    ax_side.set_xticks([])
    ax_side.set_yticks([])
    ax_side.set_xlabel("#Planet", fontsize=12)

    plt.savefig(save_path, **SAVEFIG_OPTS)
    plt.close()
    print(f"Saved {save_path}")


def make_strip_plot(sim, fsm_info, save_path, faint=frozenset()):
    r"""Per-year temporal strip of det/char (and any advance) observations."""
    DRM = sim.DRM
    if not DRM:
        print("No observations recorded; skipping strip plot.")
        return

    N_YEARS = max(1, round(sim._specs["missionLife"] / YEAR))
    STRIP_H = 0.45

    fig, axes = plt.subplots(N_YEARS, 1, sharex=True, figsize=(14, 7))
    if N_YEARS == 1:
        axes = [axes]
    fig.subplots_adjust(hspace=0.08, left=0.10, right=0.97, top=0.95, bottom=0.08)

    # General-astrophysics (Astro) lane: assume any mission time not spent on a
    # det/char window is GA (cf. find_ga_times in plot-timeline.py). Build the
    # union of det/char busy windows, then fill the gaps between them.
    busy = sorted(
        (obs["t"], obs["t"] + obs["obs_len"])
        for obs in DRM
        if obs["mode"] is not None and obs["obs_len"] > 0
    )
    merged = []
    for s, e in busy:
        if merged and s <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    ga_blocks = []  # (t0, dt) for gaps wider than 30 min, within [0, last window end]
    prev = 0.0
    for s, e in merged:
        if s - prev >= 0.5 / 24.0:
            ga_blocks.append((prev, s - prev))
        prev = e
    # draw GA blocks, alternating shade per block (assigned before year-clipping so
    # a block straddling a year boundary keeps one shade)
    for j, (g_t0, g_dt) in enumerate(ga_blocks):
        g_color = _GA_COLOR_SAT if j % 2 else _GA_COLOR_FAINT
        g_end = g_t0 + g_dt
        for yr in range(N_YEARS):
            yr_t0 = yr * YEAR
            seg_start = max(g_t0, yr_t0) - yr_t0
            seg_end = min(g_end, (yr + 1) * YEAR) - yr_t0
            if seg_start >= seg_end:
                continue
            axes[yr].barh(0, seg_end - seg_start, left=seg_start, height=STRIP_H,
                          color=g_color, alpha=0.7, edgecolor="none")

    det_label_idx = 0
    char_label_idx = 0
    for obs in DRM:
        t_start = obs["t"]
        # full telescope-busy window (overheads + extraTime), not bare intTime
        t_end = t_start + obs.get("obs_len", obs["int_time"])
        t_mid = (t_start + t_end) / 2

        if obs["mode"] is None:
            color = _ADVANCE_COLOR
        else:
            state = sim.state_history[1 + DRM.index(obs)][obs["star_num"]] \
                if False else obs["state"]
            color = _FAINT_COLOR if state in faint else fsm_info.state_colors[state]

        if obs["mode"] is None:
            y_cat, label_idx = 0, None
        elif obs["mode"] == -1:
            y_cat, label_idx = 2, det_label_idx
            det_label_idx += 1
        else:
            y_cat, label_idx = 1, char_label_idx
            char_label_idx += 1

        for yr in range(N_YEARS):
            yr_t0 = yr * YEAR
            yr_t1 = (yr + 1) * YEAR
            seg_start = max(t_start, yr_t0) - yr_t0
            seg_end = min(t_end, yr_t1) - yr_t0
            if seg_start >= seg_end:
                continue
            axes[yr].barh(y_cat, seg_end - seg_start, left=seg_start, height=STRIP_H,
                          color=color, alpha=0.7, edgecolor="none")
            if obs["mode"] is not None and yr_t0 <= t_mid < yr_t1:
                dot_color = _dot_color(obs)
                axes[yr].plot(t_mid - yr_t0, y_cat, "o", color=dot_color,
                              markersize=3.75, zorder=3, markeredgecolor="black",
                              markeredgewidth=0.5)
                above = label_idx % 2 == 0
                axes[yr].text(t_mid - yr_t0, y_cat + (0.28 if above else -0.28),
                              str(sim.row_labels[obs["star_num"]]),
                              ha="center", va="bottom" if above else "top",
                              fontsize=5, zorder=4)

    for i, ax in enumerate(axes):
        ax.set_yticks([0, 1, 2])
        ax.set_yticklabels(["Astro", "Char", "Det"])
        ax.set_ylabel(f"Year {i + 1}")
        ax.set_ylim(-0.5, 2.5)
        ax.grid(axis="x", linewidth=0.3, alpha=0.5)
    axes[0].set_xlim(0, YEAR)
    axes[-1].set_xlabel("Mission time [d]")

    state_patches = [
        mpatches.Patch(
            facecolor=_FAINT_COLOR if s in faint else fsm_info.state_colors[s],
            alpha=0.7, edgecolor="none", label=s.replace("_", " "))
        for s in fsm_info.states
    ]
    # GA (Astro) fill -- successive blocks alternate two orange shades
    state_patches.append(
        mpatches.Patch(facecolor=_GA_COLOR_SAT, alpha=0.7, edgecolor="none",
                       label="Astro (GA)")
    )
    dot_handles = [
        plt.Line2D([0], [0], marker="o", linestyle="none", color=color,
                   markersize=5, label=label)
        for color, label in _dot_legend(DRM)
    ]
    axes[-1].legend(handles=state_patches + dot_handles, loc="lower left",
                    fontsize=7, ncol=2, framealpha=0.9, edgecolor="#ccc")
    fig.suptitle(f"Observation Timeline by Year -- {sim.scenario_label()}",
                 fontweight="bold")

    plt.savefig(save_path, **SAVEFIG_OPTS)
    plt.close()
    print(f"Saved {save_path}")


def make_machine_doc_plot(sim, fsm_info, save_path, faint=frozenset()):
    r"""Annotated state-machine diagram + guard-condition documentation table."""
    ys_fsm = [p[1] for p in fsm_info.state_pos.values()]
    fsm_h = max(5.0, (max(ys_fsm) - min(ys_fsm)) * 1.5)
    fig = plt.figure(figsize=(13.0, fsm_h + 3.5))
    gs = GridSpec(2, 1, figure=fig, height_ratios=[fsm_h, 2.5], hspace=0.25,
                  top=0.93, bottom=0.04, left=0.02, right=0.98)

    ax = fig.add_subplot(gs[0])
    _draw_fsm(ax, fsm_info, set(fsm_info.states), set(fsm_info.all_transitions),
              fontsize=10, shrink=16, mini=False, faint=faint)
    ax.set_title("\n".join(("Survey Simulation State Machine",
                            f"Scenario: {sim.scenario}",
                            "Triggers, Guard Conditions, Allowed Transitions")),
                 fontweight="bold", fontsize=12, pad=8)

    horiz_idx = 0
    diag_idx = 0
    for t in fsm_info.transitions_full:
        x0, y0 = fsm_info.state_pos[t["src"]]
        x1, y1 = fsm_info.state_pos[t["dst"]]
        mx, my = (x0 + x1) / 2, (y0 + y1) / 2
        label = _edge_label(t)
        is_faint = t["dst"] in faint
        label_color = _FAINT_COLOR if is_faint else "#333"
        label_fs = 5 if is_faint else 6
        label_zorder = 2 if is_faint else 3
        if y0 == y1:
            rad = fsm_info.edge_rad[(t["src"], t["dst"])]
            arc_lift = 0.5 * rad * abs(x1 - x0)
            y_off = 0.14 + 0.10 * (horiz_idx % 2)
            horiz_idx += 1
            ax.text(mx, my + arc_lift + y_off, label, ha="center", va="bottom",
                    fontsize=label_fs, color=label_color, linespacing=1.3,
                    zorder=label_zorder,
                    bbox=dict(facecolor="white", edgecolor="none", pad=1, alpha=0.70))
        else:
            y_off = 0.13 * (diag_idx % 3) - 0.13
            diag_idx += 1
            ax.text(mx + 0.08, my + y_off, label, ha="left", va="center",
                    fontsize=label_fs, color=label_color, linespacing=1.3,
                    zorder=label_zorder,
                    bbox=dict(facecolor="white", edgecolor="none", pad=1, alpha=0.70))

    ax_doc = fig.add_subplot(gs[1])
    ax_doc.axis("off")
    cond_names = []
    seen = set()
    for t in fsm_info.transitions_full:
        for c in t["conditions"] + t["unless"]:
            if c not in seen:
                cond_names.append(c)
                seen.add(c)
    col_w = max((len(n) for n in cond_names), default=0) + 2
    lines = ["Guard conditions\n" + "-" * 48]
    for name in cond_names:
        lines.append(f"{name.ljust(col_w)}{guard_doc(name)}")
    ax_doc.text(0.02, 0.95, "\n".join(lines), ha="left", va="top",
                fontfamily="monospace", fontsize=9, transform=ax_doc.transAxes)

    plt.savefig(save_path, **SAVEFIG_OPTS)
    plt.close()
    print(f"Saved {save_path}")


def make_transition_plot(sim, fsm_info, save_path, faint=frozenset(),
                         all_stars=False):
    r"""Full machine plus per-star visited-state/taken-transition diagrams."""
    n_star = sim.SimulatedUniverse.n_star

    # which stars get a per-star panel
    if all_stars:
        rows = list(range(n_star))
    else:
        rows = []
        for i in range(n_star):
            visited, _ = _star_visits(sim, i)
            if any(
                s == "orbit_det" or s.startswith("char") or s in ("found", "success",
                                                                   "partial")
                for s in visited
            ):
                rows.append(i)
    if not rows:  # nothing interesting -> show all observed
        rows = list(range(n_star))

    n_cols = 5
    n_rows = (len(rows) + n_cols - 1) // n_cols

    ys_fsm = [p[1] for p in fsm_info.state_pos.values()]
    full_h = max(6.0, (max(ys_fsm) - min(ys_fsm)) * 1.5)
    fig_h = full_h + n_rows * 2.5
    fig_w = max(13.0, n_cols * 2.2)
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = GridSpec(2, 1, figure=fig, height_ratios=[full_h, n_rows * 2.5],
                  hspace=0.3, top=0.95, bottom=0.02, left=0.01, right=0.99)

    # per-state star counts (observed stars only); shown on the full diagram of
    # this plot only -- not the mini per-star diagrams below. nTerm = ended in
    # state; nTrans = ever transiently occupied state (anywhere in its history).
    state_counts = Counter(star.state for star in sim.stars)
    trans_counts = Counter()
    for i in range(n_star):
        visited, _ = _star_visits(sim, i)
        trans_counts.update(visited)
    sublabels = {
        s: f"({trans_counts.get(s, 0)}/{state_counts.get(s, 0)})"
        for s in fsm_info.states
    }

    ax_full = fig.add_subplot(gs[0])
    _draw_fsm(ax_full, fsm_info, set(fsm_info.states),
              set(fsm_info.all_transitions), fontsize=9, shrink=14, mini=False,
              faint=faint, sublabels=sublabels, clip_boxes=True)

    # label each arrow with how many times that transition fired over the whole
    # mission (summed across all observed stars); untaken arrows are labeled "0".
    # The label sits on the drawn connecting line: at the arc's actual midpoint,
    # matching matplotlib's arc3 (control point offset perpendicular by rad).
    edge_counts = _transition_counts(sim)
    for src, dst in fsm_info.all_transitions:
        n = edge_counts.get((src, dst), 0)
        x0, y0 = fsm_info.state_pos[src]
        x1, y1 = fsm_info.state_pos[dst]
        rad = fsm_info.edge_rad[(src, dst)]
        dx, dy = x1 - x0, y1 - y0
        mx = (x0 + x1) / 2 + 0.5 * rad * dy
        my = (y0 + y1) / 2 - 0.5 * rad * dx
        ax_full.text(
            mx, my, str(n), ha="center", va="center", fontsize=7,
            fontweight="bold", color="#111111", zorder=5,
            bbox=dict(boxstyle="round,pad=0.2", facecolor="#fff7bc",
                      edgecolor="#999999", linewidth=0.5),
        )

    sub = "Transition History by Star" + ("" if all_stars else
                                          " (reached orbit determination+)")
    ax_full.set_title("\n".join(("Survey Simulation State Machine",
                                 sim.scenario_label(), sub)),
                      fontweight="bold", fontsize=12, pad=8)

    gs_stars = GridSpecFromSubplotSpec(n_rows, n_cols, subplot_spec=gs[1],
                                       hspace=0.7, wspace=0.15)
    for panel, i in enumerate(rows):
        ax = fig.add_subplot(gs_stars[panel // n_cols, panel % n_cols])
        visited, taken = _star_visits(sim, i)
        _draw_fsm(ax, fsm_info, visited, taken, fontsize=5, shrink=4, mini=True,
                  faint=faint)
        sInd = sim.row_labels[i]
        # top line "Star {sInd}: {name}" (name from SPC; omit name if SPC absent)
        if sim.star_names is not None:
            top = f"Star {sInd}: {sim.star_names[sInd]}"
        else:
            top = f"Star {sInd}"
        ax.set_title(f"{top}\n[{sim.stars[i].state}]",
                     fontsize=8, fontweight="bold", pad=1)
    for panel in range(len(rows), n_rows * n_cols):
        ax = fig.add_subplot(gs_stars[panel // n_cols, panel % n_cols])
        ax.axis("off")

    plt.savefig(save_path, **SAVEFIG_OPTS)
    plt.close()
    print(f"Saved {save_path}")


########################################
###
###  Main
###
########################################


def main(args):
    sim = SimulationRun(args.drm)
    fsm = FSMInfo(sim._specs_raw)
    if args.layout != "rows":
        try:
            _apply_nx_layout(fsm, args.layout)
        except ImportError:
            sys.stderr.write(
                "Warning: networkx not available; using 'rows' layout.\n"
            )
    faint = args.faint | fsm.faint_states

    make_trace_plot(sim, fsm, args.outpath % ("fsm-trace", "png"), faint=faint)
    make_strip_plot(sim, fsm, args.outpath % ("fsm-strip", "png"), faint=faint)
    make_machine_doc_plot(sim, fsm, args.outpath % ("fsm-machine", "png"),
                          faint=faint)
    make_transition_plot(sim, fsm, args.outpath % ("fsm-transitions", "png"),
                         faint=faint, all_stars=args.all_stars)
    print("%s: Done." % args.progname)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Plot FSM trace/strip/machine/transition plots from a DRM.",
        epilog="",
    )
    parser.add_argument("drm", metavar="DRM", help="coroSchedulerFSM DRM pickle")
    parser.add_argument("-o", default="./plot-%s.%s", type=str, dest="outpath",
                        help="Output file pattern with two %%s slots (name, ext).")
    parser.add_argument("--layout", choices=["rows", "depth", "kk"], default="rows",
                        help="FSM node layout (default: rows; depth/kk need networkx).")
    parser.add_argument("--faint", default="", metavar="NODES",
                        help="comma-separated state names to render faintly.")
    parser.add_argument("--all-stars", action="store_true",
                        help="per-star transition grid shows every observed star.")
    args = parser.parse_args()
    args.progname = os.path.basename(sys.argv[0])
    args.faint = set(args.faint.split(",")) - {""} if args.faint else set()

    if args.outpath.count("%s") != 2:
        sys.stderr.write(
            "Fatal. Outpath (%s) must have two %%s patterns.\n" % args.outpath
        )
        sys.exit(1)

    os.umask(0o002)
    directory = os.path.dirname(args.outpath % ("dummy", "txt"))
    tries = 0
    while directory and not os.path.exists(directory) and tries < 2:
        try:
            os.makedirs(directory)
        except OSError:
            tries += 1
            time.sleep(random.uniform(0.1, 0.2))

    main(args)
    sys.exit(0)
