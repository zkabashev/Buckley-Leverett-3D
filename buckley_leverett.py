"""Heat vs. Buckley-Leverett waterflood: interactive comparison.

    python buckley_leverett.py                       interactive dashboard
    python buckley_leverett.py --v 0 --eps 0         the two pure limits
    python buckley_leverett.py --save-png out.png    one frame, no window
    python buckley_leverett.py --save-gif out.gif    time sweep, no window

The two problems are shown side by side as surfaces over the (x, t) plane.
Both start at 0 everywhere and are driven from x = 0: the hot end is held at
1, and water is injected at a fixed rate.

Each has a term that carries and a term that spreads.  By default both are
switched on and matched (the heat is carried at the speed of the water front,
and both spread equally), so the two surfaces look alike.  With ``--v 0`` the
heat is pure conduction; with ``--eps 0`` the water is the pure
Buckley-Leverett shock.
The physics lives in ``bl_physics.py``; this file only draws.
"""

import argparse
from functools import lru_cache
import time

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.widgets import Button, Slider
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

import bl_physics as phys

# ---------------------------------------------------------------------------
# Theme: one hue per model, on a dark surface
# ---------------------------------------------------------------------------
PAGE = "#0b0b0b"
SURFACE = "#191919"
INK = "#efefef"
INK_2 = "#9c9c9c"
GRID = "#303030"
AXIS = "#474747"
HEAT = "#e76624"
WATER = "#338ced"
HEAT_CMAP = LinearSegmentedColormap.from_list(
    "heat", ["#4a1c08", "#96400f", HEAT, "#f08b56", "#f6b08a"])
WATER_CMAP = LinearSegmentedColormap.from_list(
    "water", ["#0e3d7e", "#1757ac", WATER, "#6aabf1", "#9dc8f7"])

PLAY_SECONDS = 8.0      # duration of one sweep of the time slider during playback

X_FINE = np.linspace(0.0, 1.0, 401)
T_FINE = np.linspace(0.0, 1.0, 401)


def _first_installed(*families):
    installed = {font.name for font in font_manager.fontManager.ttflist}
    return next((name for name in families if name in installed), "sans-serif")


def apply_theme():
    plt.rcParams.update({
        "figure.facecolor": PAGE, "savefig.facecolor": PAGE,
        "axes.facecolor": SURFACE, "axes.edgecolor": AXIS,
        "axes.labelcolor": INK_2, "axes.titlecolor": INK,
        "axes.titlesize": 10.5, "axes.titleweight": "bold", "axes.titlelocation": "left",
        "axes.labelsize": 9, "axes.grid": True, "axes.axisbelow": True,
        "axes.spines.top": False, "axes.spines.right": False,
        "grid.color": GRID, "grid.linewidth": 0.6, "grid.linestyle": "-",
        "xtick.color": INK_2, "ytick.color": INK_2,
        "xtick.labelsize": 8, "ytick.labelsize": 8,
        "text.color": INK, "font.size": 9.5,
        "font.family": _first_installed("Segoe UI", "Helvetica Neue", "DejaVu Sans"),
        "mathtext.fontset": "dejavusans",
        "legend.frameon": False, "legend.fontsize": 8.5, "legend.labelcolor": INK,
        "lines.linewidth": 2.0, "lines.solid_capstyle": "round",
    })


# ---------------------------------------------------------------------------
# Models: everything the dashboard needs from one solution, normalised to 0..1
# ---------------------------------------------------------------------------
def _front_times(t_bt):
    """Time columns for a surface with a travelling front: dense near t = 0
    and around the breakthrough time, where the surface is steepest."""
    return np.unique(np.concatenate([np.linspace(0.0, 1.0, 34) ** 2,
                                     np.clip(np.linspace(t_bt - 0.05, t_bt + 0.07, 9), 0.0, 1.0)]))


def _arc_mesh(x, profiles, t, rows=40):
    """Surface mesh whose nodes are evenly spaced in arc length of each profile.

    ``profiles[:, j]`` is the solution on ``x`` at time ``t[j]``.  The nodes
    crowd into the front and travel with it, so no quad straddles the front
    diagonally (which would draw it as a sawtooth).
    """
    xs = np.empty((rows, len(t)))
    zs = np.empty_like(xs)
    for j in range(len(t)):
        z = profiles[:, j]
        arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x), 3.0 * np.diff(z)))])
        xs[:, j] = np.interp(np.linspace(0.0, arc[-1], rows), arc, x)
        zs[:, j] = np.interp(xs[:, j], x, z)
    return xs, np.broadcast_to(t, xs.shape), zs


class HeatModel:
    cmap, label = HEAT_CMAP, r"heat  $\theta$"

    def __init__(self, alpha, v=0.0):
        self.alpha, self.v = alpha, v

    def profile(self, t):
        return X_FINE, phys.heat_exact(X_FINE, t, self.alpha, self.v)

    def history(self, x):
        return T_FINE, phys.heat_exact(x, T_FINE, self.alpha, self.v)

    def front(self, t):
        return phys.heat_front(t, self.alpha, self.v)

    def surface(self):
        if self.v > 0.0:
            # Carried heat has a travelling front, like the waterflood.
            t = _front_times(1.0 / self.v)
            x = np.linspace(0.0, 1.0, 801)
            return _arc_mesh(x, phys.heat_exact(x[:, None], t[None, :], self.alpha, self.v), t)
        # Mesh lines follow x / sqrt(t) = const, the curves along which the
        # exact solution is constant.  t = tau**2 makes them evenly resolved.
        t = np.linspace(0.0, 1.0, 31) ** 2
        eta_max = 2.4                                         # erfc(2.4) ~ 7e-4
        edge = np.minimum(2.0 * eta_max * np.sqrt(self.alpha * t), 1.0)
        fan = np.linspace(0.0, 1.0, 25)[:, None] * edge
        ahead = edge + np.linspace(0.0, 1.0, 6)[1:, None] * (1.0 - edge)
        x = np.vstack([fan, ahead])
        tt = np.broadcast_to(t, x.shape)
        return x, tt, phys.heat_exact(x, tt, self.alpha)


class BLModel:
    cmap, label = WATER_CMAP, r"water  $S$"

    def __init__(self, mu_w, eps):
        self.mu_w, self.eps = mu_w, eps
        self.s_shock, self.v_shock = phys.welge(mu_w)
        self.exact = eps <= 0.0
        if not self.exact:
            x, t, sw = phys.solve_bl(mu_w, eps)
            theta = phys.normalised_sat(sw)
            self._x = np.append(x, 1.0)                       # close the grid at x = 1
            self._theta = np.vstack([theta, np.clip(1.5 * theta[-1] - 0.5 * theta[-2], 0, 1)])
            self._t = t
            self._front = self._measure_front()

    def _exact(self, x, t):
        return phys.normalised_sat(phys.bl_exact(x, t, self.mu_w))

    def _measure_front(self):
        """Front position at each stored time: where S crosses half the shock height."""
        level = 0.5 * float(phys.normalised_sat(self.s_shock))
        above = self._theta >= level
        i = above.shape[0] - 1 - np.argmax(above[::-1], axis=0)   # last node above the level
        j = np.minimum(i + 1, above.shape[0] - 1)
        cols = np.arange(above.shape[1])
        a, b = self._theta[i, cols], self._theta[j, cols]
        w = np.divide(a - level, a - b, out=np.zeros_like(a), where=a > b)
        front = self._x[i] + w * (self._x[j] - self._x[i])
        front = np.where(i == j, 1.01, front)                     # 1.01: already past x = 1
        front[0] = 0.0                                            # nothing injected yet
        return front

    def _snapshot(self, t):
        """Numerical solution at time t, blended between stored snapshots."""
        pos = np.clip(t, 0.0, 1.0) * (len(self._t) - 1)
        k = min(int(pos), len(self._t) - 2)
        w = pos - k
        return (1.0 - w) * self._theta[:, k] + w * self._theta[:, k + 1]

    def profile(self, t):
        if not self.exact:
            return X_FINE, np.interp(X_FINE, self._x, self._snapshot(t))
        # Put one node on each side of the front so the shock is drawn vertical.
        xf = min(self.v_shock * t, 1.0)
        x = np.concatenate([np.linspace(0.0, xf, 300) * (1.0 - 1e-12),
                            np.minimum(np.linspace(xf, 1.0, 60) * (1.0 + 1e-12), 1.0)])
        return x, self._exact(x, t)

    def history(self, x):
        if not self.exact:
            i = min(int(np.searchsorted(self._x, x, side="right")) - 1, len(self._x) - 2)
            w = (x - self._x[i]) / (self._x[i + 1] - self._x[i])
            return self._t, (1.0 - w) * self._theta[i] + w * self._theta[i + 1]
        arrival = min(x / self.v_shock, 1.0)
        t = np.concatenate([np.linspace(0.0, arrival, 40) * (1.0 - 1e-12),
                            np.minimum(np.linspace(arrival, 1.0, 360) * (1.0 + 1e-12), 1.0)])
        return t, self._exact(x, t)

    def front(self, t):
        if self.exact:
            return phys.bl_front(t, self.mu_w)
        return np.interp(t, self._t, self._front)

    def surface(self):
        if self.exact:
            # Mesh lines follow x / t = const (the characteristics), with a
            # doubled line at the front so the shock is a vertical wall.
            t = np.linspace(0.0, 1.0, 31)
            t_bt = 1.0 / self.v_shock
            if t_bt < 1.0:
                t = np.sort(np.append(t, t_bt))
            edge = np.minimum(self.v_shock * t, 1.0)
            xi = np.linspace(0.0, self.v_shock * (1.0 - 1e-9), 24)[:, None]
            fan = np.minimum(xi * t, 1.0)
            ahead = edge + np.linspace(0.0, 1.0, 6)[:, None] * (1.0 - edge)
            z_fan = self._exact(fan, np.broadcast_to(t, fan.shape))
            z_ahead = np.where(edge < 1.0, 0.0, z_fan[-1]) * np.ones_like(ahead)
            x, z = np.vstack([fan, ahead]), np.vstack([z_fan, z_ahead])
            return x, np.broadcast_to(t, x.shape), z
        # Numerical solution, on the stored snapshots nearest the wanted times.
        last = len(self._t) - 1
        cols = np.unique(np.round(_front_times(1.0 / self.v_shock) * last).astype(int))
        return _arc_mesh(self._x, self._theta[:, cols], self._t[cols])


@lru_cache(maxsize=64)
def heat_model(alpha, v):
    return HeatModel(alpha, v)


@lru_cache(maxsize=64)
def bl_model(mu_w, eps):
    return BLModel(mu_w, eps)


# ---------------------------------------------------------------------------
# Dashboard
# ---------------------------------------------------------------------------
class Dashboard:
    """Figure, widgets and update logic.

    Moving the time or position slider only changes a handful of lines, so
    those artists are drawn on top of a cached image of everything else
    (blitting) instead of re-rendering both 3-D surfaces.  The surfaces are
    rebuilt only when a physical parameter changes.
    """

    def __init__(self, *, t=0.3, x=0.5, mu_w=1.0, eps=0.02, alpha=0.02, v=None,
                 blit=True, figsize=(16, 9)):
        apply_theme()
        self.blit = blit
        self._background = None
        self._dynamic = []      # artists redrawn on every slider move
        self._playing = False
        if v is None:           # carry the heat at the speed of the water front
            v = round(phys.welge(mu_w)[1], 2)

        self.fig = plt.figure(figsize=figsize)
        self._build_axes()
        self._build_widgets(t, x, mu_w, eps, alpha, v)
        self._build_artists()

        self.heat = self.bl = None
        self._set_models(heat=True, bl=True)
        self._update_slices()

        if blit:
            for artist in self._dynamic:
                artist.set_animated(True)
            self.fig.canvas.mpl_connect("draw_event", self._on_draw)
            self.fig.canvas.mpl_connect("resize_event", self._on_resize)
        self.fig.canvas.mpl_connect("key_press_event", self._on_key)
        self._timer = self.fig.canvas.new_timer(interval=33)
        self._timer.add_callback(self._tick)

    # -- construction -------------------------------------------------------
    def _build_axes(self):
        fig = self.fig
        fig.text(0.035, 0.962, "Heat vs. Buckley–Leverett waterflood: carried and spread",
                 fontsize=16, fontweight="bold", va="center")
        fig.text(0.035, 0.928,
                 "Both obey  $\\partial_t u + \\partial_x F(u) = D\\,\\partial_{xx} u$:  "
                 "a flow carries, diffusion spreads.  Pure conduction is the limit "
                 "$v = 0$ (front like $\\sqrt{t}$);  the Buckley–Leverett shock is the "
                 "limit $\\varepsilon = 0$ (front like $t$).",
                 fontsize=10, color=INK_2, va="center")

        gs = fig.add_gridspec(2, 3, left=0.035, right=0.985, top=0.875, bottom=0.185,
                              width_ratios=[1.18, 1.18, 0.9], height_ratios=[1.5, 0.82],
                              wspace=0.16, hspace=0.34)
        self.ax3d = {}
        for key, col, zlabel in (("heat", 0, r"$\theta$"), ("bl", 1, r"$S$")):
            ax = fig.add_subplot(gs[0, col], projection="3d")
            ax.set_facecolor(PAGE)
            for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
                axis.pane.fill = False
                axis.pane.set_edgecolor(AXIS)
                axis.line.set_color(AXIS)
            ax.set(xlim=(0, 1), ylim=(0, 1), zlim=(0, 1))
            ax.set_xlabel("position  x", labelpad=-2)
            ax.set_ylabel("time  t", labelpad=-2)
            ax.set_zlabel(zlabel, labelpad=-6, fontsize=11)
            ax.tick_params(labelsize=7.5, pad=-1)
            ax.set(xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], zticks=[0, 0.5, 1])
            ax.view_init(elev=27, azim=-58)
            ax.set_box_aspect((1.0, 1.25, 0.62), zoom=1.28)
            ax.computed_zorder = False      # surface, then curtains, then slice curves
            self.ax3d[key] = ax

        def header(col, colour, name, equation):
            box = gs[0, col].get_position(fig)
            fig.add_artist(Line2D([box.x0 + 0.004, box.x0 + 0.022], [0.878, 0.878],
                                  color=colour, linewidth=4, solid_capstyle="round"))
            fig.text(box.x0 + 0.03, 0.878, name, fontsize=11.5, fontweight="bold", va="center")
            fig.text(box.x1 - 0.012, 0.878, equation, fontsize=11.5, va="center", ha="right")

        header(0, HEAT, "Heat in a flowing fluid",
               r"$\partial_t\theta + v\,\partial_x\theta = \alpha\,\partial_{xx}\theta$")
        header(1, WATER, "Water displacing oil",
               r"$\partial_t S + \partial_x f_w(S) = \varepsilon\,\partial_{xx} S$")

        self.ax_fw = fig.add_subplot(gs[0, 2])
        box = self.ax_fw.get_position()        # leave room for the note underneath
        self.ax_fw.set_position([box.x0 + 0.02, box.y0 + 0.15, box.width - 0.02,
                                 box.height - 0.18])
        self.ax_prof = fig.add_subplot(gs[1, 0])
        self.ax_hist = fig.add_subplot(gs[1, 1])
        self.ax_front = fig.add_subplot(gs[1, 2])
        box = self.ax_front.get_position()
        self.ax_front.set_position([box.x0 + 0.02, box.y0, box.width - 0.02, box.height])

        self.ax_fw.set(xlim=(0, 1), ylim=(0, 1.02), xlabel=r"water saturation  $S_w$",
                       ylabel=r"fractional flow  $f_w$")
        self.ax_fw.set_title("What carries each one: flux against value")
        self.ax_prof.set(xlabel="position  x", ylabel=r"normalised  $\theta$,  $S$")
        self.ax_prof.set_title("Slice at fixed time: profile along x")
        self.ax_hist.set(xlabel="time  t")
        self.ax_hist.set_title("Slice at fixed position: history in t")
        self.ax_front.set(xlabel="time  t", ylabel="front position  x")
        self.ax_front.set_title("How far each front has travelled")
        for ax in (self.ax_prof, self.ax_hist, self.ax_front):
            # Data stays within 0..1; the band above it holds legend and tag.
            ax.set(xlim=(0, 1), ylim=(0, 1.24), yticks=np.linspace(0, 1, 6))

    def _build_widgets(self, t, x, mu_w, eps, alpha, v):
        fig = self.fig

        def slider(rect, label, lo, hi, init, colour, fmt, step=None):
            ax = fig.add_axes(rect, facecolor=GRID)
            ax.grid(False)
            sl = Slider(ax, label, lo, hi, valinit=init, valstep=step, valfmt=fmt,
                        color=colour, track_color=GRID,
                        handle_style={"facecolor": INK, "edgecolor": PAGE, "size": 11})
            sl.label.set_color(INK)
            sl.valtext.set_color(INK)
            sl.drawon = False               # redraws are issued here, not by the widget
            self._dynamic += [a for a in (sl.poly, getattr(sl, "_handle", None), sl.valtext)
                              if a is not None]
            return sl

        h = 0.016
        self.sl_v = slider([0.105, 0.108, 0.215, h], r"heat flow speed  $v$",
                           0.0, 4.0, v, HEAT, "%.2f", 0.01)
        self.sl_alpha = slider([0.105, 0.068, 0.215, h], r"heat diffusivity  $\alpha$",
                               0.005, 0.30, alpha, HEAT, "%.3f", 0.005)
        self.sl_mu = slider([0.445, 0.108, 0.215, h], r"water viscosity  $\mu_w$ (cP)",
                            0.2, 10.0, mu_w, WATER, "%.2f", 0.05)
        self.sl_eps = slider([0.445, 0.068, 0.215, h], r"capillary diffusion  $\varepsilon$",
                             0.0, 0.10, eps, WATER, "%.3f", 0.001)
        self.sl_t = slider([0.765, 0.108, 0.16, h], "time  t", 0.0, 1.0, t, INK_2, "%.3f")
        self.sl_x = slider([0.765, 0.068, 0.16, h], "position  x", 0.0, 1.0, x, INK_2, "%.3f")

        self.sl_t.on_changed(lambda _: self._refresh())
        self.sl_x.on_changed(lambda _: self._refresh())
        self.sl_v.on_changed(lambda _: self._refresh(heat=True))
        self.sl_alpha.on_changed(lambda _: self._refresh(heat=True))
        self.sl_mu.on_changed(lambda _: self._refresh(bl=True))
        self.sl_eps.on_changed(lambda _: self._refresh(bl=True))

        def button(rect, label, action):
            ax = fig.add_axes(rect)
            ax.grid(False)
            # No hover colour: a hover would force a full redraw of both surfaces.
            btn = Button(ax, label, color=GRID, hovercolor=GRID)
            btn.label.set_color(INK)
            btn.on_clicked(lambda _: action())
            return btn

        self.btn_play = button([0.105, 0.014, 0.06, 0.034], "Play", self.toggle_play)
        self._dynamic.append(self.btn_play.label)
        fig.text(0.172, 0.031, "or press space", color=INK_2, fontsize=8.5, va="center")
        self.btn_alike = button([0.445, 0.014, 0.105, 0.034], "Make them alike", self.make_alike)
        self.btn_apart = button([0.555, 0.014, 0.105, 0.034], "Pure limits", self.pure_limits)
        fig.text(0.668, 0.031, "alike: heat carried at the water front's speed, equal spreading"
                 "      pure: $v = 0$, $\\varepsilon = 0$",
                 color=INK_2, fontsize=8.5, va="center")

    def _build_artists(self):
        dyn = self._dynamic
        self.surfaces = {}
        self.slices = {}
        for key, ax in self.ax3d.items():
            parts = {}
            for name, colour in (("x", INK_2), ("t", INK)):
                curtain = Poly3DCollection([np.zeros((3, 3))], facecolor=colour, alpha=0.13,
                                           edgecolor="none", zorder=2)
                ax.add_collection3d(curtain)
                (line,) = ax.plot([], [], [], color=colour, zorder=3,
                                  linewidth=2.4 if name == "t" else 1.6)
                parts[name] = (curtain, line)
                dyn += [curtain, line]
            self.slices[key] = parts

        def value_tag(ax):
            return ax.text(0.015, 0.955, "", transform=ax.transAxes, ha="left", va="top",
                           fontsize=10, fontweight="bold", color=INK)

        def series_legend(ax, *extra):
            ax.legend(handles=[Line2D([], [], color=HEAT, label=HeatModel.label),
                               Line2D([], [], color=WATER, label=BLModel.label), *extra],
                      loc="upper right", ncol=3, columnspacing=1.2, handlelength=1.5,
                      borderaxespad=0.3)

        top = 1.0 / self.ax_prof.get_ylim()[1]     # marker lines stop below the legend band

        # Profile along x at the chosen time.
        ax = self.ax_prof
        self.prof_other = ax.axvline(0, ymax=top, color=INK_2, linewidth=1.0)
        self.prof_fronts = {k: ax.axvline(0, ymax=top, color=c, linewidth=1.2,
                                          linestyle=(0, (1, 2.5)))
                            for k, c in (("heat", HEAT), ("bl", WATER))}
        self.prof_lines = {k: ax.plot([], [], color=c)[0] for k, c in (("heat", HEAT), ("bl", WATER))}
        self.prof_tag = value_tag(ax)
        series_legend(ax, Line2D([], [], color=INK_2, linewidth=1.2, linestyle=(0, (1, 2.5)),
                                 label="front"))
        dyn += [self.prof_other, *self.prof_fronts.values(), *self.prof_lines.values(),
                self.prof_tag]

        # History in t at the chosen position.
        ax = self.ax_hist
        self.hist_other = ax.axvline(0, ymax=top, color=INK, linewidth=1.0)
        self.hist_lines = {k: ax.plot([], [], color=c)[0] for k, c in (("heat", HEAT), ("bl", WATER))}
        self.hist_tag = value_tag(ax)
        series_legend(ax)
        dyn += [self.hist_other, *self.hist_lines.values(), self.hist_tag]

        # Flux law of Buckley-Leverett.
        ax = self.ax_fw
        ax.axvspan(0, phys.S_WC, color=GRID, alpha=0.45, linewidth=0)
        ax.axvspan(phys.S_INJ, 1, color=GRID, alpha=0.45, linewidth=0)
        (self.fw_heat,) = ax.plot([], [], color=HEAT, label=r"heat  $v\,\theta$")
        (self.fw_curve,) = ax.plot([], [], color=WATER, label=r"water  $f_w(S_w)$")
        (self.fw_tangent,) = ax.plot([], [], color=INK, linewidth=1.2, linestyle=(0, (4, 3)),
                                     label="Welge tangent")
        (self.fw_point,) = ax.plot([], [], "o", color=WATER, markersize=8,
                                   markeredgecolor=SURFACE, markeredgewidth=2)
        ax.legend(loc="lower right", handlelength=1.5, borderaxespad=0.6)
        self.fw_note = ax.text(0.0, -0.25, "", transform=ax.transAxes, ha="left", va="top",
                               fontsize=9, color=INK)
        ax.text(0.0, -0.37,
                "Heat rides a straight line: every temperature moves at $v$, so\n"
                "its front only widens.  Water rides a curve: each saturation\n"
                "moves at the local slope, and the tangent picks the one that\n"
                "outruns the rest, so its front stays sharp.",
                transform=ax.transAxes, ha="left", va="top", fontsize=8.5, color=INK_2,
                linespacing=1.45)

        # Front position against time.
        ax = self.ax_front
        self.front_now = ax.axvline(0, ymax=top, color=INK, linewidth=1.0)
        self.front_lines = {k: ax.plot([], [], color=c)[0] for k, c in (("heat", HEAT), ("bl", WATER))}
        self.front_dots = {k: ax.plot([], [], "o", color=c, markersize=8, markeredgecolor=SURFACE,
                                      markeredgewidth=2)[0]
                           for k, c in (("heat", HEAT), ("bl", WATER))}
        ax.legend(handles=[Line2D([], [], color=HEAT, label=r"heat reach  $vt + 2\sqrt{\alpha t}$"),
                           Line2D([], [], color=WATER, label="water front")],
                  loc="upper right", ncol=2, columnspacing=1.2, handlelength=1.5,
                  borderaxespad=0.3)
        dyn += [self.front_now, *self.front_dots.values()]

    # -- models and static parts ---------------------------------------------
    def _set_models(self, *, heat=False, bl=False):
        if heat:
            self.heat = heat_model(round(float(self.sl_alpha.val), 4),
                                   round(float(self.sl_v.val), 3))
            self._draw_surface("heat", self.heat)
        if bl:
            self.bl = bl_model(round(float(self.sl_mu.val), 3), round(float(self.sl_eps.val), 4))
            self._draw_surface("bl", self.bl)
        self._draw_flux_law()
        self._draw_fronts()

    def _draw_surface(self, key, model):
        if key in self.surfaces:
            self.surfaces[key].remove()
        x, t, z = model.surface()
        self.surfaces[key] = self.ax3d[key].plot_surface(
            x, t, z, facecolors=model.cmap(z), rstride=1, cstride=1, shade=False,
            linewidth=0.3, edgecolor=(1, 1, 1, 0.14), antialiased=True, zorder=1)

    def _draw_flux_law(self):
        mu_w = self.bl.mu_w
        sw = np.linspace(phys.S_WC, phys.S_INJ, 300)
        s_shock, v_shock = self.bl.s_shock, self.bl.v_shock
        f_shock = float(phys.fractional_flow(s_shock, mu_w))
        self.fw_curve.set_data(sw, phys.fractional_flow(sw, mu_w))
        self.fw_tangent.set_data([phys.S_WC, s_shock], [0.0, f_shock])
        self.fw_point.set_data([s_shock], [f_shock])
        self.fw_note.set_text(f"Water front:  $S_w^*$ = {s_shock:.3f},  speed {v_shock:.2f},  "
                              f"breakthrough  t = {1.0 / v_shock:.3f}")
        # Heat's carrying flux in the same axes: a straight line of slope v.
        # At v = front speed it lies exactly on the Welge tangent.
        v = self.heat.v
        s_end = min(phys.S_INJ, phys.S_WC + 1.0 / v) if v > 0.0 else phys.S_INJ
        self.fw_heat.set_data([phys.S_WC, s_end], [0.0, v * (s_end - phys.S_WC)])

    def _draw_fronts(self):
        for key, model in (("heat", self.heat), ("bl", self.bl)):
            if model is not None:
                front = model.front(T_FINE)
                self.front_lines[key].set_data(T_FINE, np.where(front <= 1.0, front, np.nan))

    # -- slices: the cheap, frequent update -----------------------------------
    def _update_slices(self):
        t, x = float(self.sl_t.val), float(self.sl_x.val)
        for key, model in (("heat", self.heat), ("bl", self.bl)):
            px, pz = model.profile(t)
            ht, hz = model.history(x)
            self.prof_lines[key].set_data(px, pz)
            self.hist_lines[key].set_data(ht, hz)
            front = float(model.front(t))
            self.prof_fronts[key].set_xdata([front, front])
            self.front_dots[key].set_data([t], [front if front <= 1.0 else np.nan])

            curtain, line = self.slices[key]["t"]
            line.set_data_3d(px, np.full_like(px, t), pz)
            curtain.set_verts([np.column_stack([np.r_[px, 1.0, 0.0], np.full(len(px) + 2, t),
                                                np.r_[pz, 0.0, 0.0]])])
            curtain, line = self.slices[key]["x"]
            line.set_data_3d(np.full_like(ht, x), ht, hz)
            curtain.set_verts([np.column_stack([np.full(len(ht) + 2, x), np.r_[ht, 1.0, 0.0],
                                                np.r_[hz, 0.0, 0.0]])])
        self.prof_other.set_xdata([x, x])
        self.hist_other.set_xdata([t, t])
        self.front_now.set_xdata([t, t])
        self.prof_tag.set_text(f"t = {t:.3f}")
        self.hist_tag.set_text(f"x = {x:.3f}")

    # -- drawing -------------------------------------------------------------
    def _refresh(self, *, heat=False, bl=False):
        if heat or bl:
            self._set_models(heat=heat, bl=bl)
        self._update_slices()
        if heat or bl or not self.blit or self._background is None:
            self.fig.canvas.draw_idle()
            return
        canvas = self.fig.canvas
        canvas.restore_region(self._background)
        self._draw_dynamic()
        canvas.blit(self.fig.bbox)

    def _draw_dynamic(self):
        for artist in self._dynamic:
            if isinstance(artist, Poly3DCollection):
                artist.do_3d_projection()       # normally done by the 3-D axes
            self.fig.draw_artist(artist)

    def _on_draw(self, event):
        """After every full render: cache it, then add the moving artists."""
        if event.canvas is not self.fig.canvas:
            return
        self._background = event.canvas.copy_from_bbox(self.fig.bbox)
        self._draw_dynamic()

    def _on_resize(self, _event):
        self._background = None     # wrong size now; the redraw that follows caches a new one

    # -- playback ------------------------------------------------------------
    def toggle_play(self):
        self._playing = not self._playing
        self.btn_play.label.set_text("Pause" if self._playing else "Play")
        if self._playing:
            self._last_tick = time.perf_counter()
            self._timer.start()
        else:
            self._timer.stop()
            self._refresh()

    def _tick(self):
        # Advance by wall-clock time so playback speed does not depend on frame rate.
        now = time.perf_counter()
        t = self.sl_t.val + (now - self._last_tick) / PLAY_SECONDS
        self._last_tick = now
        self.sl_t.set_val(0.0 if t > 1.0 else t)

    def _on_key(self, event):
        if event.key == " ":
            self.toggle_play()

    def set_state(self, *, t=None, x=None, mu_w=None, eps=None, alpha=None, v=None):
        for sl, value in ((self.sl_alpha, alpha), (self.sl_v, v), (self.sl_mu, mu_w),
                          (self.sl_eps, eps), (self.sl_x, x), (self.sl_t, t)):
            if value is not None and value != sl.val:
                sl.set_val(value)

    # -- presets -------------------------------------------------------------
    def make_alike(self):
        """Carry the heat at the speed of the water front and spread both equally."""
        spread = min(float(self.sl_alpha.val), self.sl_eps.valmax)
        self.set_state(v=round(self.bl.v_shock, 2), alpha=spread, eps=spread)

    def pure_limits(self):
        """Pure conduction beside the pure Buckley-Leverett shock."""
        self.set_state(v=0.0, eps=0.0)


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------
def save_gif(dash, path, *, frames=90, fps=18, dpi=60):
    """Sweep the time slice from 0 to 1 and write an animated GIF."""
    from matplotlib.animation import PillowWriter

    writer = PillowWriter(fps=fps)
    with writer.saving(dash.fig, path, dpi=dpi):
        for t in np.linspace(0.0, 1.0, frames):
            dash.set_state(t=float(t))
            writer.grab_frame()
        for _ in range(fps):                 # hold the last frame for a second
            writer.grab_frame()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--t", type=float, default=0.3, help="time slice (0..1)")
    parser.add_argument("--x", type=float, default=0.5, help="position slice (0..1)")
    parser.add_argument("--mu-w", type=float, default=1.0, help="water viscosity [cP]")
    parser.add_argument("--eps", type=float, default=0.02,
                        help="capillary diffusion (0 = pure Buckley-Leverett shock)")
    parser.add_argument("--alpha", type=float, default=0.02, help="heat diffusivity")
    parser.add_argument("--v", type=float, default=None,
                        help="speed of the flow that carries the heat (0 = pure conduction; "
                             "default: the speed of the water front)")
    parser.add_argument("--save-png", metavar="FILE", help="write one frame and exit")
    parser.add_argument("--save-gif", metavar="FILE", help="write a time-sweep animation and exit")
    parser.add_argument("--dpi", type=int, default=None, help="output resolution for --save-*")
    parser.add_argument("--no-blit", action="store_true",
                        help="redraw everything on each change (slower, maximally compatible)")
    args = parser.parse_args(argv)

    state = dict(t=args.t, x=args.x, mu_w=args.mu_w, eps=args.eps, alpha=args.alpha, v=args.v)
    if args.save_png or args.save_gif:
        plt.switch_backend("Agg")
        dash = Dashboard(blit=False, **state)
        if args.save_png:
            dash.fig.savefig(args.save_png, dpi=args.dpi or 150)
        if args.save_gif:
            save_gif(dash, args.save_gif, dpi=args.dpi or 60)
        return

    dash = Dashboard(blit=not args.no_blit, **state)
    plt.show()
    return dash


if __name__ == "__main__":
    main()
