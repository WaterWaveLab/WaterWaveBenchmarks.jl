# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Physical fields and measured errors from the five worked tutorials."""
from pathlib import Path
import sys

from anim_helper import draw_sequence
from style import hs, np, plt, save


def read(key):
    return np.loadtxt(Path(sys.argv[1]) / (key + ".csv"), delimiter=",", skiprows=2)


def sweep(key):
    data = read(key)
    return [data[data[:, 0] == p] for p in np.unique(data[:, 0])]


def drawing(fig, key, description):
    if problems := hs.check_overlaps(fig):
        raise ValueError((key, problems))
    save(fig, key, description)


def seconds(rows):
    return f"t = {rows[0, 0]:.2f} s"


def first_wave():
    frames = sweep("first")
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.42))
    for i, k in enumerate((0, 16, 40)):
        time, x, eta, _ = frames[k].T
        ax.plot(x, eta, color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.6,
                label=f"Time {time[0]:g} s")
    ax.set(xlim=(60, 175), ylim=(-.022, .43), xlabel="Position (m)", ylabel="Elevation (m)")
    hs.legend_outside(fig)
    drawing(fig, "first_crest", "The solitary wave moves to the right over two metres of water, retaining its height and shape at both check times.")

    def sign(ax, frame):
        _, x, ref, wrong = frame.T
        ax.axhline(0, color=hs.SLATE, lw=.65)
        ax.fill_between(x, 0, ref, color=hs.TEAL, alpha=.13)
        ax.plot(x, ref, color=hs.NAVY, label="Exact wave", lw=1.55)
        ax.plot(x, wrong, color=hs.WINE, ls=hs.DASHES[1], label="Wrong sign", lw=1.45)
        ax.set(xlim=(60, 175), ylim=(-.2, .44), xticks=[70, 115, 160], yticks=[-.2, 0, .2, .4])

    draw_sequence("first_sign", "Reversing the sign of the nonlinear force slows and distorts the crest. A trough forms behind it.",
                  frames, (0, 16, 40), sign, seconds, "Position (m)", "Elevation (m)")


def basin():
    x, z, u, w = read("basin").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.84))
    bed = np.linspace(-1.12, 1.12, 225)
    ax.fill_between(bed, -1.08, np.abs(bed)-1, color=hs.SAND)
    ax.fill_between(bed, np.abs(bed)-1, 0, where=np.abs(bed) <= 1, color=hs.TEAL, alpha=.14)
    ax.plot(bed, np.abs(bed)-1, color=hs.OCHRE, lw=1.75)
    ax.plot([-1, 1], [0, 0], color=hs.NAVY)
    ax.quiver(x, z, u, w, scale_units="xy", angles="xy", scale=.11, pivot="middle",
              color=hs.NAVY, width=.004, headwidth=3.4, headlength=4.2)
    ax.set(xlim=(-1.1, 1.1), ylim=(-1.08, .1), aspect="equal",
           xlabel="Position (m)", ylabel="Height (m)", yticks=[-1, -.5, 0])
    drawing(fig, "basin_flow", "Velocities of the symmetric mode at 0.4 seconds are tangent to both walls in the resting V-shaped basin.")

    def standing(ax, frame):
        _, x, eta = frame.T
        ax.axhline(0, color=hs.SLATE, lw=.65)
        ax.fill_between(x, 0, eta, color=hs.TEAL, alpha=.17)
        ax.plot(x, eta, color=hs.NAVY, lw=1.65)
        ax.set(xlim=(-1, 1), ylim=(-1.13, 1.13), xticks=[-1, 0, 1], yticks=[-1, 0, 1])

    draw_sequence("basin_nodes", "The two nodes of the symmetric standing wave stay fixed as the centre and sides exchange crests and troughs.",
                  sweep("standing"), (12, 24, 36), standing, seconds,
                  "Position (m)", "Elevation (cm)", periodic=True)

    degree, good, bad, potential = read("walls").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.97))
    for i, (values, label) in enumerate(((good, "Velocity with walls"), (bad, "Velocity without"),
                                          (potential, "Potential without"))):
        ax.semilogy(degree, values, **hs.series(i), label=label)
    ax.axhline(1e-6, color=hs.SLATE, ls=":", lw=.9)
    ax.set(xticks=degree, xlabel="Polynomial degree", ylabel="Relative error",
           yticks=[1, 1e-3, 1e-6, 1e-9])
    hs.legend_outside(fig)
    drawing(fig, "basin_walls", "Omitting the wall conditions gives an accurate surface potential but a large vertical velocity error even at degree twelve.")


def channel(ax, frame, lower):
    _, x, bed, eta, wet = frame.T
    xx, zz = x[wet == 1], eta[wet == 1]
    ax.fill_between(x, lower, bed, color=hs.SAND)
    ax.fill_between(xx, bed[wet == 1], zz, color=hs.TEAL, alpha=.19)
    ax.plot(x, bed, color=hs.OCHRE, ls=hs.DASHES[3], lw=1.35)
    ax.plot(xx, zz, color=hs.NAVY, lw=1.6)
    contacts = [0] if wet[-1] else [0, -1]
    ax.plot(xx[contacts], zz[contacts], "o", ms=4.5, mfc="white", color=hs.NAVY)


def shallow():
    t, left, right, bore = read("fronts").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.46))
    ax.fill_betweenx(t, left, right, color=hs.TEAL, alpha=.17)
    ax.plot(left, t, color=hs.NAVY, label="Left edge of fan")
    ax.plot(right, t, color=hs.TEAL, ls=hs.DASHES[2], label="Right edge")
    ax.plot(bore, t, color=hs.WINE, ls=hs.DASHES[1], label="Bore")
    ax.set(xlim=(-5, 5), ylim=(0, 1.02), xlabel="Position (m)", ylabel="Time (s)")
    hs.legend_outside(fig)
    drawing(fig, "dam_fronts", "The exact rarefaction spreads to the left while a bore travels right. A plateau separates them.")

    def canal(ax, frame):
        channel(ax, frame, -1.14)
        ax.set(xlim=(-14, 14), ylim=(-1.14, 1), xticks=[-10, 0, 10], yticks=[-1, 0, 1])

    draw_sequence("canal_shores", "The two contact points oscillate together in the parabolic canal, keeping their separation fixed.",
                  sweep("canal"), (0, 12, 24), canal, seconds,
                  "Position (m)", "Height (m)", periodic=True)


def bay():
    t, z, v = read("shore").T
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.21))
    for i, (ax, y, label) in enumerate(zip(axes, (z, v), ("Run-up", "Shore velocity"))):
        ax.axhline(0, color=hs.SLATE, lw=.65)
        ax.plot(t, y, color=hs.SERIES[i], ls=hs.DASHES[i], lw=1.5)
        ax.set(xlim=(0, np.pi), xticks=[0, 1, 2, 3], xlabel="Time", ylabel=label)
    drawing(fig, "bay_contact", "Over one dimensionless period the contact point turns at maximum run-up and maximum drawdown.")

    def section(ax, frame):
        channel(ax, frame, -.18)
        ax.set(xlim=(-.1, .5), ylim=(-.18, .11), xticks=[0, .2, .4], yticks=[-.15, -.05, .05])

    draw_sequence("bay_runup", "The shoreline climbs the slope and retreats over a cycle of the power-law bay. The dry bed has no water shading.",
                  sweep("bay"), (12, 24, 36), section, lambda r: f"t = {r[0, 0]:.2f}",
                  "Seaward distance", "Height", periodic=True)

    x, classical, improved = read("solitary").T
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.53))
    a.plot(x, classical, color=hs.NAVY, label="Classical")
    a.plot(x, improved, color=hs.WINE, ls=hs.DASHES[1], label="Improved dispersion")
    b.axhline(0, color=hs.SLATE, lw=.65)
    b.plot(x, (improved-classical)*1000, color=hs.TEAL, ls=hs.DASHES[2], lw=1.65,
           label="Improved minus classical")
    for ax in (a, b):
        ax.set(xlabel="Position (m)", xticks=[-10, 0, 10])
    a.set_ylabel("Elevation (m)")
    b.set_ylabel("Difference (mm)")
    hs.legend_outside(fig)
    drawing(fig, "solitary_difference", "Equal crest height and speed do not imply identical shoulders. The improved profile is lower on the flanks.")


def reversal():
    x, _, exact, midpoint, rk = read("forward").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.55))
    for i, (values, label) in enumerate(((midpoint, "Midpoint"), (rk, "RK4"), (exact, "Exact"))):
        ax.plot(x, values*100, **hs.series(i), label=label, ms=3.8)
    ax.set(xlabel="Position (m)", ylabel="Elevation (cm)", xticks=range(-3, 4))
    hs.legend_outside(fig)
    drawing(fig, "reversal_forward", "The seventeen samples after twenty seconds reveal a phase shift for midpoint and attenuation for RK4.")

    def returned(ax, frame):
        _, x, m, r = frame.T
        ax.axhline(0, color=hs.MIST, lw=.65)
        for i, (height, label) in enumerate(((m, "Midpoint"), (r, "RK4"))):
            ax.plot(x, height*100, **hs.series(i), ms=3, label=label)
        ax.set(xlim=(-3.2, 3.2), ylim=(-11.5, 11.5), xticks=[-3, 0, 3], yticks=[-10, 0, 10])

    draw_sequence("reversal_return", "Increasing the duration of each leg leaves the midpoint return unchanged but progressively damps the RK4 return.",
                  sweep("return"), (0, 24, 49), returned, lambda r: f"T = {r[0, 0]:.1f} s",
                  "Position (m)", "Elevation (cm)")

    t, forward, back, rk_err, loss = read("errors").T
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.67))
    for ax, y1, y2, title, labels in (
        (axes[0], forward, back, "Midpoint", ("Forward", "Return")),
        (axes[1], rk_err, loss, "RK4", ("Return", "Energy loss")),
    ):
        for values, i, label in zip((y1, y2), (0, 2) if ax is axes[0] else (2, 1), labels):
            ax.plot(t, values, **hs.series(i), label=label)
        ax.set(xticks=t, xlabel="Time per leg (s)")
        ax.set_title(title)
    axes[0].set(yscale="log", ylabel="Relative error", yticks=[1e-15, 1e-10, 1e-5, 1])
    axes[1].set(ylim=(0, .75), ylabel="Fraction of initial value")
    hs.legend_outside(fig, ncol=3)
    drawing(fig, "reversal_errors", "Forward and return errors differ sharply for midpoint. The RK4 return error rises with its energy loss.")


if __name__ == "__main__":
    first_wave()
    basin()
    shallow()
    bay()
    reversal()
