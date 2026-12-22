import lightcone.configuration as confg
from lightcone.components import _COMP_NAMES, _COMP_COLORS
from matplotlib.ticker import LogLocator, ScalarFormatter
from matplotlib.patches import Circle, Patch
from matplotlib.collections import PatchCollection
import matplotlib.pyplot as plt
from pathlib import Path
import numpy as np
import math


def halo_plot(cfg: confg.LightconeConfig):
    polarfig = confg.POLAR_FIG
    lcmapfig = confg.LCMAP_FIG
    lc_ax = confg.LC_FIG.axes[0]
    pol_ax = polarfig.axes[0] if polarfig.axes else polarfig.add_subplot(111)
    lcmap_ax = lcmapfig.axes[0] if lcmapfig.axes else lcmapfig.add_subplot(111)
    add_annots(pol_ax, offsets=(0.08, 0.98))
    header = "x_proj y_proj z_los theta xpix ypix zpix radpix"
    lc_dir = Path(cfg.cat_dir) / "LC_Coords"
    lc_dir.mkdir(parents=True, exist_ok=True)
    maxtheta = 0.0
    lcmap_handles = []
    for comp, (
        x_proj,
        y_proj,
        z_los,
        theta,
        xpix,
        ypix,
        zpix,
        radius,
    ) in confg.LC_COORDS.items():
        label = _COMP_NAMES[comp]
        color = _COMP_COLORS[comp]
        lcmap_handles.append(plot_lcmap(lcmap_ax, xpix, ypix, radius, comp))
        pol_ax.scatter(z_los, theta, s=1, alpha=0.5, label=label, color=color)
        lc_ax.scatter(z_los, y_proj, s=0.2, alpha=0.5, label=label, color=color)
        maxtheta = max(np.max(theta), maxtheta)
        rows = np.column_stack((x_proj, y_proj, z_los, theta, xpix, ypix, zpix, radius))
        lcfile = lc_dir / f"{_COMP_NAMES[comp]}.dat"
        with lcfile.open("w", encoding="utf-8") as output_file:
            output_file.write(header + "\n")
            np.savetxt(output_file, rows, fmt="%.10g")

    pol_ax.set_xlim(0, confg.MAX_D_COMOV + 50.0)
    pol_ax.set_ylim(0, maxtheta * 1.05)
    pol_ax.set_xlabel(r"$D_{com}$ [Mpc]")
    pol_ax.set_ylabel(r"$\theta$ [deg]")
    pol_ax.legend(loc="upper right")
    lcmap_ax.set_ylim(0, 1)
    lcmap_ax.set_xlim(0, 1)
    lcmap_ax.set_xlabel(r"$x_{proj}$")
    lcmap_ax.set_ylabel(r"$y_{proj}$")
    lcmap_ax.legend(handles=lcmap_handles, loc="upper right")
    lcmap_ax.set_aspect("equal", adjustable="box")
    lcmap_ax.set_title(f"LightCone Map ({confg._ANNOTS[0]})")
    lc_ax.legend(loc="lower left")
    confg.POLAR_FIG.savefig(cfg.output_dir / "polar.png", bbox_inches="tight")
    confg.LC_FIG.savefig(cfg.output_dir / "LightCone.png", bbox_inches="tight")
    confg.LCMAP_FIG.savefig(cfg.output_dir / "LightCone_Map.png", bbox_inches="tight")


def plot_lcmap(ax: plt.Axes, xpix, ypix, radius, comp):
    label = _COMP_NAMES[comp]
    color = _COMP_COLORS[comp]
    if np.all(radius == 0):
        ax.scatter(xpix, ypix, s=2, alpha=0.3, color=color, label=label)
        return
    circles = [Circle((x, y), r) for x, y, r in zip(xpix, ypix, radius) if r > 0]
    collection = PatchCollection(circles, facecolor=color, edgecolor="none", alpha=0.7)
    ax.add_collection(collection)
    zero = radius == 0
    if np.any(zero):
        ax.scatter(xpix[zero], ypix[zero], s=2, alpha=0.5, color=color)
    return Circle((0, 0), 1, facecolor=color, edgecolor="none", alpha=0.7, label=label)


def plot_2pcf(cfg: confg.LightconeConfig):
    comps = [(comp, cf) for comp, cf in confg.TWO_PCF.items() if cf]
    if not comps:
        return
    all_z = [float(z.split("_")[1]) for _, cf in comps for z in cf]
    nplt = len(comps)
    nrows = math.ceil(math.sqrt(nplt))
    ncols = math.ceil(nplt / nrows)
    allfig = plt.figure(figsize=(7 * ncols, 4 * nrows))
    axes = np.atleast_1d(allfig.subplots(nrows, ncols, sharey=False)).ravel()
    add_annots(axes[0], offsets=(0.98, 0.98), hv=("right", "top"), slp=0.065)
    for ax in axes[nplt:]:
        ax.set_visible(False)
    axes = axes[:nplt]

    norm = plt.Normalize(min(all_z), max(all_z))
    cmap = plt.get_cmap("viridis")
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cfdata_dir = cfg.cf_dir / "data"
    cfplt_dir = cfg.cf_dir / "plots"
    cfdata_dir.mkdir(parents=True, exist_ok=True)
    cfplt_dir.mkdir(parents=True, exist_ok=True)
    for ax, (comp, cf) in zip(axes, comps):
        cmp1, cmp2 = [_COMP_NAMES[cmp] for cmp in comp.split("_")]
        fig, single_ax = plt.subplots(figsize=(14, 8))
        add_annots(single_ax, offsets=(0.98, 0.98), hv=("right", "top"), slp=0.028)
        redshifts = sorted(cf.keys(), key=lambda z: float(z.split("_")[1]))
        for zkey in redshifts:
            xi, separation, error = cf[zkey]
            zstr = zkey.split("_")[1]
            z = float(zstr)
            snr = zkey.split("_")[2]
            color = cmap(norm(z))
            ax.plot(separation, xi, color=color, lw=1.2)
            single_ax.plot(separation, xi, color=color, lw=1.2)
            cffile = cfdata_dir / f"2PCF.{snr}.{cmp1}.{cmp2}_{zstr}.dat"
            rows = np.column_stack((separation, xi, error))
            with cffile.open("w", encoding="utf-8") as output_file:
                output_file.write("separation xi error\n")
                np.savetxt(output_file, rows, fmt="%.10g")
        for cf_ax in (ax, single_ax):
            cf_ax.set(
                xscale="log",
                yscale="log",
                xlabel=r"$r_{Com}\;[\mathrm{Mpc}]$",
                title=cf_plot_title(comp),
            )
            cf_ax.xaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
            cf_ax.xaxis.set_major_formatter(ScalarFormatter())
        single_ax.set_ylabel(r"$\xi(r)$")
        fig.colorbar(sm, ax=single_ax, label="Redshift", pad=0.02)
        fig.tight_layout()
        fig.savefig(cfplt_dir / f"2PCF.{cmp1}.{cmp2}.png", bbox_inches="tight")
        plt.close(fig)

    axes[0].set_ylabel(r"$\xi(r)$")
    allfig.tight_layout()
    allfig.colorbar(sm, ax=axes, label="Redshift", pad=0.02)
    allfig.savefig(cfplt_dir / "2PCF.All.png", bbox_inches="tight")
    plt.close(allfig)


def cf_plot_title(key: str) -> str:
    comp1, comp2 = key.split("_")
    if comp1 == comp2:
        return f"{_COMP_NAMES[comp1]} 2-Point Correlation Function"
    else:
        return f"{_COMP_NAMES[comp1]}-{_COMP_NAMES[comp2]} Cross-Correlation"


def add_annots(
    ax: plt.Axes,
    offsets: tuple[float, float] = (0.02, 0.98),
    hv: tuple[str, str] = ("left", "top"),
    slp: float = 0.035,
    fs: int = 10,
):
    for i, label in enumerate(confg._ANNOTS):
        ax.text(
            offsets[0],
            offsets[1] - i * slp,
            f"{label}",
            transform=ax.transAxes,
            fontsize=fs,
            ha=hv[0],
            va=hv[1],
        )
