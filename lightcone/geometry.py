import lightcone.configuration as confg
from lightcone.utils import myprint
import numpy as np
from matplotlib.axes import Axes
import lightcone.constants as cst
from dataclasses import dataclass
import lightcone.utils as utl
from lightcone.components import _COMP_NAMES
import lightcone.lcplots as lcp


@dataclass
class Slice:
    snap_num: int
    snap_str: str
    d_start: float
    ds_kpc: float
    d_end: float
    de_kpc: float
    depth: float
    dist: float
    dist_kpc: float
    width: float
    redshift: float
    z_start: float
    z_end: float
    volume: float

    @classmethod
    def initialize(
        cls,
        cfg: confg.LightconeConfig,
        snap_num: int,
        actual_redshift: float,
        d_start: float,
        d_comov: np.ndarray,
        nindex: int,
        slc_slope: float,
    ) -> "Slice":
        ds_kpc = d_start * 1e3
        nextdcmv = d_comov[nindex - 1] if nindex > 0 else confg.MAX_D_COMOV
        d_end = 0.5 * (d_comov[nindex] + nextdcmv)
        de_kpc = d_end * 1e3
        depth = d_end - d_start
        dist = 0.5 * (d_start + d_end)
        dist_kpc = dist * 1000
        width = slc_slope * dist
        slc_redshift = float(confg.Dist2Z(dist))
        start_redshift = float(confg.Dist2Z(d_start))
        end_redshift = float(confg.Dist2Z(d_end))
        snap_str = f"{snap_num:03d}"
        volume = depth * width**2 / 1e9  # volume in Gpc^3

        slice = cls(
            snap_num=snap_num,
            snap_str=snap_str,
            d_start=d_start,
            ds_kpc=ds_kpc,
            d_end=d_end,
            de_kpc=de_kpc,
            depth=depth,
            dist=dist,
            dist_kpc=dist_kpc,
            width=width,
            redshift=slc_redshift,
            z_start=start_redshift,
            z_end=end_redshift,
            volume=volume,
        )

        pct = f"{len(d_comov) - nindex}/{len(d_comov)}"
        doing = actual_redshift > cfg.zmin
        if doing:
            plot_slice_geometry(confg.LC_FIG.axes[0], d_start, d_end, width)
            confg.LC_FIG.savefig(cfg.output_dir / "LightCone.png", bbox_inches="tight")
        myprint(
            f"\n({pct}) {'PROCESS' if doing else 'SKIP'} snr={snap_num}, "
            f"z={actual_redshift:.6g}{'' if doing else f' (zmin={cfg.zmin:.6g})'}, "
            f"distance={dist:.6g} Mpc,  "
        )
        myprint(
            f"depth={depth:.6g} Mpc{'' if depth < cfg.box_size else ' (multi-box)'}, "
            f"width={width:.6g} Mpc{'' if width < cfg.box_size else ' (multi-box)'}, "
            f"volume={volume:.6g} Gpc^3"
        )
        return slice


# plot the light-cone geometry and save the figure
def plot_lightcone_geometry(
    cfg: confg.LightconeConfig,
    distances: np.ndarray,
    redshifts: np.ndarray,
    max_width: float,
) -> None:
    slope = np.tan(np.deg2rad(cfg.opening_angle))
    ax = confg.LC_FIG.add_subplot(1, 1, 1)
    offset = 50.0
    hymax = max(max_width, cfg.box_size) / 2.0 + offset
    ax.set(
        xlim=(0.0, confg.MAX_D_COMOV + offset),
        ylim=(-hymax, hymax),
        xlabel=r"$D_{com}$, slice thickness [Mpc]",
        ylabel="slice width [Mpc]",
    )

    lcp.add_annots(ax)
    ax.vlines(
        distances,
        -distances * slope / 2.0 - offset / 2,
        distances * slope / 2.0 + offset / 2,
        linestyles="--",
        color="#FFA200",
        linewidth=1.2,
        zorder=1,
    )
    if len(distances):
        d = distances[min(20, len(distances) - 1)]
        ax.text(
            d - 300.0, d * slope / 2.0 + offset, "zslice", color="#FFA200", fontsize=10
        )
    d = np.array([0.0, confg.MAX_D_COMOV + 2 * offset])

    ax.plot(d, d * slope / 2.0, color="#6F9E6D", lw=0.8, zorder=2)
    ax.plot(d, -d * slope / 2.0, color="#6F9E6D", lw=0.8, zorder=2)
    ax_top = ax.twiny()
    ax_top.set_xlim(ax.get_xlim())
    indices = np.linspace(0, len(distances) - 1, min(8, len(distances)), dtype=int)
    ax_top.set_xticks(distances[indices])
    ax_top.set_xticklabels([f"{z:.2f}" for z in redshifts[indices]])
    ax_top.set_xlabel("Redshift (z)")


# plot the light-cone slice geometry and save the figure
def plot_slice_geometry(
    ax: Axes, d_start: float, d_end: float, width: float, *, color: str = "#0071D4"
) -> None:
    y_min = -width / 2.0
    y_max = width / 2.0
    ax.plot([d_start, d_end], [y_max, y_max], color=color, lw=1.2)
    ax.plot([d_start, d_end], [y_min, y_min], color=color, lw=1.2)
    ax.plot([d_end, d_end], [y_min, y_max], color=color, lw=1.2)
    ax.plot([d_start, d_start], [y_min, y_max], color=color, lw=1.2)


# line of sight vector for fixed lightcone
def build_LoS_vector(
    slice: Slice,
    los_axis: int,
    rng: np.random.Generator,
    reference: dict[str, float],
) -> np.ndarray:
    if los_axis not in (0, 1, 2):
        raise ValueError(f"los_axis must be 0, 1, or 2; got {los_axis}")
    axes = ((1, 2), (2, 0), (0, 1))
    transverse = axes[los_axis]
    vector = np.zeros(3, dtype=float)
    vector[los_axis] = slice.dist
    if slice.dist == 0.0:
        return vector
    if "radius" not in reference:
        half_width = 0.5 * slice.width
        x_offset, y_offset = rng.uniform(-half_width, half_width, size=2)
        radius = float(np.hypot(x_offset, y_offset))
        reference.update(
            radius=radius,
            angle=float(np.arctan2(y_offset, x_offset)),
            distance=slice.dist,
        )
    radius = slice.dist * reference["radius"] / reference["distance"]
    angle = reference["angle"]
    vector[transverse[0]] = radius * np.cos(angle)
    vector[transverse[1]] = radius * np.sin(angle)
    return vector


# build center of the maps vector
def build_CoM_Vector(
    slice: Slice,
    box_size: float,
    ranges: np.ndarray,
    rng: np.random.Generator,
) -> np.ndarray:
    rangex, _, rangez = ranges
    da = ((1 + rangex) * box_size - slice.width) / 2.0
    dz = ((1 + rangez) * box_size - slice.depth) / 2.0
    com_vector = box_size / 2.0 + rng.uniform([-da, -da, -dz], [da, da, dz])
    return com_vector


def set_box_limits(CoB: np.ndarray, slc: Slice):
    min_v = CoB - np.array([slc.width, slc.width, slc.depth]) / 2
    max_v = CoB + np.array([slc.width, slc.width, slc.depth]) / 2
    if confg.DEBUG:
        myprint(
            "Map bounds (x, y, z): "
            f"({min_v[0]:.6g}-{max_v[0]:.6g}, "
            f"{min_v[1]:.6g}-{max_v[1]:.6g}, "
            f"{min_v[2]:.6g}-{max_v[2]:.6g}) Mpc",
        )
    return min_v, max_v


def objects_in_box(
    data: dict[str, np.ndarray],
    proj_ax: np.ndarray,
    box_limits: tuple[np.ndarray, np.ndarray],
    minpos_key: str = "minpos",
    maxpos_key: str = "maxpos",
) -> dict[str, np.ndarray]:
    axes = np.asarray(proj_ax, dtype=int)
    min_v, max_v = (np.asarray(value, dtype=float) for value in box_limits)

    lower = np.asarray(data[minpos_key], dtype=float)
    upper = np.asarray(data[maxpos_key], dtype=float)
    if lower.ndim != 2 or lower.shape[1] != 3 or upper.shape != lower.shape:
        raise ValueError("minpos and maxpos must have matching shape (n_objects, 3)")
    lower = lower[:, axes]
    upper = upper[:, axes]
    mask = np.all((upper >= min_v) & (lower <= max_v), axis=1)
    return utl.filter_dict(data, mask)


def haloPos_transform(
    halopos: np.ndarray,
    CoB: np.ndarray,
    LoS: np.ndarray,
    proj_ax: np.ndarray,
    opening_angle: float,
) -> np.ndarray:
    positions = np.asarray(halopos) / 1000  # convert from kpc to Mpc
    center = np.asarray(CoB, dtype=float)
    los = np.asarray(LoS, dtype=float)
    axes = np.asarray(proj_ax, dtype=int)
    if positions.ndim != 2 or positions.shape[1] != 3:
        raise ValueError("halopos must have shape (n_halos, 3)")
    if any(a.shape != (3,) for a in (center, los, axes)):
        raise ValueError("CoB, LoS, and proj_ax must each have shape (3,)")
    if not np.array_equal(np.sort(axes), np.arange(3)):
        raise ValueError("proj_ax must be a permutation of [0, 1, 2]")

    xyz = positions[:, axes].astype(float, copy=True)
    center_view = center[axes]
    origin = los[axes]
    xyz -= center_view

    # Rotate the box so that the LoS vector aligns with the z-axis.
    ox, oy, oz = origin
    alpha = np.arctan2(-oy, oz)
    beta = np.arctan2(ox, np.hypot(oy, oz))
    x, y, z = xyz.T
    sa, ca, sb, cb = np.sin(alpha), np.cos(alpha), np.sin(beta), np.cos(beta)
    z_rot, y_rot = ca * z - sa * y, sa * z + ca * y
    x_rot, z_rot = cb * x - sb * z_rot, sb * x + cb * z_rot
    # Place the rotated box at the LoS distance along the z-axis.
    z_rot += oz

    # Map angular displacement from the LoS onto the plane at z=oz.
    theta = np.arctan2(np.hypot(x_rot, y_rot), z_rot)
    phi = np.arctan2(y_rot, x_rot)
    half_angle = np.deg2rad(opening_angle) / 2.0
    distance = oz
    projected_radius = theta * distance * np.tan(half_angle) / half_angle
    xyz_new = np.column_stack(
        (
            projected_radius * np.cos(phi),
            projected_radius * np.sin(phi),
            z_rot - distance,
        )
    )
    xyz_new += center_view
    result = np.empty_like(xyz_new)
    result[:, axes] = xyz_new
    return result * 1000  # convert back to kpc


def normLC_coords(
    data: dict,
    position_key: str,
    velocity_key: str,
    box_limits: tuple[np.ndarray, np.ndarray],
    proj_ax: np.ndarray,
    distance: float,
    radius_key: str | None = None,
) -> dict:
    axes = np.asarray(proj_ax, dtype=int)
    pos = np.asarray(data[position_key], dtype=float) / (1000.0 * cst.h)
    vel = np.asarray(data[velocity_key], dtype=float)
    min_v, max_v = (np.asarray(bound, dtype=float) for bound in box_limits)
    if pos.ndim != 2 or pos.shape[1] != 3 or vel.shape != pos.shape:
        raise ValueError(
            "position and velocity arrays must both have shape (n_data, 3)"
        )
    pos = pos[:, axes]
    vel = vel[:, axes]
    span = max_v - min_v

    normalized = (pos - min_v) / span
    zbox = pos[:, 2] - 0.5 * (min_v[2] + max_v[2])
    dist = distance + zbox
    order = np.argsort(dist)
    z_cosmo = np.asarray(confg.Dist2Z(dist), dtype=float)
    redshift = z_cosmo + vel[:, 2] * 1e5 / cst.c
    flag = np.any((normalized < 0.0) | (normalized > 1.0), axis=1).astype(int)
    if radius_key is not None:
        radius = np.asarray(data[radius_key], dtype=float) / (1000.0 * cst.h)
        rad_pix = radius / span[0]

    data["rad_pix"] = rad_pix if radius_key is not None else np.zeros(len(pos))
    data["pos_pix"] = normalized
    data["z_cosmo"] = z_cosmo
    data["redshift"] = redshift
    data["flag"] = flag
    return utl.filter_dict(data, order)


def add_LC_coords(
    cfg: confg.LightconeConfig,
    data: dict,
    comp: str,
    CoB: np.ndarray,
    distance: float,
    pos_key: str = "pos",
    pixpos_key: str = "pos_pix",
    radius_key: str = "rad_pix",
) -> None:
    pos = np.asarray(data[pos_key]) / (1000.0 * cfg.h) - CoB
    coords = pos[:, cfg.proj_ax]
    x_proj = coords[:, 0]
    y_proj = coords[:, 1]
    z_los = coords[:, 2] + distance
    theta = np.arctan2(np.sqrt(x_proj**2 + y_proj**2), z_los) * 180.0 / np.pi
    confg.LC_COORDS.setdefault(comp, ([], [], [], [], [], [], [], []))
    confg.LC_COORDS[comp][0].append(x_proj)
    confg.LC_COORDS[comp][1].append(y_proj)
    confg.LC_COORDS[comp][2].append(z_los)
    confg.LC_COORDS[comp][3].append(theta)
    confg.LC_COORDS[comp][4].append(data[pixpos_key][:, 0])
    confg.LC_COORDS[comp][5].append(data[pixpos_key][:, 1])
    confg.LC_COORDS[comp][6].append(data[pixpos_key][:, 2])
    confg.LC_COORDS[comp][7].append(data[radius_key])


def objects_in_cone(
    data: dict[str, np.ndarray],
    cfg: confg.LightconeConfig,
    CoB: np.ndarray,
    box_limits: tuple[np.ndarray, np.ndarray],
    distance: float,
    pos_key: str = "pos",
    rad_key: str | None = None,
) -> dict[str, np.ndarray]:
    pos = np.asarray(data[pos_key]) / (1000.0 * cfg.h)
    rel_pos = pos - CoB
    radius = (
        np.asarray(data[rad_key]) / (1000.0 * cfg.h)
        if rad_key is not None
        else np.zeros(rel_pos.shape[0])
    )
    x_proj, y_proj, z_los = rel_pos[:, cfg.proj_ax].T
    z_los += distance
    if rad_key is not None:
        z_los += radius / np.sin(np.deg2rad(cfg.opening_angle) / 2.0)
    theta = np.arctan2(np.hypot(x_proj, y_proj), z_los) * 180.0 / np.pi

    min_v, max_v = np.asarray(box_limits, dtype=float)
    lower, upper = pos - radius[:, np.newaxis], pos + radius[:, np.newaxis]
    z_min, z_max = lower[:, cfg.proj_ax[2]], upper[:, cfg.proj_ax[2]]
    mask = (z_max >= min_v[2]) & (z_min <= max_v[2]) & (theta < cfg.opening_angle / 2.0)
    return utl.filter_dict(data, mask)
