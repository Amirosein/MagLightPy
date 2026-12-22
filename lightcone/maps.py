from matplotlib.colors import TwoSlopeNorm, Normalize, LogNorm
from matplotlib.collections import PatchCollection
from matplotlib.patches import Circle
import lightcone.configuration as confg
from lightcone.snapshots import write_flist
import matplotlib.pyplot as plt
import lightcone.geometry as geom
import lightcone.utils as utl
from lightcone.components import _COMP_COLORS
from astropy.io import fits
from pathlib import Path
import numpy as np
import hashlib
import re


def smac_param(
    cfg: confg.LightconeConfig, slc: geom.Slice, CoB, LoS, redshift, itext
) -> None:
    utl.myprint(
        f"Preparing SMAC parameters for snr {slc.snap_str} at redshift {redshift:.8g}..."
    )
    snr = slc.snap_str
    replacements = {
        "XXXX": str(snr),
        "XX00": str(CoB[0] * cfg.h),
        "YY00": str(CoB[1] * cfg.h),
        "ZZ00": str(CoB[2] * cfg.h),
        "WWWW": str(slc.depth * 1000 / (redshift + 1)),
        "SSSS": str(slc.width * 1000 / (redshift + 1)),
        "NNNN": f"{cfg.model}_{cfg.map_name}",
        "PPPP": str(cfg.npix),
        "OOOO": str(cfg.omega_lambda),
        "LLLL": str(cfg.omega_m),
        "HHHH": str(cfg.h),
        "MMTT": str(cfg.mtype),
        "MMSS": str(cfg.msub),
        "DDDD": str(cfg.mdist),
        "AAANG": str(cfg.opening_angle),
        "XXOO": str(LoS[0] * cfg.h * 1000 / (redshift + 1)),
        "YYOO": str(LoS[1] * cfg.h * 1000 / (redshift + 1)),
        "ZZOO": str(LoS[2] * cfg.h * 1000 / (redshift + 1)),
        "MINZ": str(slc.ds_kpc / (redshift + 1)),
        "MAXZ": str(slc.de_kpc / (redshift + 1)),
        "STPR": str(3 - cfg.proj_ax[2]),
        "PROJ": str(3 - cfg.proj_ax[2]),
        "IIII": itext,
        "LC00": str(1 if cfg.proj_LC else 0),
    }

    precmd = (
        f"mpiexec -n ${{SLURM_NTASKS}} {cfg.smac_exe_mpi}"
        if cfg.smac_mpi
        else f"{cfg.smac_exe_ser}"
    )
    smac_ipfile = cfg.smac_pdir / f"smac.inp.tilt.ini"
    smac_tmpp = smac_ipfile.read_text()
    smac_tmpp = re.sub(
        r"^SNAP_FILE\s*=.*$",
        f"SNAP_FILE = {cfg.snapshots_directories}/snapdir_XXXX/snap_XXXX.YYYY",
        smac_tmpp,
        flags=re.MULTILINE,
    )
    if cfg.smac_single:
        replacements[".YYYY"] = ""
        replacements["_YYYY"] = ""
        par_file = f"parfiles/smac_{cfg.map_name}_{snr}_{itext}_cone.par"
        smac_par = cfg.smac_outs / par_file
        utl.sub_file_content(smac_tmpp, smac_par, replacements)
        cmd = f"{precmd} {par_file}"
        with open(confg.SMAC_SLURM, "a") as f:
            f.write(cmd + "\n")
        smac_ffile = (
            cfg.smac_outs
            / f"{cfg.model}_{cfg.map_name}_{snr}_{itext}.a.{cfg.LoS_axis}.fits"
        )
        if cfg.sum_maps and smac_ffile.is_file():
            confg.SMAC_SNR = fits.getdata(smac_ffile, ext=1)
    else:
        scale = 1000 * cfg.h
        half_size = np.array([slc.width, slc.width, slc.depth]) * scale / 2
        min_b = CoB * scale - half_size
        max_b = CoB * scale + half_size
        limits = np.asarray([min_b, max_b], dtype=np.float64)
        region_id = hashlib.sha256(limits.tobytes()).hexdigest()[:16]
        flist_path = cfg.snlist_dir / f"{cfg.model}.{snr}.{region_id}.files.lst"
        sn_path = cfg.snapshots_directories / f"snapdir_{snr}" / f"snap_{snr}"
        flist = (
            np.atleast_1d(np.loadtxt(flist_path, dtype=int))
            if flist_path.is_file()
            else write_flist(flist_path, sn_path, min_b, max_b)
        )
        for ifile in flist:
            nfile = f"{ifile:04d}".lstrip("0") or "0"
            replacements["YYYY"] = nfile
            par_file = f"parfiles/smac_{cfg.map_name}_{snr}_{nfile}_{itext}_cone.par"
            smac_par = cfg.smac_outs / par_file
            utl.sub_file_content(smac_tmpp, smac_par, replacements)
            cmd = f"{precmd} {par_file}"
            with open(confg.SMAC_SLURM, "a") as f:
                f.write(cmd + "\n")
            smac_ffile = (
                cfg.smac_outs
                / f"{cfg.model}_{cfg.map_name}_{snr}_{nfile}_{itext}.a.{cfg.LoS_axis}.fits"
            )
            if cfg.sum_maps and not confg.SMCSNR_EXT and smac_ffile.is_file():
                smac_fd = fits.getdata(smac_ffile, ext=1)
                confg.SMAC_SNR = (
                    smac_fd if confg.SMAC_SNR is None else confg.SMAC_SNR + smac_fd
                )
    if cfg.sum_maps:
        confg.SMAC_SUM = (
            confg.SMAC_SNR
            if confg.SMAC_SUM is None
            else confg.SMAC_SUM + confg.SMAC_SNR
        )
    return


def phox_param(cfg: confg.LightconeConfig, slc: geom.Slice, CoB, redshift) -> None:
    utl.myprint(
        f"Preparing PHOX parameters for snr {slc.snap_str} at redshift {redshift:.8g}..."
    )
    snr = slc.snap_str
    ft, pf = get_phox_prefix(cfg)
    replacements = {
        "XXXX": str(snr),
        "FFFF": str(cfg.nfiles),
        "BBBB": str(cfg.box_size_mpc_h * 1000),
        "XX00": str(CoB[0] * cfg.h * 1000),
        "YY00": str(CoB[1] * cfg.h * 1000),
        "ZZ00": str(CoB[2] * cfg.h * 1000),
        "WWWW": str(slc.depth * 1000 / (redshift + 1)),
        "SSSS": str(slc.width * 1000 / (redshift + 1)),
        "ZZZZ": str(redshift),
    }
    phox_ipfile = cfg.phox_pdir / f"project_lightcone{pf}.par.ini"
    phox_par = cfg.phox_outs / f"parfiles/phox_u2_{snr}_cone.par"
    utl.sub_file_content(phox_ipfile, phox_par, replacements)
    phox_ffile = cfg.phox_outs / f"{ft}phlist_{snr}.fits"
    if cfg.sum_maps and phox_ffile.is_file():
        phox_fd = fits.getdata(phox_ffile, ext=1)
        confg.PHOX_FH = fits.getheader(phox_ffile, ext=1)
        phox_fd = phox_fd[["photon_energy", "phi", "theta"]]
        confg.PHOX_SUM = (
            np.concatenate((confg.PHOX_SUM, phox_fd))
            if confg.PHOX_SUM is not None
            else phox_fd
        )
    return


def init_slurms(cfg: confg.LightconeConfig) -> None:
    for map_name, enabled, is_mpi in (
        ("smac", cfg.run_smac, cfg.smac_mpi),
        ("phox", cfg.run_phox, False),
    ):
        if enabled:
            map_dir = cfg.smac_outs if map_name == "smac" else cfg.phox_outs
            serial_exe = cfg.smac_exe_ser if map_name == "smac" else cfg.phox_exe
            replacements = {
                "JOBNAME": map_name,
                "SERIAL_EXE_PATH": str(serial_exe),
            }
            if not is_mpi and cfg.slrm_par.is_file():
                fslrm_par = map_dir / f"{map_name}_parallel.slurm"
                utl.sub_file_content(cfg.slrm_par, fslrm_par, replacements)
            islrm = cfg.slrm_mpi if is_mpi else cfg.slrm_ser
            fslrm_name = f"{map_name}_" + islrm.name.split(".")[0] + f".slurm"
            fslrm = map_dir / fslrm_name
            utl.sub_file_content(islrm, fslrm, replacements)
            setattr(confg, f"{map_name.upper()}_SLURM", fslrm)


def get_phox_prefix(cfg: confg.LightconeConfig) -> tuple[str, str]:
    if cfg.phox_agn == cfg.phox_xrb:
        return ["", ""]
    elif cfg.phox_agn:
        return ["AGN", "_agn"]
    elif cfg.phox_xrb:
        return ["XRB", "_xrb"]


def plot_smac_maps(cfg: confg.LightconeConfig, smac_ffile: Path) -> None:
    ax: plt.Axes
    if not smac_ffile.exists():
        raise FileNotFoundError(smac_ffile)
    data = fits.getdata(smac_ffile)
    if data is None or data.ndim != 2:
        raise ValueError(
            f"Expected a 2D FITS map, got " f"{None if data is None else data.shape}"
        )
    data = np.asarray(data, dtype=float)
    ny, nx = data.shape
    if not np.isfinite(data).any():
        raise ValueError("Map contains no finite values.")
    map_name = cfg.map_name.lower()
    norm, cmap = map_norm(data, map_name)
    fig, ax = plt.subplots(figsize=(9, 7))
    im = ax.imshow(data, origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_title(f"{map_name.upper()} Map ({confg._ANNOTS[0]})")
    ax.set_xlabel("Pixel")
    ax.set_ylabel("Pixel")
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Map value")
    fig.tight_layout()
    map_file = cfg.output_dir / f"Smac_{map_name.upper()}.png"
    fig.savefig(map_file, dpi=200, bbox_inches="tight")
    mpwc_comps = ["halo"]
    if any(comp in confg.LC_COORDS for comp in mpwc_comps):
        add_circles(ax, [nx, ny], comps=["halo"], rlim=25.0)
        mpwc_file = cfg.output_dir / f"Smac_{map_name.upper()}_o.png"
        fig.savefig(mpwc_file, dpi=200, bbox_inches="tight")
    plt.close(fig)


def add_circles(ax: plt.Axes, dims: list[int], comps=None, rlim=0.0):
    if comps is None:
        comps = confg.LC_COORDS.keys()
    nx, ny = dims
    for comp, (_, _, _, _, xpix, ypix, _, radiuspix) in confg.LC_COORDS.items():
        if comp not in comps:
            continue
        color = "#f3dca5"
        x = xpix * (nx - 1)
        y = ypix * (ny - 1)
        r = radiuspix * (nx - 1)
        circles = [Circle((cx, cy), rad) for cx, cy, rad in zip(x, y, r) if rad > rlim]
        collection = PatchCollection(
            circles, facecolor="none", edgecolor=color, linewidth=0.5, alpha=1.0
        )
        ax.add_collection(collection)
        zero = radiuspix == 0
        if np.any(zero):
            ax.scatter(x[zero], y[zero], s=2, color=color, alpha=1.0)


def map_norm(data: np.ndarray, map_name: str):
    fdata = data[np.isfinite(data)]
    cmap = _CMAPS.get(map_name, "magma")
    if map_name == "ksz":
        vmax = np.percentile(np.abs(fdata), 99)
        norm = TwoSlopeNorm(vmin=-vmax, vcenter=0, vmax=vmax)
    elif map_name in {"ne", "rs"}:
        vmin, vmax = np.percentile(fdata, [1, 99])
        norm = Normalize(vmin=vmin, vmax=vmax)
    elif map_name in {"tsz", "ne_t2", "mass"}:
        vmin, vmax = np.percentile(fdata[fdata > 0], [1, 99])
        norm = LogNorm(vmin=vmin, vmax=vmax)
    return norm, cmap


_CMAPS = {
    "tsz": "inferno",
    "ksz": "RdBu_r",
    "mass": "magma",
    "ne": "viridis",
    "rs": "magma",
    "ne_t2": "cividis",
}
