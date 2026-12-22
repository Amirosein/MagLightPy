from dataclasses import dataclass, field
from typing import Callable
from pathlib import Path
import matplotlib.pyplot as plt
from astropy.io import fits
import g3read as grd
import tomllib
import numpy as np
import shutil
import re
import os

DEBUG = False
T_START = None

Dist2Z: Callable
MAX_D_COMOV: float
MAX_OPEN_ANG: float
LOS_REF = {}

LC_COORDS = {}
TWO_PCF = {}
_ANNOTS = None
POLAR_FIG = plt.figure(figsize=(14, 8))
LC_FIG = plt.figure(figsize=(14, 8))
LCMAP_FIG = plt.figure(figsize=(12, 12))

PHOX_FH: fits.Header
PHOX_SUM: np.ndarray | None = None
PHOX_SLURM: Path
SMAC_SUM: np.ndarray | None = None
SMAC_SNR: np.ndarray | None = None
SMCSNR_EXT: bool
SMAC_SLURM: Path


def load_parameters(path: str | Path) -> dict:
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Configuration file not found: {path}")
    with path.open("rb") as file:
        parameters = tomllib.load(file)
    required_sections = {
        "simulation",
        "cosmology",
        "lightcone",
        "catalogs",
        "overwrite",
        "processing",
        "maps",
    }
    missing = required_sections - parameters.keys()
    if missing:
        raise ValueError(f"Missing configuration sections: {sorted(missing)}")
    return parameters


@dataclass
class LightconeConfig:
    # Simulation
    simulation: str
    box: str | None
    res: str | None

    groups_directories: Path
    snapshots_directories: Path
    output_dir: Path
    snaps_list: Path
    models_dir: Path
    project_root: Path

    box_size_mpc_h: float
    box_size: float
    nfiles: int
    max_hfile: int
    exclude_snr: tuple[int, ...]
    full_snap_only: bool

    # Cosmology
    model: str
    h: float
    omega_m: float
    omega_lambda: float
    w_param: float | np.ndarray

    # Lightcone
    LoS_axis: str
    mpx_ax: int
    mpy_ax: int
    los_ax: int
    proj_ax: np.array
    fixed_LC: bool
    proj_LC: bool
    opening_angle: float
    seed: str
    seed_val: int
    zmin: float
    zmax: float
    nthreads: int

    # Catalog outputs
    gen_cats: bool
    clusters: bool
    galaxies: bool
    bhs: bool
    stars: bool
    halo_min_m: float
    cat_dir: Path

    # overwrite configs
    overwrite: bool
    ow_from: str
    ow_box_size_mpc_h: bool
    ow_h: bool
    ow_nfiles: bool
    ow_omega_lambda: bool
    ow_omega_m: bool
    ow_snaps_list: bool
    ow_zmax: bool
    ow_zmin: bool

    # Processing
    npix: int
    sum_maps: bool
    run_phox: bool
    run_smac: bool
    two_pcf: bool
    cf_dir: Path

    phox_agn: bool
    phox_xrb: bool
    phox_pdir: Path
    phox_exe: Path
    phox_outs: Path

    smac_pdir: Path
    smac_exe_mpi: Path
    smac_exe_ser: Path
    smac_mpi: bool
    smac_outs: Path
    snlist_dir: Path
    smac_single: bool

    slrm_mpi: Path
    slrm_ser: Path
    slrm_par: Path

    # Maps
    map_name: str
    map_id: int
    mtype: int
    msub: int
    mdist: int

    @classmethod
    def initialize(
        cls,
        parameter_path: str | Path,
    ) -> "LightconeConfig":

        project_root = Path(__file__).resolve().parent.parent
        parameters = load_parameters(parameter_path)

        sim = parameters["simulation"]
        cosmo = parameters["cosmology"]
        lightcone = parameters["lightcone"]
        processing = parameters["processing"]
        catalogs = parameters["catalogs"]
        ow = parameters["overwrite"]

        # Resolve relative paths against the project root.
        def resolve_path(value: str | Path) -> Path:
            path = Path(value)
            if not path.is_absolute():
                path = project_root / path
            return path.resolve()

        # Simulation
        box = sim.get("box")
        res = sim.get("res", "hr_bao")
        model = str(sim.get("model", "WMAP"))
        simulation = str(sim.get("name", ""))

        groups_directories = resolve_path(sim.get("groups_directories", "."))
        snapshots_directories = resolve_path(sim.get("snapshots_directories", "."))

        output_root = resolve_path(sim.get("output_root", "outputs"))
        snaps_list = resolve_path(
            sim.get("snaps_list", "data/snaps_lists/outputs_145_sparse.txt")
        )
        models_dir = resolve_path(
            sim.get(
                "models_dir",
                "/project/hydrosims/Projekte/Safe/Padme/DE_Models",
            )
        )

        # Snapshot processing
        box_size_mpc_h = float(sim.get("box_size_mpc_h", 0.0))
        nfiles = int(sim.get("nfiles", 64))
        max_hfile = int(sim.get("max_hfile", 64))
        exclude_snr = tuple(int(value) for value in sim.get("exclude_snr", []))
        full_snap_only = bool(sim.get("full_snap_only", True))

        # Cosmology
        h = float(cosmo.get("h", 0.704))
        omega_lambda = float(cosmo.get("omega_lambda", 0.728))
        omega_m = float(cosmo.get("omega_m", 0.272))
        w_param = load_w_param(cosmo.get("w_param", -1.0), project_root)

        box_size = box_size_mpc_h / h
        # Lightcone
        fixed_LC = bool(lightcone.get("fixed_LC", False))
        LoS_axis = str(lightcone.get("LoS_axis", "z")).strip().lower()
        proj_LC = bool(lightcone.get("proj_LC", True))
        opening_angle = float(lightcone.get("opening_angle", 2.5))
        seed = str(lightcone.get("seed", "1234"))
        seed_val = int(seed)
        zmax = float(lightcone.get("zmax", 1.9))
        zmin = float(lightcone.get("zmin", 0.0))
        nthreads = min(int(lightcone.get("nthreads", 8)), os.cpu_count() or 1)

        output_dir = output_root / box / res / seed
        output_dir.mkdir(parents=True, exist_ok=True)
        proj_axes = {
            "x": (1, 2, 0),
            "y": (2, 0, 1),
            "z": (0, 1, 2),
        }
        try:
            mpx_ax, mpy_ax, los_ax = proj_axes[LoS_axis]
            proj_ax = np.array(proj_axes[LoS_axis])
        except KeyError as exc:
            raise ValueError(
                f"processing.LoS_axis must be 'x', 'y', or 'z'; got {LoS_axis!r}."
            ) from exc

        # catalogs
        gen_cats = bool(catalogs.get("gen_cats", False))
        clusters = bool(catalogs.get("clusters", False))
        galaxies = bool(catalogs.get("galaxies", False))
        bhs = bool(catalogs.get("bhs", False))
        stars = bool(catalogs.get("stars", False))
        halo_min_m = 10 ** float(catalogs.get("halo_min_m", 12.5))
        two_pcf = bool(catalogs.get("two_pcf", False))
        cat_dir = output_dir / "Catalogs"
        if gen_cats:
            cat_dir.mkdir(parents=True, exist_ok=True)

        # overwrite configs
        overwrite = bool(ow.get("overwrite", False))
        ow_from = str(ow.get("ow_from", "GR")).strip().upper()

        ow_box_size_mpc_h = bool(ow.get("ow_box_size_mpc_h", False))
        ow_h = bool(ow.get("ow_h", False))
        ow_nfiles = bool(ow.get("ow_nfiles", False))
        ow_omega_lambda = bool(ow.get("ow_omega_lambda", False))
        ow_omega_m = bool(ow.get("ow_omega_m", False))
        ow_snaps_list = bool(ow.get("ow_snaps_list", False))
        ow_zmax = bool(ow.get("ow_zmax", False))
        ow_zmin = bool(ow.get("ow_zmin", False))

        # Processing
        npix = int(processing.get("npix", 4096))
        sum_maps = bool(processing.get("sum_maps", False))
        run_phox = bool(processing.get("run_phox", False))
        run_smac = bool(processing.get("run_smac", False))

        phox_agn = bool(processing.get("phox_agn", False))
        phox_xrb = bool(processing.get("phox_xrb", False))
        phox_exe = resolve_path(processing.get("phox_exe", ""))
        phox_pdir = resolve_path(processing.get("phox_pdir", ""))

        smac_exe_mpi = resolve_path(processing.get("smac_exe_mpi", ""))
        smac_exe_ser = resolve_path(processing.get("smac_exe_ser", ""))
        smac_pdir = resolve_path(processing.get("smac_pdir", ""))
        smac_single = bool(processing.get("smac_single", True))
        smac_mpi = bool(processing.get("smac_mpi", False))

        slrm_mpi = resolve_path(processing.get("slurm_script_mpi", ""))
        slrm_par = resolve_path(processing.get("slurm_script_par", ""))
        slrm_ser = resolve_path(processing.get("slurm_script_ser", ""))

        smac_outs = output_dir / "Smac"
        smac_parfiles = smac_outs / "parfiles"
        phox_outs = output_dir / "Phox"
        phox_parfiles = phox_outs / "parfiles"
        snlist_dir = output_dir.parent / "sn_files"
        cf_dir = output_dir / "CorrFuncs"
        if run_smac:
            smac_outs.mkdir(parents=True, exist_ok=True)
            shutil.rmtree(smac_parfiles, ignore_errors=True)
            smac_parfiles.mkdir(parents=True)
            if not smac_single:
                snlist_dir.mkdir(parents=True, exist_ok=True)
        if run_phox:
            phox_outs.mkdir(parents=True, exist_ok=True)
            phox_parfiles.mkdir(parents=True, exist_ok=True)
        if two_pcf:
            cf_dir.mkdir(parents=True, exist_ok=True)

        # maps
        maps = parameters.get("maps", {})

        if len(maps) != 1:
            raise ValueError(
                "Exactly one map configuration must be enabled in parameters.toml."
            )

        map_name, map_config = next(iter(maps.items()))

        map_id = int(map_config["map_id"])
        mtype = int(map_config["mtype"])
        msub = int(map_config["msub"])
        mdist = int(map_config["mdist"])

        return cls(
            simulation=simulation,
            box=box,
            res=res,
            model=model,
            groups_directories=groups_directories,
            snapshots_directories=snapshots_directories,
            output_dir=output_dir,
            snaps_list=snaps_list,
            project_root=project_root,
            models_dir=models_dir,
            box_size_mpc_h=box_size_mpc_h,
            box_size=box_size,
            nfiles=nfiles,
            max_hfile=max_hfile,
            exclude_snr=exclude_snr,
            full_snap_only=full_snap_only,
            h=h,
            omega_m=omega_m,
            omega_lambda=omega_lambda,
            w_param=w_param,
            proj_LC=proj_LC,
            npix=npix,
            opening_angle=opening_angle,
            nthreads=nthreads,
            seed=seed,
            seed_val=seed_val,
            zmin=zmin,
            zmax=zmax,
            LoS_axis=LoS_axis,
            mpx_ax=mpx_ax,
            mpy_ax=mpy_ax,
            los_ax=los_ax,
            proj_ax=proj_ax,
            fixed_LC=fixed_LC,
            gen_cats=gen_cats,
            clusters=clusters,
            galaxies=galaxies,
            bhs=bhs,
            stars=stars,
            halo_min_m=halo_min_m,
            cat_dir=cat_dir,
            sum_maps=sum_maps,
            run_phox=run_phox,
            run_smac=run_smac,
            two_pcf=two_pcf,
            slrm_mpi=slrm_mpi,
            slrm_ser=slrm_ser,
            slrm_par=slrm_par,
            cf_dir=cf_dir,
            phox_agn=phox_agn,
            phox_xrb=phox_xrb,
            phox_exe=phox_exe,
            phox_pdir=phox_pdir,
            phox_outs=phox_outs,
            smac_exe_mpi=smac_exe_mpi,
            smac_exe_ser=smac_exe_ser,
            smac_mpi=smac_mpi,
            smac_pdir=smac_pdir,
            smac_single=smac_single,
            smac_outs=smac_outs,
            snlist_dir=snlist_dir,
            map_name=map_name,
            map_id=map_id,
            mtype=mtype,
            msub=msub,
            mdist=mdist,
            overwrite=overwrite,
            ow_from=ow_from,
            ow_box_size_mpc_h=ow_box_size_mpc_h,
            ow_h=ow_h,
            ow_nfiles=ow_nfiles,
            ow_omega_lambda=ow_omega_lambda,
            ow_omega_m=ow_omega_m,
            ow_snaps_list=ow_snaps_list,
            ow_zmax=ow_zmax,
            ow_zmin=ow_zmin,
        )


def load_w_param(value: float | str, project_root: Path) -> float | np.ndarray:
    if isinstance(value, (int, float)):
        return float(value)
    if isinstance(value, str):
        path = Path(value).expanduser()
        if not path.is_absolute():
            path = project_root / path
        if not path.is_file():
            raise FileNotFoundError(f"W-parameter table not found: {path}")
        aa = np.loadtxt(path)
        wpar = np.empty((2, aa.shape[0]), dtype=float)
        wpar[0, :] = 1.0 / (aa[::-1, 0] + 1.0)
        wpar[1, :] = aa[::-1, 1]
        return wpar
    raise TypeError("cosmology.w_param must be a number or a path to a w(a) table.")


def overwrite_configs(cfg: LightconeConfig) -> None:
    settings = {
        "GR": (cfg.groups_directories, r"groups_(\d{3})", "sub_"),
        "SN": (cfg.snapshots_directories, r"snapdir_(\d{3})", "snap_"),
    }
    if cfg.ow_from not in settings:
        raise ValueError(
            f"overwrite_configs: ow_from must be 'GR' or 'SN'; got {cfg.ow_from!r}."
        )
    parent_dir, pattern, prefix = settings[cfg.ow_from]
    pattern = re.compile(pattern)
    directories = sorted(
        (
            path
            for path in parent_dir.iterdir()
            if path.is_dir() and pattern.fullmatch(path.name)
        ),
        key=lambda path: int(pattern.fullmatch(path.name).group(1)),
    )
    if not directories:
        raise ValueError(
            f"overwrite_configs: No directories found in {parent_dir} matching pattern {pattern.pattern!r}."
        )
    last_snr = int(pattern.fullmatch(directories[-1].name).group(1))
    az_list = np.zeros((last_snr + 1, 3), dtype=float)
    for idx, path in enumerate(directories):
        snr = int(pattern.fullmatch(path.name).group(1))
        base = path / f"{prefix}{snr:03d}"
        first_file = (
            base
            if base.is_file()
            else min(
                (
                    p
                    for p in path.glob(f"{base.name}.*")
                    if p.is_file() and p.suffix[1:].isdigit()
                ),
                key=lambda p: int(p.suffix[1:]),
                default=None,
            )
        )
        if first_file is not None:
            header = grd.GadgetFile(str(first_file)).header
            if idx == 0:
                if cfg.ow_box_size_mpc_h:
                    cfg.box_size_mpc_h = header.BoxSize / 1000
                if cfg.ow_nfiles:
                    cfg.nfiles = header.num_files
                if cfg.ow_h:
                    cfg.h = header.HubbleParam
                if cfg.ow_omega_lambda:
                    cfg.omega_lambda = header.OmegaLambda
                if cfg.ow_omega_m:
                    cfg.omega_m = header.Omega0
                if cfg.ow_box_size_mpc_h or cfg.ow_h:
                    cfg.box_size = cfg.box_size_mpc_h / cfg.h
                if not (cfg.ow_zmax or cfg.ow_zmin or cfg.ow_snaps_list):
                    break
            az_list[snr] = np.array([header.time, header.redshift, 1])

    epsilon = 1e-6
    mask = az_list[:, 2] == 1
    if cfg.ow_zmax:
        cfg.zmax = az_list[mask, 1].max() + epsilon
    if cfg.ow_zmin:
        cfg.zmin = max(az_list[mask, 1].min() - epsilon, 0.0)
    if cfg.ow_snaps_list:
        snaps_list_dir = cfg.project_root / "data/snaps_lists"
        snaps_list_dir.mkdir(parents=True, exist_ok=True)
        cfg.snaps_list = snaps_list_dir / f"g_{cfg.box}_{cfg.res}_{cfg.ow_from}.txt"
        with open(cfg.snaps_list, "w") as f:
            for a, _, flag in az_list[:, :]:
                textval = f"{1:11d}" if flag else f"{-1:11d}"
                f.write(f"{a:16.8g} {textval}\n")
    return


@dataclass
class CosmologyConfig:
    model: str
    h: float
    omega_m: float
    omega_lambda: float
    w_param: float | np.ndarray
    model_dir: Path
    z_table: np.ndarray | None = field(default=None, repr=False)
    h_table: np.ndarray | None = field(default=None, repr=False)
    friction_table: np.ndarray | None = field(default=None, repr=False)


# catalogs configurations
@dataclass
class cat_cfg:
    generate: bool
    halo_min_m: float
    groups_dir: Path
    snaps_dir: Path
    max_hfile: int
    fixed_LC: bool
    proj_LC: bool
    clusters: bool = False
    galaxies: bool = False
    bhs: bool = False
    stars: bool = False
