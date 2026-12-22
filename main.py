from pathlib import Path
import lightcone.utils as utl
import lightcone.constants as cst
import lightcone.geometry as geom
import lightcone.maps as mps
import lightcone.rw_files as rwf
import lightcone.construction as constr
from lightcone.utils import myprint, sepline, myArrPrint
import lightcone.configuration as confg
import lightcone.stats as stats
import lightcone.lcplots as lcp
from lightcone.cosmology import com_ds
from dataclasses import fields
import matplotlib.pyplot as plt
from scipy.interpolate import CubicSpline
from astropy.io import fits
import numpy as np
import argparse
import time
import sys

"""
Magneticum Light-Cone Pipeline
===============================

This is a Python re-implementation of the Magneticum Light-Cone Pipeline, 
designed to construct light-cones from cosmological simulation data. The pipeline
is based on the original IDL implementation developed by Prof. Klaus Dolag (USM).

Developed by:
    Amir H. Masoudnezhad
    MSc. Student in Astrophysics and Cosmology
    University of Bologna

Usage:
    python main.py --config config/myparams.toml
    If --config is not specified, the default configuration file is:
        config/parameters.toml

Options:
    --config PATH    Specify a custom TOML configuration file.
    --debug          Enable detailed logging output.
"""


def main(config_path: str | Path | None = None, debug: bool = False):
    confg.DEBUG = debug
    confg.T_START = time.perf_counter()
    ################################ Load configuration ################################
    project_dir = Path(__file__).resolve().parent
    if config_path is None:
        config_path = project_dir / "config" / "parameters.toml"
    else:
        config_path = Path(config_path)
        if not config_path.is_absolute():
            config_path = Path.cwd() / config_path

    cfg = confg.LightconeConfig.initialize(config_path)
    utl.setup_logging(cfg.output_dir)
    myprint("\nMagneticum Light-Cone Pipeline\n")
    sepline()
    if cfg.overwrite:
        owfrom = "group" if cfg.ow_from == "GR" else "snapshot"
        myprint(f"Overwriting some Configurations from {owfrom} files...")
        confg.overwrite_configs(cfg)
    used_params_path = cfg.output_dir / "used_params.log"
    with used_params_path.open("w") as file:
        for field in fields(cfg):
            line = f"{field.name}: {getattr(cfg, field.name)}\n"
            file.write(line)
            if debug:
                myprint(line.rstrip("\n"))
    if debug:
        sepline()

    cst.h = cfg.h
    cst.omega_m = cfg.omega_m
    cst.omega_lambda = cfg.omega_lambda
    cst.w_param = cfg.w_param
    cosmos = confg.CosmologyConfig(
        model=cfg.model,
        h=cfg.h,
        omega_m=cfg.omega_m,
        omega_lambda=cfg.omega_lambda,
        w_param=cfg.w_param,
        model_dir=cfg.models_dir / cfg.model,
    )
    if cosmos.model is not None:
        model_dir = cosmos.model_dir
        hubble_data = np.loadtxt(model_dir / f"{cosmos.model}_hubble_z.dat")
        friction_data = np.loadtxt(model_dir / f"{cosmos.model}_friction_z.dat")
        cosmos.z_table = hubble_data[::-1, 0]
        cosmos.h_table = hubble_data[::-1, 1]
        cosmos.friction_table = friction_data[::-1, 1]

    ctg_conf = confg.cat_cfg(
        generate=cfg.gen_cats,
        clusters=cfg.clusters,
        galaxies=cfg.galaxies,
        bhs=cfg.bhs,
        stars=cfg.stars,
        halo_min_m=cfg.halo_min_m,
        groups_dir=cfg.groups_directories,
        snaps_dir=cfg.snapshots_directories,
        max_hfile=cfg.max_hfile,
        fixed_LC=cfg.fixed_LC,
        proj_LC=cfg.proj_LC,
    )
    confg._ANNOTS = (
        (
            rf"$h = {cfg.h:.3f},\;"
            rf"\Omega_m = {cfg.omega_m:.3f},\;"
            rf"\Omega_\Lambda = {cfg.omega_lambda:.3f}$"
        ),
        (f"BoxSize = {cfg.box_size:.1f} Mpc"),
    )
    myprint("\nConfiguration loaded successfully.")
    ################################ Configuration loaded ################################
    if not cfg.snaps_list.is_file():
        raise FileNotFoundError(
            f"Snapshot outputs list file not found: {cfg.snaps_list}"
        )
    snaps, zs = rwf.get_snapshot_redshifts(
        cfg.snaps_list,
        cfg.full_snap_only,
        cfg.exclude_snr,
    )
    if debug:
        myArrPrint("Snapshot indices:", snaps)
        myArrPrint("Redshifts:", zs)
    myprint("\nSnapshot indices and redshifts loaded successfully.\n")

    nindex = len(zs) - 1
    d_comov = com_ds(zs, cosmos)

    nspline = 1000
    z4spline = np.linspace(0.0, 10.0, nspline)
    d4spline = com_ds(z4spline, cosmos)
    confg.Dist2Z = CubicSpline(d4spline, z4spline)

    model = cfg.model if cfg.model is not None else "WMAP"
    slc_slope = np.tan(np.deg2rad(cfg.opening_angle))
    confg.MAX_D_COMOV = com_ds(cfg.zmax, cosmos)
    max_width = confg.MAX_D_COMOV * slc_slope

    confg.MAX_OPEN_ANG = cfg.box_size / confg.MAX_D_COMOV * 360.0 / (2.0 * np.pi)
    myprint(
        "Geometry limits: "
        f"z_min={cfg.zmin:.3f}, "
        f"z_max={cfg.zmax:.3f}, "
        f"opening_angle={cfg.opening_angle:.3f} deg, "
        f"max_opening_angle={confg.MAX_OPEN_ANG:.3f} deg, "
        f"box_size={cfg.box_size:.3f} Mpc\n",
    )
    geometry_path = cfg.output_dir / f"{model}.geometry.dat"
    with geometry_path.open("w", encoding="utf-8") as file:
        file.write("z_min z_max open_ang max_openang boxsize\n")
        file.write(
            f"{cfg.zmin:.6f} {cfg.zmax:.6f} {cfg.opening_angle:.6f} "
            f"{confg.MAX_OPEN_ANG:.6f} {cfg.box_size:.6f}\n"
        )
        file.write("snapNr ztab zslice z_start z_end x0 y0 z0 depth width\n")

    confg.LC_FIG = plt.figure(figsize=(14, 8))
    geom.plot_lightcone_geometry(cfg, d_comov[:nindex], zs[:nindex], max_width)
    confg.LC_FIG.savefig(cfg.output_dir / "LightCone.png", bbox_inches="tight")
    if cfg.run_phox or cfg.run_smac:
        mps.init_slurms(cfg)

    light_cone_vol = 0.0  # Lightcone volume in Gpc^3
    LoS_rnd = np.random.default_rng(cfg.seed_val)
    CoM_rnd = np.random.default_rng(cfg.seed_val)
    tpcf_rnd = np.random.default_rng(cfg.seed_val)
    CoM_Vector = np.full(3, cfg.box_size / 2.0) if cfg.fixed_LC else None

    redshift = 0.0
    d_start = 0.0
    sepline()
    myprint(f"Starting LightCone Construction: \n")
    ################################# loop over redshifts ################################
    while zs[nindex] < cfg.zmax and nindex >= 0:
        redshift = zs[nindex]
        snap_num = snaps[nindex]
        slc = geom.Slice.initialize(
            cfg, snap_num, redshift, d_start, d_comov, nindex, slc_slope
        )
        light_cone_vol += slc.volume
        d_start = slc.d_end
        nindex -= 1
        if redshift <= cfg.zmin:
            continue

        snr = slc.snap_str
        rangex = rangey = int(np.ceil(slc.width / cfg.box_size)) - 1
        rangez = int(np.ceil(slc.depth / cfg.box_size)) - 1
        box_range = np.array([rangex, rangey, rangez])
        if cfg.fixed_LC:
            LoS_Vector = geom.build_LoS_vector(slc, cfg.los_ax, LoS_rnd, confg.LOS_REF)
        else:
            LoS_Vector = np.zeros(3)
            LoS_Vector[cfg.los_ax] = slc.dist
            CoM_Vector = geom.build_CoM_Vector(slc, cfg.box_size, box_range, CoM_rnd)
        if debug:
            myprint(f"Box ranges (x, y, z): ({rangex}, {rangey}, {rangez})")
            myprint(f"Line-of-sight vector: {LoS_Vector}")
            myprint(
                f"{'Fixed' if cfg.fixed_LC else 'Random'} lightcone center: {CoM_Vector}"
            )

        data = {}
        if cfg.gen_cats:
            rwf.write_catalog_heads(cfg.cat_dir, model, snr, ctg_conf)
            data = rwf.read_data(ctg_conf, snr, redshift, cosmos, cfg.nthreads)
        constr.construct_lightcone(
            redshift=redshift,
            cfg=cfg,
            slc=slc,
            box_rng=box_range,
            LoS=LoS_Vector,
            CoM=CoM_Vector,
            geo_path=geometry_path,
            ctg_conf=ctg_conf,
            data=data,
        )
        if cfg.gen_cats and cfg.two_pcf:
            boxtilenum = (2 * rangex + 1) * (2 * rangey + 1) * (2 * rangez + 1)
            stats.slc_2pcf(slc, boxtilenum, tpcf_rnd, cfg.nthreads)
    ############################################# END of loop over redshifts ###########################################

    if cfg.two_pcf and confg.TWO_PCF:
        lcp.plot_2pcf(cfg)
        confg.TWO_PCF.clear()
    for comp, coords in confg.LC_COORDS.items():
        confg.LC_COORDS[comp] = tuple(
            np.concatenate(component_coords) for component_coords in coords
        )
    if confg.LC_COORDS:
        lcp.halo_plot(cfg)

    if cfg.sum_maps:
        if cfg.run_smac:
            smac_sfile = cfg.smac_outs / f"{model}.{cfg.map_name}.a.fits"
            if confg.SMAC_SUM is not None:
                fits.writeto(smac_sfile, confg.SMAC_SUM, overwrite=True)
            if smac_sfile.is_file():
                mps.plot_smac_maps(cfg, smac_sfile)
        if cfg.run_phox and confg.PHOX_SUM is not None:
            ft, _ = mps.get_phox_prefix(cfg)
            phox_ffile = cfg.phox_outs / f"{ft}phlist.fits"
            fits.BinTableHDU(data=confg.PHOX_SUM, header=confg.PHOX_FH).writeto(
                phox_ffile, overwrite=True
            )

    confg.LC_COORDS.clear()
    plt.close(confg.LC_FIG)
    plt.close(confg.POLAR_FIG)
    plt.close(confg.LCMAP_FIG)
    expected_vol = (
        (slc.d_end / 1000) ** 3 * (4.0 / 3.0) * np.pi * cfg.opening_angle**2 / 41253.0
    )
    T_END_H, T_END_M, T_END_S = utl.mytime(time.perf_counter() - confg.T_START)
    sepline()
    myprint("\nLightcone Construction Completed Successfully!")
    myprint(
        f"Co-moving Volume of LightCone = {float(light_cone_vol):.8g} "
        f"[Gpc^3] (expected ~ {float(expected_vol):.8g})\n"
    )
    myprint(f"Total runtime: {T_END_H:02d}:{T_END_M:02d}:{T_END_S:02d} ")
    sepline()
    ################################ THE END ################################
    #########################################################################


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help=(
            "Path to the TOML configuration file. Can be an absolute path or a relative path "
            "resolved from the current working directory. If omitted, uses the default "
            "configuration file (config/parameters.toml) in the project directory."
        ),
    )
    parser.add_argument(
        "--debug",
        action="store_true",
        help="Enable debug mode with additional diagnostic output.",
    )

    args = parser.parse_args()
    main(args.config, debug=args.debug)
