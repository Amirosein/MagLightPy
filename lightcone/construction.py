from pathlib import Path
import lightcone.configuration as confg
import lightcone.maps as mps
import numpy as np
from itertools import product
from lightcone.geometry import Slice, set_box_limits
from lightcone.utils import myprint
import lightcone.catalogs as ctg
from astropy.io import fits


def construct_lightcone(
    cfg: confg.LightconeConfig,
    slc: Slice,
    ctg_conf: confg.cat_cfg,
    redshift: float,
    box_rng: np.ndarray,
    CoM: np.ndarray,
    LoS: np.ndarray,
    geo_path: Path,
    data: dict,
):
    confg.SMCSNR_EXT = False
    confg.SMAC_SNR = None
    if cfg.run_smac and cfg.sum_maps and not cfg.smac_single:
        smac_sffile = (
            cfg.smac_outs / f"{cfg.model}.{cfg.map_name}.{slc.snap_str}.a.fits"
        )
        if smac_sffile.is_file():
            confg.SMCSNR_EXT = True
            confg.SMAC_SNR = fits.getdata(smac_sffile)
    max_x, max_y, max_z = box_rng
    for ix, iy, iz in product(
        range(-max_x, max_x + 1),
        range(-max_y, max_y + 1),
        range(-max_z, max_z + 1),
    ):
        if np.sum(box_rng) > 0:
            myprint(f"Constructing Multi-Box at ({ix}, {iy}, {iz}) offsets")
        itext = f"0{ix+max_x}{iy+max_y}{iz+max_z}"
        CoB = CoM + np.array([ix, iy, iz]) * cfg.box_size
        box_limits = set_box_limits(CoB, slc)
        with geo_path.open("a", encoding="utf-8") as geo_file:
            geo_file.write(
                f"{slc.snap_str} {redshift:.8g} {slc.redshift:.8g} "
                f"{slc.z_start:.8g} {slc.z_end:.8g} "
                f"{CoB[0]:.8g} {CoB[1]:.8g} {CoB[2]:.8g} "
                f"{slc.depth:.8g} {slc.width:.8g}\n"
            )
        if cfg.gen_cats:
            ctg.build_catalogs(
                ct_cfg=ctg_conf,
                cfg=cfg,
                slc=slc,
                data=data,
                CoB=CoB,
                LoS=LoS,
                box_limits=box_limits,
            )
        if cfg.run_phox:
            mps.phox_param(cfg, slc, CoB, redshift)
        if cfg.run_smac:
            mps.smac_param(cfg, slc, CoB, LoS, redshift, itext)

    if (
        cfg.run_smac
        and cfg.sum_maps
        and not (cfg.smac_single or confg.SMCSNR_EXT)
        and confg.SMAC_SNR is not None
    ):
        smac_sffile = (
            cfg.smac_outs / f"{cfg.model}.{cfg.map_name}.{slc.snap_str}.a.fits"
        )
        fits.writeto(smac_sffile, confg.SMAC_SNR, overwrite=True)
    return None
