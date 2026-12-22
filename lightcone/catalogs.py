from pathlib import Path
import lightcone.configuration as confg
import lightcone.geometry as geom
import lightcone.utils as utl
from lightcone.rw_files import write_catalog_data
import numpy as np


def build_catalogs(
    ct_cfg: confg.cat_cfg,
    cfg: confg.LightconeConfig,
    slc: geom.Slice,
    data: dict,
    CoB: np.ndarray,
    LoS: np.ndarray,
    box_limits: np.ndarray,
):
    if not data:
        return None
    if confg.DEBUG:
        utl.myprint("Building catalogs...")
    if ct_cfg.clusters and data.get("halo"):
        halo = dict(data["halo"])
        halo["ihal"] = np.arange(len(halo["pos"]))
        if ct_cfg.fixed_LC and ct_cfg.proj_LC:
            halo["pos"] = geom.haloPos_transform(
                halo["pos"], CoB, LoS, cfg.proj_ax, cfg.opening_angle
            )
        select = np.asarray(halo["m_tophat200"]) * 1e10 / cfg.h > ct_cfg.halo_min_m
        halo = utl.filter_dict(halo, select)
        pos_mpc = np.asarray(halo["pos"], dtype=float) / (1000.0 * cfg.h)
        radius_mpc = np.asarray(halo["r_tophat200"], dtype=float) / (1000.0 * cfg.h)
        halo["minpos"] = pos_mpc - radius_mpc[:, np.newaxis]
        halo["maxpos"] = pos_mpc + radius_mpc[:, np.newaxis]
        halo = geom.objects_in_box(halo, cfg.proj_ax, box_limits)
        # halo = geom.objects_in_cone(halo, cfg, CoB, box_limits, slc.dist, "pos", "r_tophat200")
        halo = geom.normLC_coords(
            halo,
            "pos",
            "vel",
            box_limits,
            cfg.proj_ax,
            slc.dist,
            radius_key="r_tophat200",
        )
        write_catalog_data(halo, "halo")
        if len(halo["pos"]) > 0:
            geom.add_LC_coords(cfg, halo, "halo", CoB, slc.dist)
        del halo, pos_mpc, radius_mpc, select

    if ct_cfg.galaxies and data.get("sub"):
        sub = dict(data["sub"])
        sub["isub"] = np.arange(len(sub["pos"]))
        select = np.asarray(sub["mstar"][:, 4]) > 0
        sub = utl.filter_dict(sub, select)
        pos_mpc = np.asarray(sub["pos"], dtype=float) / (1000.0 * cfg.h)
        rhms_mpc = np.asarray(sub["rhms"], dtype=float) / (1000.0 * cfg.h)
        sub["minpos"] = pos_mpc - rhms_mpc[:, np.newaxis]
        sub["maxpos"] = pos_mpc + rhms_mpc[:, np.newaxis]
        sub = geom.objects_in_box(sub, cfg.proj_ax, box_limits)
        sub = geom.normLC_coords(
            sub, "pos", "vel", box_limits, cfg.proj_ax, slc.dist, radius_key="rhms"
        )
        write_catalog_data(sub, "sub")
        if len(sub["pos"]) > 0:
            geom.add_LC_coords(cfg, sub, "sub", CoB, slc.dist)
        del sub, pos_mpc, rhms_mpc, select

    if ct_cfg.bhs and data.get("bhs"):
        bhs = dict(data["bhs"])
        bhs["ibh"] = np.arange(len(bhs["pos"]))
        bhs["pos_mpc"] = np.asarray(bhs["pos"], dtype=float) / (1000.0 * cfg.h)
        bhs = geom.objects_in_box(
            bhs, cfg.proj_ax, box_limits, minpos_key="pos_mpc", maxpos_key="pos_mpc"
        )
        bhs = geom.normLC_coords(bhs, "pos", "vel", box_limits, cfg.proj_ax, slc.dist)
        write_catalog_data(bhs, "bhs")
        if len(bhs["pos"]) > 0:
            geom.add_LC_coords(cfg, bhs, "bhs", CoB, slc.dist)
        del bhs

    if ct_cfg.stars and data.get("stars"):
        stars = dict(data["stars"])
        stars["istar"] = np.arange(len(stars["pos"]))
        stars["pos_mpc"] = np.asarray(stars["pos"], dtype=float) / (1000.0 * cfg.h)
        stars = geom.objects_in_box(
            stars, cfg.proj_ax, box_limits, minpos_key="pos_mpc", maxpos_key="pos_mpc"
        )
        stars = geom.normLC_coords(
            stars, "pos", "vel", box_limits, cfg.proj_ax, slc.dist
        )
        write_catalog_data(stars, "stars")
        if len(stars["pos"]) > 0:
            geom.add_LC_coords(cfg, stars, "stars", CoB, slc.dist)
        del stars
    return
