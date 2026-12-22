import lightcone.configuration as confg
import lightcone.geometry as geom
from itertools import combinations_with_replacement
import numpy as np
import treecorr
from lightcone.utils import myprint


def slc_2pcf(
    slc: geom.Slice, box_num: int, rng: np.random.Generator, nthreads: int = 8
):
    tnum = 100
    positions = {}
    computed = False
    debug = confg.DEBUG
    slc_limits = geom.set_box_limits(np.zeros(3), slc)
    zslc = slc.redshift
    snr = slc.snap_str
    zkey = f"z_{zslc:0.2f}_{snr}"
    for comp in confg.LC_COORDS:
        coords = confg.LC_COORDS[comp][:3]
        x, y, z = (np.concatenate(axis[-box_num:]) for axis in coords)
        positions[comp] = np.column_stack((x, y, z - slc.dist))
    for comp1, comp2 in combinations_with_replacement(positions.keys(), 2):
        pos1 = positions[comp1]
        pos2 = None if comp1 == comp2 else positions[comp2]
        key = f"{comp1}_{comp2}"
        if len(pos1) <= tnum or (pos2 is not None and len(pos2) <= tnum):
            if debug:
                myprint(
                    f"Skipping 2PCF computation for {key} at z = "
                    f"{zslc:.6g} due to insufficient data points."
                )
            continue
        xi, sep, error = compute_2pcf(slc_limits, rng, pos1, pos2, nthreads=nthreads)
        if np.any(np.isfinite(xi)):
            confg.TWO_PCF.setdefault(key, {})[zkey] = (xi, sep, error)
            computed = True
            if debug:
                myprint(f"Successfully computed {key} 2PCF at z = {zslc:.6g}")
    if computed:
        myprint(f"Successfully computed 2PCFs for the slice at z = {zslc:.6g}")
    else:
        myprint(
            f"No 2PCFs computed for the slice at z = "
            f"{zslc:.6g} due to insufficient data points."
        )
    return


def compute_2pcf(
    slc_limits,
    rng: np.random.Generator,
    pos1: np.ndarray,
    pos2: np.ndarray | None = None,
    nthreads: int = 8,
):
    min_v, max_v = (np.asarray(value) for value in slc_limits)
    randnum = 200
    config = {
        "min_sep": 0.5,
        "max_sep": 20.0,
        "nbins": 20,
        "bin_type": "Log",
        "metric": "Euclidean",
        "num_threads": nthreads,
    }
    N_random1 = randnum * len(pos1)
    randp1 = rng.uniform(min_v, max_v, size=(N_random1, 3))
    data1 = treecorr.Catalog(x=pos1[:, 0], y=pos1[:, 1], z=pos1[:, 2])
    rand1 = treecorr.Catalog(x=randp1[:, 0], y=randp1[:, 1], z=randp1[:, 2])
    if pos2 is None:
        # Auto-correlation
        dd = treecorr.NNCorrelation(**config)
        dr = treecorr.NNCorrelation(**config)
        rr = treecorr.NNCorrelation(**config)
        dd.process(data1)
        dr.process(data1, rand1)
        rr.process(rand1)
        xi, varxi = dd.calculateXi(rr=rr, dr=dr)
    else:
        # Cross-correlation
        N_random2 = randnum * len(pos2)
        randp2 = rng.uniform(min_v, max_v, size=(N_random2, 3))
        data2 = treecorr.Catalog(x=pos2[:, 0], y=pos2[:, 1], z=pos2[:, 2])
        rand2 = treecorr.Catalog(x=randp2[:, 0], y=randp2[:, 1], z=randp2[:, 2])
        dd = treecorr.NNCorrelation(**config)
        dr = treecorr.NNCorrelation(**config)
        rd = treecorr.NNCorrelation(**config)
        rr = treecorr.NNCorrelation(**config)
        dd.process(data1, data2)
        dr.process(data1, rand2)
        rd.process(rand1, data2)
        rr.process(rand1, rand2)
        xi, varxi = dd.calculateXi(rr=rr, dr=dr, rd=rd)
    separation = np.sqrt(dd.left_edges * dd.right_edges)
    error = np.sqrt(varxi)

    valid = (dd.npairs > 0) & (dr.npairs > 0) & (rr.npairs > 0)
    if pos2 is not None:
        valid &= rd.npairs > 0
    xi[~valid] = np.nan
    error[~valid] = np.nan
    return xi, separation, error
