from concurrent.futures import ProcessPoolExecutor
from itertools import product
import lightcone.utils as utl
from pathlib import Path
import g3read as grd
import numpy as np


def write_flist(flist_path, sn_path: str | Path, min_box, max_box):
    utl.myprint(f"Writing snapshots list to {Path(flist_path).name}...")
    keys, num_files = box2keys(sn_path, min_box, max_box)
    ifiles = keys2files(sn_path, keys, num_files)
    with open(flist_path, "w") as f:
        for ifile in ifiles:
            f.write(f"{ifile}\n")
    return ifiles


def box2keys(sn_path, min_b, max_b):
    sn_file = utl.first_sn_file(sn_path)
    if sn_file is None:
        raise FileNotFoundError(f"No snapshot files found for {sn_path}")
    header = grd.GadgetFile(str(sn_file) + ".key").header
    num_files = header.num_files

    minbox = np.asarray(min_b, dtype=np.float64).copy()
    maxbox = np.asarray(max_b, dtype=np.float64).copy()
    swap = minbox < maxbox
    lower = np.where(swap, minbox, maxbox)
    upper = np.where(swap, maxbox, minbox)

    massarr = np.asarray(header.mass)
    domain_corner = massarr[:3]
    domain_fac = massarr[3]
    ix0 = ((lower - domain_corner) * domain_fac).astype(np.int32)
    ix1 = ((upper - domain_corner) * domain_fac).astype(np.int32)
    positions = product(
        range(int(ix0[0]), int(ix1[0]) + 1),
        range(int(ix0[1]), int(ix1[1]) + 1),
        range(int(ix0[2]), int(ix1[2]) + 1),
    )
    with ProcessPoolExecutor() as executor:
        keys = np.fromiter(
            executor.map(
                pos2keys, ((header, *pos) for pos in positions), chunksize=128
            ),
            dtype=np.uint64,
        )
    return keys, num_files


def pos2keys(args):
    header, ix, iy, iz = args
    return peano_hilbert_key(header, ix, iy, iz, integer_pos=True)


def peano_hilbert_key(head: grd.GadgetHeader, xp, yp, zp, integer_pos=False):
    rottable3 = np.array(
        [
            [36, 28, 25, 27, 10, 10, 25, 27],
            [29, 11, 24, 24, 37, 11, 26, 26],
            [8, 8, 25, 27, 30, 38, 25, 27],
            [9, 39, 24, 24, 9, 31, 26, 26],
            [40, 24, 44, 32, 40, 6, 44, 6],
            [25, 7, 33, 7, 41, 41, 45, 45],
            [4, 42, 4, 46, 26, 42, 34, 46],
            [43, 43, 47, 47, 5, 27, 5, 35],
            [33, 35, 36, 28, 33, 35, 2, 2],
            [32, 32, 29, 3, 34, 34, 37, 3],
            [33, 35, 0, 0, 33, 35, 30, 38],
            [32, 32, 1, 39, 34, 34, 1, 31],
            [24, 42, 32, 46, 14, 42, 14, 46],
            [43, 43, 47, 47, 25, 15, 33, 15],
            [40, 12, 44, 12, 40, 26, 44, 34],
            [13, 27, 13, 35, 41, 41, 45, 45],
            [28, 41, 28, 22, 38, 43, 38, 22],
            [42, 40, 23, 23, 29, 39, 29, 39],
            [41, 36, 20, 36, 43, 30, 20, 30],
            [37, 31, 37, 31, 42, 40, 21, 21],
            [28, 18, 28, 45, 38, 18, 38, 47],
            [19, 19, 46, 44, 29, 39, 29, 39],
            [16, 36, 45, 36, 16, 30, 47, 30],
            [37, 31, 37, 31, 17, 17, 46, 44],
            [12, 4, 1, 3, 34, 34, 1, 3],
            [5, 35, 0, 0, 13, 35, 2, 2],
            [32, 32, 1, 3, 6, 14, 1, 3],
            [33, 15, 0, 0, 33, 7, 2, 2],
            [16, 0, 20, 8, 16, 30, 20, 30],
            [1, 31, 9, 31, 17, 17, 21, 21],
            [28, 18, 28, 22, 2, 18, 10, 22],
            [19, 19, 23, 23, 29, 3, 29, 11],
            [9, 11, 12, 4, 9, 11, 26, 26],
            [8, 8, 5, 27, 10, 10, 13, 27],
            [9, 11, 24, 24, 9, 11, 6, 14],
            [8, 8, 25, 15, 10, 10, 25, 7],
            [0, 18, 8, 22, 38, 18, 38, 22],
            [19, 19, 23, 23, 1, 39, 9, 39],
            [16, 36, 20, 36, 16, 2, 20, 10],
            [37, 3, 37, 11, 17, 17, 21, 21],
            [4, 17, 4, 46, 14, 19, 14, 46],
            [18, 16, 47, 47, 5, 15, 5, 15],
            [17, 12, 44, 12, 19, 6, 44, 6],
            [13, 7, 13, 7, 18, 16, 45, 45],
            [4, 42, 4, 21, 14, 42, 14, 23],
            [43, 43, 22, 20, 5, 15, 5, 15],
            [40, 12, 21, 12, 40, 6, 23, 6],
            [13, 7, 13, 7, 41, 41, 22, 20],
        ],
    )
    subpix3 = np.array(
        [
            [0, 7, 1, 6, 3, 4, 2, 5],
            [7, 4, 6, 5, 0, 3, 1, 2],
            [4, 3, 5, 2, 7, 0, 6, 1],
            [3, 0, 2, 1, 4, 7, 5, 6],
            [1, 0, 6, 7, 2, 3, 5, 4],
            [0, 3, 7, 4, 1, 2, 6, 5],
            [3, 2, 4, 5, 0, 1, 7, 6],
            [2, 1, 5, 6, 3, 0, 4, 7],
            [6, 1, 7, 0, 5, 2, 4, 3],
            [1, 2, 0, 3, 6, 5, 7, 4],
            [2, 5, 3, 4, 1, 6, 0, 7],
            [5, 6, 4, 7, 2, 1, 3, 0],
            [7, 6, 0, 1, 4, 5, 3, 2],
            [6, 5, 1, 2, 7, 4, 0, 3],
            [5, 4, 2, 3, 6, 7, 1, 0],
            [4, 7, 3, 0, 5, 6, 2, 1],
            [6, 7, 5, 4, 1, 0, 2, 3],
            [7, 0, 4, 3, 6, 1, 5, 2],
            [0, 1, 3, 2, 7, 6, 4, 5],
            [1, 6, 2, 5, 0, 7, 3, 4],
            [2, 3, 1, 0, 5, 4, 6, 7],
            [3, 4, 0, 7, 2, 5, 1, 6],
            [4, 5, 7, 6, 3, 2, 0, 1],
            [5, 2, 6, 1, 4, 3, 7, 0],
            [7, 0, 6, 1, 4, 3, 5, 2],
            [0, 3, 1, 2, 7, 4, 6, 5],
            [3, 4, 2, 5, 0, 7, 1, 6],
            [4, 7, 5, 6, 3, 0, 2, 1],
            [6, 7, 1, 0, 5, 4, 2, 3],
            [7, 4, 0, 3, 6, 5, 1, 2],
            [4, 5, 3, 2, 7, 6, 0, 1],
            [5, 6, 2, 1, 4, 7, 3, 0],
            [1, 6, 0, 7, 2, 5, 3, 4],
            [6, 5, 7, 4, 1, 2, 0, 3],
            [5, 2, 4, 3, 6, 1, 7, 0],
            [2, 1, 3, 0, 5, 6, 4, 7],
            [0, 1, 7, 6, 3, 2, 4, 5],
            [1, 2, 6, 5, 0, 3, 7, 4],
            [2, 3, 5, 4, 1, 0, 6, 7],
            [3, 0, 4, 7, 2, 1, 5, 6],
            [1, 0, 2, 3, 6, 7, 5, 4],
            [0, 7, 3, 4, 1, 6, 2, 5],
            [7, 6, 4, 5, 0, 1, 3, 2],
            [6, 1, 5, 2, 7, 0, 4, 3],
            [5, 4, 6, 7, 2, 3, 1, 0],
            [4, 3, 7, 0, 5, 2, 6, 1],
            [3, 2, 0, 1, 4, 5, 7, 6],
            [2, 5, 1, 6, 3, 4, 0, 7],
        ],
    )

    if integer_pos:
        x, y, z = int(xp), int(yp), int(zp)
    else:
        massarr = np.asarray(head.mass)
        domain_corner = massarr[:3]
        domain_fac = massarr[3]
        x = int((float(xp) - domain_corner[0]) * domain_fac)
        y = int((float(yp) - domain_corner[1]) * domain_fac)
        z = int((float(zp) - domain_corner[2]) * domain_fac)

    bits = int(head.flag_feedback)
    rotation = 0
    key = 0
    mask = 1 << (bits - 1)
    for _ in range(bits):
        pix = (
            (4 if (x & mask) > 0 else 0)
            | (2 if (y & mask) > 0 else 0)
            | (1 if (z & mask) > 0 else 0)
        )
        key = (key << 3) | int(subpix3[rotation, pix])
        rotation = int(rottable3[rotation, pix])
        mask >>= 1
    return key


def keys2files(sn_path, keylist, nfiles):
    iname = Path(f"{sn_path}.key.index")
    if not iname.is_file():
        return np.arange(nfiles, dtype=np.uint32)
    with iname.open("rb") as f:
        N = int(np.fromfile(f, dtype=np.int32, count=1)[0])
        # Determine whether keys are stored as 64-bit or 32-bit.
        expected_size_64 = 4 + N * 8 * 2 + N * 4
        file_size = iname.stat().st_size
        key_dtype = np.uint64 if file_size == expected_size_64 else np.uint32
        low_list = np.fromfile(f, dtype=key_dtype, count=N)
        high_list = np.fromfile(f, dtype=key_dtype, count=N)
        file_list = np.fromfile(f, dtype=np.uint32, count=N)

    keylist = np.asarray(keylist)
    ii = np.argsort(keylist)
    sorted_keys = keylist[ii]
    jj = get_index_bounds(sorted_keys, low_list, high_list)
    if jj is None:
        return None
    matched_files = file_list[jj]
    ii = np.argsort(matched_files)
    ifiles = np.unique(matched_files[ii])
    return ifiles


def get_index_bounds(ids, low_bounds, high_bounds):
    nids = len(ids)
    nbounds = len(low_bounds)
    ind_all = []
    icountids = 0
    icountbounds = 0
    while icountids < nids and icountbounds < nbounds:
        if low_bounds[icountbounds] <= ids[icountids] <= high_bounds[icountbounds]:
            ind_all.append(icountbounds)
            while icountids < nids and ids[icountids] <= high_bounds[icountbounds]:
                icountids += 1
            icountbounds += 1
        elif ids[icountids] < low_bounds[icountbounds]:
            icountids += 1
        else:
            icountbounds += 1

    bounds = np.array(ind_all, dtype=np.uint32) if len(ind_all) > 0 else None
    return bounds
