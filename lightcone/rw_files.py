from pathlib import Path
import numpy as np
from lightcone.utils import myprint
import lightcone.utils as utl
import lightcone.configuration as confg
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
import lightcone.constants as cst
from lightcone.cosmology import z2time
import g3read as grd
import re
from lightcone.components import (
    _CAT_FILES,
    _HEADERS,
    _COMP_NAMES,
    _CAT_COLS,
    _PTYPES,
    _IS_SNAP,
    _BLOCKS,
    _FIELDS_NAMES,
)


def write_catalog_data(data: dict, comp: str) -> None:
    if comp not in _CAT_COLS:
        raise ValueError(f"Unsupported object_type {comp!r}")
    for pathfile, schema in zip(_CAT_FILES[comp], _CAT_COLS[comp].values()):
        if confg.DEBUG:
            myprint(f"Writing catalog data for to file: {pathfile.name}")
        columns = []
        for key, component, coefficient in schema:
            values = np.asarray(data[key])
            if component is not None:
                values = values[:, component]
            columns.append(np.asarray(values, dtype=float) * coefficient)
        rows = np.column_stack(columns)
        with Path(pathfile).open("a", encoding="utf-8") as output_file:
            np.savetxt(output_file, rows, fmt="%.10g")
    myprint(
        f"Successfully wrote {len(rows):,} {_COMP_NAMES[comp]} data to {_CAT_FILES[comp][0].name} and ~.sim.dat"
    )


def write_catalog_heads(
    cat_dir: str | Path, model: str, snapshot: str, conf: confg.cat_cfg
) -> None:
    if not conf.generate:
        return {}
    cat_dir = Path(cat_dir)
    created_files = {}
    enabled = {
        "halo": conf.clusters,
        "sub": conf.galaxies,
        "bhs": conf.bhs,
        "stars": conf.stars,
    }
    for name, is_enabled in enabled.items():
        if not is_enabled:
            continue
        suffix, lightcone_header, simulation_header = _HEADERS[name]
        paths = (
            cat_dir / f"{model}.{snapshot}.{suffix}.dat",
            cat_dir / f"{model}.{snapshot}.{suffix}.sim.dat",
        )
        for path, header in zip(paths, (lightcone_header, simulation_header)):
            path.write_text(header + "\n", encoding="utf-8")
        created_files[name] = paths
        _CAT_FILES[name] = paths


def read_data(
    ct_cfg: confg.cat_cfg,
    snr: str,
    redshift: float,
    cosmo: confg.CosmologyConfig,
    nthreads: int = 1,
) -> dict:
    if confg.DEBUG:
        myprint(f"Reading data for snr {snr} at redshift {redshift:.6g} ...")
    data = {}
    gr_path = Path(ct_cfg.groups_dir / f"groups_{snr}" / f"sub_{snr}")
    if utl.sf_exst(gr_path):
        if ct_cfg.galaxies:
            if confg.DEBUG:
                myprint(f"Reading SubHalos from {gr_path.parent.name} ...")
            sub = my_gread(gr_path, comp="sub", nthreads=nthreads)
            if sub:
                data["sub"] = sub
                myprint(
                    f"Successfully read {len(sub['pos']):,} SubHalos from {gr_path.parent.name}"
                )
        if ct_cfg.clusters:
            if confg.DEBUG:
                myprint(f"Reading Halos from {gr_path.parent.name} ...")
            if not ct_cfg.galaxies:
                sub = my_gread(
                    gr_path, comp="sub", fields=["SPOS", "SVEL"], nthreads=nthreads
                )
            halo = my_gread(
                gr_path, comp="halo", maxfile=ct_cfg.max_hfile, nthreads=nthreads
            )
            if halo:
                mask = np.asarray(halo["nsub"]) > 0
                processed = {
                    name: values[mask]
                    for name, values in halo.items()
                    if name not in ("pos", "vel")
                }
                fr = 0.752
                n2ne = (fr + 0.5 * (1 - fr)) / (2 * fr + 0.75 * (1 - fr))
                umu = 4.0 / (5.0 * fr + 3.0)
                processed["ysz500"] = (
                    halo["ysz500"][mask]
                    * (1 + redshift) ** 4
                    * n2ne
                    / umu
                    * cst.me
                    / cst.mp
                )
                first_sub = np.asarray(halo["first_sub"])[mask]
                processed["pos"] = sub["pos"][first_sub]
                processed["vel"] = sub["vel"][first_sub]
                data["halo"] = processed
                myprint(
                    f"Successfully read {len(processed['pos']):,} Halos from {gr_path.parent.name}"
                )

    sn_path = Path(ct_cfg.snaps_dir / f"snapdir_{snr}" / f"snap_{snr}")
    if utl.sf_exst(sn_path):
        if ct_cfg.bhs:
            if confg.DEBUG:
                myprint(f"Reading BHs from {sn_path.parent.name} ...")
            bhs = my_gread(sn_path, comp="bhs", nthreads=nthreads)
            if bhs:
                bhs["vel"] = bhs["vel"] / np.sqrt(1 + redshift)
                data["bhs"] = bhs
                myprint(
                    f"Successfully read {len(bhs['pos']):,} BHs from {sn_path.parent.name}"
                )
        if ct_cfg.stars:
            if confg.DEBUG:
                myprint(f"Reading Stars from {sn_path.parent.name} ...")
            stars = my_gread(sn_path, comp="stars", reduction=2000, nthreads=nthreads)
            if stars:
                stars["vel"] = stars["vel"] / np.sqrt(1 + redshift)
                stars["metal"] = (
                    np.sum(stars["fmetal"][:, 1:], axis=1)
                    / (stars["imass"] - np.sum(stars["fmetal"], axis=1))
                    / 0.02
                )
                z_star_f = utl.first_sn_file(sn_path)
                z_star = grd.GadgetFile(str(z_star_f)).header.redshift
                z_age = 1.0 / stars["age"] - 1.0
                stars["age"] = (
                    z2time(z_star, cosmo) - z2time(z_age, cosmo)
                ) / cst.GYEAR
                data["stars"] = stars
                myprint(
                    f"Successfully read {len(stars['pos']):,} Stars from {sn_path.parent.name}"
                )
    return data


def my_gread(
    path: str | Path,
    comp: str,
    fields: list = None,
    maxfile: int = -1,
    reduction: int = 1,
    nthreads: int = 1,
) -> dict:
    if nthreads > 1:
        return my_g3par(path, comp, fields, maxfile, reduction, nthreads)
    else:
        return my_g3ser(path, comp, fields, maxfile, reduction)


def my_g3par(
    path: str | Path,
    comp: str,
    fields: list = None,
    maxfile: int = -1,
    reduction: int = 1,
    nthreads: int = 4,
) -> dict:
    if reduction < 1:
        raise ValueError("reduction must be >= 1")
    if nthreads < 1:
        raise ValueError("nthreads must be >= 1")

    base = Path(path)
    fields = _BLOCKS[comp] if fields is None else fields
    selected_files, file_rows, total_rows = get_snfiles(base, comp, maxfile, nthreads)
    if not selected_files:
        return {}

    filenames = [filename for _, filename in selected_files]
    n_files = len(filenames)
    raw_offsets, output_offsets = file_offsets(file_rows, reduction)
    n_selected = (total_rows + reduction - 1) // reduction
    raw_data = {}
    allocation_lock = Lock()
    nthreads = min(nthreads, n_files)

    chunk_indices = np.array_split(np.arange(n_files), nthreads)
    chunks = []
    for indices in chunk_indices:
        indices = indices.tolist()
        if not indices:
            continue
        chunks.append(
            (
                [filenames[i] for i in indices],
                [file_rows[i] for i in indices],
                [raw_offsets[i] for i in indices],
                [output_offsets[i] for i in indices],
            )
        )
    with ThreadPoolExecutor(max_workers=nthreads) as executor:
        futures = []
        for files_chunk, rows_chunk, raw_offsets_chunk, output_offsets_chunk in chunks:
            futures.append(
                executor.submit(
                    read_snfiles,
                    files_chunk,
                    rows_chunk,
                    raw_offsets_chunk,
                    output_offsets_chunk,
                    fields,
                    reduction,
                    raw_data,
                    allocation_lock,
                    n_selected,
                    comp,
                )
            )
        for future in futures:
            future.result()
    return _fnames(raw_data, comp)


def my_g3ser(
    path: str | Path,
    comp: str,
    fields: list = None,
    maxfile: int = -1,
    reduction: int = 1,
) -> dict:
    if reduction < 1:
        raise ValueError("reduction must be >= 1")
    base = Path(path)
    fields = _BLOCKS[comp] if fields is None else fields
    selected_files, file_rows, total_rows = get_snfiles(base, comp, maxfile)
    if not selected_files:
        return {}
    filenames = [filename for _, filename in selected_files]
    raw_offsets, output_offsets = file_offsets(file_rows, reduction)
    n_selected = (total_rows + reduction - 1) // reduction
    raw_data = {}
    allocation_lock = Lock()
    read_snfiles(
        files_chunk=filenames,
        rows_chunk=file_rows,
        raw_offsets_chunk=raw_offsets,
        output_offsets_chunk=output_offsets,
        fields=fields,
        reduction=reduction,
        raw_data=raw_data,
        allocation_lock=allocation_lock,
        n_selected_total=n_selected,
        comp=comp,
    )
    return _fnames(raw_data, comp)


def read_snfiles(
    files_chunk,
    rows_chunk,
    raw_offsets_chunk,
    output_offsets_chunk,
    fields,
    reduction,
    raw_data,
    allocation_lock,
    n_selected_total,
    comp,
):
    is_snap = _IS_SNAP[comp]
    ptype = _PTYPES[comp]
    for filename, file_rows, raw_offset, output_offset in zip(
        files_chunk, rows_chunk, raw_offsets_chunk, output_offsets_chunk
    ):
        reader = grd.GadgetFile(filename, is_snap=is_snap)
        result = reader.read_new(fields, ptype)
        indices = np.arange(file_rows)
        keep = (indices + raw_offset) % reduction == 0
        n_keep = int(np.count_nonzero(keep))
        output_start = output_offset
        output_stop = output_start + n_keep
        for name, arr in result.items():
            if name not in raw_data:
                with allocation_lock:
                    if name not in raw_data:
                        raw_data[name] = np.empty(
                            (n_selected_total, *arr.shape[1:]),
                            dtype=arr.dtype,
                        )
            raw_data[name][output_start:output_stop] = arr[keep]
        if confg.DEBUG:
            myprint(
                f"Successfully read: {filename.split('/')[-1]} "
                f"({n_keep}/{n_selected_total})"
            )
        del result
        del reader


def get_snfiles(
    path: str | Path,
    comp: str,
    maxfile: int = -1,
    nthreads: int = 1,
):
    base = Path(path)
    ptype = _PTYPES[comp]
    is_snap = _IS_SNAP[comp]
    pattern = re.compile(rf"^{re.escape(base.name)}(?:\.(\d+))?$")
    files = []
    for file in base.parent.iterdir():
        match = pattern.match(file.name)
        if match and file.is_file():
            files.append((int(match.group(1) or 0), str(file)))
    files.sort(key=lambda item: item[0])
    selected_files = files[:] if maxfile <= 0 else files[:maxfile]
    if not selected_files:
        return [], [], 0
    filenames = [filename for _, filename in selected_files]
    if nthreads > 1:
        nthreads = min(nthreads, len(filenames))
        with ThreadPoolExecutor(max_workers=nthreads) as executor:
            file_rows = list(
                executor.map(
                    lambda fname: get_snfile_rows(fname, is_snap, ptype), filenames
                )
            )
    else:
        file_rows = [get_snfile_rows(fname, is_snap, ptype) for fname in filenames]
    total_rows = sum(file_rows)
    return selected_files, file_rows, total_rows


def get_snfile_rows(filename: str, is_snap: bool, ptype: int) -> int:
    reader = grd.GadgetFile(filename, is_snap=is_snap)
    return int(reader.header.npart[ptype])


def file_offsets(file_rows: list[int], reduction: int):
    raw_offsets = []
    output_offsets = []
    raw_offset = 0
    output_offset = 0
    for rows in file_rows:
        raw_offsets.append(raw_offset)
        output_offsets.append(output_offset)
        n_keep = (raw_offset + rows + reduction - 1) // reduction - (
            raw_offset + reduction - 1
        ) // reduction
        raw_offset += rows
        output_offset += n_keep
    return raw_offsets, output_offsets


def _fnames(
    raw_data: dict,
    comp: str,
):
    if not raw_data:
        return {}
    f_names = _FIELDS_NAMES[comp]
    data = {}
    for field, name in f_names["fields"].items():
        if field in raw_data:
            data[name] = raw_data[field]
    for field, components in f_names["components"].items():
        if field in raw_data:
            for idx, name in components.items():
                data[name] = raw_data[field][:, idx]
    return data


# Return snapshot indices and redshifts from the outputs list.
def get_snapshot_redshifts(
    sn_list: str | Path,
    full_snap_only: bool,
    exclude_snr: list[int],
) -> tuple[np.ndarray, np.ndarray]:
    outputs = np.loadtxt(sn_list, ndmin=2)
    scale_factors = outputs[:, 0]
    snap_flags = outputs[:, 1].astype(int)
    mask = snap_flags > 0 if full_snap_only else snap_flags >= 0
    if exclude_snr:
        mask &= ~np.isin(np.arange(len(outputs)), exclude_snr)
    snapshots = np.flatnonzero(mask)
    redshifts = 1.0 / scale_factors[mask] - 1.0
    return snapshots, redshifts
