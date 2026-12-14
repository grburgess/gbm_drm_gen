"""Stateless, process-safe DRM API.

Pure functions reproducing ``DRMGen`` exactly (same formulas, same call to
``_build_drm``). The only per-process state is the cached response database.
"""

import numpy as np

from gbm_drm_gen.basersp_numba import (get_database,
                                       get_trigdat_precalc_database)
from gbm_drm_gen.drmgen import (_build_drm, det_name_lookup, det_name_lookup2,
                                lu)
from gbm_drm_gen.input_edges import tte_edges
from gbm_drm_gen.utils.geometry import ang2cart, is_occulted


def _det_number(det):
    if det in det_name_lookup:
        return det_name_lookup[det]
    if det in det_name_lookup2:
        return det_name_lookup[det_name_lookup2[det]]
    raise RuntimeError(f"{det} is not valid")


def _spacecraft_axes(quaternions, sc_pos):
    """Spacecraft axes and Earth direction (geo_az, geo_el), as in DRMGen."""
    scx = np.zeros(3)
    scy = np.zeros(3)
    scz = np.zeros(3)

    geodir = np.zeros(3)

    scx[0] = (
        quaternions[0] ** 2
        - quaternions[1] ** 2
        - quaternions[2] ** 2
        + quaternions[3] ** 2
    )
    scx[1] = 2.0 * (
        quaternions[0] * quaternions[1]
        + quaternions[3] * quaternions[2]
    )
    scx[2] = 2.0 * (
        quaternions[0] * quaternions[2]
        - quaternions[3] * quaternions[1]
    )
    scy[0] = 2.0 * (
        quaternions[0] * quaternions[1]
        - quaternions[3] * quaternions[2]
    )
    scy[1] = (
        -quaternions[0] ** 2
        + quaternions[1] ** 2
        - quaternions[2] ** 2
        + quaternions[3] ** 2
    )
    scy[2] = 2.0 * (
        quaternions[1] * quaternions[2]
        + quaternions[3] * quaternions[0]
    )
    scz[0] = 2.0 * (
        quaternions[0] * quaternions[2]
        + quaternions[3] * quaternions[1]
    )
    scz[1] = 2.0 * (
        quaternions[1] * quaternions[2]
        - quaternions[3] * quaternions[0]
    )
    scz[2] = (
        -quaternions[0] ** 2
        - quaternions[1] ** 2
        + quaternions[2] ** 2
        + quaternions[3] ** 2
    )

    geodir[0] = -scx.dot(sc_pos)
    geodir[1] = -scy.dot(sc_pos)
    geodir[2] = -scz.dot(sc_pos)

    denom = np.sqrt(geodir.dot(geodir))

    geodir /= denom

    geo_az = np.arctan2(geodir[1], geodir[0])

    if geo_az < 0.0:
        geo_az += 2 * np.pi
    while geo_az > 2 * np.pi:
        geo_az -= 2 * np.pi

    geo_el = np.arctan2(
        np.sqrt(geodir[0] ** 2 + geodir[1] ** 2), geodir[2])

    geo_el = 90 - np.rad2deg(geo_el)

    geo_az = np.rad2deg(geo_az)

    return scx, scy, scz, geo_az, geo_el


def _source_coords(scx, scy, scz, ra, dec):
    source_pos_sc = np.zeros(3)
    source_pos = ang2cart(ra, dec)

    source_pos_sc[0] = scx.dot(source_pos)
    source_pos_sc[1] = scy.dot(source_pos)
    source_pos_sc[2] = scz.dot(source_pos)

    el = np.arccos(source_pos_sc[2])
    az = np.arctan2(source_pos_sc[1], source_pos_sc[0])

    if az < 0.0:
        az += 2 * np.pi
    el = 90 - np.rad2deg(el)
    az = np.rad2deg(0.0 + az)

    return [az, el]


def _trigdat_mask(det_number, out_edges):
    """(is_trigdat, mask) exactly as in DRMGen.__init__."""
    trigdat = True
    mask = np.array([], dtype=int)

    if det_number < 12:
        trigdat_edges = np.array(
            [3.4, 10., 22., 44., 95., 300., 500., 800., 2000.])
    else:
        trigdat_edges = np.array(
            [150., 400., 850., 1500., 3000., 5500., 10000., 20000., 50000.])

    for e_l, e_h in zip(out_edges[:-1], out_edges[1:]):
        elow_index = np.argwhere(np.isclose(e_l,
                                            trigdat_edges,
                                            rtol=0.01))
        if len(elow_index) == 0:
            trigdat = False
        elif np.isclose(e_h, trigdat_edges[elow_index[0, 0]+1], rtol=0.01):
            mask = np.append(mask, elow_index[0, 0])
        else:
            trigdat = False

    if trigdat:
        return True, mask
    return False, None


def _ein(database, n_in):
    ein = np.zeros(n_in, dtype=np.float32)
    ein[: database.ienerg] = database.energ_lo
    ein[database.ienerg] = database.energ_hi[-1]
    return ein


def _tmp_phot_bin(in_edges, n_in):
    n_tmp_phot_bin = 2 * n_in + n_in % 2

    tmp_phot_bin = np.zeros(n_tmp_phot_bin)
    tmp_phot_bin[::2] = in_edges[:-1]
    tmp_phot_bin[1::2] = 10 ** (
        (np.log10(in_edges[:-1]) + np.log10(in_edges[1:])) / 2.0
    )
    return n_tmp_phot_bin, tmp_phot_bin


def _prepare(det, mat_type, out_edges, in_edges):
    det_number = _det_number(det)
    if in_edges is None:
        in_edges = tte_edges["bgo" if det_number > 11 else "nai"]
    n_in = len(in_edges) - 1
    n_out = len(out_edges) - 1

    db = get_database(lu[det_number])
    trigdat, mask = _trigdat_mask(det_number, out_edges)
    if trigdat:
        precalc = get_trigdat_precalc_database(lu[det_number], mask)
    else:
        precalc = get_trigdat_precalc_database(lu[det_number], [0])
    n_tmp, tmp_phot_bin = _tmp_phot_bin(in_edges, n_in)
    return dict(
        db=db, precalc=precalc, trigdat=trigdat, mask=mask, in_edges=in_edges,
        out_edges=out_edges, n_in=n_in, n_out=n_out, ein=_ein(db, n_in),
        n_tmp=n_tmp, tmp_phot_bin=tmp_phot_bin, mat_type=mat_type)


def _one(p, quat, sc_pos, ra, dec):
    scx, scy, scz, geo_az, geo_el = _spacecraft_axes(quat, sc_pos)
    az, el = _source_coords(scx, scy, scz, ra, dec)
    db = p["db"]
    d = _build_drm(
        az,
        el,
        geo_az,
        geo_el,
        nobins_in=p["n_in"],
        nobins_out=p["n_out"],
        Azimuth=db.Azimuth,
        Zenith=db.Zenith,
        grid_points_list=db.grid_points_list,
        milliaz=db.milliaz,
        millizen=db.millizen,
        in_edge=p["in_edges"],
        lat_edge=db.lat_edge,
        lat_cent=db.lat_cent,
        theta_cent=db.theta_cent,
        phi_cent=db.phi_cent,
        double_phi_cent=db.double_phi_cent,
        ienerg=db.ienerg,
        out_edge=p["out_edges"],
        ein=p["ein"],
        epx_lo=db.epx_lo,
        epx_hi=db.epx_hi,
        ichan=db.ichan,
        matrix_type=p["mat_type"],
        rsps=db.rsps,
        n_tmp_phot_bin=p["n_tmp"],
        tmp_phot_bin=p["tmp_phot_bin"],
        at_scat_data=db.at_scat_data,
        trigdat_precalc_rsps=p["precalc"].rsps,
        trigdat=p["trigdat"],
        trigdat_mask=p["mask"],
    )
    return np.ascontiguousarray(np.asarray(d).T, dtype=np.float64)


def _zeros_out(p):
    return np.zeros((p["n_out"], p["n_in"]))


def drm(det, time, ra, dec, mat_type=2, occult=True, *, geometry, out_edges,
        in_edges=None):
    """DRM (n_out, n_in) for one detector, time and sky position."""
    p = _prepare(det, mat_type, out_edges, in_edges)
    quat = geometry.quaternion(time)
    sc_pos = geometry.sc_pos(time)
    if occult and is_occulted(ra, dec, sc_pos):
        return _zeros_out(p)
    return _one(p, quat, sc_pos, ra, dec)


def drm_batch(det, times, ras, decs, mat_type=2, occult=True, *, geometry,
              out_edges, in_edges=None):
    """Stack of DRMs, shape (N, n_out, n_in); inputs broadcast to N."""
    times, ras, decs = np.broadcast_arrays(
        *(np.atleast_1d(np.asarray(x, dtype=float)) for x in (times, ras, decs)))
    p = _prepare(det, mat_type, out_edges, in_edges)
    out = np.zeros((len(times), p["n_out"], p["n_in"]))
    for i, (t, ra, dec) in enumerate(zip(times, ras, decs)):
        quat = geometry.quaternion(t)
        sc_pos = geometry.sc_pos(t)
        if occult and is_occulted(ra, dec, sc_pos):
            continue
        out[i] = _one(p, quat, sc_pos, ra, dec)
    return out
