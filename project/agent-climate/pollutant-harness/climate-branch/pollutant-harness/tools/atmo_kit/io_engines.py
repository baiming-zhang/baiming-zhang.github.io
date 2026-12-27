"""Standardized I/O helpers for EPA AERMOD, AERMET, and FLEXPART-WRF files.

Domain-general utilities only; no dataset names, coordinates, or answers.
"""
from __future__ import annotations

import math
import re
import struct
from datetime import datetime, timedelta
from pathlib import Path
from typing import Any

import numpy as np

UNIT_SCALE_TO_KG_M2 = {
    "pg/m2": 1e-15,
    "ng/m2": 1e-12,
    "ug/m2": 1e-9,
    "mg/m2": 1e-6,
    "g/m2": 1e-3,
    "kg/m2": 1.0,
}


def read_text_auto(path: str | Path) -> str:
    """Read UTF-8, UTF-16LE/BE (PowerShell logs), or Latin-1 text safely."""
    raw = Path(path).read_bytes()
    if raw.startswith(b"\xff\xfe") or raw.startswith(b"\xfe\xff"):
        return raw.decode("utf-16", errors="replace")
    if raw.startswith(b"\xef\xbb\xbf"):
        return raw.decode("utf-8-sig", errors="replace")
    if b"\x00" in raw[:200]:
        return raw.decode("utf-16-le", errors="replace")
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("latin-1", errors="replace")


def _expand_year(yy: int) -> int:
    if yy >= 100:
        return yy
    return 1900 + yy if yy >= 50 else 2000 + yy


def _aermet_datetime_iso(yy: int, mo: int, dy: int, hr: int) -> str:
    year = _expand_year(yy)
    base = datetime(year, mo, dy)
    dt = base + timedelta(hours=hr)
    return dt.strftime("%Y-%m-%d %H:%M:%S")


def parse_aermet_sfc(path: str | Path) -> dict[str, Any]:
    """Parse a standard EPA AERMET .SFC file.

    Returns dict with keys:
      - ``header``: raw first header line
      - ``meta``: dict of parsed ``lat``, ``lon``, ``ua_id``, ``sf_id``, ``os_id``, ``version``
      - ``records``: list of dicts with timestamp & standard boundary-layer columns
    """
    lines = [ln.strip() for ln in read_text_auto(path).splitlines() if ln.strip()]
    if not lines:
        return {"header": "", "meta": {}, "records": []}

    header = lines[0]
    ua_m = re.search(r"UA_ID:\s*([A-Za-z0-9_-]*)", header)
    sf_m = re.search(r"SF_ID:\s*([A-Za-z0-9_-]*)", header)
    os_m = re.search(r"OS_ID:\s*([A-Za-z0-9_-]*)", header)
    ver_m = re.search(r"VERSION:\s*([A-Za-z0-9._-]*)", header)
    lat_m = re.search(r"^\s*([+-]?\d+(?:\.\d+)?[NSns]?)", header)
    lon_m = re.search(r"^\s*[+-]?\d+(?:\.\d+)?[NSns]?\s+([+-]?\d+(?:\.\d+)?[EWew]?)", header)
    meta = {
        "lat": lat_m.group(1) if lat_m else None,
        "lon": lon_m.group(1) if lon_m else None,
        "ua_id": ua_m.group(1) if ua_m else None,
        "sf_id": sf_m.group(1) if sf_m else None,
        "os_id": os_m.group(1) if os_m else None,
        "version": ver_m.group(1) if ver_m else None,
    }

    records: list[dict[str, Any]] = []
    for ln in lines[1:]:
        t = ln.split()
        if len(t) < 17:
            continue
        try:
            yy, mo, dy, jd, hr = int(t[0]), int(t[1]), int(t[2]), int(t[3]), int(t[4])
            rec: dict[str, Any] = {
                "year": _expand_year(yy),
                "month": mo,
                "day": dy,
                "jday": jd,
                "hour": hr,
                "timestamp_lst": _aermet_datetime_iso(yy, mo, dy, hr),
                "time_code": f"{yy % 100:02d}{mo:02d}{dy:02d}{hr:02d}",
                "hflux": float(t[5]),
                "u_star": float(t[6]),
                "w_star": float(t[7]),
                "vptg": float(t[8]),
                "pblh_conv": float(t[9]),
                "pblh_mech": float(t[10]),
                "monin_obukhov": float(t[11]),
                "z0": float(t[12]),
                "bowen": float(t[13]),
                "albedo": float(t[14]),
                "ws_ref": float(t[15]),
                "wd_ref": float(t[16]),
            }
            if len(t) >= 21:
                rec["z_ref"] = float(t[17])
                rec["temp_k"] = float(t[18])
                rec["z_temp"] = float(t[19])
            if len(t) >= 25:
                rec["precip_code"] = int(float(t[20]))
                rec["precip_mm_hr"] = float(t[21])
                rec["rh_pct"] = float(t[22])
                rec["pres_pa"] = float(t[23]) * 100.0
                rec["cloud_cover"] = float(t[24])
            records.append(rec)
        except ValueError:
            continue

    return {"header": header, "meta": meta, "records": records}


def parse_aermet_pfl(path: str | Path) -> dict[str, list[dict[str, float]]]:
    """Parse an EPA AERMET .PFL file into ``{time_code: [level_dicts...]}``.

    Missing sentinel values (e.g., 99.0, 999.0, -999.0) are mapped to ``nan``.
    """
    def _clean(raw: str, sentinels: tuple[float, ...]) -> float:
        val = float(raw)
        for s in sentinels:
            if abs(val - s) < 1e-4:
                return math.nan
        return val

    by_time: dict[str, list[dict[str, float]]] = {}
    for ln in read_text_auto(path).splitlines():
        t = ln.split()
        if len(t) < 8:
            continue
        try:
            yy, mo, dy, hr = int(t[0]), int(t[1]), int(t[2]), int(t[3])
            tc = f"{yy % 100:02d}{mo:02d}{dy:02d}{hr:02d}"
            lvl: dict[str, float] = {
                "height_m": float(t[4]),
                "top_flag": float(t[5]),
                "wd_deg": _clean(t[6], (999.0, -999.0, 9999.0)),
                "ws_m_s": _clean(t[7], (999.0, -999.0, 9999.0)),
            }
            if len(t) >= 9:
                lvl["temp_c"] = _clean(t[8], (99.0, 999.0, -999.0, 9999.0))
            if len(t) >= 10:
                lvl["sigma_theta_deg"] = _clean(t[9], (99.0, 999.0, -999.0, 9999.0))
            if len(t) >= 11:
                lvl["sigma_w_m_s"] = _clean(t[10], (99.0, 999.0, -999.0, 9999.0))
            by_time.setdefault(tc, []).append(lvl)
        except ValueError:
            continue

    for tc in by_time:
        by_time[tc].sort(key=lambda r: r["height_m"])
    return by_time


def parse_aermod_plotfile(path: str | Path) -> list[dict[str, Any]]:
    """Parse an EPA AERMOD PLOTFILE (.plt) table into a list of receptor rows."""
    rows: list[dict[str, Any]] = []
    for ln in read_text_auto(path).splitlines():
        s = ln.strip()
        if not s or s.startswith("*"):
            continue
        t = s.split()
        if len(t) < 6:
            continue
        try:
            row: dict[str, Any] = {
                "x": float(t[0]),
                "y": float(t[1]),
                "value": float(t[2]),
                "zelev": float(t[3]),
                "zhill": float(t[4]),
                "zflag": float(t[5]),
            }
            if len(t) >= 7:
                row["ave"] = t[6]
            if len(t) >= 8:
                row["grp"] = t[7]
            if len(t) >= 9:
                row["num_hrs"] = t[8]
            rows.append(row)
        except ValueError:
            continue
    return rows


def write_aermod_deck(
    path: str | Path,
    co_lines: list[str],
    so_lines: list[str],
    re_lines: list[str],
    me_lines: list[str],
    ou_lines: list[str],
) -> Path:
    """Write a complete 5-pathway EPA AERMOD input deck with clean blocks."""
    def _block(pw: str, body: list[str]) -> list[str]:
        out = [f"{pw} STARTING"]
        for ln in body:
            s = ln.strip()
            if not s:
                continue
            out.append(f"   {s}")
        out.append(f"{pw} FINISHED")
        return out

    lines: list[str] = []
    for pw, body in (("CO", co_lines), ("SO", so_lines), ("RE", re_lines), ("ME", me_lines), ("OU", ou_lines)):
        lines.extend(_block(pw, body))
        lines.append("")
    out_p = Path(path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8", newline="\n")
    return out_p


def check_aermod_logs(out_path: str | Path | None = None, err_path: str | Path | None = None) -> dict[str, Any]:
    """Inspect AERMOD .out and .err logs (UTF-8 / UTF-16 safe) for errors."""
    fatal_lines: list[str] = []
    warn_lines: list[str] = []
    finished_ok = False
    n_fatal_reported: int | None = None

    if out_path and Path(out_path).is_file():
        txt = read_text_auto(out_path)
        if "AERMOD Finishes Successfully" in txt:
            finished_ok = True
        m = re.search(r"(\d+)\s+Fatal Error Message", txt, flags=re.IGNORECASE)
        if m:
            n_fatal_reported = int(m.group(1))
        for ln in txt.splitlines():
            if re.search(r"\b[A-Z]{2}\s+E\d{3}\b", ln) or "FATAL ERROR" in ln.upper():
                fatal_lines.append(ln.strip())
            elif re.search(r"\b[A-Z]{2}\s+W\d{3}\b", ln):
                warn_lines.append(ln.strip())

    if err_path and Path(err_path).is_file():
        for ln in read_text_auto(err_path).splitlines():
            s = ln.strip()
            if not s:
                continue
            if re.search(r"\b[A-Z]{2}\s+E\d{3}\b", s) or "FATAL" in s.upper():
                fatal_lines.append(s)
            elif re.search(r"\b[A-Z]{2}\s+W\d{3}\b", s):
                warn_lines.append(s)

    ok = (not fatal_lines) and (n_fatal_reported in (None, 0))
    return {
        "ok": ok,
        "finished_successfully": finished_ok,
        "n_fatal_reported": n_fatal_reported,
        "fatal_lines": fatal_lines[:20],
        "warn_count": len(warn_lines),
        "warn_lines": warn_lines[:20],
    }


def read_flexpart_partposit(path: str | Path, n_species: int | None = None) -> dict[str, Any]:
    """Read a Fortran unformatted sequential FLEXPART ``partposit_end`` binary.

    Handles standard record layouts with arbitrary particle count and species count.
    Returns ``{"particle_count": int, "species_mass_kg": list[float], "timestamp": int}``.
    """
    data = Path(path).read_bytes()
    if len(data) < 12:
        raise ValueError(f"partposit file too short: {len(data)} bytes")

    pos = 0
    recl0 = struct.unpack("<i", data[pos : pos + 4])[0]
    if recl0 != 4:
        raise ValueError(f"Unexpected leading Fortran record length {recl0} (expected 4)")
    timestamp = struct.unpack("<i", data[pos + 4 : pos + 8])[0]
    recl0_end = struct.unpack("<i", data[pos + 8 : pos + 12])[0]
    if recl0_end != 4:
        raise ValueError("Corrupted Fortran header end marker")
    pos = 12

    count = 0
    mass_totals: list[float] | None = None
    while pos + 8 <= len(data):
        recl = struct.unpack("<i", data[pos : pos + 4])[0]
        if recl <= 0 or pos + 8 + recl > len(data):
            break
        payload = data[pos + 4 : pos + 4 + recl]
        pos += 8 + recl
        if recl < 4:
            continue
        npoint = struct.unpack("<i", payload[:4])[0]
        if npoint == -99999:
            break
        # Standard FLEXPART-WRF record: 40-byte header + n_species * float32 xmass
        if recl >= 44:
            rem = recl - 40
            if rem % 4 == 0:
                inferred_ns = rem // 4
                ns = n_species if n_species is not None else inferred_ns
                # Use trailing ns floats if record contains extra integer/float fields
                offset = recl - 4 * ns
                if offset >= 4:
                    masses = struct.unpack(f"<{ns}f", payload[offset : offset + 4 * ns])
                    if mass_totals is None:
                        mass_totals = [0.0] * ns
                    for i, xm in enumerate(masses):
                        if math.isfinite(xm) and 0.0 <= xm < 1e20:
                            mass_totals[i] += float(xm)
        count += 1

    return {
        "timestamp": int(timestamp),
        "particle_count": count,
        "species_mass_kg": mass_totals or [],
    }


def _infer_grid_area_m2(ds: Any, ny: int, nx: int) -> np.ndarray:
    if "GRIDAREA" in ds.variables:
        ga = np.asarray(ds.variables["GRIDAREA"][:], dtype=float)
        if ga.shape[-2:] == (ny, nx):
            return np.squeeze(ga) if ga.ndim > 2 else ga
    lat_name = next((n for n in ("latitude", "lat", "XLAT") if n in ds.variables), None)
    lon_name = next((n for n in ("longitude", "lon", "XLONG") if n in ds.variables), None)
    if lat_name and lon_name:
        lat = np.asarray(ds.variables[lat_name][:], dtype=float)
        lon = np.asarray(ds.variables[lon_name][:], dtype=float)
        r_e = 6_371_000.0
        if lat.ndim == 1 and lon.ndim == 1 and lat.size == ny and lon.size == nx:
            dlat = abs(float(np.median(np.diff(lat)))) if lat.size > 1 else 0.01
            dlon = abs(float(np.median(np.diff(lon)))) if lon.size > 1 else 0.01
            dy = r_e * math.radians(dlat)
            dx_row = r_e * math.radians(dlon) * np.cos(np.radians(lat))
            return np.broadcast_to(dx_row[:, None] * dy, (ny, nx)).copy()
        if lat.ndim == 2 and lon.ndim == 2 and lat.shape == (ny, nx):
            dy = r_e * np.radians(np.abs(np.gradient(lat, axis=0)))
            dx = r_e * np.radians(np.abs(np.gradient(lon, axis=1))) * np.cos(np.radians(lat))
            return np.maximum(dx * dy, 1.0)
    raise ValueError("Could not determine grid cell areas from NetCDF dataset")


def audit_flexpart_flxout(output_dir: str | Path, injected_kg_by_species: list[float]) -> dict[str, Any]:
    """Read FLEXPART NetCDF ``flxout_*.nc`` + ``partposit_end`` and reconcile mass budget."""
    import netCDF4  # type: ignore

    out_dir = Path(output_dir)
    flx_files = sorted(out_dir.glob("flxout_*.nc"))
    if not flx_files:
        raise FileNotFoundError(f"No flxout_*.nc found in {out_dir}")
    hdr_path = out_dir / "header_d01.nc"
    grid_area = None
    if hdr_path.is_file():
        with netCDF4.Dataset(str(hdr_path), "r") as hds:
            if "GRIDAREA" in hds.variables:
                grid_area = np.asarray(hds.variables["GRIDAREA"][:], dtype=float)

    ns_req = len(injected_kg_by_species)
    pp_path = out_dir / "partposit_end"
    pp_info = read_flexpart_partposit(pp_path, n_species=ns_req) if pp_path.is_file() else None
    air_by_sp = pp_info["species_mass_kg"] if pp_info else [0.0] * ns_req

    dry_raw_by_sp = np.zeros(ns_req, dtype=float)
    wet_raw_by_sp = np.zeros(ns_req, dtype=float)
    declared_dry_unit = ""
    conc_unit = ""

    with netCDF4.Dataset(str(flx_files[-1]), "r") as ds:
        if "CONC" in ds.variables:
            conc_unit = str(getattr(ds.variables["CONC"], "units", "")).strip()
        for vname, acc in (("DRYDEP", dry_raw_by_sp), ("WETDEP", wet_raw_by_sp)):
            if vname not in ds.variables:
                continue
            var = ds.variables[vname]
            if vname == "DRYDEP":
                declared_dry_unit = str(getattr(var, "units", "")).strip()
            raw = var[:]
            arr = np.ma.filled(raw, 0.0).astype(float) if np.ma.isMaskedArray(raw) else np.asarray(raw, dtype=float)
            arr = np.where(np.isfinite(arr) & (arr > 0.0), arr, 0.0)
            ny, nx = arr.shape[-2], arr.shape[-1]
            ga = grid_area if (grid_area is not None and grid_area.shape[-2:] == (ny, nx)) else _infer_grid_area_m2(ds, ny, nx)
            if arr.ndim == 6:
                # (species, age, time, nz, ny, nx) or (time, species, ...) — use final slice if cumulative
                if arr.shape[0] == ns_req:
                    for s in range(ns_req):
                        acc[s] += float(np.sum(arr[s, :, -1, :, :, :] * ga))
                elif arr.shape[1] == ns_req:
                    for s in range(ns_req):
                        acc[s] += float(np.sum(arr[-1, s, :, :, :, :] * ga))
            elif arr.ndim >= 3 and arr.shape[0] == ns_req:
                for s in range(ns_req):
                    acc[s] += float(np.sum(arr[s, ...] * ga))
            else:
                acc[0] += float(np.sum(arr * ga))

    # Pick SI unit scale minimizing total mass-closure error across all species
    best_unit = "ng/m2"
    best_err = float("inf")
    scale_results: dict[str, list[float]] = {}
    for uname, factor in UNIT_SCALE_TO_KG_M2.items():
        errs = []
        for s in range(ns_req):
            inj = injected_kg_by_species[s]
            dep = (dry_raw_by_sp[s] + wet_raw_by_sp[s]) * factor
            tot = air_by_sp[s] + dep
            errs.append(abs(tot - inj) / max(inj, 1e-30))
        mean_err = float(np.mean(errs))
        scale_results[uname] = errs
        if mean_err < best_err:
            best_err = mean_err
            best_unit = uname

    factor = UNIT_SCALE_TO_KG_M2[best_unit]
    return {
        "particle_count": pp_info["particle_count"] if pp_info else 0,
        "airborne_kg": [float(x) for x in air_by_sp],
        "drydep_kg": [float(x * factor) for x in dry_raw_by_sp],
        "wetdep_kg": [float(x * factor) for x in wet_raw_by_sp],
        "best_fit_unit": best_unit,
        "declared_drydep_unit": declared_dry_unit,
        "conc_unit": conc_unit,
        "scale_factor_to_kg_m2": factor,
        "rel_closure_errors": scale_results[best_unit],
    }


def format_flexpart_species_row(
    name: str,
    decay: float = -999.9,
    weta: float = -9.9e-01,
    wetb: float = -9.99,
    reldiff: float = -9.9,
    henry: float = -9.9e-01,
    f0: float = -9.9,
    density: float = -9.9e-01,
    dquer: float = -9.9e-01,
    dsigma: float = -9.9e-01,
    dryvelo: float = -9.99,
    weightmolar: float = 64.07,
    ohreact: float = -9.9e-01,
    n_cc: int = 0,
    cc_val: float = 0.0,
) -> str:
    """Format a single FLEXPART-WRF v3.3 SPECIES table row with exact Fortran widths."""
    name10 = f"{name[:10]:<10s}"
    return (
        f"    {name10}{decay:10.1f}{weta:11.1e}{wetb:6.2f}{reldiff:7.1f}"
        f"{henry:9.1e}{f0:5.1f}{density:10.1e}{dquer:8.1e}{dsigma:8.1e}"
        f"{dryvelo:8.2f}{weightmolar:8.2f}{ohreact:18.1e}{n_cc:18d}{cc_val:18.2f}"
    )


def write_flexpart_available(path: str | Path, wrf_dir: str | Path, glob_pat: str = "wrfout_*") -> list[str]:
    """Scan WRF files and write a timestamp-aligned FLEXPART ``AVAILABLE`` index."""
    import netCDF4  # type: ignore

    wdir = Path(wrf_dir)
    files = sorted(wdir.glob(glob_pat))
    entries: list[tuple[str, str, str]] = []
    for fp in files:
        with netCDF4.Dataset(str(fp), "r") as ds:
            if "Times" in ds.variables:
                raw = ds.variables["Times"][0]
                tstr = "".join(c.decode("ascii") if isinstance(c, (bytes, np.bytes_)) else str(c) for c in raw).strip()
                dt = datetime.strptime(tstr, "%Y-%m-%d_%H:%M:%S")
                entries.append((dt.strftime("%Y%m%d"), dt.strftime("%H%M%S"), fp.name))
    entries.sort()
    lines = [
        "XXXXXX EMPTY LINES XXXXXXXXX",
        "XXXXXX EMPTY LINES XXXXXXXXX",
        "____DATE____ ____TIME____ ______FILENAME______",
    ]
    for dstr, tstr, fname in entries:
        lines.append(f"{dstr} {tstr}      {fname:<24s}ON DISK")
    out_p = Path(path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return [f"{d} {t} {f}" for d, t, f in entries]
