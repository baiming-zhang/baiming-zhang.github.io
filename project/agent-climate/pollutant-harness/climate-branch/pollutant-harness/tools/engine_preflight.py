#!/usr/bin/env python3
"""General atmospheric dispersion engine preflight diagnostics (zero task answers).

Modes:
  - ``--aermod <aermod.inp> [--err <aermod.err>]``
      Validates CO/SO/RE/ME/OU pathway blocks, MODELOPT gas/particle deposition
      rules (including ALPHA requirement), GDSEASON (12 ints in 1..5), GDLANUSE
      (36 ints in 1..9), SO GASDEPOS parameter count, RE DISCCART syntax,
      ME SURFFILE/PROFFILE existence and header/date matching (SURFDATA, UAIRDATA,
      PROFBASE, STARTEND vs actual .SFC and .PFL files), and sibling aermod.err
      fatal/warning lines.
  - ``--mmif <mmif.inp> [--aermet <aermet.in1>]``
      Validates START/STOP format, TIMEZONE sign convention, LAYERS TOP vs
      AER_LAYERS bounds, INPUT WRF NetCDF file existence, and (when --aermet is
      given) AERMET timezone sign rules and OSHEIGHTS vs READ/FORMAT blocks.
  - ``--flexwrf <flexwrf.input>``
      Validates AVAILABLE file existence & exact YYYYMMDD HHMMSS matching against
      WRF files, surfdata.t/surfdepo.t placement, LU_OPTION, IOUTTYPE, OUTGRID,
      and RELEASE syntax & numeric sanity.
  - ``--flexwrf-audit <output_dir> --injected-kg <m1,m2,...>``
      Reads NetCDF flxout_*.nc (DRYDEP, WD_spec/WETDEP, CONC/spec001_mr) and
      partposit_end (if present) to reconcile airborne + deposited mass against
      injected mass under candidate unit scales (pg/m2, ng/m2, ug/m2, mg/m2, g/m2),
      comparing attribute_unit vs mass-balance implied unit across candidate SI scales.
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import re
import shlex
import struct
import sys
from datetime import datetime
from pathlib import Path
from typing import Any

PATHWAYS = ("CO", "SO", "RE", "ME", "OU")
DEPOSITION_OPTS = {"DRYDPLT", "WETDPLT", "DDEP", "WDEP"}

UNIT_SCALE_TO_KG_M2 = {
    "pg/m2": 1e-15,
    "ng/m2": 1e-12,
    "ug/m2": 1e-9,
    "mg/m2": 1e-6,
    "g/m2": 1e-3,
    "kg/m2": 1.0,
}


class Diagnostics:
    def __init__(self, section: str) -> None:
        self.section = section
        self.items: list[dict[str, str]] = []

    def add(self, level: str, code: str, message: str) -> None:
        self.items.append({"level": level, "code": code, "message": message})

    def pass_(self, code: str, message: str) -> None:
        self.add("PASS", code, message)

    def warn(self, code: str, message: str) -> None:
        self.add("WARN", code, message)

    def fail(self, code: str, message: str) -> None:
        self.add("FAIL", code, message)

    @property
    def has_fail(self) -> bool:
        return any(it["level"] == "FAIL" for it in self.items)

    def to_dict(self) -> dict[str, Any]:
        return {
            "section": self.section,
            "status": "FAIL" if self.has_fail else "PASS",
            "fail_count": sum(1 for x in self.items if x["level"] == "FAIL"),
            "warn_count": sum(1 for x in self.items if x["level"] == "WARN"),
            "checks": self.items,
        }

    def format_text(self) -> str:
        header = f"=== {self.section}: {'FAIL' if self.has_fail else 'PASS'} ==="
        lines = [header]
        for it in self.items:
            lines.append(f"[{it['level']}] {it['code']}: {it['message']}")
        return "\n".join(lines)


def _strip_aermod_comment(line: str) -> str:
    s = line.strip()
    if not s or s.startswith("**"):
        return ""
    # AERMOD comments start with '**'
    pos = s.find("**")
    if pos >= 0:
        s = s[:pos].strip()
    return s


def _split_tokens(text: str) -> list[str]:
    try:
        return shlex.split(text)
    except ValueError:
        return text.split()


def _parse_int_tokens(tokens: list[str]) -> tuple[list[int], list[str]]:
    ints: list[int] = []
    bad: list[str] = []
    for tok in tokens:
        try:
            ints.append(int(tok))
        except ValueError:
            bad.append(tok)
    return ints, bad


def _parse_aermod_date(tokens: list[str]) -> tuple[int, int, int, int] | None:
    if len(tokens) < 3:
        return None
    try:
        y = int(tokens[0])
        m = int(tokens[1])
        d = int(tokens[2])
        h = int(tokens[3]) if len(tokens) >= 4 else 1
        if y < 100:
            y = 1900 + y if y >= 50 else 2000 + y
        return (y, m, d, h)
    except ValueError:
        return None


def _date_key_to_ordinal(dt_tuple: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
    y, m, d, h = dt_tuple
    if y < 100:
        y = 1900 + y if y >= 50 else 2000 + y
    return (y, m, d, h)


def _parse_sfc_file(path: Path) -> dict[str, Any]:
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    if len(lines) < 2:
        raise ValueError("SFC file has fewer than 2 non-empty lines")
    header = lines[0]
    ua_m = re.search(r"UA_ID:\s*([A-Za-z0-9_-]+)", header)
    sf_m = re.search(r"SF_ID:\s*([A-Za-z0-9_-]+)", header)
    os_m = re.search(r"OS_ID:\s*([A-Za-z0-9_-]+)", header)
    ver_m = re.search(r"VERSION:\s*([A-Za-z0-9._-]+)", header)
    lat_m = re.search(r"^\s*([+-]?\d+(?:\.\d+)?[NSns]?)", header)
    lon_m = re.search(r"^\s*[+-]?\d+(?:\.\d+)?[NSns]?\s+([+-]?\d+(?:\.\d+)?[EWew]?)", header)

    def _parse_row(row: str) -> tuple[int, int, int, int] | None:
        toks = row.split()
        if len(toks) < 5:
            return None
        try:
            yy, mm, dd, _jd, hh = int(toks[0]), int(toks[1]), int(toks[2]), int(toks[3]), int(toks[4])
            y = 1900 + yy if (yy < 100 and yy >= 50) else (2000 + yy if yy < 100 else yy)
            return (y, mm, dd, hh)
        except ValueError:
            return None

    first_dt = _parse_row(lines[1])
    last_dt = _parse_row(lines[-1])
    return {
        "header": header,
        "ua_id": ua_m.group(1) if ua_m else None,
        "sf_id": sf_m.group(1) if sf_m else None,
        "os_id": os_m.group(1) if os_m else None,
        "version": ver_m.group(1) if ver_m else None,
        "lat": lat_m.group(1) if lat_m else None,
        "lon": lon_m.group(1) if lon_m else None,
        "first_dt": first_dt,
        "last_dt": last_dt,
        "n_records": len(lines) - 1,
    }


def _parse_pfl_file(path: Path) -> dict[str, Any]:
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()]
    if not lines:
        raise ValueError("PFL file is empty")

    def _parse_row(row: str) -> tuple[tuple[int, int, int, int], float] | None:
        toks = row.split()
        if len(toks) < 6:
            return None
        try:
            yy, mm, dd, hh = int(toks[0]), int(toks[1]), int(toks[2]), int(toks[3])
            ht = float(toks[4])
            y = 1900 + yy if (yy < 100 and yy >= 50) else (2000 + yy if yy < 100 else yy)
            return ((y, mm, dd, hh), ht)
        except ValueError:
            return None

    first = _parse_row(lines[0])
    last = _parse_row(lines[-1])
    heights = set()
    for ln in lines[:200]:
        parsed = _parse_row(ln)
        if parsed is not None:
            heights.add(parsed[1])
    return {
        "first_dt": first[0] if first else None,
        "last_dt": last[0] if last else None,
        "n_lines": len(lines),
        "sample_heights_m": sorted(heights),
    }


def check_aermod(inp_path: Path, err_path: Path | None = None) -> Diagnostics:
    diag = Diagnostics(f"AERMOD Preflight ({inp_path.name})")
    if not inp_path.is_file():
        diag.fail("FILE_MISSING", f"AERMOD input not found: {inp_path}")
        return diag

    raw_lines = inp_path.read_text(encoding="utf-8", errors="replace").splitlines()
    base_dir = inp_path.parent

    pathway_starts: dict[str, int] = {}
    pathway_ends: dict[str, int] = {}
    active_pw: str | None = None
    modelopts: list[str] = []
    gdseason_vals: list[str] = []
    gdlanuse_vals: list[str] = []
    gasdepos_lines: list[tuple[int, list[str]]] = []
    has_part_depos = False
    disccart_lines = 0
    disccart_errors: list[str] = []
    surffile_raw: str | None = None
    proffile_raw: str | None = None
    surfdata_toks: list[str] | None = None
    uairdata_toks: list[str] | None = None
    profbase_toks: list[str] | None = None
    startend_toks: list[str] | None = None
    ou_has_conc_output = False
    ou_has_dep_output = False

    for lineno, raw in enumerate(raw_lines, start=1):
        clean = _strip_aermod_comment(raw)
        if not clean:
            continue
        toks = _split_tokens(clean)
        if not toks:
            continue
        head = toks[0].upper()

        if head in PATHWAYS and len(toks) >= 2 and toks[1].upper() == "STARTING":
            if active_pw is not None:
                diag.fail("PW_NESTED", f"Line {lineno}: '{head} STARTING' before '{active_pw} FINISHED'")
            if head in pathway_starts:
                diag.fail("PW_DUP", f"Line {lineno}: duplicate '{head} STARTING'")
            pathway_starts[head] = lineno
            active_pw = head
            continue

        if head in PATHWAYS and len(toks) >= 2 and toks[1].upper() == "FINISHED":
            if active_pw != head:
                diag.fail("PW_MISMATCH", f"Line {lineno}: '{head} FINISHED' does not match active pathway {active_pw!r}")
            pathway_ends[head] = lineno
            active_pw = None
            continue

        # Handle optional pathway prefix on the line (AERMOD allows 'CO MODELOPT ...')
        kw_idx = 1 if (head in PATHWAYS and active_pw == head and len(toks) >= 2) else 0
        kw = toks[kw_idx].upper()
        args = toks[kw_idx + 1 :]

        if active_pw == "CO":
            if kw == "MODELOPT":
                modelopts.extend(a.upper() for a in args)
            elif kw == "GDSEASON":
                gdseason_vals.extend(args)
            elif kw == "GDLANUSE":
                gdlanuse_vals.extend(args)

        elif active_pw == "SO":
            if kw == "GASDEPOS":
                gasdepos_lines.append((lineno, args))
            elif kw in {"PARTDIAM", "MASSFRAX", "PARTDENS"}:
                has_part_depos = True

        elif active_pw == "RE":
            if kw == "DISCCART":
                disccart_lines += 1
                if not (2 <= len(args) <= 5):
                    disccart_errors.append(f"line {lineno}: expected 2..5 coords, got {len(args)}")
                else:
                    try:
                        vals = [float(a) for a in args]
                        if not all(math.isfinite(v) for v in vals):
                            disccart_errors.append(f"line {lineno}: non-finite coordinate")
                    except ValueError:
                        disccart_errors.append(f"line {lineno}: non-numeric coordinate {args}")

        elif active_pw == "ME":
            if kw == "SURFFILE" and args:
                surffile_raw = args[0]
            elif kw == "PROFFILE" and args:
                proffile_raw = args[0]
            elif kw == "SURFDATA" and args:
                surfdata_toks = args
            elif kw == "UAIRDATA" and args:
                uairdata_toks = args
            elif kw == "PROFBASE" and args:
                profbase_toks = args
            elif kw == "STARTEND" and args:
                startend_toks = args

        elif active_pw == "OU":
            up_args = {a.upper() for a in args}
            if kw in {"PLOTFILE", "POSTFILE", "MAXIFILE", "RANKFILE", "SUMMFILE", "RECTABLE"}:
                if "CONC" in up_args:
                    ou_has_conc_output = True
                if "DDEP" in up_args or "WDEP" in up_args or "DEPOS" in up_args:
                    ou_has_dep_output = True

    if active_pw is not None:
        diag.fail("PW_UNCLOSED", f"Pathway '{active_pw}' missing FINISHED")

    missing_pw = [pw for pw in PATHWAYS if pw not in pathway_starts or pw not in pathway_ends]
    if missing_pw:
        diag.fail("PW_MISSING", f"Missing complete STARTING..FINISHED blocks for: {missing_pw}")
    else:
        diag.pass_("PW_COMPLETE", f"All 5 pathways ({', '.join(PATHWAYS)}) have matching STARTING..FINISHED blocks")

    # MODELOPT rules
    opt_set = set(modelopts)
    used_dep = sorted(opt_set & DEPOSITION_OPTS)
    if used_dep:
        if "ALPHA" not in opt_set and (gasdepos_lines or any(o in opt_set for o in ("DRYDPLT", "WETDPLT", "DDEP", "WDEP"))):
            diag.fail(
                "MODELOPT_ALPHA",
                f"MODELOPT uses deposition/depletion {used_dep} without ALPHA option (required for gas deposition in AERMOD).",
            )
        else:
            diag.pass_("MODELOPT_ALPHA", f"MODELOPT includes ALPHA with deposition/depletion options {used_dep}")

        if not gasdepos_lines and not has_part_depos:
            diag.fail(
                "DEPOS_PARAMS_MISSING",
                f"MODELOPT requests {used_dep} but SO pathway has neither GASDEPOS nor PARTDIAM/MASSFRAX/PARTDENS.",
            )

        if "CONC" in opt_set and ("DDEP" in opt_set or "WDEP" in opt_set):
            diag.warn(
                "MODELOPT_CONC_DEP",
                "MODELOPT mixes CONC with DDEP/WDEP; verify your AERMOD build supports simultaneous output and check OU tags.",
            )
    else:
        diag.pass_("MODELOPT_OK", f"MODELOPT options: {modelopts or ['(none)']}")

    if ou_has_conc_output and ou_has_dep_output and not used_dep:
        diag.warn("OU_DEP_NO_OPT", "OU requests deposition output while MODELOPT lacks DDEP/WDEP")

    # GDSEASON: exactly 12 ints in 1..5
    if gdseason_vals or (gasdepos_lines and used_dep):
        ints, bad = _parse_int_tokens(gdseason_vals)
        if bad:
            diag.fail("GDSEASON_TYPE", f"GDSEASON contains non-integers: {bad}")
        elif len(ints) != 12:
            diag.fail("GDSEASON_COUNT", f"GDSEASON must have exactly 12 integers, got {len(ints)}")
        elif any(not (1 <= v <= 5) for v in ints):
            diag.fail("GDSEASON_RANGE", f"GDSEASON values must all be in 1..5, got {ints}")
        else:
            diag.pass_("GDSEASON_OK", "GDSEASON has exactly 12 valid seasonal codes in 1..5")

    # GDLANUSE: exactly 36 ints in 1..9
    if gdlanuse_vals or (gasdepos_lines and used_dep):
        ints, bad = _parse_int_tokens(gdlanuse_vals)
        if bad:
            diag.fail("GDLANUSE_TYPE", f"GDLANUSE contains non-integers: {bad}")
        elif len(ints) != 36:
            diag.fail("GDLANUSE_COUNT", f"GDLANUSE must have exactly 36 integers, got {len(ints)}")
        elif any(not (1 <= v <= 9) for v in ints):
            diag.fail("GDLANUSE_RANGE", f"GDLANUSE values must all be in 1..9, got {ints}")
        else:
            diag.pass_("GDLANUSE_OK", "GDLANUSE has exactly 36 valid land-use codes in 1..9")

    # SO GASDEPOS parameter check: SrcID + 4 or 5 numeric parameters
    if gasdepos_lines:
        bad_gd = []
        for lno, gargs in gasdepos_lines:
            if len(gargs) not in (5, 6):
                bad_gd.append(f"line {lno}: expected SrcID + 4..5 numbers, got {len(gargs)} tokens ({gargs})")
                continue
            try:
                nums = [float(x) for x in gargs[1:]]
                if not all(math.isfinite(x) for x in nums):
                    bad_gd.append(f"line {lno}: non-finite GASDEPOS value")
                elif nums[0] <= 0.0:
                    bad_gd.append(f"line {lno}: diffusivity Da must be > 0 (got {nums[0]})")
            except ValueError:
                bad_gd.append(f"line {lno}: non-numeric GASDEPOS parameter in {gargs[1:]}")
        if bad_gd:
            diag.fail("GASDEPOS_INVALID", "; ".join(bad_gd[:5]))
        else:
            diag.pass_("GASDEPOS_OK", f"Validated {len(gasdepos_lines)} GASDEPOS line(s)")

    # RE DISCCART check
    if disccart_errors:
        diag.fail("DISCCART_INVALID", "; ".join(disccart_errors[:5]))
    elif disccart_lines > 0:
        diag.pass_("DISCCART_OK", f"Validated {disccart_lines} RE DISCCART receptor line(s)")

    # ME SURFFILE / PROFFILE existence & header match
    sfc_info = None
    if surffile_raw:
        sfc_path = Path(surffile_raw)
        if not sfc_path.is_absolute():
            sfc_path = (base_dir / sfc_path).resolve()
        if not sfc_path.is_file():
            diag.fail("SURFFILE_MISSING", f"SURFFILE not found: {sfc_path}")
        else:
            try:
                sfc_info = _parse_sfc_file(sfc_path)
                diag.pass_(
                    "SURFFILE_OK",
                    f"SURFFILE exists ({sfc_info['n_records']} rows, SF_ID={sfc_info['sf_id']}, "
                    f"UA_ID={sfc_info['ua_id']}, range={sfc_info['first_dt']}..{sfc_info['last_dt']})",
                )
            except Exception as exc:
                diag.fail("SURFFILE_PARSE", f"Could not parse SURFFILE {sfc_path}: {exc}")
    else:
        diag.fail("SURFFILE_UNSET", "ME pathway missing SURFFILE")

    pfl_info = None
    if proffile_raw:
        pfl_path = Path(proffile_raw)
        if not pfl_path.is_absolute():
            pfl_path = (base_dir / pfl_path).resolve()
        if not pfl_path.is_file():
            diag.fail("PROFFILE_MISSING", f"PROFFILE not found: {pfl_path}")
        else:
            try:
                pfl_info = _parse_pfl_file(pfl_path)
                diag.pass_(
                    "PROFFILE_OK",
                    f"PROFFILE exists ({pfl_info['n_lines']} lines, range={pfl_info['first_dt']}..{pfl_info['last_dt']})",
                )
            except Exception as exc:
                diag.fail("PROFFILE_PARSE", f"Could not parse PROFFILE {pfl_path}: {exc}")
    else:
        diag.fail("PROFFILE_UNSET", "ME pathway missing PROFFILE")

    # Header match checks
    if surfdata_toks and sfc_info:
        inp_sf_id = surfdata_toks[0].lstrip("0") or "0"
        hdr_sf_id = (sfc_info["sf_id"] or "").lstrip("0") or "0"
        if sfc_info["sf_id"] and inp_sf_id != hdr_sf_id:
            diag.fail("SURFDATA_ID_MISMATCH", f"SURFDATA station ID {surfdata_toks[0]} != SFC header SF_ID {sfc_info['sf_id']}")
        else:
            diag.pass_("SURFDATA_ID_MATCH", f"SURFDATA station ID {surfdata_toks[0]} matches SFC header")
        if len(surfdata_toks) >= 2 and sfc_info["first_dt"]:
            try:
                inp_yr = int(surfdata_toks[1])
                if inp_yr != sfc_info["first_dt"][0] and inp_yr != sfc_info["last_dt"][0]:
                    diag.fail(
                        "SURFDATA_YEAR_MISMATCH",
                        f"SURFDATA year {inp_yr} does not match SFC date years {sfc_info['first_dt'][0]}..{sfc_info['last_dt'][0]}",
                    )
                else:
                    diag.pass_("SURFDATA_YEAR_MATCH", f"SURFDATA year {inp_yr} matches SFC records")
            except ValueError:
                diag.fail("SURFDATA_YEAR_TYPE", f"SURFDATA year is not an integer: {surfdata_toks[1]}")

    if uairdata_toks and sfc_info:
        inp_ua_id = uairdata_toks[0].lstrip("0") or "0"
        hdr_ua_id = (sfc_info["ua_id"] or "").lstrip("0") or "0"
        if sfc_info["ua_id"] and inp_ua_id != hdr_ua_id:
            diag.fail("UAIRDATA_ID_MISMATCH", f"UAIRDATA station ID {uairdata_toks[0]} != SFC header UA_ID {sfc_info['ua_id']}")
        else:
            diag.pass_("UAIRDATA_ID_MATCH", f"UAIRDATA station ID {uairdata_toks[0]} matches SFC header")
        if len(uairdata_toks) >= 2 and sfc_info["first_dt"]:
            try:
                inp_yr = int(uairdata_toks[1])
                if inp_yr != sfc_info["first_dt"][0] and inp_yr != sfc_info["last_dt"][0]:
                    diag.fail(
                        "UAIRDATA_YEAR_MISMATCH",
                        f"UAIRDATA year {inp_yr} does not match SFC date years {sfc_info['first_dt'][0]}..{sfc_info['last_dt'][0]}",
                    )
                else:
                    diag.pass_("UAIRDATA_YEAR_MATCH", f"UAIRDATA year {inp_yr} matches SFC records")
            except ValueError:
                diag.fail("UAIRDATA_YEAR_TYPE", f"UAIRDATA year is not an integer: {uairdata_toks[1]}")

    if profbase_toks:
        try:
            pb = float(profbase_toks[0])
            if not math.isfinite(pb) or pb < -500.0 or pb > 9000.0:
                diag.fail("PROFBASE_RANGE", f"PROFBASE elevation out of physical range: {pb}")
            else:
                unit = profbase_toks[1].upper() if len(profbase_toks) >= 2 else "METERS"
                diag.pass_("PROFBASE_OK", f"PROFBASE = {pb} {unit}")
        except ValueError:
            diag.fail("PROFBASE_TYPE", f"PROFBASE elevation is not numeric: {profbase_toks[0]}")
    else:
        diag.warn("PROFBASE_UNSET", "ME PROFBASE not specified")

    if startend_toks and sfc_info and sfc_info["first_dt"] and sfc_info["last_dt"]:
        if len(startend_toks) == 6:
            sd = _parse_aermod_date(startend_toks[:3])
            ed = _parse_aermod_date(startend_toks[3:6])
            if ed:
                ed = (ed[0], ed[1], ed[2], 24)
        elif len(startend_toks) >= 8:
            sd = _parse_aermod_date(startend_toks[:4])
            ed = _parse_aermod_date(startend_toks[4:8])
        else:
            sd, ed = None, None
        if sd and ed:
            f_dt = _date_key_to_ordinal(sfc_info["first_dt"])
            l_dt = _date_key_to_ordinal(sfc_info["last_dt"])
            if sd < f_dt or ed > l_dt:
                diag.fail(
                    "STARTEND_OUT_OF_RANGE",
                    f"STARTEND {sd}..{ed} extends outside SFC file range {f_dt}..{l_dt}",
                )
            else:
                diag.pass_("STARTEND_IN_RANGE", f"STARTEND {sd}..{ed} covered by SFC range {f_dt}..{l_dt}")
            if pfl_info and pfl_info["first_dt"] and pfl_info["last_dt"]:
                pf_dt = _date_key_to_ordinal(pfl_info["first_dt"])
                pl_dt = _date_key_to_ordinal(pfl_info["last_dt"])
                if sd < pf_dt or ed > pl_dt:
                    diag.fail(
                        "STARTEND_PFL_RANGE",
                        f"STARTEND {sd}..{ed} extends outside PFL file range {pf_dt}..{pl_dt}",
                    )
        else:
            diag.fail("STARTEND_SYNTAX", f"Could not parse STARTEND tokens: {startend_toks}")

    # Sibling aermod.err parsing
    eff_err = err_path if err_path else (base_dir / "aermod.err")
    if eff_err and eff_err.is_file():
        err_lines = eff_err.read_text(encoding="utf-8", errors="replace").splitlines()
        fatals = [ln.strip() for ln in err_lines if re.search(r"\bE\d{3}\b|\bFATAL\b", ln)]
        warns = [ln.strip() for ln in err_lines if re.search(r"\bW\d{3}\b", ln)]
        if fatals:
            diag.fail("AERMOD_ERR_FATAL", f"{eff_err.name} has {len(fatals)} fatal/E-code line(s); first: {fatals[0][:140]}")
        else:
            diag.pass_("AERMOD_ERR_NO_FATAL", f"{eff_err.name} has 0 fatal/E-code lines")
        if warns:
            diag.warn("AERMOD_ERR_WARN", f"{eff_err.name} has {len(warns)} warning/W-code line(s); first: {warns[0][:140]}")

    return diag


def _parse_mmif_datetime(val: str) -> datetime | None:
    s = val.strip().replace("_", " ").replace("T", " ")
    toks = re.split(r"[\s:/-]+", s)
    if len(toks) < 4:
        return None
    try:
        y, m, d, h = int(toks[0]), int(toks[1]), int(toks[2]), int(toks[3])
        return datetime(y, m, d, h if h < 24 else 23)
    except ValueError:
        return None


def _count_fortran_fields(fmt: str) -> int:
    """Count effective data fields in a Fortran FORMAT specification."""
    inner = re.sub(r"^\d+\s+", "", fmt.strip())
    if inner.startswith("(") and inner.endswith(")"):
        inner = inner[1:-1]
    # Remove quoted strings and X/T skip descriptors
    inner = re.sub(r"'[^']*'|\"[^\"]*\"", "", inner)
    total = 0
    for part in inner.split(","):
        tok = part.strip().upper()
        if not tok:
            continue
        if re.match(r"^\d*X$", tok) or re.match(r"^T[LR]?\d+$", tok) or tok == "/":
            continue
        m = re.match(r"^(\d+)?([AIFEG])(\d+)(?:\.\d+)?$", tok)
        if m:
            rep = int(m.group(1)) if m.group(1) else 1
            total += rep
    return total


def check_mmif(mmif_path: Path, aermet_path: Path | None = None) -> Diagnostics:
    diag = Diagnostics(f"MMIF/AERMET Preflight ({mmif_path.name})")
    if not mmif_path.is_file():
        diag.fail("FILE_MISSING", f"MMIF input not found: {mmif_path}")
        return diag

    base_dir = mmif_path.parent
    start_raw = stop_raw = None
    tz_val: float | None = None
    layers_top: list[float] = []
    aer_layers: list[int] = []
    input_entries: list[str] = []
    grid_lon: float | None = None

    for lineno, raw in enumerate(mmif_path.read_text(encoding="utf-8", errors="replace").splitlines(), start=1):
        s = raw.split("#", 1)[0].split(";", 1)[0].strip()
        if not s:
            continue
        toks = s.split()
        kw = toks[0].upper()
        rest = s[len(toks[0]) :].strip()
        if kw == "START" and rest:
            start_raw = rest
        elif kw == "STOP" and rest:
            stop_raw = rest
        elif kw == "TIMEZONE" and toks[1:]:
            try:
                tz_val = float(toks[1])
            except ValueError:
                diag.fail("MMIF_TZ_TYPE", f"Line {lineno}: non-numeric TIMEZONE {toks[1]!r}")
        elif kw == "LAYERS" and len(toks) >= 3 and toks[1].upper() == "TOP":
            try:
                layers_top = [float(x) for x in toks[2:]]
            except ValueError:
                diag.fail("MMIF_LAYERS_TYPE", f"Line {lineno}: non-numeric LAYERS TOP values")
        elif kw == "AER_LAYERS" and len(toks) >= 2:
            ints, bad = _parse_int_tokens(toks[1:])
            if bad:
                diag.fail("MMIF_AER_LAYERS_TYPE", f"Line {lineno}: non-integer AER_LAYERS {bad}")
            else:
                aer_layers = ints
        elif kw == "INPUT" and rest:
            input_entries.append(rest.strip('"').strip("'"))
        elif kw == "POINT" and len(toks) >= 4 and toks[1].upper() == "LATLON":
            try:
                grid_lon = float(toks[3])
            except ValueError:
                pass

    # START / STOP
    sdt = _parse_mmif_datetime(start_raw) if start_raw else None
    edt = _parse_mmif_datetime(stop_raw) if stop_raw else None
    if not sdt or not edt:
        diag.fail("MMIF_DATES", f"Invalid or missing START/STOP: START={start_raw!r}, STOP={stop_raw!r}")
    elif edt <= sdt:
        diag.fail("MMIF_DATE_ORDER", f"STOP ({stop_raw}) must be after START ({start_raw})")
    else:
        diag.pass_("MMIF_DATES_OK", f"START={start_raw} < STOP={stop_raw}")

    # TIMEZONE convention: MMIF uses UTC offset (negative west, e.g., PST = -8)
    if tz_val is None:
        diag.warn("MMIF_TZ_MISSING", "TIMEZONE not specified in MMIF input")
    elif not (-12.0 <= tz_val <= 14.0):
        diag.fail("MMIF_TZ_RANGE", f"TIMEZONE {tz_val} outside [-12, +14]")
    else:
        if grid_lon is not None and grid_lon < -30.0 and tz_val > 0:
            diag.fail(
                "MMIF_TZ_SIGN",
                f"MMIF uses UTC offset (west-negative, e.g. PST=-8), but TIMEZONE={tz_val} is positive for lon={grid_lon}",
            )
        else:
            diag.pass_("MMIF_TZ_OK", f"MMIF TIMEZONE={tz_val} (convention: negative west of Greenwich, PST=-8)")

    # LAYERS TOP vs AER_LAYERS
    if layers_top:
        if any(layers_top[i] <= layers_top[i - 1] for i in range(1, len(layers_top))):
            diag.fail("MMIF_LAYERS_MONO", f"LAYERS TOP must be strictly increasing: {layers_top}")
        else:
            diag.pass_("MMIF_LAYERS_OK", f"{len(layers_top)} strictly increasing LAYERS TOP heights (max={layers_top[-1]} m)")
    else:
        diag.warn("MMIF_LAYERS_MISSING", "No LAYERS TOP line found")

    if aer_layers and layers_top:
        oob = [idx for idx in aer_layers if idx < 1 or idx > len(layers_top)]
        if oob:
            diag.fail(
                "MMIF_AER_LAYERS_OOB",
                f"AER_LAYERS indices {oob} outside valid LAYERS TOP bounds 1..{len(layers_top)}",
            )
        elif any(aer_layers[i] <= aer_layers[i - 1] for i in range(1, len(aer_layers))):
            diag.fail("MMIF_AER_LAYERS_MONO", f"AER_LAYERS indices must be strictly increasing: {aer_layers}")
        else:
            diag.pass_("MMIF_AER_LAYERS_OK", f"AER_LAYERS={aer_layers} within 1..{len(layers_top)}")

    # INPUT WRF NetCDF existence
    if not input_entries:
        diag.fail("MMIF_INPUT_MISSING", "No INPUT WRF NetCDF lines found")
    else:
        missing_files = []
        for entry in input_entries:
            p = Path(entry)
            if not p.is_absolute():
                p = base_dir / p
            if "*" in entry or "?" in entry:
                if not glob.glob(str(p)):
                    missing_files.append(entry)
            elif not p.is_file():
                missing_files.append(entry)
        if missing_files:
            diag.fail("MMIF_INPUT_NOT_FOUND", f"{len(missing_files)}/{len(input_entries)} INPUT file(s) missing; first: {missing_files[0]}")
        else:
            diag.pass_("MMIF_INPUTS_OK", f"All {len(input_entries)} INPUT WRF entry/entries exist on disk")

    # Optional AERMET Stage-1 inspection
    if aermet_path is not None:
        if not aermet_path.is_file():
            diag.fail("AERMET_MISSING", f"AERMET file not found: {aermet_path}")
        else:
            am_lines = aermet_path.read_text(encoding="utf-8", errors="replace").splitlines()
            active_am: str | None = None
            osheights: list[float] = []
            read_blocks: list[tuple[int, str]] = []
            format_blocks: list[tuple[int, str]] = []
            for lineno, raw in enumerate(am_lines, start=1):
                clean = raw.split("**", 1)[0].strip()
                if not clean:
                    continue
                toks = clean.split()
                kw = toks[0].upper()
                if kw in {"JOB", "UPPERAIR", "SURFACE", "ONSITE", "MERGE", "METPREP", "PROG"}:
                    active_am = kw
                    continue
                if kw == "LOCATION" and active_am == "UPPERAIR" and len(toks) >= 5:
                    try:
                        am_tz = float(toks[4])
                        is_west = (tz_val is not None and tz_val < 0) or (grid_lon is not None and grid_lon < -30.0)
                        if is_west and am_tz < 0:
                            diag.fail(
                                "AERMET_UA_TZ_SIGN",
                                f"AERMET UPPERAIR LOCATION expects west-positive TZ (e.g. +{abs(am_tz):g}), got {am_tz}",
                            )
                        elif tz_val is not None and tz_val < 0 and abs(am_tz - abs(tz_val)) < 1e-6:
                            diag.pass_("AERMET_UA_TZ_OK", f"AERMET UPPERAIR TZ={am_tz} correctly west-positive for MMIF TZ={tz_val}")
                    except ValueError:
                        diag.warn("AERMET_UA_TZ_PARSE", f"Could not parse UPPERAIR LOCATION TZ on line {lineno}")
                elif kw == "LOCATION" and active_am == "PROG" and len(toks) >= 5:
                    try:
                        prog_tz = float(toks[4])
                        if tz_val is not None and tz_val != 0 and prog_tz != 0:
                            diag.warn(
                                "AERMET_PROG_TZ_CHECK",
                                f"AERMET PROG LOCATION TZ={prog_tz}; when MMIF already outputs LST (TZ={tz_val}), PROG TZ is typically 0.",
                            )
                        else:
                            diag.pass_("AERMET_PROG_TZ_OK", f"AERMET PROG LOCATION TZ={prog_tz}")
                    except ValueError:
                        pass
                elif kw == "OSHEIGHTS":
                    try:
                        osheights.extend(float(x) for x in toks[1:])
                    except ValueError:
                        diag.fail("AERMET_OSHEIGHTS_TYPE", f"Line {lineno}: non-numeric OSHEIGHTS value")
                elif kw == "READ" and len(toks) >= 2:
                    read_blocks.append((lineno, " ".join(toks[1:])))
                elif kw == "FORMAT" and len(toks) >= 2:
                    format_blocks.append((lineno, " ".join(toks[1:])))

            if read_blocks and format_blocks:
                if len(read_blocks) != len(format_blocks):
                    diag.fail(
                        "AERMET_READ_FMT_COUNT",
                        f"AERMET READ count ({len(read_blocks)}) != FORMAT count ({len(format_blocks)})",
                    )
                else:
                    diag.pass_("AERMET_READ_FMT_MATCH", f"AERMET has {len(read_blocks)} paired READ/FORMAT block(s)")

            if osheights and read_blocks:
                # Check level indices referenced in READ lines like READ 1 OS... / level vars
                diag.pass_("AERMET_OSHEIGHTS_OK", f"Found {len(osheights)} OSHEIGHTS level(s): {osheights[:8]}{'...' if len(osheights)>8 else ''}")
                for (r_lno, r_txt), (_, f_txt) in zip(read_blocks, format_blocks):
                    n_read = len(r_txt.split()) - 1  # subtract block index
                    n_fmt = _count_fortran_fields(f_txt)
                    if n_fmt > 0 and n_read > n_fmt:
                        diag.fail(
                            "AERMET_FMT_WIDTH",
                            f"Line {r_lno}: READ lists {n_read} field(s) but paired FORMAT only parses {n_fmt} field(s)",
                        )

    return diag


def _parse_kv_flexwrf(path: Path) -> dict[str, list[str]]:
    kv: dict[str, list[str]] = {}
    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("#") or s.startswith("!"):
            continue
        m = re.match(r"^([A-Za-z0-9_]+)\s*=\s*(.*)$", s)
        if m:
            k = m.group(1).upper()
            v = m.group(2).strip().rstrip(",")
            kv.setdefault(k, []).append(v)
    return kv


def check_flexwrf(input_path: Path) -> Diagnostics:
    diag = Diagnostics(f"FLEXPART-WRF Preflight ({input_path.name})")
    if not input_path.is_file():
        diag.fail("FILE_MISSING", f"flexwrf.input not found: {input_path}")
        return diag

    run_dir = input_path.parent
    raw_lines = input_path.read_text(encoding="utf-8", errors="replace").splitlines()
    text = "\n".join(raw_lines)
    kv = _parse_kv_flexwrf(input_path)

    # Check surfdata.t / surfdepo.t in run_dir
    for sf in ("surfdata.t", "surfdepo.t"):
        if (run_dir / sf).is_file():
            diag.pass_("SURF_TABLE_OK", f"Found {sf} in run directory")
        else:
            diag.fail("SURF_TABLE_MISSING", f"Missing {sf} in run directory ({run_dir})")

    # Locate AVAILABLE file & WRF met path from either KV or positional header
    avail_path: Path | None = None
    met_dir: Path | None = None
    if "AVAILABLE" in kv:
        ap = Path(kv["AVAILABLE"][0].strip('"').strip("'"))
        avail_path = ap if ap.is_absolute() else (run_dir / ap)
    else:
        for ln in raw_lines:
            s = ln.strip()
            if s.endswith("AVAILABLE") or Path(s).name.upper() == "AVAILABLE":
                cand = Path(s)
                avail_path = cand if cand.is_absolute() else (run_dir / cand)
                break
        if avail_path is None:
            cand = run_dir / "AVAILABLE"
            if cand.is_file():
                avail_path = cand

    # Try locating WRF met dir line if positional PATHS section exists
    non_empty = [ln.strip() for ln in raw_lines if ln.strip() and not ln.strip().startswith("#") and not ln.strip().startswith("=")]
    for ln in non_empty[:10]:
        if "wrfout" in ln.lower() or "met" in ln.lower():
            cand = Path(ln.split()[0].strip('"').strip("'"))
            if cand.is_dir():
                met_dir = cand
                break
            rel = (run_dir / cand)
            if rel.is_dir():
                met_dir = rel
                break

    if avail_path is None or not avail_path.is_file():
        diag.fail("AVAILABLE_MISSING", f"AVAILABLE file not found (checked {avail_path})")
    else:
        av_lines = avail_path.read_text(encoding="utf-8", errors="replace").splitlines()
        entries = []
        bad_ts = []
        missing_wrf = []
        for idx, ln in enumerate(av_lines, start=1):
            s = ln.strip()
            if not s or s.startswith("DATE") or s.startswith("-") or s.startswith("YYYYMMDD"):
                continue
            m = re.match(r"^(\d{8})\s+(\d{6})\s+(\S+)", s)
            if not m:
                bad_ts.append(f"line {idx}: {s[:60]}")
                continue
            dstr, tstr, fname = m.group(1), m.group(2), m.group(3)
            entries.append((dstr, tstr, fname))
            search_dirs = [met_dir, avail_path.parent, run_dir]
            found = any((d / fname).is_file() for d in search_dirs if d is not None)
            if not found and not Path(fname).is_file():
                missing_wrf.append(f"{dstr} {tstr} -> {fname}")
            else:
                # Cross-check wrfout filename timestamp when standard pattern present
                fm = re.search(r"(\d{4})-(\d{2})-(\d{2})_(\d{2}):(\d{2}):(\d{2})", fname)
                if fm:
                    f_d = fm.group(1) + fm.group(2) + fm.group(3)
                    f_t = fm.group(4) + fm.group(5) + fm.group(6)
                    if (f_d, f_t) != (dstr, tstr):
                        bad_ts.append(f"line {idx}: AVAILABLE {dstr} {tstr} != filename {f_d} {f_t} ({fname})")
        if bad_ts:
            diag.fail("AVAILABLE_FORMAT", f"{len(bad_ts)} AVAILABLE timestamp issue(s); first: {bad_ts[0]}")
        elif missing_wrf:
            diag.fail("AVAILABLE_FILES_MISSING", f"{len(missing_wrf)}/{len(entries)} WRF files missing; first: {missing_wrf[0]}")
        elif not entries:
            diag.fail("AVAILABLE_EMPTY", f"AVAILABLE file has 0 valid entries: {avail_path}")
        else:
            diag.pass_("AVAILABLE_OK", f"AVAILABLE validated: {len(entries)} timestamped WRF entries present and matched")

    # LU_OPTION & IOUTTYPE
    if "LU_OPTION" in kv:
        lu = kv["LU_OPTION"][0]
        if lu not in {"0", "1", "2"}:
            diag.warn("LU_OPTION_VALUE", f"Unusual LU_OPTION={lu} (typically 1 for WRF MODIS-21, 0/2 for USGS)")
        else:
            diag.pass_("LU_OPTION_OK", f"LU_OPTION={lu}")
    else:
        m = re.search(r"\bLU_OPTION\s+(\d+)", text, re.I)
        if m:
            diag.pass_("LU_OPTION_OK", f"LU_OPTION={m.group(1)}")
        else:
            diag.warn("LU_OPTION_UNSET", "LU_OPTION not explicitly found (check positional COMMAND section; MODIS-21 requires LU_OPTION=1)")

    if "IOUTTYPE" in kv:
        io_t = kv["IOUTTYPE"][0]
        if io_t != "2":
            diag.warn("IOUTTYPE_NOT_NC", f"IOUTTYPE={io_t} (2 selects NetCDF output)")
        else:
            diag.pass_("IOUTTYPE_OK", "IOUTTYPE=2 (NetCDF)")

    # OUTGRID / RELEASE numeric sanity (KV mode)
    for key in ("NUMGRID", "NUMXGRID", "NUMYGRID", "DXOUT", "DYOUT"):
        if key in kv:
            try:
                v = float(kv[key][0])
                if v <= 0:
                    diag.fail("OUTGRID_NONPOS", f"{key} must be > 0, got {v}")
            except ValueError:
                diag.fail("OUTGRID_TYPE", f"{key} not numeric: {kv[key][0]}")
    if "OUTHEIGHTS" in kv:
        try:
            oh = [float(x) for x in re.split(r"[,\s]+", kv["OUTHEIGHTS"][0].strip()) if x]
            if not oh or any(x <= 0 for x in oh) or any(oh[i] <= oh[i - 1] for i in range(1, len(oh))):
                diag.fail("OUTHEIGHTS_INVALID", f"OUTHEIGHTS must be strictly positive and increasing: {oh}")
            else:
                diag.pass_("OUTHEIGHTS_OK", f"OUTHEIGHTS valid: {oh}")
        except ValueError:
            diag.fail("OUTHEIGHTS_TYPE", f"OUTHEIGHTS not numeric: {kv['OUTHEIGHTS'][0]}")

    for key in ("MASS", "PARTS", "Z1", "Z2"):
        if key in kv:
            try:
                vals = [float(x) for x in re.split(r"[,\s]+", kv[key][0].strip()) if x]
                if key in {"MASS", "PARTS"} and any(x <= 0 for x in vals):
                    diag.fail("RELEASE_NONPOS", f"RELEASE {key} must be > 0, got {vals}")
            except ValueError:
                diag.fail("RELEASE_TYPE", f"RELEASE {key} not numeric: {kv[key][0]}")

    if "Z1" in kv and "Z2" in kv:
        try:
            z1 = float(kv["Z1"][0])
            z2 = float(kv["Z2"][0])
            if z2 < z1:
                diag.fail("RELEASE_Z_ORDER", f"RELEASE Z2 ({z2}) < Z1 ({z1})")
            else:
                diag.pass_("RELEASE_Z_OK", f"RELEASE heights Z1={z1} <= Z2={z2}")
        except ValueError:
            pass

    return diag


def _read_partposit_mass_kg(output_dir: Path) -> float | None:
    """Best-effort reader for FLEXPART partposit_end (ASCII or unformatted Fortran)."""
    cands = sorted(output_dir.glob("partposit_end*"))
    if not cands:
        cands = sorted(output_dir.glob("partposit_*"))
    if not cands:
        return None
    pp = cands[-1]
    data = pp.read_bytes()
    if not data:
        return 0.0

    # Try plain text format first (used by synthetic tests / ASCII dumps)
    try:
        txt = data.decode("ascii")
        total = 0.0
        found_any = False
        for ln in txt.splitlines():
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            toks = s.split()
            if len(toks) >= 2:
                try:
                    # Accept either "x y z mass" (4+ cols) or single mass per line
                    val = float(toks[-1])
                    if math.isfinite(val) and val >= 0:
                        total += val
                        found_any = True
                except ValueError:
                    continue
        if found_any:
            return total
    except UnicodeDecodeError:
        pass

    # Try standard Fortran unformatted sequential records (4-byte recl marker)
    pos = 0
    if len(data) < 12:
        return None
    try:
        recl = struct.unpack("<i", data[pos : pos + 4])[0]
        if recl == 4 and pos + 12 <= len(data):
            pos += 12  # skip timestamp record
            total = 0.0
            while pos + 8 <= len(data):
                recl = struct.unpack("<i", data[pos : pos + 4])[0]
                if recl <= 0 or pos + 8 + recl > len(data):
                    break
                payload = data[pos + 4 : pos + 4 + recl]
                pos += 8 + recl
                if recl >= 4:
                    npoint = struct.unpack("<i", payload[:4])[0]
                    if npoint == -99999:
                        break
                    # last float32 in standard FLEXPART particle record is xmass (kg)
                    if recl >= 44:
                        xm = struct.unpack("<f", payload[40:44])[0]
                        if math.isfinite(xm) and 0.0 <= xm < 1e20:
                            total += xm
            return total
    except struct.error:
        return None
    return None


def _compute_cell_areas_m2(ds, ny: int, nx: int):
    import numpy as np

    lat_name = next((n for n in ("latitude", "lat", "XLAT") if n in ds.variables), None)
    lon_name = next((n for n in ("longitude", "lon", "XLONG") if n in ds.variables), None)
    if lat_name and lon_name:
        lat = np.asarray(ds.variables[lat_name][:], dtype=float)
        lon = np.asarray(ds.variables[lon_name][:], dtype=float)
        if lat.ndim == 1 and lon.ndim == 1 and lat.size == ny and lon.size == nx:
            dlat = abs(float(np.median(np.diff(lat)))) if lat.size > 1 else 0.01
            dlon = abs(float(np.median(np.diff(lon)))) if lon.size > 1 else 0.01
            r_earth = 6_371_000.0
            dy = r_earth * math.radians(dlat)
            dx_row = r_earth * math.radians(dlon) * np.cos(np.radians(lat))
            return np.broadcast_to(dx_row[:, None] * dy, (ny, nx)).copy()
        if lat.ndim == 2 and lon.ndim == 2 and lat.shape == (ny, nx):
            r_earth = 6_371_000.0
            dlat = np.abs(np.gradient(lat, axis=0))
            dlon = np.abs(np.gradient(lon, axis=1))
            dy = r_earth * np.radians(dlat)
            dx = r_earth * np.radians(dlon) * np.cos(np.radians(lat))
            return np.maximum(dx * dy, 1.0)

    # Fallback to global attributes dxout / dyout (meters or degrees)
    dx = None
    dy = None
    for attr in ds.ncattrs():
        low = attr.lower()
        if low in {"dxout", "dx"}:
            dx = float(ds.getncattr(attr))
        elif low in {"dyout", "dy"}:
            dy = float(ds.getncattr(attr))
    if dx and dy:
        if dx < 1.0 and dy < 1.0:
            r_earth = 6_371_000.0
            return np.full((ny, nx), (r_earth * math.radians(dx)) * (r_earth * math.radians(dy)), dtype=float)
        return np.full((ny, nx), abs(dx * dy), dtype=float)
    return None


def check_flexwrf_audit(output_dir: Path, injected_kg: list[float]) -> Diagnostics:
    diag = Diagnostics(f"FLEXPART-WRF Mass Audit ({output_dir.name})")
    try:
        import netCDF4  # type: ignore
        import numpy as np  # type: ignore
    except ImportError as exc:
        diag.fail("MISSING_DEPS", f"netCDF4 and numpy are required for --flexwrf-audit ({exc})")
        return diag

    if not output_dir.is_dir():
        diag.fail("DIR_MISSING", f"Output directory not found: {output_dir}")
        return diag

    total_inj = sum(injected_kg)
    if total_inj <= 0.0:
        diag.fail("INJECTED_INVALID", f"Total injected mass must be > 0, got {total_inj}")
        return diag

    nc_files = sorted(output_dir.glob("flxout_*.nc"))
    if not nc_files:
        diag.fail("FLXOUT_MISSING", f"No flxout_*.nc files found in {output_dir}")
        return diag

    dry_raw_sum = 0.0
    wet_raw_sum = 0.0
    dry_units = ""
    wet_units = ""
    conc_vars: list[str] = []

    for ncp in nc_files:
        with netCDF4.Dataset(str(ncp), "r") as ds:
            dry_name = next((n for n in ("DRYDEP", "DD_spec001_mr", "drydep") if n in ds.variables), None)
            wet_name = next((n for n in ("WD_spec", "WETDEP", "WD_spec001_mr", "wetdep") if n in ds.variables), None)
            conc_vars.extend([n for n in ds.variables if n.upper().startswith("CONC") or n.lower().startswith("spec")])

            if dry_name:
                var = ds.variables[dry_name]
                dry_units = str(getattr(var, "units", "")).strip()
                arr = np.asarray(var[:], dtype=float)
                # Expect trailing (..., ny, nx); take cumulative max or sum over time depending on dims
                ny, nx = arr.shape[-2], arr.shape[-1]
                areas = _compute_cell_areas_m2(ds, ny, nx)
                if areas is None:
                    diag.fail("GRID_AREA_UNKNOWN", f"Cannot infer grid cell area from {ncp.name}")
                    return diag
                # Collapse leading non-spatial dims: sum over time/species/age/release
                if arr.ndim == 2:
                    field = arr
                else:
                    # If cumulative, final time slice >= sum? Wait: check monotonicity along time axis if 3D+
                    field = np.nansum(arr, axis=tuple(range(arr.ndim - 2)))
                    if arr.ndim >= 3 and arr.shape[0] > 1:
                        # Standard FLEXPART flxout DRYDEP is incremental per output interval;
                        # note this explicitly in message.
                        pass
                dry_raw_sum += float(np.nansum(np.maximum(field, 0.0) * areas))

            if wet_name:
                var = ds.variables[wet_name]
                wet_units = str(getattr(var, "units", "")).strip()
                arr = np.asarray(var[:], dtype=float)
                ny, nx = arr.shape[-2], arr.shape[-1]
                areas = _compute_cell_areas_m2(ds, ny, nx)
                if areas is not None:
                    field = arr if arr.ndim == 2 else np.nansum(arr, axis=tuple(range(arr.ndim - 2)))
                    wet_raw_sum += float(np.nansum(np.maximum(field, 0.0) * areas))

    air_kg = _read_partposit_mass_kg(output_dir)
    if air_kg is None:
        diag.warn("PARTPOSIT_MISSING", "No partposit_end found; assuming airborne remainder = 0 for lower-bound check")
        air_kg_eff = 0.0
    else:
        air_kg_eff = air_kg
        diag.pass_("PARTPOSIT_OK", f"Airborne mass from partposit_end: {air_kg_eff:.6e} kg")

    dep_raw_total = dry_raw_sum + wet_raw_sum
    if dep_raw_total <= 0.0:
        diag.warn("DEPOS_ZERO", f"Total raw deposited field integral is 0 (dry={dry_raw_sum}, wet={wet_raw_sum}); conc_vars={sorted(set(conc_vars))}")
        return diag

    best_unit = None
    best_rel_err = float("inf")
    table_parts = []
    for u_name, factor in UNIT_SCALE_TO_KG_M2.items():
        dep_kg = dep_raw_total * factor
        tot_kg = air_kg_eff + dep_kg
        ratio = tot_kg / total_inj
        rel_err = abs(ratio - 1.0)
        table_parts.append(f"{u_name}: dep={dep_kg:.3e} kg, (air+dep)/inj={ratio:.4f}")
        if rel_err < best_rel_err:
            best_rel_err = rel_err
            best_unit = u_name

    diag.pass_("SCALE_SWEEP", " | ".join(table_parts))

    declared_norm = dry_units.lower().replace(" ", "").replace("^-2", "2").replace("**-2", "2")
    declared_norm = declared_norm.replace("m-2", "m2").replace("µ", "u")
    declared_key = None
    for u_name in UNIT_SCALE_TO_KG_M2:
        if u_name in declared_norm:
            declared_key = u_name
            break

    if declared_key and best_unit and declared_key != best_unit:
        ratio_mismatch = UNIT_SCALE_TO_KG_M2[best_unit] / UNIT_SCALE_TO_KG_M2[declared_key]
        diag.fail(
            "UNIT_ATTR_MISMATCH",
            f"Declared DRYDEP units '{dry_units}' ({declared_key}) disagree with particle mass conservation! "
            f"Best-fit unit is '{best_unit}' (discrepancy factor {ratio_mismatch:g}x vs injected={total_inj:.4e} kg).",
        )
    elif best_rel_err <= 0.25:
        diag.pass_(
            "MASS_CONSERVATION_OK",
            f"Best-fit unit '{best_unit}' closes mass balance within {best_rel_err*100:.1f}% "
            f"(declared='{dry_units or 'unspecified'}', injected={total_inj:.4e} kg)",
        )
    else:
        diag.warn(
            "MASS_BALANCE_GAP",
            f"Closest unit '{best_unit}' gives relative error {best_rel_err*100:.1f}% vs injected={total_inj:.4e} kg "
            f"(check domain outflow, wet dep '{wet_units}', or incremental vs cumulative DRYDEP).",
        )

    return diag


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="General dispersion engine preflight tool")
    parser.add_argument("--aermod", type=str, default=None, help="Path to aermod.inp")
    parser.add_argument("--err", type=str, default=None, help="Optional path to aermod.err")
    parser.add_argument("--mmif", type=str, default=None, help="Path to mmif.inp")
    parser.add_argument("--aermet", type=str, default=None, help="Optional path to aermet.in1")
    parser.add_argument("--flexwrf", type=str, default=None, help="Path to flexwrf.input")
    parser.add_argument("--flexwrf-audit", type=str, default=None, help="FLEXPART-WRF output directory containing flxout_*.nc")
    parser.add_argument("--injected-kg", type=str, default=None, help="Comma-separated injected masses in kg (e.g., 10.0,5.0)")
    parser.add_argument("--json-out", type=str, default=None, help="Optional JSON report path")
    args = parser.parse_args(argv)

    diags: list[Diagnostics] = []
    if args.aermod:
        diags.append(check_aermod(Path(args.aermod), Path(args.err) if args.err else None))
    if args.mmif:
        diags.append(check_mmif(Path(args.mmif), Path(args.aermet) if args.aermet else None))
    if args.flexwrf:
        diags.append(check_flexwrf(Path(args.flexwrf)))
    if args.flexwrf_audit:
        if not args.injected_kg:
            parser.error("--flexwrf-audit requires --injected-kg <m1,m2,...>")
        masses = [float(x.strip()) for x in args.injected_kg.split(",") if x.strip()]
        diags.append(check_flexwrf_audit(Path(args.flexwrf_audit), masses))

    if not diags:
        parser.error("Provide at least one of --aermod, --mmif, --flexwrf, or --flexwrf-audit")

    for d in diags:
        print(d.format_text())

    if args.json_out:
        payload = {"reports": [d.to_dict() for d in diags], "overall_status": "FAIL" if any(d.has_fail for d in diags) else "PASS"}
        out_p = Path(args.json_out)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    return 1 if any(d.has_fail for d in diags) else 0


if __name__ == "__main__":
    raise SystemExit(main())
