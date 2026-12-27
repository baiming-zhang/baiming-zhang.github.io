#!/usr/bin/env python3
"""General physics, contract, mass-balance, and user-parameterized probe tool.

Strictly domain-general self-check primitives. Contains no benchmark task IDs,
no hardcoded perturbation factors, no verifier thresholds, and no target data.

Modes:
  - ``--script <solve.py> [--require-time-loop]``
      Checks UTF-8 without BOM, Python AST syntax, and (optionally) detects
      an explicit time-stepping loop.
  - ``--contract <output_contract.json> --outputs <dir> [--ids-ref <file>]``
      Verifies declared files exist, have required columns, exact string ID
      set equality (when reference IDs are supplied), finite numerics, and
      non-negativity on non-coordinate fields.
  - ``--mass-balance <json_or_csv> [--released <float>]``
      Summarizes non-negativity, finiteness, component totals, and (when a
      released total or budget fields exist) relative mass closure error.
  - ``--perturb-run <solve.py> --input-dir <dir> [--config <cfg.json>]``
      ``[--scale-col <col> --factor <float>] [--set <key=val> ...]``
      ``[--out-arg <flag>] [--timeout <sec>]``
      Copies inputs into clean temporary directories, runs the baseline and
      the user-specified perturbation, and reports exit code, runtime,
      min/max values, and numeric ratios versus baseline.
"""
from __future__ import annotations

import argparse
import ast
import csv
import json
import math
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

TIME_VAR_NAMES = {
    "t", "it", "istep", "step", "nstep", "nt", "dt", "time", "time_s",
    "hour", "ihour", "hr", "idx_t", "t_idx", "k_t", "day", "ts",
}

SIGNED_COL_HINTS = {
    "lon", "longitude", "lat", "latitude", "x", "y", "z", "x_m", "y_m", "z_m",
    "elev", "elevation", "elev_m", "z_flag_m", "sigma_m", "arc_km",
    "bias", "diff", "error", "residual", "u", "v", "w", "dx", "dy", "dz",
    "temp", "t_c", "temperature", "hflx", "hflux", "heat_flux", "l", "mol",
    "obukhov", "monin_obukhov", "log_error", "signed", "delta", "anomaly",
    "corr", "r2", "slope", "intercept", "hour", "hour_idx", "time", "time_s",
    "time_code", "year", "month", "day", "jday", "istep", "step",
    "receptor_index", "wd", "wd_ref", "wind_dir", "wind_from_deg",
    "wind_to_deg", "wdir",
}

ID_COL_CANDIDATES = (
    "station_id", "receptor_id", "facility_id", "source_id", "stack_id",
    "probe_id", "sensor_id", "id",
)


def _utf8_no_bom_check(path: Path) -> tuple[bool, str]:
    raw = path.read_bytes()
    if raw.startswith(b"\xef\xbb\xbf"):
        return False, "File contains a UTF-8 BOM (save as plain UTF-8)"
    try:
        raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        return False, f"File is not valid UTF-8: {exc}"
    return True, "UTF-8 without BOM OK"


def _detect_time_loop(tree: ast.AST) -> tuple[bool, str]:
    for node in ast.walk(tree):
        if isinstance(node, ast.For):
            if isinstance(node.target, ast.Name) and node.target.id.lower() in TIME_VAR_NAMES:
                return True, f"Detected time loop variable '{node.target.id}' at line {node.lineno}"
            if isinstance(node.target, ast.Tuple):
                for elt in node.target.elts:
                    if isinstance(elt, ast.Name) and elt.id.lower() in TIME_VAR_NAMES:
                        return True, f"Detected time loop variable '{elt.id}' at line {node.lineno}"
            src = ast.unparse(node.iter).lower() if hasattr(ast, "unparse") else ""
            if any(tok in src for tok in ("n_steps", "nsteps", "nt", "t_end", "time_s", "t_out", "hours")):
                return True, f"Detected time-like loop iterable at line {node.lineno}"
        elif isinstance(node, ast.While):
            cond = ast.unparse(node.test).lower() if hasattr(ast, "unparse") else ""
            if any(name in cond for name in TIME_VAR_NAMES):
                return True, f"Detected time-stepping while loop at line {node.lineno}"
    return False, "No obvious time-stepping loop detected"


def check_script(path: Path, require_time_loop: bool = False) -> tuple[bool, list[str]]:
    msgs: list[str] = []
    ok = True
    if not path.is_file():
        return False, [f"[FAIL] Script not found: {path}"]

    utf_ok, utf_msg = _utf8_no_bom_check(path)
    msgs.append(f"[{'PASS' if utf_ok else 'FAIL'}] {utf_msg}")
    ok = ok and utf_ok

    text = path.read_text(encoding="utf-8", errors="replace")
    try:
        tree = ast.parse(text, filename=str(path))
        msgs.append(f"[PASS] Python AST syntax OK ({len(text.splitlines())} lines)")
    except SyntaxError as exc:
        msgs.append(f"[FAIL] SyntaxError at line {exc.lineno}: {exc.msg}")
        return False, msgs

    if require_time_loop:
        tl_ok, tl_msg = _detect_time_loop(tree)
        msgs.append(f"[{'PASS' if tl_ok else 'FAIL'}] {tl_msg}")
        ok = ok and tl_ok
    return ok, msgs


def _is_signed_col(name: str) -> bool:
    low = name.strip().lower()
    if low in SIGNED_COL_HINTS:
        return True
    if any(low.endswith(suf) for suf in ("_x", "_y", "_z", "_lat", "_lon", "_deg", "_err", "_bias")):
        return True
    return False


def _read_csv_table(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        cols = [c.strip() for c in (reader.fieldnames or [])]
        rows = [{(k.strip() if k else ""): (v.strip() if v is not None else "") for k, v in r.items()} for r in reader]
    return cols, rows


def _extract_id_set(path: Path) -> set[str]:
    if not path.is_file():
        return set()
    if path.suffix.lower() == ".json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        if isinstance(obj, list):
            return {str(x) for x in obj}
        if isinstance(obj, dict):
            for k in ("ids", "station_ids", "receptor_ids", "facility_ids", "items"):
                if isinstance(obj.get(k), list):
                    return {str(x) for x in obj[k]}
            return {str(k) for k in obj.keys()}
        return set()
    cols, rows = _read_csv_table(path)
    id_col = next((c for c in cols if c.lower() in ID_COL_CANDIDATES), None)
    if id_col is None and cols:
        id_col = cols[0]
    if id_col is None:
        return set()
    return {(r.get(id_col) or "").strip() for r in rows if (r.get(id_col) or "").strip()}


def _check_numeric_array(name: str, vals: list[float], allow_negative: bool) -> list[str]:
    errs: list[str] = []
    if not vals:
        return errs
    if any(not math.isfinite(v) for v in vals):
        errs.append(f"non-finite values in '{name}'")
        return errs
    if not allow_negative:
        vmin = min(vals)
        vmax = max(vals)
        tol = 1e-9 * max(abs(vmax), 1.0)
        if vmin < -tol:
            errs.append(f"negative value in '{name}': min={vmin:.6g}, max={vmax:.6g}")
    return errs


def _check_csv_file(path: Path, required_cols: list[str], ids_ref: set[str]) -> tuple[bool, list[str]]:
    msgs: list[str] = []
    ok = True
    cols, rows = _read_csv_table(path)
    if not cols:
        return False, [f"[FAIL] {path.name}: empty header"]
    missing = [c for c in required_cols if c not in cols]
    if missing:
        ok = False
        msgs.append(f"[FAIL] {path.name}: missing columns {missing} (found {cols})")
    if not rows:
        ok = False
        msgs.append(f"[FAIL] {path.name}: 0 data rows")
        return ok, msgs

    if ids_ref:
        id_col = next((c for c in cols if c.lower() in ID_COL_CANDIDATES), None)
        if id_col:
            got = {(r.get(id_col) or "").strip() for r in rows if (r.get(id_col) or "").strip()}
            if got != ids_ref:
                ok = False
                msgs.append(
                    f"[FAIL] {path.name}: ID set mismatch on '{id_col}' "
                    f"(missing={sorted(ids_ref - got)[:5]}, extra={sorted(got - ids_ref)[:5]})"
                )
            else:
                msgs.append(f"[PASS] {path.name}: ID set matches reference ({len(got)} unique)")

    for col in cols:
        if col.lower() in ID_COL_CANDIDATES or col.lower() in {"name", "label", "unit", "units", "status", "notes"}:
            continue
        vals: list[float] = []
        parseable = 0
        for r in rows:
            s = (r.get(col) or "").strip()
            if not s or s.lower() in {"nan", "inf", "-inf"}:
                if s.lower() in {"inf", "-inf"}:
                    ok = False
                    msgs.append(f"[FAIL] {path.name}: infinite value in '{col}'")
                continue
            try:
                vals.append(float(s))
                parseable += 1
            except ValueError:
                continue
        if parseable == 0:
            continue
        errs = _check_numeric_array(f"{path.name}:{col}", vals, allow_negative=_is_signed_col(col))
        if errs:
            ok = False
            for e in errs:
                msgs.append(f"[FAIL] {e}")
    if ok:
        msgs.append(f"[PASS] {path.name}: {len(rows)} rows, columns & numerics OK")
    return ok, msgs


def _check_json_file(path: Path, required_keys: list[str]) -> tuple[bool, list[str]]:
    msgs: list[str] = []
    ok = True
    try:
        obj = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return False, [f"[FAIL] {path.name}: invalid JSON ({exc})"]

    if isinstance(obj, dict):
        missing = [k for k in required_keys if k not in obj]
        if missing:
            ok = False
            msgs.append(f"[FAIL] {path.name}: missing keys {missing}")
        bad_num: list[str] = []

        def _walk(node: Any, prefix: str) -> None:
            if isinstance(node, bool):
                return
            if isinstance(node, (int, float)):
                if not math.isfinite(float(node)):
                    bad_num.append(f"{prefix}={node}")
            elif isinstance(node, dict):
                for k, v in node.items():
                    _walk(v, f"{prefix}.{k}" if prefix else str(k))
            elif isinstance(node, list):
                for i, v in enumerate(node[:500]):
                    _walk(v, f"{prefix}[{i}]")

        _walk(obj, "")
        if bad_num:
            ok = False
            msgs.append(f"[FAIL] {path.name}: non-finite values {bad_num[:5]}")
    if ok:
        msgs.append(f"[PASS] {path.name}: valid JSON & finite numerics OK")
    return ok, msgs


def _check_npz_file(path: Path, required_keys: list[str]) -> tuple[bool, list[str]]:
    try:
        import numpy as np  # type: ignore
    except ImportError:
        return True, [f"[WARN] {path.name}: numpy unavailable, skipping NPZ internals"]
    msgs: list[str] = []
    ok = True
    try:
        with np.load(str(path), allow_pickle=False) as data:
            keys = list(data.files)
            missing = [k for k in required_keys if k not in keys]
            if missing:
                ok = False
                msgs.append(f"[FAIL] {path.name}: missing arrays {missing} (found {keys})")
            for k in keys:
                arr = np.asarray(data[k])
                if not np.issubdtype(arr.dtype, np.number):
                    continue
                if not np.all(np.isfinite(arr)):
                    ok = False
                    msgs.append(f"[FAIL] {path.name}[{k}]: contains NaN/Inf")
                    continue
                if not _is_signed_col(k) and arr.size > 0:
                    vmin = float(arr.min())
                    vmax = float(arr.max())
                    if vmin < -1e-9 * max(abs(vmax), 1.0):
                        ok = False
                        msgs.append(f"[FAIL] {path.name}[{k}]: negative values min={vmin:.4g}, max={vmax:.4g}")
    except Exception as exc:
        return False, [f"[FAIL] {path.name}: failed to read NPZ ({exc})"]
    if ok:
        msgs.append(f"[PASS] {path.name}: NPZ arrays finite & non-negative OK")
    return ok, msgs


def check_contract(contract_path: Path, outputs_dir: Path, ids_ref_path: Path | None) -> tuple[bool, list[str]]:
    if not contract_path.is_file():
        return False, [f"[FAIL] Contract file not found: {contract_path}"]
    if not outputs_dir.is_dir():
        return False, [f"[FAIL] Outputs directory not found: {outputs_dir}"]
    contract = json.loads(contract_path.read_text(encoding="utf-8"))
    ids_ref = _extract_id_set(ids_ref_path) if ids_ref_path else set()

    def _extract_fields(spec: Any) -> list[str]:
        if not isinstance(spec, dict):
            return []
        raw = spec.get("columns") or spec.get("keys") or spec.get("required_columns") or []
        if isinstance(raw, dict):
            return [str(k) for k in raw.keys()]
        if isinstance(raw, list):
            out: list[str] = []
            for x in raw:
                if isinstance(x, dict) and (x.get("name") or x.get("column")):
                    out.append(str(x.get("name") or x.get("column")))
                else:
                    out.append(str(x))
            return out
        return []

    entries: list[tuple[str, list[str]]] = []
    raw_files = contract.get("files") or contract.get("required_files") or contract.get("outputs") or []
    if isinstance(raw_files, dict):
        for name, spec in raw_files.items():
            entries.append((str(name), _extract_fields(spec)))
    elif isinstance(raw_files, list):
        for item in raw_files:
            if isinstance(item, str):
                entries.append((item, []))
            elif isinstance(item, dict):
                fname = item.get("path") or item.get("filename") or item.get("name")
                if not fname:
                    continue
                entries.append((str(fname), _extract_fields(item)))

    if not entries:
        return True, ["[WARN] Contract lists no explicit files to validate"]

    ok = True
    msgs: list[str] = []
    for rel_name, req_fields in entries:
        fp = outputs_dir / rel_name
        if not fp.is_file():
            # Fallback: check outputs_dir parent in case script writes to workspace root
            alt = outputs_dir.parent / rel_name
            if alt.is_file():
                fp = alt
            else:
                ok = False
                msgs.append(f"[FAIL] Missing declared output: {rel_name}")
                continue
        suf = fp.suffix.lower()
        if suf == ".csv":
            fok, fmsgs = _check_csv_file(fp, req_fields, ids_ref)
        elif suf == ".json":
            fok, fmsgs = _check_json_file(fp, req_fields)
        elif suf == ".npz":
            fok, fmsgs = _check_npz_file(fp, req_fields)
        else:
            sz = fp.stat().st_size
            fok = sz > 0
            fmsgs = [f"[{'PASS' if fok else 'FAIL'}] {fp.name}: size={sz} bytes"]
        ok = ok and fok
        msgs.extend(fmsgs)
    return ok, msgs


def check_mass_balance(path: Path, released_override: float | None = None) -> tuple[bool, list[str]]:
    if not path.is_file():
        return False, [f"[FAIL] File not found: {path}"]
    msgs: list[str] = []
    ok = True
    suf = path.suffix.lower()

    if suf == ".json":
        obj = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(obj, dict):
            return False, [f"[FAIL] Expected JSON object in {path.name}"]
        nums: dict[str, float] = {}
        for k, v in obj.items():
            if isinstance(v, (int, float)) and not isinstance(v, bool):
                fv = float(v)
                if not math.isfinite(fv):
                    ok = False
                    msgs.append(f"[FAIL] Non-finite field '{k}': {v}")
                    continue
                nums[k] = fv
        rel_val = released_override
        if rel_val is None:
            for k in sorted(nums):
                kl = k.lower()
                if any(tok in kl for tok in ("released", "injected", "total_in", "input_mass")):
                    rel_val = nums[k]
                    break
        comp_sum = 0.0
        comp_keys: list[str] = []
        for k, v in nums.items():
            kl = k.lower()
            if any(tok in kl for tok in ("rel_mass_error", "rel_err", "ratio", "released", "injected", "total_in")):
                continue
            if any(tok in kl for tok in ("mass", "air", "dep", "decay", "escap", "outflow", "remain")):
                comp_sum += v
                comp_keys.append(k)
                if v < -1e-9 * max(abs(rel_val or 1.0), 1.0):
                    ok = False
                    msgs.append(f"[FAIL] Negative mass component '{k}' = {v:.6g}")
        msgs.append(f"[INFO] Components ({len(comp_keys)}): {comp_keys}, sum={comp_sum:.6g}")
        if rel_val is not None and rel_val > 0:
            rel_err = abs(comp_sum - rel_val) / rel_val
            msgs.append(f"[INFO] Released={rel_val:.6g}, closure_rel_err={rel_err:.4e}")
        return ok, msgs

    if suf == ".csv":
        cols, rows = _read_csv_table(path)
        if not rows:
            return False, [f"[FAIL] {path.name}: no data rows"]
        for col in cols:
            if col.lower() in ID_COL_CANDIDATES or _is_signed_col(col):
                continue
            vals: list[float] = []
            for r in rows:
                s = (r.get(col) or "").strip()
                if not s:
                    continue
                try:
                    fv = float(s)
                except ValueError:
                    continue
                if not math.isfinite(fv):
                    ok = False
                    msgs.append(f"[FAIL] Non-finite value in '{col}'")
                else:
                    vals.append(fv)
            if vals:
                vmin, vmax, vsum = min(vals), max(vals), sum(vals)
                if vmin < -1e-9 * max(abs(vmax), 1.0):
                    ok = False
                    msgs.append(f"[FAIL] Negative value in '{col}': min={vmin:.6g}")
                msgs.append(f"[INFO] {col}: n={len(vals)}, min={vmin:.6g}, max={vmax:.6g}, sum={vsum:.6g}")
        return ok, msgs

    return False, [f"[FAIL] Unsupported file type for --mass-balance: {path.suffix}"]


def _parse_kv_assignments(items: list[str]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for item in items:
        if "=" not in item:
            raise ValueError(f"Expected key=value for --set, got {item!r}")
        k, raw = item.split("=", 1)
        k = k.strip()
        raw = raw.strip()
        try:
            out[k] = json.loads(raw)
        except json.JSONDecodeError:
            out[k] = raw
    return out


def _set_nested_key(cfg: dict[str, Any], dotted_key: str, value: Any) -> None:
    parts = dotted_key.split(".")
    cur = cfg
    for part in parts[:-1]:
        if part not in cur or not isinstance(cur[part], dict):
            cur[part] = {}
        cur = cur[part]
    cur[parts[-1]] = value


def _scale_csv_column(csv_path: Path, col_name: str, factor: float) -> int:
    cols, rows = _read_csv_table(csv_path)
    if col_name not in cols:
        return 0
    changed = 0
    for r in rows:
        raw = (r.get(col_name) or "").strip()
        if not raw:
            continue
        try:
            val = float(raw)
        except ValueError:
            continue
        if math.isfinite(val):
            r[col_name] = f"{val * factor:.12g}"
            changed += 1
    if changed > 0:
        with csv_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=cols)
            writer.writeheader()
            writer.writerows(rows)
    return changed


def _summarize_outputs(out_dir: Path) -> dict[str, dict[str, float]]:
    summary: dict[str, dict[str, float]] = {}
    for fp in sorted(out_dir.rglob("*")):
        if not fp.is_file():
            continue
        rel = str(fp.relative_to(out_dir))
        if fp.suffix.lower() == ".csv":
            cols, rows = _read_csv_table(fp)
            for col in cols:
                if col.lower() in ID_COL_CANDIDATES or _is_signed_col(col):
                    continue
                vals: list[float] = []
                for r in rows:
                    s = (r.get(col) or "").strip()
                    try:
                        fv = float(s)
                        if math.isfinite(fv):
                            vals.append(fv)
                    except ValueError:
                        continue
                if vals:
                    summary[f"{rel}:{col}"] = {
                        "min": min(vals),
                        "max": max(vals),
                        "mean": sum(vals) / len(vals),
                    }
        elif fp.suffix.lower() == ".json":
            try:
                obj = json.loads(fp.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError):
                continue
            if isinstance(obj, dict):
                for k, v in obj.items():
                    if isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v)):
                        summary[f"{rel}:{k}"] = {"min": float(v), "max": float(v), "mean": float(v)}
        elif fp.suffix.lower() == ".npz":
            try:
                import numpy as np  # type: ignore
                with np.load(str(fp), allow_pickle=False) as d:
                    for k in d.files:
                        arr = np.asarray(d[k])
                        if np.issubdtype(arr.dtype, np.number) and arr.size > 0 and np.all(np.isfinite(arr)):
                            summary[f"{rel}:{k}"] = {
                                "min": float(arr.min()),
                                "max": float(arr.max()),
                                "mean": float(arr.mean()),
                            }
            except Exception:
                continue
    return summary


def _run_solver(
    script: Path,
    in_dir: Path | None,
    cfg_path: Path | None,
    out_dir: Path,
    timeout_s: int,
) -> tuple[int, float, str]:
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, str(script.resolve())]
    if cfg_path is not None:
        cmd.extend(["--config", str(cfg_path.resolve())])
    elif in_dir is not None:
        cmd.extend(["--input-dir", str(in_dir.resolve())])
    cmd.extend(["--out", str(out_dir.resolve())])
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=timeout_s,
            check=False,
        )
        dt = time.perf_counter() - t0
        tail = (proc.stdout or "").strip()[-400:]
        return proc.returncode, dt, tail
    except subprocess.TimeoutExpired:
        return -1, time.perf_counter() - t0, f"TIMEOUT after {timeout_s}s"


def run_perturb_probe(
    script: Path,
    input_dir: Path | None,
    config_path: Path | None,
    scale_col: str | None,
    factor: float | None,
    kv_overrides: dict[str, Any],
    timeout_s: int,
) -> tuple[bool, list[str]]:
    if not script.is_file():
        return False, [f"[FAIL] Solver script not found: {script}"]
    if input_dir is None and config_path is None:
        return False, ["[FAIL] --perturb-run requires either --input-dir or --config"]

    msgs: list[str] = []
    ok = True
    with tempfile.TemporaryDirectory(prefix="pb_perturb_") as td:
        root = Path(td)
        base_out = root / "out_base"
        pert_out = root / "out_pert"

        if config_path is not None:
            if not config_path.is_file():
                return False, [f"[FAIL] Config not found: {config_path}"]
            base_cfg = root / "base_cfg.json"
            pert_cfg = root / "pert_cfg.json"
            cfg_obj = json.loads(config_path.read_text(encoding="utf-8"))
            base_cfg.write_text(json.dumps(cfg_obj, indent=2), encoding="utf-8")

            pert_obj = json.loads(json.dumps(cfg_obj))
            for k, v in kv_overrides.items():
                _set_nested_key(pert_obj, k, v)
            pert_cfg.write_text(json.dumps(pert_obj, indent=2), encoding="utf-8")

            rc_b, dt_b, tail_b = _run_solver(script, None, base_cfg, base_out, timeout_s)
            rc_p, dt_p, tail_p = _run_solver(script, None, pert_cfg, pert_out, timeout_s)
        else:
            assert input_dir is not None
            if not input_dir.is_dir():
                return False, [f"[FAIL] Input directory not found: {input_dir}"]
            base_in = root / "in_base"
            pert_in = root / "in_pert"
            shutil.copytree(input_dir, base_in)
            shutil.copytree(input_dir, pert_in)

            touched = 0
            if scale_col and factor is not None:
                for csv_fp in sorted(pert_in.rglob("*.csv")):
                    touched += _scale_csv_column(csv_fp, scale_col, factor)
                msgs.append(f"[INFO] Scaled column '{scale_col}' by factor={factor:g} across {touched} cell(s)")
            for k, v in kv_overrides.items():
                for json_fp in sorted(pert_in.rglob("*.json")):
                    try:
                        obj = json.loads(json_fp.read_text(encoding="utf-8"))
                    except (OSError, json.JSONDecodeError):
                        continue
                    if isinstance(obj, dict) and k.split(".")[0] in obj:
                        _set_nested_key(obj, k, v)
                        json_fp.write_text(json.dumps(obj, indent=2), encoding="utf-8")
                        touched += 1
            if touched == 0 and (scale_col or kv_overrides):
                msgs.append("[WARN] No matching CSV column or JSON key found for requested perturbation")

            rc_b, dt_b, tail_b = _run_solver(script, base_in, None, base_out, timeout_s)
            rc_p, dt_p, tail_p = _run_solver(script, pert_in, None, pert_out, timeout_s)

        msgs.append(f"[{'PASS' if rc_b == 0 else 'FAIL'}] Baseline: rc={rc_b}, time={dt_b:.2f}s")
        if rc_b != 0:
            ok = False
            msgs.append(f"[INFO] Baseline output tail: {tail_b}")
        msgs.append(f"[{'PASS' if rc_p == 0 else 'FAIL'}] Perturbed: rc={rc_p}, time={dt_p:.2f}s")
        if rc_p != 0:
            ok = False
            msgs.append(f"[INFO] Perturbed output tail: {tail_p}")

        if rc_b == 0 and rc_p == 0:
            sum_b = _summarize_outputs(base_out)
            sum_p = _summarize_outputs(pert_out)
            for key in sorted(set(sum_b.keys()) & set(sum_p.keys())):
                sb, sp = sum_b[key], sum_p[key]
                ratio = (sp["mean"] / sb["mean"]) if abs(sb["mean"]) > 1e-12 else float("nan")
                ratio_txt = f"{ratio:.4g}" if math.isfinite(ratio) else "n/a"
                msgs.append(
                    f"[INFO] {key}: base[min={sb['min']:.4g}, mean={sb['mean']:.4g}, max={sb['max']:.4g}] "
                    f"| pert[min={sp['min']:.4g}, mean={sp['mean']:.4g}, max={sp['max']:.4g}] "
                    f"| mean_ratio={ratio_txt}"
                )
    return ok, msgs


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="General physics, contract, mass-balance, and perturbation checker"
    )
    parser.add_argument("--script", type=str, default=None, help="Python solver script to check")
    parser.add_argument("--require-time-loop", action="store_true", help="Require explicit time-stepping loop")
    parser.add_argument("--contract", type=str, default=None, help="Path to output_contract.json")
    parser.add_argument("--outputs", type=str, default=None, help="Directory holding generated outputs")
    parser.add_argument("--ids-ref", type=str, default=None, help="Optional reference CSV/JSON for exact ID check")
    parser.add_argument("--mass-balance", type=str, default=None, help="JSON or CSV file to inspect for mass closure")
    parser.add_argument("--released", type=float, default=None, help="Optional known released mass for closure check")
    parser.add_argument("--perturb-run", type=str, default=None, help="Solver script for user-parameterized perturbation test")
    parser.add_argument("--input-dir", type=str, default=None, help="Input directory for --perturb-run")
    parser.add_argument("--config", type=str, default=None, help="JSON config file for --perturb-run")
    parser.add_argument("--scale-col", type=str, default=None, help="CSV column name to scale in --perturb-run")
    parser.add_argument("--factor", type=float, default=None, help="Multiplier for --scale-col")
    parser.add_argument("--set", dest="set_items", action="append", default=[], help="key=value override for JSON config")
    parser.add_argument("--timeout", type=int, default=45, help="Per-run timeout in seconds")
    args = parser.parse_args(argv)

    ran = False
    all_ok = True

    if args.script:
        ran = True
        ok, msgs = check_script(Path(args.script), require_time_loop=args.require_time_loop)
        print("=== SCRIPT CHECK ===")
        print("\n".join(msgs))
        all_ok = all_ok and ok

    if args.contract:
        if not args.outputs:
            parser.error("--contract requires --outputs <dir>")
        ran = True
        ok, msgs = check_contract(
            Path(args.contract),
            Path(args.outputs),
            Path(args.ids_ref) if args.ids_ref else None,
        )
        print("=== CONTRACT CHECK ===")
        print("\n".join(msgs))
        all_ok = all_ok and ok

    if args.mass_balance:
        ran = True
        ok, msgs = check_mass_balance(Path(args.mass_balance), released_override=args.released)
        print("=== MASS BALANCE CHECK ===")
        print("\n".join(msgs))
        all_ok = all_ok and ok

    if args.perturb_run:
        ran = True
        kv = _parse_kv_assignments(args.set_items)
        ok, msgs = run_perturb_probe(
            Path(args.perturb_run),
            Path(args.input_dir) if args.input_dir else None,
            Path(args.config) if args.config else None,
            args.scale_col,
            args.factor,
            kv,
            timeout_s=args.timeout,
        )
        print("=== PERTURBATION CHECK ===")
        print("\n".join(msgs))
        all_ok = all_ok and ok

    if not ran:
        parser.error("Provide at least one of --script, --contract, --mass-balance, or --perturb-run")

    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
