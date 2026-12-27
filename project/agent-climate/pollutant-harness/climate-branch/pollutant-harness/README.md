# Frozen Harness Snapshot (`harness_v3`)

This directory contains the exact, zero-leakage **SHA-256 frozen** atmospheric dispersion harness evaluated in **PollutantBench v3.0** (`0/36` forbidden reads, byte-identical across Phase A in-domain and Phase B held-out OOD).

## Contents

| Path | Description |
| --- | --- |
| `FROZEN_V3_SHA256.json` | SHA-256 checksums for all 8 frozen Python files |
| `tools/handbook.py` | Domain workflow reference |
| `tools/engine_preflight.py` | Static input/deck preflight validator |
| `tools/physics_check.py` | Post-run physical sanity & conservation checker |
| `tools/atmo_kit/` | 26 pure-`numpy`/`scipy`/`pandas` functions (`io_engines`, `pbl_ops`, `num_ops`, `inv_ops`) |

## Verify Checksums

```bash
python3 - <<'EOF'
import hashlib, json, pathlib
root = pathlib.Path(".")
manifest = json.loads((root / "FROZEN_V3_SHA256.json").read_text())["files"]
for rel, exp in sorted(manifest.items()):
    act = hashlib.sha256((root / "tools" / rel).read_bytes()).hexdigest()
    assert act == exp, f"Mismatch: {rel}"
print(f"FREEZE VERIFY PASS: {len(manifest)} files byte-identical.")
EOF
```

See [../docs/SEMANTIC_TOOLS.md](../docs/SEMANTIC_TOOLS.md) for the API catalog and [../records/README.md](../records/README.md) for all verified episode outcomes.
