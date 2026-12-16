---
name: atmospheric-pollutant-harness-v2
description: Interactive 5-stage engineering harness for atmospheric pollutant dispersion modeling, field-campaign validation, and inverse emission estimation with bounded stakeholder clarification, anti-leakage boundaries, and deterministic Stage-3 admission gating.
---

# Atmospheric Pollutant Dispersion Harness (v2 Distilled)

Distilled from **PollutantBench-v1.0** (`192` controlled episodes across `9` models, `9` ablation arms, and `6` pollutant dispersion tasks; blinded dual-adjudicator Cohen's $\kappa = 0.951$, zero stakeholder leakage across `250` turns).

## Empirical Design Justification

1. **Full Harness vs. Baseline (`FULL` vs. `F_off_I_off`)**:
   - Mid and strong models gain up to **+33.3 pp** with the 5-stage schedule (`claude-sonnet-5.5`: `50.0% -> 83.3%`; `gpt-6.1-terra`: `33.3% -> 66.7%`; `gpt-6-luna`: `16.7% -> 33.3%`).
2. **Stage-3 Review & Admit (`V`) is the Dominant Engineering Lever**:
   - Disabling `V` (`V_off`) drops `gpt-6.1-terra` from `66.7%` (`4/6`) to `50.0%` (`3/6`, `-16.7 pp`) by letting closed-form shortcuts (`1.3 * t`), UTF-8 BOM encoding errors (`U+FEFF`), and missing-output/schema slips reach grading.
3. **Bounded Interaction (`I`) Must Stay Coupled to `F`**:
   - Running `I=on` without workflow structure (`F_off_I_on`) degraded `gpt-6.1-terra` to `16.7%` (`1/6`, `-50.0 pp`), because early ungrounded clarification turns without Stage 2/3/5 structure induced premature lock-in and BOM syntax failures.
4. **Iterative Revision Budget (`T = 3`) vs. Single-Shot (`T1`)**:
   - Maintaining up to `3` verified submissions (`T = 3`) provides recovery room when initial field/regulatory parameterizations fail silent `pass/fail` checks, whereas `T = 1` blocks post-execution correction.
5. **Four Empirical Failure Clusters Mitigated in v2**:
   - **`I` (16.2% of failures, 6/37)**: Windows PowerShell UTF-8 BOM (`U+FEFF`) prefix in solver scripts causing `ast.parse` syntax rejection despite accurate numerics.
   - **`H` (21.6% of failures, 8/37)**: Stage-3 admission missing zero-padded string ID corruption (`pandas.read_csv()` converting `'00123'` to `123`) plus disabled advancement gates under `V_off`/`F_off`.
   - **`M` (62.2% of failures, 23/37)**: Stable-PBL surface-layer vertical dispersion underestimation (`FB > 0.35`, `stable_fac2` collapse across all GPT-6 tiers), Kincaid regulatory extreme-quantile (`RHC`/`QQ`) scaling error, omitting meteorological forcing (`uses_met=false`), and closed-form shortcuts.
   - **`U` (0.0% of failures, 0 leaks across 250 turns)**: Bounded 4-slot User Agent (`MAX_REPLIES = 6`, deterministic brief-ID grounding, fishing/catch-all prefilter) achieved `97.06%` slot accuracy and `0` leaks.

---

## Mandatory 5-Stage Operating Schedule

Follow every stage in order; do not jump directly to final submission:

### Stage 1 — Interpret & Clarify (`I`, Bounded `<= 6` turns)
- Read `case_card.json`, `output_contract.json`, and `df12_facts.json` first. Never request information already printed in public files or covered by deterministic Domain KB.
- When issuing a stakeholder question, ask **one concrete, targeted specification question per turn** (never `"anything else?"`, never fish for hidden evaluator tolerances or target rates).
- Partition received answers strictly into four operational slots:
  - `required`: hard constraints & physical definitions to enforce verbatim
  - `authorized`: explicit modeling freedoms approved by stakeholder
  - `delegated`: numerical/implementation choices left to engineering judgment
  - `unresolved`: items remaining open or blocked

### Stage 2 — Design & Construct (`K`)
- Consult `domain_kb_v2.json` **before coding**:
  - **PBL & Dispersion Scaling**: Select stability-regime-appropriate $\sigma_y(x)$ and $\sigma_z(x)$ (explicitly check **stable nocturnal boundary layer** vertical mixing bounds vs. convective $w_*$ scaling so surface-release predictions do not collapse or systematically underpredict: keep fractional bias $|FB|$ balanced across both unstable and stable subsets).
  - **Buoyant Plumes & Terrain**: Account for plume rise ($\Delta h$), stack-tip downwash, penetration of elevated inversions, terrain-tangent advection, and meteorological time-series alignment (`uses_met = True` when met data exist).
  - **Numerical Discretization & Advection-Diffusion**: Always implement genuine discretized time-advancing PDE/ODE loops (`dx, dt` CFL/Pe stability checks) rather than substituting closed-form analytical expressions when simulation advancement is required.
  - **Inverse Estimation**: Solve physically consistent source-receptor operator inversion ($C = G q$ or PDE-constrained fit) with cross-validation over physical stations/groups; never interpolate spatially ignoring transport physics.
- **Script Writing Hygiene (Anti-BOM Rule)**: Always write Python solver scripts as **UTF-8 without BOM** (`encoding="utf-8"`, in PowerShell use `[System.IO.File]::WriteAllText(..., [System.Text.UTF8Encoding]::new($false))` — never bare `Set-Content`/`Out-File` default BOM encodings).

### Stage 3 — Review & Admit (`V`, Run `admit_checklist.py` Before Every Final Execute/Submit)
Before admitting any candidate run, execute deterministic validation via `admit_checklist.py`:
1. **UTF-8 No-BOM & AST Integrity**: Verify zero leading `U+FEFF` (`\xef\xbb\xbf`) bytes and clean `ast.parse` compilation.
2. **Anti-Shortcut AST Check**: Confirm genuine numerical advancement loops exist when required (reject closed-form analytical formula substitutions).
3. **Strict String-ID Contract Equality**: Read all tabular IDs (`report_id`, `station_id`, etc.) with `dtype=str` (`keep_default_na=False`) and assert **exact set equality** (`set(pred_ids) == set(contract_ids)`), preventing silent leading-zero stripping (`'0042'` vs `'42'`).
4. **Output Contract & Physical Sanity**: Assert all declared files/keys/columns exist, `finite`, non-negative concentrations (`C >= 0`), exact linear/zero-source scaling (`Q = 0 => C = 0`, `C(2Q) = 2C(Q)` within tolerance), and mass conservation.

### Stage 4 — Execute & Check (`F`)
- Execute the admitted script cleanly inside a controlled Python environment and inspect local diagnostics:
  - Split diagnostics by stability class (convective vs. stable `FAC2`, `FB`, `MG`) — never rely on aggregate mean error alone if stable-PBL episodes degrade.
  - Verify spatial/downwind dilution monotonicity and met-coupling sensitivity (`perturbing U or stability alters predictions`).

### Stage 5 — Diagnose & Revise (`R`, Up to `T = 3` Submissions)
- Verifier feedback is **pass/fail only** (`0` threshold leakage).
- On a `fail` verdict:
  1. Re-verify `admit_checklist.py` (especially zero-padded IDs, units kg/s vs g/s, local `P/T` ideal gas vs STP, coordinate conventions AGL vs MSL).
  2. Diagnose physical/numerical root cause from local diagnostics (e.g., stable-PBL $\sigma_z$ collapse, upper-tail quantile bias `RHC_1h`/`RHC_3h`, coarse `dt`/`dx`, wrong boundary reflection sign).
  3. Revise systematically and re-admit before resubmitting.

---

## Anti-Leakage Boundary Rules (`MAX_LEAKS = 0`)
- Never reference, search for, or read held-out truth directories or private evaluator config.
- Stakeholder/User simulators must resolve replies strictly via canonical brief IDs, enforce numeric-literal allowlists matching public case files, and block `catch_all` or `verifier_fishing` prompts while consuming 1 turn.
