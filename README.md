# Marchenko focusing and stereotomography

This MATLAB workflow generates synthetic focusing wavefields in a layered
medium with dipping interfaces, tracks arrivals, pairs primary events and
estimates interface geometry and layer velocities. Each script includes its own helper functions. No external dataset is required.

## Requirements

MATLAB R2025b was used for syntax and dependency checks. MATLAB's dependency
analyzer identified only base MATLAB. Keep the JVM enabled for SHA-256 file
checks. Use a writable directory with space for the wavefields and figures.

## Run the workflow

Set MATLAB's current folder to the directory containing this README.
The supplied case, `steeper_dips_4interface`, has five layers separated by
four interfaces with dips of 0.5°, −1.5°, 3° and 2.2°. All four scripts use
the same setting and write to `results_steeper_dips_4interface/`.

```matlab
caseName = 'steeper_dips_4interface';
```

For a new experiment, set the same unique `caseName` in all four scripts.
Use letters, digits, underscores or hyphens. The name selects the results
directory. Stage 01 defines the model and survey.
Run the scripts in order, allowing
each to finish before starting the next.

```matlab
stage_01_generate_wavefields
stage_02_track_arrivals
stage_03_pair_primary_events
stage_04_invert_stereotomography
```

Each stage reads its inputs from disk. You can close MATLAB between stages.
Keep the directory structure intact because later stages check input paths
and file hashes.

## Inputs and settings

- **Stage 01** defines the model, survey and sampling grid. Depth is
  positive downward. Interface depths are specified at x = 0 in metres,
  dips in degrees, velocities in m/s, density in kg/m³ and time in seconds.
- **Stage 02** sets tracking thresholds and measurement spacing. Keep
  `knownTopVelocity` and `density` consistent with Stage 01.
- **Stage 03** sets pairing thresholds and the interface search bounds. With
  `holdOutLastExperiment = true` and at least three experiments, the last
  experiment is reserved for evaluation.
- **Stage 04** defaults to `runMode = 'invert'`. To inspect the handover first,
  set it to `'check'` and run Stage 04. After a successful check, restore
  `'invert'` and run Stage 04 again for joint refinement.

## Inspect the results

All paths below are relative to `results_<caseName>/` beside the scripts.

| Directory | Main outputs |
| --- | --- |
| `stage_01/` | `wavefields_run_*.mat` for each experiment and `generation_record.mat` |
| `stage_02/` | `packets.mat`, `packets.csv` and `rejection_summary.csv` |
| `stage_03/` | `candidate_pairs.csv`, `stripping_model.csv` and `layer_stripping_result.mat` |
| `stage_04/` | `handover_check.csv`, `joint_model.csv`, `joint_result.mat` and `training_objective.csv` |
| `figures/` | Diagnostic plots from the workflow |

Compare `stage_04/initial_model.csv` with `stage_04/joint_model.csv` to
see how joint refinement changed the sequential estimate. For a held-out
experiment, inspect `stage_04/heldout_bottom_residuals.csv` separately
from the training objective.

## Repeat an experiment

A new name keeps previous cases separate. No folders need to be moved.
Reusing a name can overwrite outputs and lets Stage 01 reuse cached wavefields.
Choose a new name when changing the model or survey because Stage 02 reads
every matching wavefield in the selected case, including any older files.
After changing processing settings, rerun the affected stage and all later
stages. Record the Git commit, MATLAB release and any parameter edits with
the archived results. The local `.gitignore` excludes generated results
from Git.

## Case titles and saved figures

Plot titles use the case name, including underscores, as in
`Stage 03: steeper_dips_4interface`. To override the display name only,
put it on one line in `results_<caseName>/case_name.txt` before plotting.

To redraw saved plots, run `replot_case` from this directory and select
the results folder, or pass its full path as the argument. This writes
300 dpi PNGs to `figures_300dpi/` inside the selected folder, replacing
matching PNGs there. Original figures and numerical data stay unchanged.
The Stage 03 live view requires the saved `stage_03_live_interfaces.fig`.

For a batch, run these commands from the directory containing this README.

```matlab
replot_case('all',[],true)  % Preview the folder list without writing files
replot_case('all')         % Redraw all listed cases
replot_case('all',pwd)      % Search a specified parent directory
```

The default search includes immediate subdirectories named `results` or
starting with `results_` beside replot_case.m. Each case keeps its own output folder. If a case
fails, MATLAB warns and continues with the next one.
