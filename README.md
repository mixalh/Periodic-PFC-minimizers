# Periodic PFC minimizers

MATLAB code that generates every figure of

> J.B. van den Berg and J.F. Williams, *Periodic energy minimizers and the phase diagram of the 3D phase field crystal model* (2026).

The code finds periodic energy minimizers of the phase field crystal energy in all admissible space groups, continues them through the (m, α) plane, traces the phase boundaries, and proves the change in energy ordering at points along them with computer-assisted (Newton–Kantorovich) proofs in interval arithmetic.

## Requirements

- MATLAB with the Parallel Computing, Optimization, and Statistics and Machine Learning Toolboxes.
- [INTLAB](https://www.tuhh.de/ti3/rump/intlab/) for the proofs. Set the environment variable `INTLAB_ROOT` to the folder that holds `startintlab.m`.

## Running

From the repository root:

```bash
INTLAB_ROOT=/path/to/Intlab matlab -batch ReproducePaper
```

or `ReproducePaper` in a MATLAB session started in the repository root. The paper's figures are written to `Figures/`.

The run has seven stages. Each stage writes `.mat` files in `BuildPhaseDiagram/`, so it can be rerun on its own once the earlier stages have run.

| Stage | What it does | Time on 16 cores |
|---|---|---|
| `profiles` | Steepest descent over all space groups near onset, Newton refinement, proofs | about 1.5 h |
| `branches` | Continuation in α; Frank–Kasper phases seeded from their atom positions | about 2.5 h |
| `msweeps` | Pseudo-arclength continuation in m at each α | up to about 30 h |
| `boundaries` | Trace the phase boundaries | about 1 h |
| `diagram` | Phase diagrams, example patterns, energy and length-scale curves | minutes |
| `proofs` | Proofs at the phase-boundary points | about 1100 single-core hours |
| `figures` | κ → 0 figure, model-comparison overlays, export of the paper's PNGs | minutes |

Options:

- `ReproducePaper('From', 'proofs')` resumes at a stage.
- `ReproducePaper('Only', {'diagram', 'figures'})` runs only the stages listed.
- `ReproducePaper('DryRun', true)` checks that every step resolves and INTLAB is found, without running anything.

The TikZ sketch of the continuation procedure is drawn in LaTeX and has no code here.

## Layout

- `ReproducePaper.m`: the single entry point.
- `Base/`: solve one problem and run one proof (energy, gradient, Jacobian, symmetry reduction, `checksol`).
- `Drivers/`: PFC problem parameters, symbol and tail constants.
- `Graphics/`: plotting of single solutions.
- `BuildPhaseDiagram/`: the pipeline stages and the figure scripts. `UnusualSpheres/` seeds and traces the Frank–Kasper σ and A15 phases.
- `data/`: two input files that the code does not compute.
  - `OK_JBJFOK_boundaries.mat`: phase-boundary points of the Ohta–Kawasaki phase diagram of van den Berg & Williams, Physica D 415 (2021) 132732. Used for the PFC/Ohta–Kawasaki comparison figure.
  - `LB_Zhang2026_Fig1.csv`: Landau–Brazovskii phase boundaries digitised from Fig. 1 of Zhang, Cui, Jiang, Shi, Zhang, Yin & Zhang, Phys. Rev. Research 8, 013196 (2026). Used for the Landau–Brazovskii overlay figure.
- `Figures/`: output folder for the paper's PNGs.

## Note on the κ → 0 figure

`PlotKappaToZero` uses m-sweeps that keep the dilute simple cubic sheet, which the current sweeps cut off. It reads them from `BuildPhaseDiagram/PriorRun_Mar2026/ExperimentResults/MBranch_alpha_*.mat`. If that folder is absent, the script prints a warning and skips the figure.

## License

MIT; see `LICENSE`.
