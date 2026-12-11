# Eigenmodes of the spTMS-evoked cortical response

<!-- TODO(Lachlan): paper title, authors, link -->

Code to run analysis used in *Geometric and non-geometric contributions to cortex-wide responses following local neural perturbation*. It calculates the geometric eigenmodes of the cortex, simulates a corticothalamic wave model, decomposes cortical activity into eigenmodes, and fits mode-frequency atoms with orthogonal matching pursuit (OMP). Left hemisphere only.

This repository uses a simulation, and does not contain any empirical data. 

## Running

In MATLAB, from this folder:

```matlab
run_all
```

This runs `step1_eigenmodes`, `step2_simulation`, `step3_mode_decomposition` and `step4_omp` (about a minute). Results are saved in `outputs/` and figures in `figures/`. Parameters are in `get_config.m`.

Requires MATLAB and the Signal Processing Toolbox (`hilbert`). If the toolbox is missing, a replacement `hilbert` written by Claude Code (Opus 5.5) is used.

## Your data

Steps 3 and 4 run on `cfg.data_file` in `get_config.m`, which is the step 2 simulation by default. To use your own data, point it to a `.mat` file containing:

- `data`: [32492 × T] activity on the fs_LR 32k left hemisphere (FreeSurfer/HCP surface), and
- `t`: [1 × T] time in seconds, sampled at 1 kHz.

Then run steps 3 and 4. The figures below are regenerated from whatever data were analysed last.

## Figures

**Step 1. Eigenmodes** of the cortical surface, ordered from longest to shortest wavelength.

![Eigenmodes](figures/step1_eigenmodes.png)

**Step 2. Simulation** of the model's response to a brief Gaussian pulse over the occipital cortex. Colour is scaled separately for each panel.

![Simulation](figures/step2_simulation.png)

**Step 3. Mode time-series**: the weight of each eigenmode (rows) over time (columns) for the analysed data.

![Mode time-series](figures/step3_mode_timeseries.png)

**Step 4. OMP atoms.** Each atom is one eigenmode oscillating as a damped cosine at one frequency. The most strongly selected atoms are shown, with the atom's time course (red) against its mode's time-series (grey):

![OMP atoms](figures/step4_omp_atoms.png)

The weight of every selected atom for the first modes and frequencies. A mode can be described by several frequencies:

![Mode-frequency map](figures/step4_omp_map.png)

The dispersion relation: every selected atom placed at its mode's wavenumber (k = √λ) and its frequency, coloured by its weight relative to the strongest atom of the same mode. The grey background is the model's expected response at each wavenumber, with its resonance as the dark ridge.

![Dispersion relation](figures/step4_omp_dispersion.png)

## Data and code credits

`data/fsLR_32k_lh_surface.mat` holds the vertices and faces of the HCP S1200 group-average left white surface (`S1200.L.white_MSMAll.32k_fs_LR.surf.gii`, read with the [GIFTI toolbox](https://github.com/gllmflndn/gifti)) and its medial-wall mask, both from Pang et al. (2023), Nature 618, 566–574 (https://github.com/NSBLab/BrainEigenmodes). Data were provided in part by the Human Connectome Project, WU-Minn Consortium (Principal Investigators: David Van Essen and Kamil Ugurbil; 1U54MH091657), funded by the 16 NIH Institutes and Centers that support the NIH Blueprint for Neuroscience Research, and by the McDonnell Center for Systems Neuroscience at Washington University.

The wave model and eigenmode decomposition are adapted from James Pang (Monash University), and the OMP written by co-author Nathan Stevenson (QIMR Berghofer).

## Citation

Geometric and non-geometric contributions to cortex-wide responses following local neural perturbation, Lachlan H.W. Hamilton, Nathan J. Stevenson, James C. Pang, Sina Mansour L., Richa Phogat, Sebastien Naze, Andrew Zalesky, Michael Breakspear, Silvia Cassarotto, Timo Nieminen, Hsiang-Yuan Lin, Mario Rosanova, Luca Cocchi, James A. Roberts. (2026)
