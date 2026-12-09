# Eigenmodes of the spTMS-evoked cortical response

<!-- TODO(Lachlan): add paper title, authors, journal/preprint link and DOI -->

Code for the computational tools used in *[paper title]*. The repository has the tools, not the results: the spTMS-EEG data can't be shared, so the analysis runs on a simulated response instead. Everything uses the left hemisphere only.

The pipeline:

1. calculates the **geometric eigenmodes** of the cortical surface;
2. **simulates** the cortical response to a brief, TMS-like pulse over the occipital cortex with a corticothalamic damped wave model;
3. **decomposes** activity on the surface into **eigenmode weights** over time;
4. splits the eigenmode time-series into **mode-frequency atoms** with orthogonal matching pursuit (OMP), and plots them as a **dispersion relation** (frequency against spatial wavenumber).

Running all steps takes about a minute on a laptop. Steps 3 and 4 can also be run on your own data with `analyse_data.m` (see [Analysing your own data](#analysing-your-own-data)).

## Quick start

In MATLAB, from this folder:

```matlab
run_all
```

Figures go to `outputs/figures/`, and the intermediate results go to `outputs/` as `.mat` files.

Each step can also be run on its own (`step1_eigenmodes`, `step2_simulation`, `step3_mode_decomposition`, `step4_omp`), as long as the steps before it have been run at least once. All parameters are in `get_config.m`.

## Requirements

- MATLAB R2020a or newer (tested on R2024b).
- No toolboxes or external packages. The GIFTI reader, the analytic-signal (Hilbert) function and the colormap are included.

## Repository structure

```
run_all.m                    Runs steps 1-4 in order
get_config.m                 All paths and parameters
step1_eigenmodes.m           Laplacian -> eigenmodes; plots the first modes
step2_simulation.m           Gaussian pulse -> wave model; plots snapshots
step3_mode_decomposition.m   Surface activity -> mode weights; plots a_mu(t)
step4_omp.m                  Mode weights -> OMP atoms; plots atoms, mode-frequency map, dispersion
analyse_data.m               Steps 3-4 on your own data
functions/
  read_gifti.m                Minimal GIFTI reader (.surf.gii, .func.gii)
  load_surface.m              Loads the surface and medial-wall mask
  load_surface_data.m         Loads a [V x T] time-series (.mat or .func.gii)
  map_points_to_surface.m     Maps values at 3D points onto the surface (as in the paper)
  create_laplacian_from_mesh.m  Mesh -> sparse graph Laplacian
  calculate_eigenmodes.m      Laplacian -> eigenmodes/eigenvalues (medial wall removed)
  calc_eigendecomposition.m   Least-squares projection of data onto modes
  gaussian_pulse_3D.m         3D Gaussian input on the surface
  simulate_wave_model.m       Corticothalamic wave model, solved per mode (Fourier)
  coord2freq_1D.m, freq2coord_1D.m  Continuous Fourier transform helpers
  omp_mode_frequency.m        Orthogonal matching pursuit with mode-frequency atoms
  analytic_signal.m           Analytic signal (same as hilbert())
  plot_brain_surface.m        Surface plotting
  plot_mode_timeseries.m      Mode weights image (modes x time)
  plot_omp_atoms.m            First OMP atoms: eigenmode and time course
  plot_mode_frequency_map.m   OMP atoms on a mode x frequency grid
  plot_dispersion.m           OMP atoms as frequency vs. wavenumber, with the model's resonance
  brain_axes_grid.m           Figure layout with equal-sized brain panels
  diverging_colormap.m        Blue-white-red colormap
data/
  S1200.L.white_MSMAll.32k_fs_LR.surf.gii   Group-average left white surface
  fsLR_32k_cortex-lh_mask.txt               1 = cortex, 0 = medial wall
outputs/                      Created when the code runs (not tracked)
```

## The steps

### Step 1: Geometric eigenmodes (`step1_eigenmodes.m`)

On the left-hemisphere fs_LR 32k white surface (32,492 vertices):

1. A graph Laplacian is built from the mesh. Each edge between vertices *i* and *j* has weight 1/d²ᵢⱼ, and rows sum to zero.
2. The medial wall is removed. Its rows and columns are dropped without rebalancing the diagonal, which effectively holds the medial wall at zero.
3. The 250 eigenmodes ψ with the smallest eigenvalues λ are found with `eigs`.

**Output:** `outputs/step1_eigenmodes.mat`, and a figure of the first 10 modes (lateral and medial views).

### Step 2: Simulation (`step2_simulation.m`)

The input is a 3D Gaussian centred over the occipital pole (the best fit to the occipital spTMS condition in the paper), applied for 0.5 ms. Each mode μ then evolves under the corticothalamic damped wave equation

$$
\left[\frac{1}{\gamma_s^2}\frac{\partial^2}{\partial t^2} + \frac{2}{\gamma_s}\frac{\partial}{\partial t} + 1 + r_s^2\lambda_\mu\right] a_\mu(t) = G\,a_\mu(t-\tau) + q_\mu(t),
$$

where q_μ(t) is the input projected onto mode μ. The equation is solved exactly in the frequency domain, and the activity on the surface is φ(**r**, t) = Σ_μ a_μ(t) ψ_μ(**r**).

| Parameter | Symbol | Value |
|---|---|---|
| Axonal range | r_s | 84 mm |
| Damping rate | γ_s | 25 s⁻¹ |
| Corticothalamic gain | G | 0.88 |
| Corticothalamic delay | τ | 85 ms |
| Time step / length | | 0.5 ms / 300 ms (saved every 1 ms) |

To simulate a different initial condition, replace `input_map` in `step2_simulation.m` with any [V × 1] map, or with a [V × T] input history.

**Output:** `outputs/step2_simulation.mat`, and a figure of snapshots of the response, including the corticothalamic return at about τ = 85 ms.

### Step 3: Eigenmode decomposition (`step3_mode_decomposition.m`)

Activity on the surface, φ(**r**, t), is projected onto the eigenmodes by least squares:

$$
\mathbf{a}(t) = (\Psi^\top\Psi)^{-1}\Psi^\top \boldsymbol{\phi}(t).
$$

This is the same operation that was applied in the paper to source-reconstructed spTMS-EEG mapped onto this surface. Here it is applied to the simulation from step 2, so it recovers the simulated mode time-series; the script prints this check. To decompose your own data, use `analyse_data.m`.

**Output:** `outputs/step3_mode_weights.mat`, and a figure of the first 30 mode time-series (modes on the y-axis, time on the x-axis).

### Step 4: Orthogonal matching pursuit (`step4_omp.m`)

The mode time-series are described by a sparse set of **atoms**. Each atom is one eigenmode μ oscillating as a damped cosine, e^(−βt) cos(2πft), at one frequency f. The dictionary holds every mode-frequency pair. The atoms are made complex (analytic signals), so each fitted weight also carries a phase. OMP repeatedly picks the atom that best matches what is still unexplained, then re-fits all selected atoms together.

The default settings use more modes and frequencies than the paper, so that the dispersion relation is visible. Step 4 takes about 15 s:

| | This repository | Paper |
|---|---|---|
| Modes | 100 | 75 |
| Frequencies | 0–72 Hz, 4 Hz steps (19) | 0–64 Hz, 4 Hz steps (17) |
| Decay β | 12 s⁻¹ | 12 s⁻¹ |
| Time window | 250 ms | 250 ms |
| Atoms selected | 300 | 225 |

The decay β is fixed for every atom. It should suit the decay of the signal being decomposed: the paper chose 12 s⁻¹ from a sweep over decay rates on both the data and the simulations. The unexplained signal is reported as the residual norm as a percentage of the signal norm.

`omp_mode_frequency.m` gives the same result as the paper's implementation (same atoms selected, weights equal to single precision), without storing the full complex dictionary, which would need several GB at these settings. The analytic-signal operator is Hermitian, so projecting the residual onto every complex atom is the same as projecting the residual's (conjugated) analytic signal onto the real, block-sparse atoms.

**Dispersion relation.** Each mode μ has a spatial wavenumber k_μ = √λ_μ. Without the thalamic loop, the wave model's modes oscillate at f = γ_s r_s k_μ / 2π, so higher modes oscillate faster. Plotting each atom's frequency against its mode's wavenumber shows whether the signal follows this relation. The dispersion figure draws the model's resonance (the peak of its transfer function at each k) as the background ridge. In the simulation, the strongest atom of each mode sits on this ridge. The weaker atoms at 0 Hz partly correct the envelope, because the simulation decays at γ_s = 25 s⁻¹ while the atoms decay at 12 s⁻¹.

**Output:** `outputs/step4_omp.mat`, and three figures:
- the first atoms selected, showing each atom's eigenmode and its time course against the mode's time-series;
- a mode-by-frequency map of the selected atoms, coloured by |atom weight| (log scale);
- the dispersion relation: atoms at (k_μ, f), sized by their weight relative to the strongest atom of the same mode, over the model's resonance.

## Analysing your own data

### Running the analysis

`analyse_data.m` runs the eigenmode decomposition (step 3) and OMP (step 4) on a time-series that is on the fs_LR 32k left hemisphere, and makes the same figures:

```matlab
results = analyse_data('my_data.func.gii', 'fs', 1000);                   % OMP from the first sample
results = analyse_data('my_data.func.gii', 'fs', 1000, 't_start', 0.020); % OMP from 20 ms
results = analyse_data('my_data.mat');                                    % .mat with `data` and `t`
```

- **Input:** a `.mat` file with a variable `data` [V × T] (and optionally `t`, the time of each sample in s), or a GIFTI metric file (`.func.gii`) with one array per time point. V is 32,492 (every vertex) or 29,696 (cortex only, in CIFTI order). Medial-wall values are ignored, and NaNs are set to zero.
- **Settings:** the OMP settings come from `cfg.omp` in `get_config.m`. The OMP is applied to a 250 ms window starting at `t_start`; the paper used the 250 ms after the first global peak of the trial-averaged response.
- **Output:** results and figures go to `outputs/<file name>/`. The script also prints how well the eigenmodes represent the data: the mean spatial correlation between the data and its eigenmode reconstruction. The paper found r > 0.9 for EEG.
- **Eigenmodes:** these come from step 1, which is run first if needed.

### Getting your data onto the fs_LR 32k surface

The eigenmodes are defined on the vertices of the HCP fs_LR 32k left white surface (`data/S1200.L.white_MSMAll.32k_fs_LR.surf.gii`), so your data needs one value per vertex of this mesh at each time point. fs_LR is the HCP's version of the FreeSurfer surfaces, with left and right hemispheres in vertex correspondence. How to get there depends on where your data are now:

| Your data | Route |
|---|---|
| Points in MNI space: EEG/MEG source reconstruction (SPM, Brainstorm, FieldTrip, MNE) | `map_points_to_surface.m`, the method used in the paper (A) |
| Already fs_LR 32k, e.g. HCP fMRI `.dtseries.nii` | Extract the left cortex with Connectome Workbench (B) |
| On a FreeSurfer fsaverage surface (fsaverage, fsaverage5, fsaverage6) | Resample fsaverage → fs_LR 32k (C) |
| A volume (NIfTI) in MNI space | Project the volume onto the surface (D) |
| An individual's FreeSurfer reconstruction | Register to fs_LR, or compute modes on the individual's own surface (E) |

**A. Source points in MNI space (the paper's route).** In the paper, EEG was source-reconstructed onto SPM's 3,004-vertex template cortical mesh (MNI space). Each fs_LR vertex then took a Gaussian-weighted sum of the source values (σ = 5 mm):

```matlab
cfg  = get_config();
surf = load_surface(cfg);
% points: [P x 3] left-hemisphere source locations in MNI mm; values: [P x T]
data = map_points_to_surface(points, values, surf, 5);
t    = (0:size(data, 2) - 1) / fs;
save('my_data.mat', 'data', 't');
```

Use left-hemisphere points only. The S1200 group surface is in MNI space, so the points must be too. It is worth checking the alignment by plotting both:

```matlab
plot3(surf.mesh.Vertices(:,1), surf.mesh.Vertices(:,2), surf.mesh.Vertices(:,3), 'k.', 'MarkerSize', 1); hold on
plot3(points(:,1), points(:,2), points(:,3), 'r.'); axis equal
```

σ sets how much the mapping smooths: it should be about the spacing of the source points. The overall scale of the mapped data doesn't matter, because the decomposition and OMP are linear.

**B. Data already on fs_LR 32k (CIFTI).** Extract the left cortex as a GIFTI metric file with [Connectome Workbench](https://www.humanconnectome.org/software/connectome-workbench):

```bash
wb_command -cifti-separate data.dtseries.nii COLUMN -metric CORTEX_LEFT data_L.func.gii
```

**C. Data on FreeSurfer fsaverage.** Resample from the fsaverage sphere to the fs_LR 32k sphere, using the files in the HCP Pipelines' `global/templates/standard_mesh_atlases/resample_fsaverage/` folder:

```bash
wb_command -metric-resample lh.data.func.gii \
    fsaverage_std_sphere.L.164k_fsavg_L.surf.gii \
    fs_LR-deformed_to-fsaverage.L.sphere.32k_fs_LR.surf.gii \
    ADAP_BARY_AREA data_L.32k_fs_LR.func.gii \
    -area-metrics fsaverage.L.midthickness_va_avg.164k_fsavg_L.shape.gii \
                  fs_LR.L.midthickness_va_avg.32k_fs_LR.shape.gii
```

For fsaverage5 or fsaverage6, use the matching `fsaverage5_std_sphere...`/`fsaverage6_std_sphere...` and area files. Alternatively, in Python, [neuromaps](https://netneurolab.github.io/neuromaps/) does the same: `transforms.fsaverage_to_fslr(data, '32k', hemi='L')`.

**D. Volume data (NIfTI) in MNI space.** Project the volume onto the surface, e.g. with neuromaps (`transforms.mni152_to_fslr(img, '32k')`, which returns the left and right hemispheres), or with `wb_command -volume-to-surface-mapping` using fs_LR 32k white and pial surfaces.

**E. An individual FreeSurfer subject.** Either:
- register the subject to fs_LR (e.g. with [ciftify](https://github.com/edickie/ciftify) `ciftify_recon_all`, or the HCP PostFreeSurfer pipeline), then resample the data as in C using the subject's registered spheres; or
- compute the eigenmodes on the subject's own surface. Convert it to GIFTI, make a cortex mask from FreeSurfer's cortex label, and point `cfg.surface_file` and `cfg.mask_file` in `get_config.m` at them:

  ```bash
  mris_convert lh.white lh.white.surf.gii
  ```
  ```matlab
  lab  = readmatrix('lh.cortex.label', 'FileType', 'text', 'NumHeaderLines', 2);
  mask = zeros(n_vertices, 1);  mask(lab(:, 1) + 1) = 1;   % label vertices are 0-based
  writematrix(mask, 'lh_cortex_mask.txt');
  ```
  Then rerun step 1. Your data must be on the same vertices (e.g. sampled with FreeSurfer's `mri_vol2surf`, or an MNE source estimate on the full-resolution surface). The native surface has about 130k vertices, so step 1 takes longer. The eigenmodes and wavenumbers will be specific to that brain.

## Data

The only data included are the HCP S1200 group-average left white surface (fs_LR 32k) and its medial-wall mask. Both are also distributed with Pang et al. (2023), *Geometric constraints on human brain function*, Nature 618, 566–574 (https://github.com/NSBLab/BrainEigenmodes).

Data were provided in part by the Human Connectome Project, WU-Minn Consortium (Principal Investigators: David Van Essen and Kamil Ugurbil; 1U54MH091657), funded by the 16 NIH Institutes and Centers that support the NIH Blueprint for Neuroscience Research, and by the McDonnell Center for Systems Neuroscience at Washington University.

## Acknowledgements

- `calc_eigendecomposition.m` and the Fourier wave-model solver are adapted from code by James Pang (Monash University). `coord2freq_1D.m` and `freq2coord_1D.m` are by Kevin Aquino and James Pang.
- The OMP decomposition (`omp_mode_frequency.m`) is adapted from code by Nathan Stevenson (QIMR Berghofer).

## Citation

<!-- TODO(Lachlan): add citation / BibTeX -->

## Licence

<!-- TODO(Lachlan): choose a licence (e.g. MIT, GPL-3.0). Check compatibility with the adapted code from J. Pang / K. Aquino. -->
