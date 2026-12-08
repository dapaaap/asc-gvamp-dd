# ASC-GVAMP — Adaptive Stopping Criterion for GVAMP on Bandlimited Direct-Detection Channels

Course project for **TT25-31003 Sistem Komunikasi Digital**, Teknik Telekomunikasi, ITERA — group **RC-G1**.

We reproduce the GVAMP/SIC direct-detection receiver of Plabst et al. (IEEE TIT, 2026) and add an
**Adaptive Stopping Criterion (ASC)**: the detector stops iterating as soon as its own GMI estimate has
converged, instead of always spending a fixed budget of 250 iterations. Same information rate, fewer
iterations, less wall-clock time.

| | baseline (fixed 250 it.) | ASC (τ = 3e-3, P = 8, I_min = 35) |
|---|---|---|
| Information rate | 3.4800 bpcu | 3.4838 bpcu (−0.11 %) |
| GVAMP iterations | 58.2 | 46.8 (−19.7 %) |
| Runtime | 4.379 s | 3.412 s (−22.1 %) |

16-ASK-0.2, pre-PD (optical) noise, S = 1 SIC stage, Ptx = 18 dB, n = 2048, Nb = 4.
Numbers come from `asc-gvamp/exp_out/exp1_summary.txt`; nothing here is estimated.

## How the ASC works

Let `I_k` be the GMI estimate after GVAMP iteration `k` and

```
δ_k = |I_k − I_{k−1}| / max(|I_k|, ε)
```

the relative change of that estimate. The receiver stops at

```
K = min { k ≥ I_min : max_{j = k−P+1 … k} δ_j < τ }
```

i.e. after `P` consecutive iterations whose GMI has moved by less than `τ`. `I_min` guards against the
flat pre-annealing plateau: with `I_min ≤ 20` the detector stops while the GMI is still flat and loses
≈ 8 % rate (see the `Imin` rows in `exp3_sensitivity.csv`).

| Parameter | Meaning | Value used |
|---|---|---|
| `τ` | relative GMI-change threshold | 3e-3 |
| `P` | consecutive stable iterations required | 8 |
| `I_min` | minimum iterations before stopping is allowed | 35 |

## Repository layout

```
asc-gvamp/                MATLAB implementation (fork of gvamp-sic-dd + ASC)
  gvamp.m                 main simulator; ASC args, STOPITER/STOPTIME/STOPREASON logs
  asc_base_args.m         shared name-value defaults for all experiments
  exp1_traces.m           convergence traces, baseline vs ASC (Fig. 1 / Fig. 2)
  exp2_repeated.m         rate/SER/NMSE/iterations/runtime, 6 blocks/SNR, S = 1 and S = 4
  exp3_sensitivity.m      sweep over τ, P, I_min
  exp4_modulation.m       system variation: 16-ASK-0.2 vs 16-ASK-1 (bipolar vs unipolar offset)
  paper_fig.m             redraws the paper figure on a light canvas, vector PDF
  exp_out/                all CSV/TXT logs, .mat traces and figures produced by the scripts
  results/                raw simulator output (one .txt + .mat per run)
  helpers/                upstream helper library (VAMP, EXIT, gAMP, gx2 — vendored)
  README.md               upstream documentation of the simulator and channel model
paper/                    IEEE conference paper (LaTeX + compiled PDF + figure)
deliverables/             01 audit (ID), 04 slide outline (EN), paper bundle
```

## Requirements

- MATLAB R2025a (base + Statistics and Machine Learning Toolbox; no other add-ons).
- For the paper: any LaTeX distribution, or [Tectonic](https://tectonic-typesetting.github.io/):
  `tectonic -X compile main.tex`.

## Quick start

```matlab
cd asc-gvamp

% single baseline run vs single ASC run (Fig. 1 / Fig. 2, ~10 s)
exp1_traces

% repeated experiments: 6 blocks/SNR, S = 1 and S = 4  (~2 min)
exp2_repeated

% parameter sensitivity of tau, P, I_min        (~1 min)
exp3_sensitivity

% modulation variation 16-ASK-0.2 vs 16-ASK-1   (~10 s)
exp4_modulation

% paper figure only
paper_fig
```

Every script writes its tables to `exp_out/` and prints a summary to the console. A single run with
default settings is:

```matlab
[fn, vv] = gvamp(asc_base_args('S', 1, 'Ptx', '18', 'Nb', 4, ...
                               'asc_on', true, 'asc_tau', 3e-3, 'asc_P', 8, 'asc_Imin', 35));
R = load(fullfile('results', vv, fn + ".mat"));
R.IqYX(1)                 % information rate [bpcu]
mean(R.STOPITER_ten(:))   % iterations actually run
mean(R.STOPTIME_ten(:))   % GVAMP wall-clock time [s]
```

`gvamp` returns the name of the result file it wrote and the results sub-folder, so runs never clobber
each other. `asc_on` defaults to `false`, so the same call with `asc_on = false` reproduces the published
baseline.
ASC runs are tagged in their output filename (`…,ASC=1,tau=0.003,P=8,Imin=35`), so baseline and ASC
results never overwrite each other.

## Results

### Convergence, single run (EXP1)

| | rate [bpcu] | iterations | runtime [s] |
|---|---|---|---|
| baseline | 3.4800 | 58.2 | 4.379 |
| ASC | 3.4838 | 46.8 | 3.412 |

Rate change −0.11 %, iteration saving 19.7 %, runtime saving 22.1 %.

### Repeated runs (EXP2, 6 independent blocks per SNR point, mean over blocks)

S = 1:

| Ptx [dB] | rate base | rate ASC | SER base | SER ASC | it. base | it. ASC | time base | time ASC |
|---|---|---|---|---|---|---|---|---|
| 6 | 1.2719 | 1.2716 | 0.7574 | 0.7578 | 69.5 | 63.5 | 4.090 | 3.769 |
| 12 | 2.4410 | 2.3593 | 0.4868 | 0.5154 | 54.0 | 42.0 | 3.265 | 2.550 |
| 18 | 3.4733 | 3.4730 | 0.1488 | 0.1472 | 57.5 | 46.5 | 3.401 | 2.812 |
| 24 | 3.9861 | 3.9862 | 0.00342 | 0.00317 | 50.5 | 39.5 | 2.966 | 2.333 |

S = 4: rate 1.5325/2.5648/3.5252/3.9910 → 1.5327/2.5649/3.5250/3.9912 bpcu with iterations
45.0/42.7/42.5/40.8 → 42.2/38.7/37.6/35.6. NMSE stays within 0.03 dB of the baseline everywhere.

### Sensitivity (EXP3, S = 2, Ptx = 20 dB, baseline 41.8 it. / 3.6342 bpcu)

| τ | 3e-2 | 1e-2 | 3e-3 | 1e-3 | 3e-4 |
|---|---|---|---|---|---|
| iterations | 33.7 | 35.0 | 36.2 | 37.8 | 40.3 |
| rate loss | 0.18 % | 0.03 % | 0.02 % | 0.00 % | −0.01 % |

`P = 2/4/8/16` gives 34.2/34.8/36.2/38.8 iterations; `I_min = 10/20` gives 25.5 iterations but an
8.08 % rate loss, which is why `I_min = 35` is used.

### Modulation variation (EXP4, S = 4)

| setup | rate base | rate ASC | it. base | it. ASC |
|---|---|---|---|---|
| 16-ASK-0.2 (bipolar, offset 0.2) | 3.7175 | 3.7179 | 39.1 | 35.0 |
| 16-ASK-1 (unipolar) | 2.9688 | 2.9689 | 35.4 | 34.7 |

## Paper and deliverables

- `paper/main.tex`, `paper/main.pdf` — 1-page IEEE conference paper (IEEEtran, two columns).
- `deliverables/01_audit_progres_dan_hasil_awal.md` — progress audit and first results (Bahasa Indonesia).
- `deliverables/04_outline_presentasi_12_slide.md` — 12-slide presentation outline with speaker notes.
- `deliverables/paper/` — self-contained paper bundle (PDF, source, figure, result tables).

## Credits and citation

The simulator, channel model and baseline results are from

> D. Plabst, M. Akrout, T. Prinz, A. Mezghani and G. Kramer, "Information Rates of Approximate Message
> Passing for Bandlimited Direct-Detection Channels," *IEEE Trans. Inf. Theory*, vol. 72, no. 9,
> pp. 6655–6678, 2026. doi: [10.1109/TIT.2026.3686091](https://doi.org/10.1109/TIT.2026.3686091)

Upstream code: <https://github.com/DPlabst/gvamp-sic-dd>. If you use the simulator, cite the paper above.
The ASC modification, the experiment scripts and the paper in `paper/` are our own work.

## License

MIT — see [LICENSE](LICENSE). Upstream copyright © 2026 Daniel Plabst; ASC modifications © 2026 the
authors listed in `paper/main.tex`.

## Authors

Adif Dafa Raihan · Cindy Auliya · Fatiya Azzahra · Grasia Okta Adelia · Andryansyah Amir
Teknik Telekomunikasi, Institut Teknologi Sumatera (ITERA), Lampung, Indonesia.
