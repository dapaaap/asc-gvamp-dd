# 12-Slide Outline & Speaker Notes — ASC for GVAMP-SIC

**Talk:** Energy-Efficient Adaptive Stopping Criterion for GVAMP-SIC Detection in Bandlimited Direct-Detection Channels
**Slot:** 15 min total = 11:00 content + 3:30 Q&A + 0:30 buffer
**Format:** 16:9, title 40 pt, body ≥ 24 pt, ≤ 6 short bullets per slide, one idea per slide, no paragraph text on slides — say it in the notes.

| # | Slide | Time | Cumulative |
|---|---|---|---|
| 1 | Title | 0:30 | 0:30 |
| 2 | Why 300 GBaud hurts | 1:00 | 1:30 |
| 3 | Baseline: GVAMP-SIC | 1:00 | 2:30 |
| 4 | The gap: iterations outlive convergence | 1:10 | 3:40 |
| 5 | Our rule: ASC | 1:15 | 4:55 |
| 6 | Why it is safe | 1:00 | 5:55 |
| 7 | Setup & reproduction | 0:50 | 6:45 |
| 8 | Result 1: same trajectory, shorter | 1:20 | 8:05 |
| 9 | Result 2: iterations and runtime | 1:00 | 9:05 |
| 10 | Result 3: τ, P, I_min | 1:10 | 10:15 |
| 11 | Takeaway & limits | 0:45 | 11:00 |
| 12 | Q&A | 3:30 + 0:30 buffer | 15:00 |

---

## Slide 1 — Title

**On slide**
- Energy-Efficient Adaptive Stopping Criterion for GVAMP-SIC Detection in Bandlimited Direct-Detection Channels
- Adif Dafa Raihan · NIM 124400055 · RC-G1
- Teknik Telekomunikasi, ITERA
- Course TT25-31003 · 2026

**Visual:** dark title slide, one thin accent line, no clip art.

**Notes (0:30)**
"Good morning. I am Adif from group RC-G1. Our baseline is the 2026 IEEE Transactions on Information Theory paper by Plabst and co-authors on GVAMP for bandlimited direct-detection channels. Our contribution is a small but measurable change: instead of running the detector for a fixed budget, we let the detector decide when it has converged. Fifteen minutes, about eleven for the content and the rest for questions."

---

## Slide 2 — Why 300 GBaud hurts

**On slide**
- Short-reach optical links: IM/DD, cheap, no coherent receiver
- 300 GBaud → severe ISI from dispersion
- Square-law detection destroys phase
- Coherent capacity is the benchmark to chase

**Visual:** simple block diagram — TX → fiber → PD → ADC → DSP, one arrow per stage. Grey out the phase box.

**Notes (1:00)**
"Short-reach links are intensity-modulated and directly detected: one laser, one photodiode, no local oscillator. That is cheap, but it costs us the phase. At 300 gigabaud, dispersion spreads a symbol over many neighbours, so the receiver sees heavy intersymbol interference, and the square-law photodiode adds a signal-dependent noise term. The question in the baseline paper is how close a practical receiver can get to the coherent capacity bound under those constraints."

---

## Slide 3 — Baseline: GVAMP-SIC

**On slide**
- GAMP engine + SIC across $S$ stages
- Output denoiser models photodetection: $p(y_k \mid x_k)$
- Input denoiser enforces $M$-ASK alphabet $\mathcal{A}$
- Damping stabilizes the message exchange
- One iteration ≈ $\mathcal{O}(N\log N)$

**Visual:** two-box loop (input denoiser ⇄ output denoiser) with damping arrow; reuse the figure style of the paper.

**Notes (1:00)**
"The baseline is a generalized approximate message passing receiver combined with successive interference cancellation. Messages alternate between two denoisers: the output denoiser knows the physical channel, the input denoiser knows the alphabet. Damping keeps the loop stable. Each iteration costs an FFT pair, so the block cost is literally the number of iterations times N log N. That last point is the whole motivation for our work."

---

## Slide 4 — The gap: iterations outlive convergence

**On slide**
- Baseline stops when damping collapses — or at 250 iterations
- Damping is only loosely coupled to the rate
- GMI has a pre-annealing plateau
- Stopping on the plateau costs up to 20 % of the rate
- Nothing in the rule looks at the quantity we care about

**Visual:** rate-vs-iteration sketch with a flat plateau, an annealing descent, and a red "stop here" marker in the wrong place.

**Notes (1:10)**
"Here is the gap. The baseline stops when the damping factor falls below a threshold, or after 250 iterations. But damping is a stability knob, not a rate knob. The curve we actually care about, the generalized mutual information, has two phases: a long plateau while the annealing schedule has not kicked in, and then a sharp descent to the final value. A rule that fires on flatness alone can stop on the plateau and lose up to twenty percent of the rate. The baseline errs on the safe side: it burns iterations long after the GMI has saturated."

---

## Slide 5 — Our rule: ASC

**On slide**
- Relative GMI change: $\delta_k = \lvert I_k - I_{k-1}\rvert / \max(\lvert I_k\rvert, \varepsilon)$
- Stop at $K = \min\{k \ge I_{\min} : \max_{j=k-P+1}^{k}\delta_j < \tau\}$
- $\tau$: accuracy floor
- $P$: rejects flat samples from damping roll-backs
- $I_{\min}$: must exceed the annealing horizon

**Visual:** the two equations large, three colour-coded parameter chips beneath ($\tau$, $P$, $I_{\min}$), and a timeline strip showing plateau → guard → stop.

**Notes (1:15)**
"We replace the stop test with a rate-aware one. At each iteration we compute the relative change of the GMI, delta_k. We stop at the first iteration, at or after a guard I_min, at which the largest delta over the last P iterations is below tau. Each parameter has one job. Tau sets how accurate the final rate has to be. P protects against a single flat sample caused by a damping roll-back. I_min keeps us out of the plateau: it must be larger than the annealing horizon. The rule reuses the GMI we already compute, so it adds no FFT and no extra state."

---

## Slide 6 — Why it is safe

**On slide**
- GMI is a fixed-point functional of the state-evolution variances
- A stalled GMI bounds the achievable rate
- Truncation ≠ perturbation: same trajectory, earlier exit
- Cost: one scalar comparison per iteration

**Visual:** two overlapping curves — identical until the red stop marker, then baseline continues flat.

**Notes (1:00)**
"Why should this be safe? In the state evolution, the GMI is a functional of the fixed point of the variance recursions. Once that functional stops moving on a relative scale of tau for P consecutive iterations, further iterations cannot buy a meaningful rate increase; the trajectory has converged. So ASC truncates the trajectory rather than perturbing it, which is exactly what we will see in the measurement. The overhead is one scalar comparison per iteration, negligible next to an FFT."

---

## Slide 7 — Setup & reproduction

**On slide**
- 16-ASK, offset 0.2, pre-PD optical noise
- $L = 4$ km, $R_s = 300$ GBaud, roll-off 0.01
- $N = 2048$, $S = 1$, 6 blocks per point
- 6 / 12 / 18 / 24 dB, 250-iteration cap
- Baseline reproduced: 3.533 bpcu at 18 dB, SER 0.128

**Visual:** small parameter table, plus a tick mark "reproduced" next to the baseline number.

**Notes (0:50)**
"The setup is the pre-PD configuration of the baseline paper. Sixteen-ASK with a small offset, four kilometres of fibre, 300 gigabaud, root-raised-cosine with roll-off 0.01, blocks of 2048 samples. We sweep 6 to 24 dB with six Monte Carlo blocks per point. Before changing anything we reproduced the published baseline: 3.533 bits per channel use at 18 dB with symbol error rate 0.128, matching the authors' logs. So the comparison starts from a verified point."

---

## Slide 8 — Result 1: same trajectory, shorter

**On slide**
- Fig. 1: GMI vs iteration, baseline vs ASC (18 dB)
- Curves coincide until ASC stops
- Stop: 57.5 → 46.5 iterations (−19 %)
- Rate: 3.473 vs 3.473 bpcu
- NMSE within 0.03 dB

**Visual:** the paper's Fig. 1, full width, legend at 24 pt, annotation arrow at the stop point.

**Notes (1:20)**
"This is the central figure. Blue is the baseline, red is ASC, at 18 dB. The two curves are indistinguishable until the red one stops at iteration 46, while the baseline keeps going to 57 — the baseline is running on a curve that has already flattened. The rate is unchanged to three decimals, 3.473 bits per channel use in both cases, and the NMSE agrees within 0.03 dB. So the saving is pure: we removed iterations that bought nothing. Across the whole sweep the saving runs from 8.6 to 22.2 percent."

---

## Slide 9 — Result 2: iterations and runtime

**On slide**
- Iterations down at every SNR (S = 1)
- 6 dB: 69.5 → 63.5 · 18 dB: 57.5 → 46.5 · 24 dB: 50.5 → 39.5
- Runtime 3.40 → 2.81 s at 18 dB (−17 %)
- Rate flat except 12 dB: one block stops on the plateau, −3.4 %
- S = 4: 10.5 % saving (offset 0.2), 2.0 % (unipolar)

**Visual:** two side-by-side bar panels (iterations, runtime) over SNR; or one line plot of saving vs SNR.

**Notes (1:00)**
"Averaged over six blocks the iteration count drops at every SNR, and wall-clock time drops with it: 3.40 to 2.81 seconds at 18 dB. The rate is flat everywhere except 12 dB, where one block stopped on the plateau and lost 3.4 percent. That outlier is not a bug to hide — it is the measurement that told us the guard is mandatory. With four SIC stages the saving shrinks to 10.5 percent, and for the unipolar offset to 2 percent, which is where the method's limits show up."

---

## Slide 10 — Result 3: τ, P, I_min

**On slide**
- τ from 3e-4 to 3e-2: 40.3 → 33.7 iterations, loss 0.00 → 0.18 %
- P = 2 … 16: 34.2 → 38.8 iterations
- I_min = 10 or 20: 25.5 iterations but −8.1 % rate
- I_min = 35: 36.2 iterations, 0.02 % loss
- Adopted: τ = 3e-3, P = 8, I_min = 35

**Visual:** one plot, three panels (τ, P, I_min) with iterations on the left axis and rate loss on the right; the chosen point circled.

**Notes (1:10)**
"Finally the calibration. Tau trades accuracy for iterations in a smooth, predictable way: at 3e-2 we save 19.5 percent for a 0.18 percent rate loss, at 3e-4 we save almost nothing. P behaves as expected, larger P is more conservative. I_min is the interesting one: 10 or 20 look great on the iteration axis, 39 percent saving, but they fire on the plateau and cost 8 percent of the rate. At 35 we are past the annealing horizon, and the loss is two hundredths of a percent. That is why we operate at tau 3e-3, P 8, I_min 35."

---

## Slide 11 — Takeaway & limits

**On slide**
- ASC: rate-aware stopping, zero extra FFT
- 19 % fewer iterations at 18 dB, no measurable rate loss
- Guard separates safe saving from an 8–22 % collapse
- Limit: I_min must track the annealing schedule (one calibration per point)
- Saving shrinks with more SIC stages and unipolar offset

**Visual:** three numbers big (19 %, 0.03 dB, 8.1 %) and one caution line.

**Notes (0:45)**
"To close: we changed one rule, the stopping test, and made it rate-aware. At 18 dB it removes 19 percent of the iterations with no measurable loss in rate, and the guard is what separates a safe saving from a collapse of up to 22 percent. The honest limitation is that I_min must follow the annealing schedule, so each operating point needs one calibration. Thank you — I am happy to take questions."

---

## Slide 12 — Q&A

**On slide**
- Questions
- (backup, hidden slides: full parameter table · sensitivity CSV · code layout)

**Visual:** plain slide with the paper's one-line summary and contact.

**Notes (3:30 + 0:30 buffer)**
Likely questions and one-line answers:
1. *Why not just lower the iteration cap?* A fixed cap cannot adapt: 6 dB needs 63 iterations, 24 dB needs 39. A cap tuned for one SNR over-spends at the other.
2. *How is this different from damping-based stopping?* Damping measures stability of the message updates; ASC measures movement of the rate functional itself, which is what the receiver is graded on.
3. *Does it change the fixed point?* No — ASC only truncates; the state evolution and the denoisers are untouched, and the NMSE agrees within 0.03 dB.
4. *What about the 12 dB outlier?* One block stopped on the plateau; with I_min = 35 at S = 1 it is an edge case, and it is the reason the guard exists.
5. *Cost of the rule?* One scalar comparison per iteration; no FFT, no extra memory beyond one GMI value.
6. *Generalization?* The rule is generic to any iterative detector that reports a rate estimate; the calibration of I_min is the part that is channel-specific.

---

## Production checklist

- [ ] Every slide uses the same two fonts and one accent colour.
- [ ] Numbers on slides match `paper/main.tex` (19 %, 57.5→46.5, 3.473 bpcu, 0.03 dB, 8.1 %, 3.40→2.81 s).
- [ ] Fig. 1 exported from `paper/figs/fig_paper_rate.pdf` (vector), not a screenshot.
- [ ] Rehearse to 11:00 content; if over, cut slide 6 (keep slides 5, 8, 10 intact).
- [ ] Backup slides carry the full EXP2/EXP3 tables for Q&A.
