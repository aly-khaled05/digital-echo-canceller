# Digital Acoustic Echo Canceller (AEC)

End-to-end mixed-signal modeling, system identification, echo cancellation, and closed-loop howling control for a hands-free digital acoustic echo canceller operating at $f_s = 16\text{ kHz}$ (simulated on a $192\text{ kHz}$ fine analog grid).

## Key Verified Results

| Phase | Specification Requirement | Achieved Result | Status |
| :--- | :--- | :--- | :---: |
| **Phase 0** | Capture $\ge 99\%$ of speech energy ($f_p < f_s/2$) | $99\%$ below $7.18\text{ kHz}$ ($f_p = 7.2\text{ kHz}$, $f_s = 16\text{ kHz}$) | ✅ |
| **Phase 1** | AA & reconstruction filters ($\le 1\text{ dB}$ ripple, $\ge 40\text{ dB}$ stop) | 5th-order Elliptic; ASR $-53.8$ to $-62.7\text{ dB}$; $0.172\text{ ms}$ chain delay | ✅ |
| **Phase 1** | Converter quantizer $\text{SNR} \ge 60\text{ dB}$ | $64.15\text{ dB}$ ($B_A = B_D = 14\text{ bits}$, $p = 0$) | ✅ |
| **Phase 2** | Calibrated room: $\text{ERL} = 6\text{ dB}$, $\text{ENR} = 30\text{ dB}$ | White ERL $6.00\text{ dB}$ (speech $5.50\text{ dB}$); ENR $30.06\text{ dB}$ | ✅ |
| **Phase 3** | Exact discrete FIR equivalence ($N = 1024$) | $-120.05\text{ dB}$ discrepancy vs. `sound_system` | ✅ |
| **Phase 4** | Baseline LS channel identification ($2\text{ s}$ white noise) | $-45.02\text{ dB}$ misalignment ($\kappa(X^T X) = 2.64$) | ✅ |
| **Phase 5** | High echo suppression & intact double-talk speech | $\approx 44.5\text{ dB}$ true attenuation; near-end $\rho = 0.9851$ | ✅ |
| **Phase 6** | Closed-loop stability at $g = 1$ and $g = 10$ | Both stable; $+44.4\text{ dB}$ gain margin increase | ✅ |
| **Phase 6** | Howling detector ($0$ FA over $600\text{ s}$; $\ge 10/12$ onsets) | $12/12$ detected (median delay $1.75\text{ s}$); $0$ false alarms | ✅ |
| **Phase 6** | Full-call recovery ($\le 3.0\text{ s}$, clipping $< 0.5\text{ s}$) | $2.5\text{ s}$ resume; $0.00\text{ s}$ clipping; NLMS mute-free recovery in $0.9\text{ s}$ | ✅ |

## Highlighted Results

### Echo Cancellation & Double-Talk Preservation (Phase 5, Q38)
![Echo Cancellation Performance](outputs/phase_5/Q38_x_d_e.png)

### Closed-Loop Gain Margin Improvement (Phase 6, Q48)
![Closed-Loop Gain Margin](outputs/phase_6/Q48_H_and_H_Hhat.png)

### Full-Call Howling Detection & Recovery (Phase 6, Q53 & Q54)
| Four Howling Reactions (Q53) | Mute-Free Geigel-DTD NLMS Tracking (Q54) |
| :---: | :---: |
| ![Howling Reactions](outputs/phase_6/Q53_level_of_e_n_for_four_reactions.png) | ![NLMS Tracking](outputs/phase_6/Q54_NLMS_tracking.png) |

## Code Map

| Phase | Script | Questions | Primary Scope |
| :--- | :--- | :--- | :--- |
| **Phase 0** | `phase0.m` | Q1–Q6 | Speech inspection, FFT spectra, pitch, cumulative energy, $192\text{ kHz}$ upsampling |
| **Phase 1** | `phase1.m` | Q7–Q16 | Aliasing, Butterworth vs. Elliptic filters, DAC ZOH droop, ADC SNR & bit depth |
| **Phase 2** | `phase2.m` | Q17–Q23 | Room RIR (`room_A.txt`), comb filters, ERL/ENR calibration, talker echo & howling |
| **Phase 3** | `phase3.m` | Q24–Q30 | Discrete FIR equivalence, DTFT vs. analog, Z-plane zeros, OSR grid convergence |
| **Phase 4** | `phase4.m` | Q31–Q37 | Least-squares channel identification, misalignment scaling, Tikhonov regularization |
| **Phase 5** | `phase5.m` | Q38–Q43 | Echo cancellation, double talk, under-modeling, ADC resolution, speaker nonlinearity |
| **Phase 6** | `phase6.m` | Q44–Q54 | Closed-loop stability, notch filters, 3-rule howling detector, call recovery, NLMS |

Supporting routines (`sound_system.m`, `howl_detect.m`, converter models, and utilities) live in `functions/`.

## Quick Start

### Requirements
* **MATLAB R2024b** (or compatible recent release)
* **Signal Processing Toolbox**

### Running the Simulations
1. Clone the repository and open MATLAB in the project root directory.
2. Add the helper functions to your MATLAB path and run any phase script:

```matlab
addpath('functions');
phase0;   % Run Phase 0 (Q1–Q6)
phase5;   % Run Phase 5 (Q38–Q43)
phase6;   % Run Phase 6 (Q44–Q54)
