# Model Parameters and Network Snapshots

The repository ships two fixed network realizations representing the two V1
layer 4C$\alpha$ models:

| Preset | Paper model | F1 EE / EI (BG, grating) | F1 EE / EI (onset) | LGN E / I (BG, grating) | LGN E / I (onset) | F2 equality case |
| --- | --- | --- | --- | --- | --- | --- |
| `disordered_lgn` (default, alias `high_cx`) | D0 | 2.25 / 1.50 | 2.25 / 1.50 | 1.15 / 1.20 | 1.15 / 1.20 | 0.92 |
| `low_lgn` | L1 | 1.30 / 1.20 | 1.30 / 1.30 | 1.11 / 1.15 | 1.07 / 1.20 | 0.90 |

LGN values are initial gains. EE and EI denote E-to-E and E-to-I.
`model_config` supplies run settings. `prepare_inputs` resolves them for the
selected condition, including `onset_f1_ei_scale` when specified. The raw
`param_v1` in a snapshot only supplies base parameters. Use the effective
`param_v1` returned by `prepare_inputs` for direct solver calls.

Each `.mat` file contains 11 runtime variables: `param`, `param_v1`, `init_v1`,
`kernel3`, `grid`, `Cat`, `Cat_i`, `LVwire`, `LVwire_i`, `inde`, and `indi`.
Use `S = load('data/disordered_lgn.mat')` to inspect them without polluting the
base workspace.

## Network Geometry and Connectivity

- **Cortical patch**: 4 hypercolumns covering $0.5^\circ \times 0.5^\circ$ of
  visual space, with periodic (torus) boundary conditions.
- **Populations**: 13,689 excitatory (E) neurons on a $117 \times 117$ grid,
  2,401 inhibitory (I) neurons on a $49 \times 49$ grid, and 110 LGN afferents
  (55 ON, 55 OFF) on a $10 \times 11$ grid (`grid`).
- **Central analysis ROI**: `inde(1,:)` selects 841 E neurons (594 simple, 247
  complex) and `indi(1,:)` selects 145 I neurons in the central hypercolumn,
  which prefers **vertical** gratings.
  - In `disordered_lgn`, the 247 central complex cells partition into 58 low
    (2--5 LGN), 86 medium (7--8 LGN), and 103 high (10--11 LGN).
  - In `low_lgn`, the 247 central complex cells partition into 74 (0 LGN), 81
    (1 LGN), and 92 (2 LGN).
- **Connectivity convention**: Presynaptic row to postsynaptic column
  (`cmee`: E->E, `cmie`: E->I, `cmei`: I->E, `cmii`: I->I).
- **Network generation scripts**: Standalone scripts illustrating Section 2
  template and connectivity construction are provided under `scripts/`. By
  default, simulations load the fixed `.mat` snapshots above so runs are
  directly comparable across users.

### Fixed network revisions

- Both models use the same `LVwire_i`. The coordinates of the postsynaptic
  I cells determine the LGN neighborhoods for 634 previously reassigned
  rows. Of those, 623 rows changed and 11 already matched. Each I cell
  retains its original number of inputs. LGN-to-E and recurrent wiring
  remain unchanged.
- In Low-LGN, the 164 E cells with `Cat(:,1)==7` and `Cat(:,2)==4` had no
  assigned L6 coefficient. Their `l6cof` is now 38, the value used by the
  reference run for this group. The choice of 38 is a modeling assumption
  based on the five-input simple cells.
- Historical scripts that expect the old 16/25 ms snapshots and apply their
  own repairs require the earlier release at Git revision `e26b742`.
  Applying an additional shift to these snapshots would change the delays.

## Base Synaptic Weights and Cortical Dynamics

Both snapshots store base synaptic weights in `param_v1`:

- `see = 0.0245`, `sie = 0.0176`, `sei = 0.051`, `sii = 0.09`
- `selgn = 0.0529`, `silgn = 0.09881`
- `sel6 = 0.0072`, `sil6 = 0.0059`, `segabab = 1.5`

Model-specific connectivity (`cmee`, `Cat`, `LVwire`) and lookup tables
(`l6cof`, `seetfm`, `sei_list`, `sincre_e`) are loaded from the corresponding
snapshot.

In `src/V1_4_fast.m` (integration step `dt = 0.1 ms`):

- **Membrane leak**: $\tau_{\text{leak}}^E = 20\text{ ms}$,
  $\tau_{\text{leak}}^I = 15\text{ ms}$.
- **Reversal potentials & threshold**: $V^E = 14/3$, $V^I = -2/3$, base spike
  threshold $V_{\text{thresh}} = 1$, reset $V_{\text{rest}} = 0$. After an E
  spike, the threshold increment is set to `0.5` and decays exponentially with
  $\tau_{\text{thresh}} = 5.05\text{ ms}$.
- **Synaptic time constants (rise / decay)**:
  - AMPA: `0.5 / 2 ms` (LGN, L4, L6; 80% of L4/L6 EPSC)
  - NMDA: `2 / 80 ms` (20% of L4/L6 EPSC)
  - GABA-A: `0.5 / 5 ms`
  - GABA-B: `3 / 100 ms` (triggered when an E cell receives >265 I spikes in 30 ms)
- **Short-term depression ($F_1$ curves)**:

```matlab
e_decay = ([1.2 1.2 1.2 1.20 1.19 1.16 1.12 1.07 1 0.96 0.94 0.92] - 0.92) * f1_ee_scale / 3 + 0.92;
i_decay = ([1.1 1.02 0.98 0.96 0.95 0.95 0.95 0.95 0.95 0.95 0.95 0.95] - 0.95) * f1_ei_scale / 1.5 + 0.95;
```

  With `disordered_lgn` (`2.25 / 1.5`), the initial multipliers are `1.13` and
  `1.10`. With `low_lgn` (`1.3 / 1.2`), they are `~1.0413` and `1.07`.
  The Low-LGN onset EI scale is `1.3`, giving an initial multiplier of `1.08`.
- **F2 equality case**. When `see_check == 0.92`, the lookup value is
  at least `0.92` and the interspike interval is at most 133 ms, both
  outgoing multipliers use `f2_equal_branch`. The threshold stays at 0.92
  for both models.
- **Ambient conductance**: Ornstein-Uhlenbeck process updated each step.
- **Layer 6 feedback**: Computed from a $21 \times 21$ Gaussian-weighted local
  E firing rate (89% simple, 11% complex) mapped through `L6tfm`, with
  activity-dependent facilitation.

## Visual Stimuli and LGN Inputs

- **Spatial & temporal kernels**: Loaded from `kernel3` (1 ms temporal sampling;
  18 ms OFF and 27 ms ON leading zeros). Both temporal kernels have 423 samples.
  The first nonzero samples have MATLAB indices 19 and 28. The ON waveform
  retains the raw simulation sample order. `cfg.kernel_extra_delay_ms` adds
  the same optional delay to both kernels and defaults to zero.
- **LGN LIF parameters**: `c = 0.001`, `IB = 0.1`, `tau_leak = 0.1` (rate in
  $\text{ms}^{-1}$, i.e., 10 ms time constant), `lambda = 1`, `dt = 0.1 ms`,
  `s_ex = 0.075`, `v_th = 1.15`.
- **Drifting grating geometry**: Fixed at SF = 2.5 cycles/degree and speed = 4
  degrees/second (`param.speed = 0.004` deg/ms, TF = 10 Hz).
  - `cfg.direction = [1 0]` or `[-1 0]`: **vertical** grating drifting right or
    left (**optimal** orientation for the central ROI).
  - `cfg.direction = [0 1]` or `[0 -1]`: **horizontal** grating drifting up or
    down (**orthogonal** orientation for the central ROI).
- **LGN synaptic gain rules**:
  - `bg` and `grating` use `src/ex_gen2.m` (history-dependent step transitions
    from `lgn_gain_e_initial / lgn_gain_i_initial` to `1.12 / 1.05` and `1.0`).
  - `onset` uses `src/ex_gen_onset_test.m`. Each afferent uses its first
    gain up to and including `onset_s`, follows its 20-spike curve after
    onset and uses gain 1 thereafter. The excursions from 1 in the E template
    are multiplied by 15/25 (D0) or 7/25 (L1). Both I curves use 20/28.

## Trial settings

For both Fig. 5 examples, set `cfg.direction = [1 0]`, `cfg.phase_pi = 0`,
`cfg.backend = 'matlab'` and `cfg.v1_seed = []`. Use one row per call to
`run_simulation`. The seeds below are `cfg.lgn_seed`.

| Model | Condition | Duration (s) | Onset (s) | LGN seed | ROI spikes |
| --- | --- | --- | --- | --- | --- |
| D0 (cell 7299) | `grating` | 3 | 0 | 1291022201 | 100692 |
| D0 (cell 7299) | `onset` | 2.5 | 1.5 | 1291022801 | 47773 |
| L1 (cell 6959) | `grating` | 4 | 0 | 1273000201 | 131836 |
| L1 (cell 6959) | `onset` | 2.5 | 1.5 | 1273000601 | 37157 |

After `setup`, `folders = check_fig5()` runs all four trials in this order.
It checks spike counts and every 0.1 ms event tick against the archived
LGN and ROI trains. This optional test takes several minutes. Exact replay
depends on the MATLAB version and floating-point environment (reference
platform MATLAB R2025b, Windows x64).

The LGN stage runs for `max(7, cfg.duration_s)` seconds. The V1 stage uses
only events within `cfg.duration_s`. A grating has 1,000 leading blank
**spatial** samples at 0.001 degree each. Onset trials use `LGN4` with the
specified onset time and no spatial prefix. Background uses zero contrast.

MATLAB continues the LGN random stream by default. An explicit numeric
`cfg.v1_seed` resets the V1 generator. The native C++ generator uses
`cfg.lgn_seed` if `cfg.v1_seed` is empty and produces different spike trains.
