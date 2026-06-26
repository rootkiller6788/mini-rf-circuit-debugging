# Course Tree — Phase Noise & Oscillator Measurement

## Prerequisite Dependency Tree

```
Level 0: Mathematics Foundation
  ├── Calculus (integration, differentiation, Taylor series)
  ├── Probability/Statistics (Gaussian noise, confidence intervals, BER)
  ├── Fourier Analysis (power spectral density, Wiener-Khinchin theorem)
  ├── Laplace Transform (s-domain transfer functions for PLL)
  └── Linear Algebra (least squares fitting, normal equations)

Level 1: Electronics Foundation
  ├── Circuit Theory (RLC resonance, Q-factor, impedance)
  ├── Semiconductor Physics (flicker noise, shot noise, thermal noise)
  ├── Analog Electronics (amplifier noise figure, feedback systems)
  └── RF/Microwave (S-parameters, mixers, phase detectors, delay lines)

Level 2: Phase Noise & Oscillator Theory (THIS MODULE)
  ├── L1: Definitions (phase noise, Allan variance, jitter types)
  ├── L2: Core Concepts (dBc conversion, AM-PM, noise floor)
  ├── L3: Math Structures (power-law model, ISF, PLL transfer functions)
  ├── L4: Fundamental Laws (Leeson, Hajimiri-Lee, Friis)
  ├── L5: Algorithms (Allan variance, jitter computation, PLL synthesis)
  ├── L6: Canonical Problems (oscillator characterization, PLL budgeting)
  ├── L7: Applications (GPS, 5G NR, general RF measurement)
  ├── L8: Advanced Topics (cross-correlation, cyclostationary ISF, DSM)
  └── L9: Research Frontiers (cryogenic, OEO, MEMS)

Level 3: Dependent Modules
  ├── mini-wireless-mobile-comm (LO phase noise in transceivers)
  ├── mini-radar-remote-sensing (pulsed oscillator measurement)
  ├── mini-navigation-positioning (GPS OCXO stability)
  └── mini-communication-principle (phase noise impact on BER/EVM)
```

## Internal Dependencies Within This Module

```
phase_noise_defs.h/.c (foundation)
  ├── oscillator_model.h/.c (Leeson, Hajimiri-Lee)
  │   └── pll_noise.h/.c (PLL noise synthesis)
  ├── phase_noise_measure.h/.c (measurement methods)
  │   └── pll_noise.h/.c (PLL measurement method)
  ├── allan_variance.h/.c (frequency stability)
  │   └── oscillator_model.h/.c (power-law conversion)
  └── jitter_analysis.h/.c (jitter computation)
      └── oscillator_model.h/.c (phase noise integration)
```

## Build Order
1. `phase_noise_defs.c` — no internal dependencies
2. `oscillator_model.c` — depends on phase_noise_defs.h
3. `phase_noise_measure.c` — depends on phase_noise_defs.h, oscillator_model.h
4. `allan_variance.c` — depends on phase_noise_defs.h
5. `jitter_analysis.c` — depends on phase_noise_defs.h
6. `pll_noise.c` — depends on phase_noise_defs.h, oscillator_model.h
