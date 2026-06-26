# Prerequisite Dependency Tree — SMA Connector Board Launch

## Dependencies (what this module needs)

```
SMA Connector Board Launch
├── Circuit Analysis (Z, Y, S, ABCD parameters)
│   ├── Impedance concept (Z = R + jX)
│   ├── Kirchhoff's laws (KVL, KCL)
│   └── Complex number arithmetic
├── Electromagnetic Waves
│   ├── Maxwell's equations → skin effect
│   ├── TEM/TE/TM mode theory
│   ├── Coaxial waveguide theory
│   └── Microstrip quasi-TEM theory
├── Transmission Line Theory
│   ├── Telegrapher's equations
│   ├── Characteristic impedance Z₀
│   ├── Reflection coefficient Γ
│   ├── VSWR concept
│   └── Smith chart (optional)
├── RF/Microwave Engineering
│   ├── S-parameter measurement basics
│   ├── Network analyzer operation
│   ├── Calibration concepts (SOLT, TRL)
│   └── Impedance matching (QWT, stub)
├── Digital Signal Processing
│   ├── DFT/FFT for time-domain gating
│   └── Digital filtering (windowing)
├── Numerical Methods
│   ├── Finite difference method
│   ├── Newton-Raphson iteration
│   ├── Numerical integration (Simpson, Gauss)
│   └── Matrix inversion (Gaussian elimination)
└── Materials Science (basic)
    ├── Conductor resistivity
    ├── Dielectric permittivity
    └── Loss tangent concept
```

## Dependents (what depends on this module)

```
SMA Connector Board Launch → provides:
├── mini-wireless-mobile-comm (RF front-end design)
├── mini-radar-remote-sensing (antenna-to-receiver interface)
├── mini-navigation-positioning (GPS receiver front-end)
├── mini-iot-edge-computing (wireless module integration)
├── mini-emc-signal-integrity (connector EMI/leakage)
└── mini-electronic-mfg-test (production RF testing)
```

## Learning Path

1. Start with circuit analysis and complex numbers
2. Learn transmission line theory (distributed vs lumped)
3. Understand S-parameters and network analyzer concepts
4. Study coaxial and microstrip geometries
5. Apply to real connector launch design
6. Master calibration and de-embedding techniques
