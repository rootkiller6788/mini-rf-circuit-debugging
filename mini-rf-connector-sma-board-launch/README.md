# mini-rf-connector-sma-board-launch

SMA Connector Board Launch Design & Analysis Library — RF/microwave connector-to-PCB transition design, VNA calibration, and de-embedding.

## Module Status: COMPLETE ✅

- **L1-L6**: Complete (all core definitions, concepts, math structures, laws, algorithms, canonical problems)
- **L7**: Partial+ (3 applications: 5G mmWave test fixture, amplifier de-embedding, field solver validation)
- **L8**: Partial+ (5/9 advanced topics: Debye, Djordjevic-Sarkar, Kobayashi dispersion, conformal mapping, surface roughness)
- **L9**: Partial (documented, not implemented — research frontiers)

## Quick Start

```bash
make all          # Build the static library libsma_launch.a
make test         # Run all unit tests (70+ assertions)
make examples     # Run all examples
make linecount    # Verify include/ + src/ ≥ 3000 lines
make check        # Run filler/stub/safety scans
```

## Core Definitions (L1)

| Term | Definition | Code |
|------|-----------|------|
| VSWR | (1+|Γ|)/(1-|Γ|) | `sma_vswr_from_gamma()` |
| Return Loss | -20·log₁₀(|Γ|) [dB] | `sma_return_loss()` |
| Insertion Loss | -20·log₁₀(|S₂₁|) [dB] | `sma_insertion_loss()` |
| Reflection Γ | (Z_L-Z₀)/(Z_L+Z₀) | `sma_reflection_coefficient()` |
| SMA Z₀ | (60/√ε_r)·ln(b/a) [Ω] | `sma_coaxial_z0()` |
| Microstrip Z₀ | Wheeler formula | `sma_microstrip_z0()` |
| Skin Depth δ | √(ρ/(πfμ₀μᵣ)) [m] | `sma_skin_depth()` |

## Core Theorems (L4)

| Theorem | Formula | Code/File |
|---------|---------|-----------|
| Wheeler's Formula | Z₀(ms) = f(w/h, ε_r) | `sma_microstrip_z0()` |
| Telegrapher's Eq | dV/dz = -(R+jωL)I | `sma_gamma_from_rlgc()` |
| Friis Cascade NF | F_total = F₁+(F₂-1)/G₁ | `sma_cascade_noise_figure()` |
| Quarter-wave Z | Z_qwt = √(Z₀·Z_L) | `sma_quarter_wave_z()` |
| TE11 Cutoff | f_c = c₀/(π(a+b)√ε_r) | `sma_te11_cutoff_frequency()` |
| Rollett K-factor | K = stability criterion | `sma_rollet_k_factor()` |

## Core Algorithms (L5)

| Algorithm | Purpose | Code |
|-----------|---------|------|
| SOLT Calibration | 12-term VNA error correction | `sma_full_2port_solt()` |
| TRL Calibration | Reference-plane calibration | `sma_trl_calibration()` |
| TDR Layer Peeling | Impedance profile reconstruction | `sma_tdr_impedance_profile()` |
| Klopfenstein Taper | Optimal impedance matching taper | `sma_klopfenstein_taper()` |
| FDM Laplace Solver | 2D field computation (Gauss-Seidel SOR) | `fd_laplace_sor()` |
| De-embedding | Fixture removal | `sma_fixture_removal()` |

## Canonical Problems (L6)

1. **Edge-Mount SMA Launch**: Design optimal geometry for given PCB → `example_edge_mount.c`
2. **VNA Calibration & De-embedding**: Characterize DUT through connector fixtures → `example_deembedding.c`
3. **Field Solver Validation**: Compare analytical vs numerical impedance → `example_field_solver.c`

## Nine-School Curriculum Mapping

| School | Course | Coverage |
|--------|--------|----------|
| MIT | 6.630 EM Waves | S-parameters, ABCD, Telegrapher's equations |
| Stanford | EE359 Wireless | RF front-end, VNA calibration |
| Berkeley | EE117 EM Waves | Microstrip, CPW, Wheeler's formula |
| Illinois | ECE 451 Microwave | Connector transitions, calibration |
| Michigan | EECS 411 Microwave | Coaxial lines, skin effect, loss |
| Georgia Tech | ECE 6350 EM | FDM field solving |
| TU Munich | HF Engineering | SMA connector design, TE11 modes |
| ETH | 227-0455 EM | Guided waves, coaxial/microstrip |
| 清华 | 电磁场/通信原理 | Coaxial analysis, noise figure |

## File Structure

```
mini-rf-connector-sma-board-launch/
├── Makefile                      # make test/all/clean/linecount/check
├── README.md                     # This file
├── include/
│   ├── sma_connector.h           # SMA connector definitions & physics
│   ├── sma_launch_geometry.h     # Board launch geometry & microstrip/CPW
│   ├── sma_rf_params.h           # S-parameters, VSWR, calibration, Friis
│   ├── sma_transmission_line.h   # RLGC, Telegrapher's eq, TDR, dispersion
│   └── sma_calibration.h         # Error models, SOLT, TRL, gating
├── src/
│   ├── sma_connector.c           # Skin effect, dielectric loss, SMA specs
│   ├── sma_launch_geometry.c     # Microstrip/CPW/Stripline, taper design
│   ├── sma_rf_params.c           # S-param math, SOLT/TRL, de-embedding
│   ├── sma_transmission_line.c   # RLGC, TDR, dielectric dispersion
│   ├── sma_calibration.c         # Error models, gate, acceptance test
│   ├── sma_field_solver.c        # 2D FDM Laplace solver, microstrip field
│   └── sma_launch.lean           # Lean 4 formalization (16 theorems)
├── tests/
│   └── test_sma_core.c           # 70+ assertions covering L1-L6
├── examples/
│   ├── example_edge_mount.c      # 5G mmWave launch design workflow
│   ├── example_deembedding.c     # VNA cal + amplifier de-embedding
│   └── example_field_solver.c    # FDM vs analytical validation
├── demos/                        # (reserved)
├── benches/                      # (reserved)
└── docs/
    ├── knowledge-graph.md        # Full L1-L9 knowledge map
    ├── coverage-report.md        # Per-level completion assessment
    ├── gap-report.md             # Missing items by priority
    ├── course-alignment.md       # Nine-school course mapping detail
    └── course-tree.md            # Prerequisite dependency tree
```

## Key References

- Wheeler, "Transmission-Line Properties of a Strip...," IEEE MTT-25, 1977
- Pozar, "Microwave Engineering," 4th ed., 2011
- Engen & Hoer, "Thru-Reflect-Line," IEEE MTT-27, 1979
- Djordjevic & Sarkar, "Wideband Characterization of FR-4," IEEE EMC, 2001
- Klopfenstein, "A Transmission Line Taper of Improved Design," IRE, 1956
- Kobayashi, "Dispersion Formula for Microstrip," IEEE MTT-36, 1988
- Agilent AN 1287-3, "Network Analyzer Calibration"
- Keysight AN 1364-1, "De-embedding S-Parameter Networks"
- MIL-STD-348 / IEC 60169-15, SMA connector specifications

## Build Requirements

- C11 compiler (gcc or clang)
- POSIX math library (-lm)
- Lean 4 (optional, for formalization verification only)
