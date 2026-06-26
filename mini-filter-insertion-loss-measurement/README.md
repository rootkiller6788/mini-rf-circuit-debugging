# Mini Filter Insertion Loss Measurement — mini-filter-insertion-loss-measurement

RF filter insertion loss measurement using Vector Network Analyzer (VNA) techniques.
Covers calibration, error correction, de-embedding, and uncertainty analysis.

## Module Status: COMPLETE ✅

- **L1-L6: Complete** — All core definitions, concepts, math structures, laws, algorithms, and canonical problems fully implemented
- **L7: Complete** — 3 application examples (5G NR n78, WiFi 2.45 GHz, Keysight 85052B cal)
- **L8: Partial+** — 3 advanced topics (Monte Carlo uncertainty, AFR, TRL)
- **L9: Partial** — 4 research frontiers documented

## Nine-Level Knowledge Coverage

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| L1 | Definitions | ✅ Complete | 16 struct types, 8 enums, 8 validation functions |
| L2 | Core Concepts | ✅ Complete | S-parameters, impedance matching, VNA concepts |
| L3 | Math Structures | ✅ Complete | Complex algebra, S/ABCD/T/Y conversions, cascading |
| L4 | Fundamental Laws | ✅ Complete | Reciprocity, passivity, losslessness, Friis, Rollett |
| L5 | Algorithms | ✅ Complete | 29 algorithms (SOLT, TRL, BW extraction, uncertainty) |
| L6 | Canonical Problems | ✅ Complete | 3 working examples with full measurement pipelines |
| L7 | Applications | ✅ Complete | 5G NR, WiFi, calibration kit applications |
| L8 | Advanced Topics | ⚠️ Partial+ | Monte Carlo, AFR, TRL implemented |
| L9 | Research Frontiers | ⚠️ Partial | On-wafer, OTA, AI-cal, quantum (documented) |

## Core Definitions (L1)

- **Insertion Loss**: IL = -20·log₁₀(|S₂₁|) [dB]
- **Return Loss**: RL = -20·log₁₀(|S₁₁|) [dB]
- **S-Parameters**: 2-port scattering matrix at each frequency
- **3-dB Bandwidth**: BW where IL increases 3 dB from passband minimum
- **Shape Factor**: SF₆₀/₃ = BW₆₀dB / BW₃dB
- **Quality Factor**: Q = f₀ / BW₃dB (loaded Q)
- **Passband Ripple**: max IL variation within passband
- **Group Delay**: τ_g = -dφ/dω
- **VSWR**: (1+|Γ|)/(1-|Γ|)
- **Type A/B Uncertainty**: Per GUM (JCGM 100:2008)
- **De-embedding**: Removal of test fixture effects

## Core Theorems (L4)

| Theorem | Formula | Verification |
|---------|---------|-------------|
| Reciprocity | S₂₁ = S₁₂ for isotropic media | `check_reciprocity()` in filter_il_theory.c |
| Passivity | ‖S‖ ≤ 1 in induced 2-norm | `check_passivity()` in filter_il_theory.c |
| Losslessness | SᴴS = I (unitary) | `check_losslessness()` in filter_il_theory.c |
| Kramers-Kronig | Minimum-phase constraint | `check_causality_phase_deviation()` |
| Friis Noise | F_total = F₁ + Σ(Fᵢ-1)/∏Gⱼ | `friis_cascaded_noise_factor()` |
| Rollett Stability | K > 1 ⇒ unconditionally stable | `rollett_stability_k()` |
| Butterworth | \|H(jω)\|² = 1/(1+ω²ᴺ) | `butterworth_lpf_mag()` |
| Chebyshev | \|H(jω)\|² = 1/(1+ε²T²_N(ω)) | `chebyshev1_lpf_mag()` |
| Welch-Satterthwaite | ν_eff = u_c⁴/Σ(cᵢ⁴uᵢ⁴/νᵢ) | In `compute_combined_uncertainty()` |
| Maximum Power Transfer | Z_L = Z_S* for max power | `input_impedance()`, `output_impedance()` |

## Core Algorithms (L5)

| Algorithm | Function | Source |
|-----------|----------|--------|
| SOLT 12-term calibration | `calibrate_solt_full()` | filter_il_calibrate.c |
| TRL 8-term calibration | `calibrate_trl()` | filter_il_calibrate.c |
| One-port 3-term calibration | `calibrate_one_port()` | filter_il_calibrate.c |
| 3-dB bandwidth extraction | `find_bandwidth_crossing()` | filter_il_measure.c |
| Passband ripple detection | `measure_passband_ripple()` | filter_il_measure.c |
| Filter order from S₂₁ slope | `estimate_filter_order_from_slope()` | filter_il_measure.c |
| Full measurement pipeline | `measure_filter_full()` | filter_il_measure.c |
| Moving average smoothing | `moving_average_s21()` | filter_il_measure.c |
| Type A uncertainty (GUM) | `type_a_uncertainty()` | filter_il_uncertainty.c |
| Combined uncertainty (GUM) | `compute_combined_uncertainty()` | filter_il_uncertainty.c |
| Welch-Satterthwaite DOF | In `compute_combined_uncertainty()` | filter_il_uncertainty.c |
| Monte Carlo simulation | `monte_carlo_il_uncertainty()` | filter_il_uncertainty.c |
| ABCD de-embedding | `abcd_deembed()` | filter_il_deembed.c |
| T-parameter de-embedding | `t_deembed()` | filter_il_deembed.c |
| AFR (Auto Fixture Removal) | `afr_estimate_fixture_from_2x_thru()` | filter_il_deembed.c |
| Open-Short de-embedding | `open_short_deembed()` | filter_il_deembed.c |
| Port extension | `port_extension_sweep()` | filter_il_deembed.c |
| S→ABCD conversion | `s_to_abcd()` | filter_il_theory.c |
| ABCD→S conversion | `abcd_to_s()` | filter_il_theory.c |
| S→T conversion | `s_to_t()` | filter_il_theory.c |
| Two-port cascade | `cascade_s_params()` | filter_il_theory.c |
| Phase unwrapping | `unwrap_phase_rad()` | filter_il_theory.c |
| Group delay computation | `compute_group_delay()` | filter_il_theory.c |
| Phase linearity RMS | `phase_linearity_rms()` | filter_il_theory.c |
| Mismatch uncertainty | `uncertainty_mismatch_db()` | filter_il_uncertainty.c |
| Noise floor uncertainty | `uncertainty_noise_db()` | filter_il_uncertainty.c |
| Full uncertainty budget | `build_filter_il_uncertainty_budget()` | filter_il_uncertainty.c |
| Calibration quality score | `calibration_quality_score()` | filter_il_calibrate.c |
| Error term interpolation | `interpolate_12term_errors()` | filter_il_calibrate.c |

## Canonical Problems (L6)

1. **Butterworth BPF IL measurement** — `examples/example_simple_il.c`
   WiFi 2.45 GHz bandpass filter, full characterization pipeline

2. **VNA SOLT calibration** — `examples/example_vna_calibration.c`
   Keysight 85052B 3.5mm cal kit, 12-term error correction

3. **Complete filter characterization** — `examples/example_filter_characterize.c`
   5G NR n78 band (3.3-3.8 GHz), Chebyshev filter with uncertainty budget

## Course Mapping (Nine Schools)

| School | Course | Topic Mapped |
|--------|--------|-------------|
| MIT | 6.630 EM Waves | S-parameter theory, two-port networks |
| Stanford | EE359 Wireless | VNA calibration, S-parameter measurement |
| Berkeley | EE117 EM | Scattering parameters, impedance |
| Illinois | ECE 451 EM | Microwave measurements |
| Michigan | EECS 411 Microwave | Filter measurement, TRL calibration |
| Georgia Tech | ECE 6350 EM | Network analyzer techniques |
| TU Munich | HF Engineering | Filter characterization, VNA |
| ETH | 227-0455 EM Waves | Calibration, precision measurement |
| Tsinghua | 电磁场 | Microwave network theory |

## Building

```bash
make          # Build library and run tests
make examples # Build example programs
make clean    # Clean build artifacts
```

## File Structure

```
mini-filter-insertion-loss-measurement/
├── Makefile                         # Build system
├── README.md                        # This file
├── include/                         # Header files (4 files)
│   ├── filter_il_defs.h            # Core definitions, enums, structs
│   ├── filter_il_theory.h          # S/ABCD/T conversions, transfer fns
│   ├── filter_il_measure.h         # Measurement algorithms
│   └── filter_il_calibrate.h       # Calibration and error correction
├── src/                             # Implementation (7 files)
│   ├── filter_il_defs.c            # Math utilities, validation
│   ├── filter_il_theory.c          # Theory implementation
│   ├── filter_il_measure.c         # Measurement pipeline
│   ├── filter_il_calibrate.c       # SOLT, TRL, response calibration
│   ├── filter_il_uncertainty.c     # GUM uncertainty analysis
│   ├── filter_il_deembed.c         # De-embedding algorithms
│   └── filter_il_verify.lean       # Lean 4 formal verification
├── tests/
│   └── test_filter_il.c            # Comprehensive test suite
├── examples/                        # End-to-end examples (3 files)
│   ├── example_simple_il.c
│   ├── example_vna_calibration.c
│   └── example_filter_characterize.c
├── docs/                            # Knowledge documents (5 files)
│   ├── knowledge-graph.md          # L1-L9 coverage table
│   ├── coverage-report.md          # Coverage assessment
│   ├── gap-report.md               # Missing items
│   ├── course-alignment.md         # Nine-school mapping
│   └── course-tree.md              # Dependency tree
├── demos/
└── benches/
```

## Key References

- Pozar, "Microwave Engineering", 4th ed. — Ch.4 (Network Analysis), Ch.8 (Filters)
- Dunsmore, "Handbook of Microwave Component Measurements" — Ch.3 (Cal), Ch.7 (De-embed)
- Engen & Hoer, "Thru-Reflect-Line", IEEE T-MTT 1979
- JCGM 100:2008 (GUM) — Guide to the Expression of Uncertainty
- Keysight AN 1287-3 — Applying Error Correction to NA Measurements
- NIST Technical Note 1520 — VNA Uncertainty
