# mini-rf-amplifier-bias-stability-measure

## Module Status: COMPLETE

**RF Amplifier Bias Stability Measurement** — DC bias design, stability analysis,
thermal management, and measurement techniques for RF power amplifiers.

---

## 九层知识覆盖摘要 (Knowledge Coverage)

| Level | Name | Status | Key Items |
|-------|------|--------|-----------|
| **L1** | Definitions | **Complete** | Q-point, Amplifier classes (A/B/AB/C/D/E/F/J), S-parameters, K-factor, mu-factor, thermal resistance, P1dB, PAE, noise figure, conduction angle |
| **L2** | Core Concepts | **Complete** | Load line analysis, bias stability against beta, thermal runaway, stability circles, RF-DC isolation, temperature compensation |
| **L3** | Math Structures | **Complete** | Complex arithmetic for S-parameters, Ebers-Moll BJT model, thermal-electrical analogy, Newton-Raphson solver |
| **L4** | Fundamental Laws | **Complete** | Rollett stability criterion (K>1, |Delta|<1), Stern mu-factor, Edwards-Sinsky mu_es, Barkhausen criterion, Fourier heat conduction |
| **L5** | Algorithms/Methods | **Complete** | DC operating point solver, stability factor computation, bias network synthesis, thermal runaway prediction, frequency sweep |
| **L6** | Canonical Problems | **Complete** | Class A amplifier bias design, stability check across frequency, temperature compensation (SpaceX LEO thermal range) |
| **L7** | Applications | **Partial+** | WiFi 802.11 PA driver, satellite LNA bias (SpaceX/Tesla), GPS receiver LNA |
| **L8** | Advanced Topics | **Partial+** | Edwards-Sinsky geometric stability, continuous mode (Class J), GaN HEMT biasing |
| **L9** | Research Frontiers | **Partial** | Documented: 6G RIS PA biasing, quantum-limited amplifiers |

---

## 核心定义 (L1 Definitions)

- **Q-point**: DC voltage-current pair (Vce, Ic) at device terminals with no RF
- **Rollett K-factor**: K = (1-|S11|^2-|S22|^2+|Delta|^2) / (2*|S12*S21|)
- **Stern mu-factor**: mu = (1-|S11|^2) / (|S22-Delta*conj(S11)| + |S12*S21|)
- **Edwards-Sinsky mu_es**: Geometric distance to instability boundary
- **Conduction angle**: theta = 2*arccos((Vbe_bias-Vbe_on)/Vrf_peak)
- **Thermal resistance Rth_ja**: Junction-to-ambient [K/W]
- **PAE**: Power-added efficiency = 100*(Pout-Pin)/Pdc

## 核心定理 (L4 Theorems)

1. **Rollett (1962)**: Unconditional stability iff K > 1 AND |Delta| < 1
2. **Stern (1966)**: mu > 1 iff unconditionally stable (single parameter)
3. **Edwards-Sinsky (1992)**: mu_es > 1 iff unconditionally stable (geometric)
4. **Fourier Heat**: Tj = Ta + P_diss * Rth_ja
5. **Thermal Runaway**: dPdiss/dTj > 1/Rth_ja triggers positive feedback

## 核心算法 (L5 Algorithms)

- DC operating point: Newton-Raphson on Ebers-Moll equations
- Stability sweep: Frequency-domain K/mu/mu_es computation
- Bias network synthesis: Resistor selection for target Q-point
- Thermal runaway prediction: dIc/dT sensitivity analysis
- Bias stability: S_beta factor computation

## 九校课程映射

| School | Course | Topic |
|--------|--------|-------|
| MIT | 6.630 | RF amplifier design, stability |
| Stanford | EE314 | RF integrated circuits, PA design |
| Berkeley | EE142 | RF circuit design, stability analysis |
| Georgia Tech | ECE 6350 | EM and RF design |
| Michigan | EECS 411 | Microwave circuits, thermal design |
| TU Munich | High-Frequency Eng | PA biasing and thermal |
| ETH | 227-0455 | High-frequency electronics |

---

## Build & Test

```bash
make          # Build all object files
make test     # Run all tests
make examples # Run all examples
make clean    # Clean build artifacts
```

## File Structure

```
mini-rf-amplifier-bias-stability-measure/
  include/   (6 headers: bias_types, stability_factors, thermal_analysis,
              bias_network, measurement_circuit, rf_amplifier_model)
  src/       (6 C sources + 1 Lean formalization)
  tests/     (2 test suites: bias_core, stability)
  examples/  (3 end-to-end examples)
  docs/      (5 knowledge documents)
  Makefile
  README.md
```

---

## Module Status: COMPLETE

- L1-L6: Complete
- L7: Complete (3 applications: WiFi PA, GPS LNA, satellite LNA)
- L8: Partial (2/5 advanced topics implemented)
- L9: Partial (documented, not implemented)
