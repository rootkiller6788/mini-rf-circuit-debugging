# Course Alignment — Phase Noise & Oscillator Measurement

## Nine-School Curriculum Mapping

| School | Course | Topics Covered | Implementation |
|--------|--------|----------------|----------------|
| **MIT** | 6.630 EM Waves | Resonator Q, cavity noise, oscillator fundamentals | `leeson_phase_noise`, `leeson_resonator_bandwidth` |
| **Stanford** | EE359 Wireless Comm | LO phase noise, PLL synthesis, jitter in receivers | `pll_synthesize_output_noise`, `jitter_from_phase_noise` |
| | EE247 RF/Optical | Oscillator design, ISF theory, cyclostationary noise | `hajimiri_lee_phase_noise`, `isf_waveform_init` |
| **Berkeley** | EE105 Analog Circuits | Oscillator noise, Leeson model, flicker noise | `leeson_phase_noise`, `leeson_flicker_corner` |
| | EE123 DSP | Clock jitter in ADCs, phase noise integration | `jitter_rms_phase`, `jitter_eye_closure_ui` |
| **Illinois** | ECE 310 DSP | Timing jitter effects, Allan variance | `allan_compute_overlapping` |
| | ECE 459 Comm | Frequency synthesis, PLL phase noise | `pll_noise_budget_report` |
| **Michigan** | EECS 411 Microwave | Oscillator measurement, delay line discriminator | `measure_delay_line_sensitivity` |
| | EECS 455 Comm | LO requirements, phase noise masks | `phase_noise_validate_measurement` |
| **Georgia Tech** | ECE 6350 EM | Cross-correlation measurement, system noise floor | `measure_crosscorr_noise_reduction` |
| | ECE 6601 Comm | PLL modeling, fractional-N synthesis | `pll_fracn_quantization_noise` |
| **TU Munich** | High-Freq Engineering | Oscillator characterization, Allan variance, PLL design | `allan_variance_t`, `pll_config_t` |
| **ETH** | 227-0455 HF Engineering | Microwave oscillator design, phase noise measurement | Full module coverage |
| **Tsinghua** | Signal & Systems | Fourier analysis foundation for phase noise PSD | `phase_noise_dbc_to_sphi` |
| | Communication Principles | Phase noise impact on BER, jitter budget | `jitter_budget_totalize` |

## Key Textbook References

| Textbook | Author | Topics |
|----------|--------|--------|
| Phase Noise and Frequency Stability in Oscillators | Rubiola (2009) | Comprehensive phase noise theory and measurement |
| Phaselock Techniques, 3rd Ed. | Gardner (2005) | PLL theory, noise analysis |
| PLL Performance, Simulation, and Design, 4th Ed. | Banerjee (2006) | Practical PLL design, spur analysis |
| Jitter, Noise, and Signal Integrity at High-Speed | M.P. Li (2007) | Jitter analysis, bathtub curves |
| Handbook of Frequency Stability Analysis | Riley, NIST SP 1065 | Allan variance, noise types |
| Microwave Circuit Design | Vendelin, Pavio, Rohde (2005) | AM-PM conversion, oscillator design |
