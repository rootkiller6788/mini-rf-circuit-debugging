# mini-rf-circuit-debugging

From-scratch, zero-dependency C implementations of RF circuit debugging techniques: VSWR & return loss measurements, filter insertion loss characterization, impedance matching network tuning, oscillator phase noise analysis, amplifier bias-stability evaluation, SMA connector board-launch design, shielding-cavity isolation assessment, and software-defined radio signal processing.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|---|---|---|
| [mini-antenna-vswr-return-loss-test](mini-antenna-vswr-return-loss-test/) | VSWR, return loss, reflection coefficient, Smith chart, VNA calibration (SOLT/TRL), impedance matching, S-parameters | MIT 6.630, Stanford EE359, Berkeley EE117 |
| [mini-filter-insertion-loss-measurement](mini-filter-insertion-loss-measurement/) | Insertion loss measurement, filter theory, VNA error correction, calibration, S-parameter de-embedding | MIT 6.630, Stanford EE359, Michigan EECS 411 |
| [mini-matching-network-lc-stub-tuning](mini-matching-network-lc-stub-tuning/) | L-network design, T/Pi network synthesis, single/double-stub tuning, quarter-wave transformer, Q-factor control | MIT 6.630, Stanford EE359, Georgia Tech ECE 6350 |
| [mini-phase-noise-oscillator-measure](mini-phase-noise-oscillator-measure/) | Phase noise measurement, Leeson model, Hajimiri-Lee model, Allan variance, jitter analysis, PLL noise budgeting | MIT 6.776, Stanford EE314, UCLA EE215A |
| [mini-rf-amplifier-bias-stability-measure](mini-rf-amplifier-bias-stability-measure/) | Bias network design, Rollett K-factor, stability circles, thermal analysis, amplifier characterization circuits | MIT 6.776, Stanford EE314, Berkeley EE242 |
| [mini-rf-connector-sma-board-launch](mini-rf-connector-sma-board-launch/) | SMA connector geometry, board launch design, transmission line modeling, de-embedding, VNA calibration | MIT 6.630, Georgia Tech ECE 6350, ETH 227-0455 |
| [mini-rf-shielding-cavity-isolation](mini-rf-shielding-cavity-isolation/) | RF shielding theory, cavity resonator modes, aperture leakage, seam transfer impedance, shielding effectiveness | MIT 6.630, Stanford EE359, Missouri S&T EE 360 |
| [mini-software-defined-radio-sdr-lab](mini-software-defined-radio-sdr-lab/) | Digital down conversion (DDC), NCO/CORDIC, AM/FM demodulation, FIR filter design, IQ signal processing | Stanford EE359, Berkeley EE123, MIT 6.02 |

## Design Philosophy

- **Zero dependencies** — only ISO C standard library (C99/C11); no external math or RF libraries required.
- **From scratch** — every algorithm is built from first principles: Smith chart computations, S-parameter algebra, Leeson equation, Rollett stability, CORDIC rotation.
- **Measurement-driven** — code is structured around real-world RF bench measurements: VNA sweeps, spectrum analyzer traces, oscilloscope time-domain captures.
- **Layered knowledge** — headers are annotated with knowledge layers (L1 definitions through L6 experiments) and textbook references (Pozar, Gonzalez, Ludwig & Bogdanov).

## Building

Each sub-module compiles independently with any C99-compliant compiler. Example:

```bash
cd mini-antenna-vswr-return-loss-test
gcc -std=c99 -O2 -Wall -Wextra -o build/antenna_vswr_test \
    src/*.c -Iinclude -lm
./build/antenna_vswr_test
```

To build all sub-modules:

```bash
for sm in mini-*/; do
    echo "Building $sm..."
    (cd "$sm" && mkdir -p build && gcc -std=c99 -O2 -Wall -Wextra -o build/main src/*.c -Iinclude -lm)
done
```

## Project Structure

```
mini-rf-circuit-debugging/
├── mini-antenna-vswr-return-loss-test/      # VSWR, return loss, Smith chart, VNA SOLT/TRL calibration
├── mini-filter-insertion-loss-measurement/   # Filter insertion loss, error correction, de-embedding
├── mini-matching-network-lc-stub-tuning/     # L-networks, T/Pi synthesis, single/double-stub tuning
├── mini-phase-noise-oscillator-measure/      # Leeson/Hajimiri-Lee models, Allan variance, PLL noise
├── mini-rf-amplifier-bias-stability-measure/ # Bias networks, Rollett K-factor, thermal stability
├── mini-rf-connector-sma-board-launch/       # SMA geometry, board launch, de-embedding, VNA calibration
├── mini-rf-shielding-cavity-isolation/       # Cavity resonators, aperture leakage, shield effectiveness
├── mini-software-defined-radio-sdr-lab/      # DDC, NCO/CORDIC, AM/FM demod, FIR filter design
├── .gitignore                                # Build artifacts, IDE files, OS files
├── README.md                                 # This file (English)
└── README-CN.md                              # Chinese version
```

## License

MIT License — see individual sub-module directories for details.
