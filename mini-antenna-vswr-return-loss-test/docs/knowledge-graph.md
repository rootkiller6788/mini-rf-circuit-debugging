# Knowledge Graph ¡ª mini-antenna-vswr-return-loss-test

## L1: Definitions
- VSWR, Return Loss, Reflection Coefficient, Mismatch Loss
- Characteristic Impedance, S-parameters (S11,S21,S12,S22)
- Complex Impedance Z=R+jX, Admittance Y=G+jB
- Standing Wave Pattern, Calibration Standards (SOLT)
- Quality Factor Q, Smith Chart, Transmission Line
- Quarter-Wave Transformer, Touchstone File (.sNp)

## L2: Core Concepts
- Forward/reflected traveling waves
- Impedance matching for max power transfer
- Standing wave formation and superposition
- Smith chart: constant-R circles, constant-X arcs, VSWR circles
- Bilinear transformation: Gamma <-> normalized Z
- Conjugate match: Z_L = Z_S*
- VNA measurement principles
- De-embedding, Stability analysis (Rollett K-factor)

## L3: Mathematical Structures
- Complex algebra, Bilinear (Mobius) transformation
- Telegrapher's equations, S/Z/Y-parameter conversion
- Chebyshev polynomials, Cramer's rule
- Linear interpolation, Monte Carlo simulation

## L4: Fundamental Laws
- Gamma = (Z_L-Z0)/(Z_L+Z0)
- VSWR = (1+|Gamma|)/(1-|Gamma|)
- RL = -20*log10(|Gamma|), ML = -10*log10(1-|Gamma|^2)
- Z_in = Z0*(Z_L+j*Z0*tan(beta*l))/(Z0+j*Z_L*tan(beta*l))
- Quarter-wave: Z_t = sqrt(Z_in*Z_out)
- Rollett: K>1 and |Delta|<1 for stability

## L5: Algorithms/Methods
- VSWR frequency sweep, VSWR bandwidth detection
- L/Pi/T-network matching synthesis
- Single/double-stub matching, Quarter-wave transformer
- Chebyshev multi-section transformer
- S-parameter cascade/de-embed
- SOLT 1-port/12-term calibration
- TRL calibration, Monte Carlo tolerance analysis
- Smith chart matching path computation

## L6: Canonical Problems
- Single-frequency antenna impedance matching
- Broadband VSWR measurement
- Multi-port network S-parameter analysis
- Slotted-line impedance measurement
- Matching network design for complex loads
- VNA calibration and error correction

## L7: Applications
- Cellular antenna testing (1790/2020 MHz)
- WiFi antenna measurement (2.4/5 GHz)
- GPS antenna verification (L1 1.575 GHz)
- Satellite/RFID antenna matching
- Touchstone file I/O for industry data exchange

## L8: Advanced Topics
- Monte Carlo yield analysis for matching networks
- Stochastic impedance variations
- MIMO antenna isolation
- Chebyshev equal-ripple transformers
- TRL for on-wafer measurements

## L9: Research Frontiers
- 6G RIS impedance control
- Terahertz antenna matching
- AI-based impedance tuning
- MEMS tunable matching networks
