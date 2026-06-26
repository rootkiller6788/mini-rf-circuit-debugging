# Knowledge Graph — RF Amplifier Bias Stability Measure

## L1: Definitions
- Q-point (BiasingPoint): Vce, Ic, Ib, Vbe, power_diss, gm, r_pi
- AmplifierClass: A, B, AB, C, D, E, F, J
- DeviceType: BJT_NPN, BJT_PNP, MOS_NCH, MOS_PCH, MESFET, HEMT, HBT
- SParameters/SMatrix: S11, S12, S21, S22 (polar and rectangular)
- NoiseParameters: F_min, Gamma_opt, Rn
- LinearityMetrics: P1dB, IP3, PAE, gain, NF
- TemperatureCoefficients: tcvbe, tcbeta, tcvth
- ConductionAngle: theta, efficiency, class mapping
- StabilityClass: absolutely, conditionally, unconditionally unstable
- ThermalModel: Rth_ja, Rth_jc, Tj, Ta

## L2: Core Concepts
- DC load line: Vce = Vcc - Ic*(Rc+Re)
- AC load line: determined by Rc||RL
- Bias stability against beta variation (S_beta factor)
- Thermal runaway: dP/dT > 1/Rth feedback loop
- Stability circles on Smith chart
- RF-DC isolation via choke/bypass networks
- Temperature compensation with diodes/thermistors
- Conduction angle to amplifier class mapping
- Junction capacitance voltage dependence
- Small-signal parameters from bias (gm, r_pi)

## L3: Mathematical Structures
- Complex arithmetic: add, multiply, divide, magnitude
- Ebers-Moll BJT model: Ic = Is*exp(Vbe/(nf*Vt))*(1+Vce/VA)
- MOSFET square-law: Id = Kp/2*W/L*(Vgs-Vth)^2*(1+lambda*Vds)
- Thermal-electrical analogy: V<->T, I<->P, R<->Rth
- S-parameter matrix algebra
- Newton-Raphson iteration for nonlinear DC solution
- Stability factor algebra: K, Delta, B1, B2

## L4: Fundamental Laws
- Rollett (1962): K>1 AND |Delta|<1 => unconditional stability
- Stern (1966): mu>1 iff unconditional stability
- Edwards-Sinsky (1992): mu_es geometric stability criterion
- Fourier heat conduction: Tj = Ta + P*Rth_ja
- Thermal voltage: Vt = kT/q (statistical mechanics)
- Barkhausen criterion: loop gain=1, phase=0 at oscillation

## L5: Algorithms/Methods
- DC operating point solver (Newton-Raphson)
- Stability factor computation (K, mu, mu_es)
- Stability circle center/radius computation
- MAG/MSG optimal termination calculation
- Bias network resistor synthesis
- Thermal runaway boundary prediction
- Frequency sweep stability analysis
- S-parameter format conversion

## L6: Canonical Problems
- Class A RF amp bias design (Vcc/2 centered Q-point)
- Multi-frequency stability verification
- Temperature compensation network design (SpaceX LEO)
- P1dB compression measurement
- Oscillation detection via spectrum analysis
- Heatsink sizing for RF power amplifier

## L7: Applications
- WiFi 802.11b/g/n PA driver stage (2.4 GHz, Class A)
- GPS LNA bias (1.575 GHz, low noise, stable)
- Satellite communication PA (LEO thermal range, SpaceX/Tesla)

## L8: Advanced Topics
- Edwards-Sinsky geometric stability interpretation
- Class J continuous-mode amplifier biasing
- GaN HEMT depletion-mode biasing techniques
- Load-pull measurement for optimal bias

## L9: Research Frontiers
- 6G RIS (Reconfigurable Intelligent Surface) PA biasing
- Cryogenic LNA biasing for quantum computing readout
- AI-optimized dynamic bias for efficiency enhancement
- Terahertz CMOS PA bias stability
