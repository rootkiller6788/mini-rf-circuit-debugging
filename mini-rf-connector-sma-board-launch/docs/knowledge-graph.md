# Knowledge Graph — SMA Connector Board Launch

## L1: Definitions
- [x] SMA connector types: straight, right-angle, bulkhead, edge-mount, vertical, panel-mount
- [x] SMA gender: male (plug), female (jack)
- [x] SMA impedance standards: 50 Ω, 75 Ω, custom
- [x] Mechanical dimensions: MIL-STD-348, IEC 60169-15
- [x] Electrical parameters: Z₀, VSWR, insertion loss, return loss, power rating, frequency max
- [x] PCB transmission line types: microstrip, grounded CPW, stripline, differential
- [x] PCB material properties: ε_r, tanδ, thickness, copper weight, roughness
- [x] VSWR definition: VSWR = (1+|Γ|)/(1-|Γ|)
- [x] Return loss: RL = -20log₁₀(|Γ|)
- [x] Insertion loss: IL = -20log₁₀(|S₂₁|)
- [x] Reflection coefficient: Γ = (Z_L-Z₀)/(Z_L+Z₀)
- [x] Mismatch loss: ML = -10log₁₀(1-|Γ|²)

## L2: Core Concepts
- [x] Coaxial transmission line: TEM mode, Z₀ = (60/√ε_r)·ln(b/a)
- [x] TE11 mode cutoff: f_c ≈ c₀/(π(a+b)√ε_r)
- [x] Connector equivalent circuit: series L, shunt C, R, G
- [x] PCB stackup: layer structure, dielectric properties
- [x] Edge-mount launch geometry: pad, via fence, antipad, taper
- [x] Vertical launch: through-hole via, back-drilling, stub resonance
- [x] Right-angle launch: bent center pin, clearance
- [x] Differential launch: coupled pair, Z_diff, Z_comm
- [x] Microstrip: Wheeler's formula, quasi-TEM, ε_eff
- [x] Grounded CPW: conformal mapping, elliptic integrals
- [x] Stripline: Cohn's formula, symmetric embedded
- [x] Skin effect: δ = √(ρ/(πfμ₀μᵣ))
- [x] Surface roughness: Morgan-Hammerstad correction
- [x] Dielectric loss: α_d ∝ f·√ε_r·tanδ
- [x] Transmission line input impedance: Z_in(d)
- [x] Quarter-wave transformer: Z_qwt = √(Z₀·Z_L)

## L3: Mathematical Structures
- [x] S-parameters (2-port): 2×2 complex scattering matrix
- [x] ABCD (chain) parameters: 2×2 cascade matrix
- [x] T-parameters (transfer scattering): 2×2 complex
- [x] S↔ABCD, S↔T parameter conversions
- [x] ABCD cascade = matrix multiplication (monoid structure)
- [x] RLGC per-unit-length parameters: distributed circuit model
- [x] Complex propagation constant: γ = α + jβ = √((R+jωL)(G+jωC))
- [x] Complex characteristic impedance: Z₀ = √((R+jωL)/(G+jωC))
- [x] Telegrapher's equations: dV/dz = -(R+jωL)I, dI/dz = -(G+jωC)V
- [x] Smith chart: normalized impedance ↔ reflection coefficient mapping
- [x] 12-term error model matrix
- [x] 8-term error model matrix
- [x] Complete elliptic integrals K(k) via AGM
- [x] 2D Laplace equation discretization (FDM stencil)
- [x] Conformal mapping for coaxial↔microstrip

## L4: Fundamental Laws
- [x] Transmission line theory (Telegrapher's equations solution)
- [x] Skin effect law: δ ∝ 1/√f
- [x] Friis noise figure cascade: F_total = F₁ + (F₂-1)/G₁ + ...
- [x] Power transfer: transducer/available gain formulas
- [x] Reciprocity: S₁₂ = S₂₁ for passive isotropic networks
- [x] Passivity: |S₁₁|²+|S₂₁|² ≤ 1
- [x] Rollett K-factor for stability
- [x] Wheeler's microstrip formula (derived from conformal mapping)
- [x] Coaxial impedance formula: Z₀ = (60/√ε_r)·ln(b/a)
- [x] Phase velocity: v_p = ω/β = c₀/√ε_eff

## L5: Algorithms/Methods
- [x] FDM Laplace solver with Gauss-Seidel + SOR
- [x] SOLT calibration: 3-term 1-port and 12-term 2-port solutions
- [x] TRL calibration: eigenvalue method
- [x] Port extension / de-embedding: phase rotation removal
- [x] TDR impedance profile reconstruction (layer-peeling)
- [x] Klopfenstein impedance taper design
- [x] Newton-Raphson for microstrip width synthesis
- [x] DFT/IDFT for time-domain gating
- [x] Simpson's 1/3 numerical integration
- [x] 3-point Gauss-Legendre quadrature
- [x] Elliptic integral computation via AGM
- [x] Fixture removal by back-to-back measurement
- [x] Adapter characterization
- [x] One-port Open-Short characterization of loads

## L6: Canonical Problems
- [x] Edge-mount SMA launch design (pad + taper + via fence)
- [x] SMA-to-microstrip transition S-parameter model
- [x] Vertical SMA launch modeling
- [x] Right-angle launch geometry
- [x] Differential pair launch
- [x] VNA calibration: SOLT full 2-port
- [x] TRL calibration for connector measurement
- [x] Fixture de-embedding for DUT extraction
- [x] Time-domain gating for connector isolation
- [x] Connector acceptance testing (DC continuity, IL, RL, leakage, isolation)
- [x] Load standard characterization from Open-Short

## L7: Applications
- [x] 5G mmWave FR2 (26 GHz) test fixture — example_edge_mount.c
- [x] GaAs MMIC amplifier characterization — example_deembedding.c
- [x] Field solver validation of Wheeler formula — example_field_solver.c
- [ ] Satellite communications (SMA in vacuum/thermal cycling)
- [ ] Radar test equipment (VNA calibration kits)
- [ ] Production automated connector testing
- [ ] Cryogenic RF (quantum computing readout chains)

## L8: Advanced Topics
- [x] Debye dielectric relaxation model
- [x] Djordjevic-Sarkar wideband dielectric model
- [x] Kobayashi microstrip dispersion
- [x] Conformal mapping for transition analysis
- [x] Surface roughness loss correction
- [ ] Anisotropic substrate modeling
- [ ] Full-wave 3D FEM/BEM simulation
- [ ] Nonlinear connector behavior (PIM, multipaction)
- [ ] Thermal effects on connector impedance

## L9: Research Frontiers
- [ ] Sub-THz interconnects (WR-3 to WR-1 waveguide transitions)
- [ ] Wafer-level packaging — integrated antenna/connector
- [ ] Additive-manufactured RF connectors
- [ ] Quantum-limited measurement chains
- [ ] AI-optimized launch geometry (generative design)
