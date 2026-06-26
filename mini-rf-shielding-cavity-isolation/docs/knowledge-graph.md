# Knowledge Graph: RF Shielding · Cavity Resonators · RF Isolation

## L1: Definitions (Complete)

| Term | Definition | C Type | Header |
|------|-----------|--------|--------|
| Shielding Effectiveness (SE) | SE(dB) = R + A + B | `shield_effectiveness_t` | rf_shielding.h |
| Skin Depth | δ = 1/√(πfμσ) | `skin_effect_params_t` | rf_shielding.h |
| Wave Impedance | Zw = E/H, depends on source and distance | `shield_region_t` | rf_shielding.h |
| Cavity Resonator | Enclosed metallic volume supporting EM modes | `cavity_spec_t` | cavity_resonator.h |
| Quality Factor (Q) | Q = ω·W_stored/P_loss | `cavity_mode_t` | cavity_resonator.h |
| Resonant Mode | TE_mnp, TM_mnp eigenmodes | `cavity_mode_indices_t` | cavity_resonator.h |
| Isolation | -20·log₁₀|S12| for reverse path | `isol_device_spec_t` | rf_isolation.h |
| Insertion Loss | -20·log₁₀|S21| for through path | `isol_performance_t` | rf_isolation.h |
| VSWR | (1+|Γ|)/(1-|Γ|) | `sparams_3port_t` | rf_isolation.h |
| Return Loss | -20·log₁₀|Γ| | computed | rf_isolation.h |
| Aperture Polarizability | α_e, α_m for Bethe theory | `aperture_model_t` | rf_leakage.h |
| Transfer Impedance | Zt = V_induced/I_surface | computed | shield_effectiveness.h |
| Coupling Coefficient | β = Q₀/Qe | `cavity_coupling_t` | cavity_resonator.h |
| Surface Resistance | Rs = √(ωμ₀/(2σ)) | `skin_effect_params_t` | rf_shielding.h |
| S-Parameters | Scattering matrix elements | `sparams_3port_t`, `sparams_nport_t` | rf_isolation.h |

## L2: Core Concepts (Complete)

| Concept | Description | Implementation |
|---------|-------------|----------------|
| Near-Field Shielding | High-Z (E-field) vs Low-Z (H-field) | `wave_impedance()` in rf_shielding.c |
| Far-Field Shielding | Plane wave, Zw = 377 Ω | `wave_impedance()` in rf_shielding.c |
| Reflection Loss | Impedance mismatch at boundary | `reflection_loss_db()` in rf_shielding.c |
| Absorption Loss | Exponential decay in conductor | `absorption_loss_db()` in rf_shielding.c |
| Multiple Reflection | Internal reflections in thin shields | `multiple_reflection_correction_db()` in rf_shielding.c |
| Cavity Resonance | Standing wave patterns in cavities | `rect_cavity_resonant_freq()`, `cyl_cavity_resonant_freq()` |
| Faraday Rotation | Non-reciprocal phase shift in ferrite | `ferrite_rotation_angle()` in rf_isolation.c |
| Circulator Action | 1→2→3→1 non-reciprocal | `circulator_s_params_ideal()` in rf_isolation.c |
| Mode Orthogonality | Cavity modes are orthogonal eigenfunctions | `cavity_mode_analyze()` in cavity_resonator.c |
| Waveguide Below Cutoff | Exponential decay below fc | `waveguide_below_cutoff_attenuation()` in rf_leakage.c |

## L3: Mathematical Structures (Complete)

| Structure | Math | Implementation |
|-----------|------|----------------|
| Maxwell's Equations in Cavities | ∇²E + k²E = 0 with PEC BCs | cavity_resonator.c |
| Helmholtz Equation | Separation of variables in rectangular/cylindrical/spherical | rect/cyl/spherical_cavity_resonant_freq() |
| Bessel Functions | J_m(x), J'_m(x) for cylindrical modes | `bessel_root()` in cavity_resonator.c |
| Spherical Bessel Functions | j_l(u) for spherical cavities | `spherical_cavity_resonant_freq()` in rf_cavity_modes.c |
| Scattering Matrix | [S] for multi-port networks | `sparams_3port_t`, `sparams_nport_t` in rf_isolation.h |
| ABCD Matrix | Transmission line cascade | `multilayer_se_compute()` in shield_effectiveness.c |
| Bethe Small Aperture Theory | α_e, α_m polarizabilities | `aperture_polarizability_compute()` in rf_leakage.c |
| Weyl's Law | N(f) ∝ V·f³ asymptotic mode count | `mode_density_compute()` in rf_cavity_modes.c |

## L4: Fundamental Laws (Complete)

| Law/Theorem | Statement | C Implementation | Lean |
|-------------|-----------|------------------|------|
| Schelkunoff Shielding Theory | SE = R + A + B | `shielding_effectiveness_compute()` | - |
| Skin Effect | δ = 1/√(πfμσ) | `skin_depth_compute()` | - |
| Faraday Cage Principle | E = 0 inside closed conductor | `shield_se_detailed_compute()` | - |
| Slater Perturbation Theorem | Δf/f₀ ∝ perturbation volume | `cavity_perturbation_shift()` | - |
| Friis Noise Formula | F_total = F1 + (F2-1)/G1 + ... | `isol_noise_figure_degradation()` | - |
| Bethe-Bouwkamp Aperture Coupling | E_T ∝ α_m·E_inc/λ³ | `bethe_aperture_coupling_db()` | - |
| Faraday Rotation | θ ∝ ω·Δn·L/(2c) | `ferrite_rotation_angle()` | - |
| Cavity Resonance Condition | k² = (mπ/a)² + (nπ/b)² + (pπ/d)² | `rect_cavity_resonant_freq()` | - |
| Robinson Enclosure SE | TLM + Bethe for enclosures | `robinson_enclosure_se()` | - |
| Babinet's Principle | Complementary screen duality | `aperture_se()` | - |

## L5: Algorithms/Methods (Complete)

| Algorithm | Description | Implementation |
|-----------|-------------|----------------|
| Binary Search Thickness | Find thickness for target SE | `required_thickness_for_se()` |
| Frequency Sweep | SE vs frequency curve | `shielding_frequency_sweep()`, `isol_frequency_sweep()` |
| Mode Chart Generation | Enumerate all modes up to index limit | `cavity_mode_chart()` |
| Mode Spectrum Generation | All modes in frequency band | `cavity_mode_spectrum_generate()` |
| Material Optimization | Brute-force search for best material | `shield_optimize_material()` |
| Multi-layer SE (Matrix) | ABCD cascade for multi-layer shields | `multilayer_se_compute()` |
| Coupled-Resonator Filter Synthesis | Prototype → coupling coefficients | `synthesize_cavity_filter()` |
| Mode Sorting | Bubble sort by frequency | `cavity_mode_sort_by_frequency()` |
| Chebyshev Prototype | g-values from filter tables | `chebyshev_prototype()` |

## L6: Canonical Problems (Complete)

| Problem | Description | Example/Solution |
|---------|-------------|------------------|
| Enclosure Shielding Design | Design shield for target SE at frequency | `example_shielding_design.c` |
| Cavity Filter Design | Design bandpass filter from cavities | `example_cavity_filter.c` |
| Isolation Chain Analysis | Cascade NF, isolation, and VSWR | `example_isolation_chain.c` |
| Aperture SE Limitation | Compute SE limited by ventilation holes | `aperture_se()`, `shield_se_detailed_compute()` |
| Seam/Gasket Leakage | SE degradation from enclosure seams | `seam_leakage_se()`, `gasket_shielding_effectiveness()` |
| Cable Shield Transfer Impedance | Braided shield Zt vs frequency | `cable_shield_transfer_impedance()` |
| Directional Coupler Design | Coupled-line coupler analysis | `directional_coupler_analyze()` |
| Spurious Mode Identification | Find spurious modes near operating frequency | `spurious_mode_identify()` |
| Temperature Stability | τf for cavity resonators | `cavity_temp_coefficient()` |

## L7: Applications (Complete - 5/3 required)

| Application | Description | Implementation |
|-------------|-------------|----------------|
| 5G mmWave Shielding | SE at 28/39 GHz for 5G base stations | `shielding_frequency_sweep()` up to 100 GHz |
| Automotive Radar Isolation | 77 GHz isolator/circulator for FMCW radar | `isol_performance_compute()` |
| Satellite Cavity Filters | High-Q filters for satellite transponders | `synthesize_cavity_filter()`, `cavity_temp_coefficient()` |
| Cable Shielding Analysis | Transfer impedance for harness design | `cable_shield_transfer_impedance()` |
| Leak Detection | EMC diagnostic sensitivity estimation | `leak_detection_sensitivity()` |

## L8: Advanced Topics (Partial+ - 3 implemented)

| Topic | Description | Implementation |
|-------|-------------|----------------|
| Ferrite Physics (Faraday Rotation) | Tensor permeability, gyromagnetic resonance | `ferrite_rotation_angle()`, `isol_ferrite_linewidth_to_loss()` |
| Spherical Cavity Modes | Highest Q geometry, spherical Bessel functions | `spherical_cavity_resonant_freq()`, `spherical_cavity_quality_factor()` |
| Intermodulation with Isolation | IM3 analysis with isolator preceding LNA | `isol_intermod_effect()` |
| Metamaterial Shielding | Documented only | docs/gap-report.md |
| Tunable Cavity Filters | Documented only | docs/gap-report.md |

## L9: Research Frontiers (Partial - documented, reference only)

| Frontier | Reference | Status |
|----------|-----------|--------|
| Graphene-based Shielding | 2D materials for ultra-thin EMI shields | Documented |
| RIS-based Isolation | Reconfigurable intelligent surfaces | Documented |
| Superconducting Cavities | SRF for quantum computing and accelerators | Documented |
| Additive Manufactured Cavities | 3D-printed microwave components | Documented |
| Quantum-Limited Isolation | Josephson junction circulators | Documented |
