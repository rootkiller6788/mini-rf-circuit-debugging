# Course Alignment — SMA Connector Board Launch

## MIT
- **6.630 EM Waves**: S-parameters, ABCD matrices, Telegrapher's equations → sma_rf_params.c, sma_transmission_line.c
- **6.450 Digital Comm**: Noise figure, Friis equation (connector as first element) → sma_rf_params.c
- **6.003 Signal Processing**: DFT/IDFT for time-domain gating → sma_calibration.c

## Stanford
- **EE359 Wireless**: RF front-end, connector characterization, VNA measurements → sma_calibration.c
- **EE247 Optical/High-Speed**: TDR for interconnect characterization → sma_transmission_line.c
- **EE102A Signal Processing**: Discrete-time signal analysis → sma_calibration.c

## Berkeley
- **EE117 EM Waves**: Microstrip/CPW transmission lines, Wheeler's formula → sma_launch_geometry.c
- **EE105 Analog**: Impedance matching, Smith chart → sma_rf_params.c
- **EE123 DSP**: FFT/DFT implementation → sma_calibration.c

## Illinois
- **ECE 451 Microwave Circuits**: Connector transitions, calibration, de-embedding → sma_calibration.c
- **ECE 310 DSP**: Spectral analysis → sma_calibration.c

## Michigan
- **EECS 411 Microwave Engineering**: Coaxial lines, skin effect, dielectric loss → sma_connector.c
- **EECS 455 Communications**: Noise figure analysis → sma_rf_params.c

## Georgia Tech
- **ECE 6350 EM**: Field solver methods, FDM → sma_field_solver.c
- **ECE 6601 Comm**: System-level RF analysis → sma_rf_params.c

## TU Munich
- **High-Frequency Engineering**: SMA connector design, coaxial theory, higher-order modes → sma_connector.c
- **Signal Processing**: DFT, calibration mathematics → sma_calibration.c

## ETH
- **227-0455 EM**: Guided waves, coaxial/microstrip comparison → sma_connector.c, sma_launch_geometry.c
- **227-0411 RF Measurement**: VNA calibration, error models, de-embedding → sma_calibration.c

## 清华
- **信号与系统**: Transmission line theory, Fourier analysis → sma_transmission_line.c
- **通信原理**: Noise figure, Friis equation → sma_rf_params.c
- **电磁场**: Coaxial field analysis, higher-order modes → sma_connector.c
- **数字信号处理**: IDFT for time-domain gating → sma_calibration.c

## Summary
All nine target universities' core curricula are represented across the module's components.
The strongest alignment is with microwave engineering (Illinois, Michigan, Georgia Tech)
and RF measurement techniques (Stanford, ETH).
