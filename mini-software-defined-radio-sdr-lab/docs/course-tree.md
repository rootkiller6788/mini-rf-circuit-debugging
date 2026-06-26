# Course Tree ? mini-software-defined-radio-sdr-lab

## Prerequisite Dependency Tree

```
Level 0: Prerequisites (from other modules)
??? mini-signal-system-theory (L1-L3)
?   ??? Fourier transform, convolution
?   ??? Sampling theorem (Nyquist)
?   ??? Complex numbers, phasors
??? mini-communication-principle (L1-L2)
?   ??? Modulation types (AM, FM, PM)
?   ??? Bandpass signal representation
??? mini-digital-signal-process (L3-L5)
?   ??? FIR/IIR filter design
?   ??? FFT algorithms
?   ??? Multirate signal processing
??? mini-electromagnetic-wave (L1)
    ??? Free-space propagation, path loss

Level 1: SDR Fundamentals (this module, L1-L2)
??? IQ sample representation
??? SDR receiver architectures
??? ADC specifications and quantization
??? Frequency planning and Nyquist zones
??? dB/power conversions, thermal noise

Level 2: SDR Building Blocks (this module, L3-L5)
??? NCO (phase accumulator, LUT, CORDIC)
??? FIR filters (window method, Kaiser)
??? CIC filters (Hogenauer)
??? Half-band filters
??? Polyphase decomposition
??? Rational resampling

Level 3: DDC Chain (this module, L5)
??? Complex mixing (frequency translation)
??? Multi-stage decimation
??? CIC compensation
??? Channel filtering

Level 4: Demodulation (this module, L6)
??? AM envelope/coherent
??? FM arctan/approx discriminator
??? Costas loop (BPSK/QPSK)
??? Gardner / Mueller-Muller TED
??? AGC, DC removal, IQ correction
??? PLL loop filter

Level 5: Synchronization (this module, L6)
??? Preamble correlation
??? Schmidl-Cox frame detection
??? Frequency offset estimation (CP/pilot)
??? Channel equalization (ZF/MMSE)

Level 6: Applications (this module, L7-L8)
??? FM broadcast receiver
??? BPSK data link
??? Spectrum scanner
??? Polyphase channelizer
??? (Future: OFDM, ADS-B, GPS)

Next Modules (dependent on this one):
??? mini-wireless-mobile-comm ? OFDM, MIMO
??? mini-radar-remote-sensing ? FMCW, pulse compression
??? mini-navigation-positioning ? GPS receiver chain
```
