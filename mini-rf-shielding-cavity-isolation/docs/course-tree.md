# Course Dependency Tree: RF Shielding · Cavity · Isolation

## Prerequisite Knowledge Dependencies

```
                          ┌─────────────────────┐
                          │   mini-rf-shielding- │
                          │  cavity-isolation    │
                          └──────────┬──────────┘
                                     │
            ┌────────────────────────┼────────────────────────┐
            │                        │                        │
     ┌──────▼──────┐          ┌──────▼──────┐          ┌──────▼──────┐
     │  RF Shielding│          │   Cavity    │          │RF Isolation │
     │  Theory      │          │  Resonator  │          │  Theory     │
     └──────┬──────┘          └──────┬──────┘          └──────┬──────┘
            │                        │                        │
   ┌────────┼────────┐      ┌────────┼────────┐      ┌────────┼────────┐
   │        │        │      │        │        │      │        │        │
   ▼        ▼        ▼      ▼        ▼        ▼      ▼        ▼        ▼
┌──────┐ ┌──────┐ ┌────┐ ┌──────┐ ┌────┐ ┌────┐ ┌──────┐ ┌────┐ ┌──────┐
│Maxwell│ │Trans- │ │Skin│ │Helm- │ │Q   │ │Mode│ │S-Para│ │VSWR│ │Noise │
│Equat. │ │mission│ │Effect│ │holtz │ │Factor│ │Chart│ │meters│ │RL │ │Figure│
│       │ │Line   │ │     │ │Eq.   │ │     │ │    │ │      │ │   │ │      │
└──┬───┘ └───┬───┘ └──┬─┘ └──┬───┘ └──┬─┘ └──┬─┘ └──┬───┘ └─┬──┘ └──┬───┘
   │         │        │      │        │       │       │       │        │
   ▼         ▼        ▼      ▼        ▼       ▼       ▼       ▼        ▼
┌──────────────────────────────────────────────────────────────────────────┐
│                     FOUNDATION MODULES (prerequisites)                   │
├──────────────────────────────────────────────────────────────────────────┤
│  mini-electromagnetic-wave  ·  mini-circuit-analysis                     │
│  mini-signal-system-theory  ·  mini-communication-principle              │
│  mini-analog-electronics    ·  mini-digital-signal-process               │
└──────────────────────────────────────────────────────────────────────────┘
```

## Core Dependencies

### RF Shielding path
1. **mini-electromagnetic-wave** → Maxwell's equations, plane waves
2. **mini-circuit-analysis** → Transmission line theory, impedance
3. **mini-analog-electronics** → Noise, signal integrity basics
4. → **RF Shielding Theory** → SE computation, materials, multi-layer

### Cavity Resonator path
1. **mini-electromagnetic-wave** → Helmholtz equation, boundary conditions
2. **mini-signal-system-theory** → Eigenvalue problems, Fourier analysis
3. **mini-circuit-analysis** → RLC equivalent circuits, resonance
4. → **Cavity Resonator Theory** → Modes, Q factor, coupling

### RF Isolation path
1. **mini-communication-principle** → S-parameters, link budgets
2. **mini-electromagnetic-wave** → Ferrite tensor permeability
3. **mini-digital-signal-process** → Filter design, frequency response
4. → **RF Isolation Theory** → Circulators, couplers, cascade analysis

## Downstream Modules (Depend on This Module)

```
┌─────────────────────────────────┐
│  mini-rf-shielding-cavity-      │
│  isolation  (THIS MODULE)       │
└──────────────┬──────────────────┘
               │
     ┌─────────┼─────────┐
     │         │         │
     ▼         ▼         ▼
┌────────┐ ┌────────┐ ┌────────┐
│mini-   │ │mini-   │ │mini-   │
│wireless│ │radar-  │ │emc-    │
│mobile  │ │remote- │ │signal  │
│comm    │ │sensing │ │integrity│
└────────┘ └────────┘ └────────┘
```
