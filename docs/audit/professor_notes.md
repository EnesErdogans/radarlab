# Professor's feedback (relayed by Enes, 2026-12-01)

- **Main point:** "Check the micro-Doppler." This was the professor's main feedback. It was general, with no list of specific errors.

## How this round handles it
- **Audit coverage.** Audit S2 covered micro-Doppler in depth (1 critical, 7 major, 5 minor). T1 tested it too (rows M1–M8).
- **Priority in G1.** Every micro-Doppler finding is now a G1 priority:
  - S2-F1: rotor tilt and per-rotor rpm.
  - S2-F2/F3: bird.
  - S2-F4/F5: 3-D pedestrian.
  - S2-F10: cyclist.
  - S2-F13: occlusion.
- **Moved earlier.** These fixes do not depend on 3-D, so they move from G5 into G1:
  - S2-F6/F7: STFT window and the gap-aware time axis.
  - S7-F2: tip-speed readout and aliasing warning.
  - S2-F9/F12: weak tests and the broken example.
- **After G1, a literature validation report.** `docs/validation/micro_doppler.md` will reproduce published spectrograms and numbers quantitatively in both engines:
  - V.C. Chen, *The Micro-Doppler Effect in Radar*: rotor blades, pedestrian (Boulic), bird;
  - Rahman & Robertson: K-band drone and bird;
  - Björklund et al.: pedestrian;
  - the UW AWR1843 real walker.
