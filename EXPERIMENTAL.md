# Experimental Geant4 (unofficial)

This branch is **not an official Geant4 release**. It is Geant4 11.5.0 (tag `v11.5.0`) plus 32 changes by
Daniel Chahine, written with AI assistance (Claude Code): bug fixes found in an audit of the optical,
scintillation, de-excitation and QMD code, and one speed-up that leaves results unchanged. The Geant4
Collaboration has not reviewed or endorsed these changes; Geant4's licence and copyright notices are unchanged.

Several fixes change physics results. Anything computed with this branch should say so and name the commit.

Each change is one commit on top of `v11.5.0`: `git log v11.5.0..experimental-11.5.0`.

| # | Change | Geant4 Bugzilla | Our review stage | Check on this build |
|---|---|---|---|---|
| 1 | G4Cerenkov: use the true RINDEX maximum and handle non-monotonic RINDEX | not reported | validated | reproducer not rerun on this build |
| 2 | G4Evaporation: ignore closed channels in the early exit of the channel loop | 2820 | filed | bug in 11.5.0, gone here |
| 3 | G4ExcitationHandler: keep the photon evaporation pointer valid in setters | 2816 | filed | bug in 11.5.0, gone here |
| 4 | G4FermiBreakUpUtil: do not reject pairs by parity without the orbital (-1)^L factor | not reported | reproduced | reproducer not rerun on this build |
| 5 | G4GEMChannel: sample the kinetic energy with a proper rejection envelope | not reported | validated | reproducer not rerun on this build |
| 6 | G4ComponentGGNuclNuclXsc: read the pp inelastic cross section before the Lambda-p call | not reported | reproduced | reproducer not rerun on this build |
| 7 | G4IonsShenCrossSection: use the total centre-of-mass kinetic energy | 2824 | filed | bug in 11.5.0, gone here |
| 8 | G4LightIonQMDPhysics: do not add a second proton inelastic process | 2825 | filed | bug in 11.5.0, gone here |
| 9 | G4OpBoundaryProcess: handle TIR into the outer medium of coated surfaces | 2812 | filed | bug in 11.5.0, gone here |
| 10 | G4OpBoundaryProcess: set polarization on normal-incidence shortcuts in DielectricLUTDAVIS | 2814 | filed | bug in 11.5.0, gone here |
| 11 | G4OpBoundaryProcess: do not sample an unused facet normal in DielectricDielectric | not reported | validated | reproducer not rerun on this build |
| 12 | G4OpBoundaryProcess: sample all theta and phi bins of the LBNL LUT | 2817 | filed | bug in 11.5.0, gone here |
| 13 | G4OpBoundaryProcess: set A_trans in the TM-only branch of DielectricMetal | 2813 | filed | bug in 11.5.0, gone here |
| 14 | G4OpMieHG: project old polarization instead of dividing by k.e | 2818 | filed | bug in 11.5.0, gone here |
| 15 | G4OpBoundaryProcess: use the current photon energy for GROUPVEL at StepTooSmall | 2821 | filed | bug in 11.5.0, gone here |
| 16 | G4QMDReaction, G4LightIonQMDReaction: sample the Be8 decay direction isotropically | not reported | reproduced | reproducer not rerun on this build |
| 17 | G4QMDReaction: clear the system before retrying an elastic-like event | 2815 | filed | bug in 11.5.0, gone here |
| 18 | QMD DoClusterJudgment: merge linked clusters whichever holds the smaller id | 2828 | filed | reproducer not rerun on this build |
| 19 | G4LightIonQMDCollision: delete the daughters of resonance decays in binary collisions | 2826 | filed | reproducer not rerun on this build |
| 20 | QMD killCMMotionAndAngularM: fill rr[0][2] and rr[1][2] of the inertia tensor | 2827 | filed | reproducer not rerun on this build |
| 21 | G4QMDMeanField: avoid redundant work in the O(N^2) loops | not reported | validated | reproducer not rerun on this build |
| 22 | G4Scintillation, G4QuasiScintillation: free old integral tables in BuildPhysicsTable | 2822 | filed | bug in 11.5.0, gone here |
| 23 | G4Scintillation: return early on steps without energy deposit | 2823 | filed | bug in 11.5.0, gone here |
| 24 | G4FermiBreakUpUtil: use a valid statistical weight for J=99 (unknown spin) levels | not reported | validated | reproducer not rerun on this build |
| 25 | G4Scintillation, G4QuasiScintillation: make the third component the remainder | 2819 | filed | superseded by change 32 |
| 26 | G4OpBoundaryProcess: do not loop forever on a Detector_LUT Davis surface | 2829 | filed | reproducer not rerun on this build |
| 27 | G4OpBoundaryProcess: index the Davis LUT blocks by the incidence angle bin | not reported | reviewed | reproducer not rerun on this build |
| 28 | G4OpBoundaryProcess: set the polarization after a Davis LUT reflection | comment on 2814 | filed | reproducer not rerun on this build |
| 29 | G4OpticalSurface: copy the Davis LUT arrays in the copy constructor and assignment | 2830 | filed | reproducer not rerun on this build |
| 30 | G4OpBoundaryProcess: use the Davis tables below one degree of incidence | comment on 2814 | filed | reproducer not rerun on this build |
| 31 | G4LightIonQMD: avoid redundant work in the mean-field pair loops (same results) | not reported | speed-up, no bug | QMD output identical before and after (6 cases) |
| 32 | G4Scintillation, G4QuasiScintillation: sample the split of photons between components | 2819 (correction not posted yet) | validated | totals and component shares correct at 2, 25 and 500 photons per step |

Review stage: `reproduced` = the bug is shown by a test program; `validated` = the fix is also shown to remove it;
`reviewed` = an independent review agreed; `filed` = reported to Geant4 (not yet answered unless stated).

Check on this build: for 14 changes the reported reproducer was built against stock 11.5.0 and against this
branch; the bug shows in stock and is gone here. The other reproducers have not been rerun on this build yet.
