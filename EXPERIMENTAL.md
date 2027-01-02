# Experimental Geant4 (unofficial)

This branch is **not an official Geant4 release**. It is Geant4 11.5.0 (tag `v11.5.0`) plus 48 changes by
Daniel Chahine, written with AI assistance (Claude Code): bug fixes found in an audit of the optical,
scintillation, de-excitation and QMD code, and five speed-ups (rows 11, 21, 31, 36 and 40) that leave results
unchanged (row 11: statistically equal, because it removes one random draw), and two optional features
(rows 37 and 42) that are off by default and change results when switched on. The Geant4
Collaboration has not reviewed or endorsed these changes; Geant4's licence and copyright notices are unchanged.

Several fixes change physics results. Anything computed with this branch should say so and name the commit.

Each change is one commit on top of `v11.5.0`: `git log v11.5.0..experimental-11.5.0`.

| # | Change | Geant4 Bugzilla | Our review stage | Check on this build |
|---|---|---|---|---|
| 1 | G4Cerenkov: use the true RINDEX maximum and handle non-monotonic RINDEX | not reported | validated | bug in 11.5.0, gone here |
| 2 | G4Evaporation: ignore closed channels in the early exit of the channel loop | 2820 | filed | bug in 11.5.0, gone here |
| 3 | G4ExcitationHandler: keep the photon evaporation pointer valid in setters | 2816 | filed | bug in 11.5.0, gone here |
| 4 | G4FermiBreakUpUtil: do not reject pairs by parity without the orbital (-1)^L factor | not reported | validated | superseded by change 43 |
| 5 | G4GEMChannel: sample the kinetic energy with a proper rejection envelope | not reported | validated | bug in 11.5.0, gone here |
| 6 | G4ComponentGGNuclNuclXsc: read the pp inelastic cross section before the Lambda-p call | not reported | validated | bug in 11.5.0, gone here |
| 7 | G4IonsShenCrossSection: use the total centre-of-mass kinetic energy | 2824 | filed | bug in 11.5.0, gone here |
| 8 | G4LightIonQMDPhysics: do not add a second proton inelastic process | 2825 | filed | bug in 11.5.0, gone here |
| 9 | G4OpBoundaryProcess: handle TIR into the outer medium of coated surfaces | 2812 | filed | bug in 11.5.0, gone here |
| 10 | G4OpBoundaryProcess: set polarization on normal-incidence shortcuts in DielectricLUTDAVIS | 2814 | filed | bug in 11.5.0, gone here |
| 11 | G4OpBoundaryProcess: do not sample an unused facet normal in DielectricDielectric | not reported | validated | results statistically equal with and without the change (it removes one random draw); 1.16 times faster in a ground-surface boundary test |
| 12 | G4OpBoundaryProcess: sample all theta and phi bins of the LBNL LUT | 2817 | filed | bug in 11.5.0, gone here |
| 13 | G4OpBoundaryProcess: set A_trans in the TM-only branch of DielectricMetal | 2813 | filed | bug in 11.5.0, gone here |
| 14 | G4OpMieHG: project old polarization instead of dividing by k.e | 2818 | filed | bug in 11.5.0, gone here |
| 15 | G4OpBoundaryProcess: use the current photon energy for GROUPVEL at StepTooSmall | 2821 | filed | bug in 11.5.0, gone here |
| 16 | G4QMDReaction, G4LightIonQMDReaction: sample the Be8 decay direction isotropically | not reported | validated | bug in 11.5.0, gone here (the code is reached only with the de-excitation handler set to fDummy, not in the default setup) |
| 17 | G4QMDReaction: clear the system before retrying an elastic-like event | 2815 | filed | bug in 11.5.0, gone here |
| 18 | QMD DoClusterJudgment: merge linked clusters whichever holds the smaller id | 2828 | filed | bug in 11.5.0, gone here |
| 19 | G4LightIonQMDCollision: delete the daughters of resonance decays in binary collisions | 2826 | filed | bug in 11.5.0, gone here |
| 20 | QMD killCMMotionAndAngularM: fill rr[0][2] and rr[1][2] of the inertia tensor | 2827 | filed | bug in 11.5.0, gone here |
| 21 | G4QMDMeanField: avoid redundant work in the O(N^2) loops | not reported | validated | QMD output identical with and without the change (4 cases); 1.22 to 1.40 times faster |
| 22 | G4Scintillation, G4QuasiScintillation: free old integral tables in BuildPhysicsTable | 2822 | filed | bug in 11.5.0, gone here |
| 23 | G4Scintillation: return early on steps without energy deposit | 2823 | filed | bug in 11.5.0, gone here |
| 24 | G4FermiBreakUpUtil: use a valid statistical weight for J=99 (unknown spin) levels | not reported | validated | superseded by change 43 |
| 25 | G4Scintillation, G4QuasiScintillation: make the third component the remainder | 2819 | filed | superseded by change 32 |
| 26 | G4OpBoundaryProcess: do not loop forever on a Detector_LUT Davis surface | 2829 | filed | bug in 11.5.0, gone here |
| 27 | G4OpBoundaryProcess: index the Davis LUT blocks by the incidence angle bin | not reported | reviewed | bug in 11.5.0, gone here |
| 28 | G4OpBoundaryProcess: set the polarization after a Davis LUT reflection | comment on 2814 | filed | bug in 11.5.0, gone here |
| 29 | G4OpticalSurface: copy the Davis LUT arrays in the copy constructor and assignment | 2830 | filed | bug in 11.5.0, gone here |
| 30 | G4OpBoundaryProcess: use the Davis tables below one degree of incidence | comment on 2814 | filed | bug in 11.5.0, gone here |
| 31 | G4LightIonQMD: avoid redundant work in the mean-field pair loops (same results) | not reported | speed-up, no bug | QMD output identical before and after (6 cases) |
| 32 | G4Scintillation, G4QuasiScintillation: sample the split of photons between components | 2819 (correction not posted yet) | validated | superseded by change 35 |
| 33 | G4QMDMeanField: make the pair forces equal and opposite | not reported | validated | bug in 11.5.0, gone here (momentum gained by an isolated moving C-12 nucleus in 100 fm/c: 1.40 MeV/c in 11.5.0, 0 here) |
| 34 | G4QMDReaction, G4LightIonQMDReaction: boost de-excitation products with the excited mass | not reported | validated | with and without the change on this branch, 12C + 12C at 290 MeV/u: energy per event falls by 3.00 MeV in G4QMDReaction (excess 3.53 to 0.53 MeV) and by 2.48 MeV in G4LightIonQMDReaction (its balance stays 17 MeV short from other effects) |
| 35 | G4Scintillation, G4QuasiScintillation: assign each photon to a component with a uniform draw | 2819 (correction not posted yet) | validated | totals and component shares correct at 1 to 500 photons per step, also for components with a share of 0.1% to 1.5% (change 32 gave those no photons in steps with few photons) |
| 36 | G4ParticleHPThermalScattering: build lists once, interpolate only read angles (same results) | not reported | speed-up, no bug | output identical to 11.5.0 (1.76 million samples of 8 materials; 240000 thermal neutrons on 8 threads), and since rows 47 and 48 identical to 11.5.0 plus those two fixes (same 1.76 million samples, 25 Dec); the sampling call is 3.6 times faster |
| 37 | G4ParticleHP: optional tables of the Doppler-broadened neutron elastic and capture cross sections (`/process/had/particle_hp/use_Doppler_tables`, off by default) | not reported | optional feature, no bug fix | option off: output as 11.5.0 on 8 threads (1 or 2 events in 200000 differ, as between two 11.5.0 runs). Option on: results change; table values lie up to 0.5% below the mean of the 11.5.0 sampling loop (Gd-157 capture at 100 eV), captures per neutron agree within 1.1 standard errors in a test run, CPU 3.2 to 5.4 times lower in that run; building the tables took 4 to 6 minutes there |
| 38 | G4Scatterer: delete the shared collision list with the last scatterer only | not reported | validated | bug in 11.5.0, gone here (after another G4Scatterer is deleted, Scatter(p, p) gives products in 0 of 1000 calls in 11.5.0, 1000 of 1000 here) |
| 39 | G4AngularDistributionPP, G4AngularDistributionNP: interpolate the cumulative distribution in the top angle bin | not reported | validated | bug in 11.5.0, gone here (top-bin samples all at 178.5 degrees in 11.5.0, spread over 178.5 to 179.5 degrees here; the other 23994993 of 24 million samples equal) |
| 40 | G4QMDMeanField: reuse the potential of the density loop in the pair-force weights (same results) | not reported | speed-up, no bug | QMD output identical with and without the mean-field speed-ups (5 cases) |
| 41 | G4CrossSectionDataStore: forget cached cross sections at the start of each track (store and the neutron HP capture, elastic, inelastic and fission data sets) | not reported | validated | bug in 11.5.0, gone here (ten 8-thread neutron HP runs of 200000 events differ from the 1-thread run in 0 to 2 events each in 11.5.0, 7 in all; in none here; a one-element case differs in 11.5.0, equal here; CPU time unchanged) |
| 42 | G4LightIonQMDReaction: optional rescaling that keeps the total momentum when a fragment has negative excitation energy (`SetKeepMomentumOfNegativeExFragments(true)` or environment variable `G4LIGHTIONQMD_KEEP_MOMENTUM_EXNEG`, off by default) | not reported | optional feature, fix not validated against data | option off: output identical to this branch without the change (4 light-ion QMD and 5 QMD cases). Option on: results change; lab p_z balance of 12C+1H at 290 MeV/u goes from -22.057 +- 0.214 to -5.902 +- 0.043 MeV/c, of 12C+12C from -6.310 +- 0.307 to -6.180 +- 0.050 MeV/c (12000 events each; per-event spread 23.4 to 4.7 and 33.7 to 5.5 MeV/c); CPU time unchanged |
| 43 | G4FermiBreakUpUtil: reject identical spin-0 pairs unless J is even with positive parity; weight unknown-spin levels 1 (replaces changes 4 and 24) | not reported | validated | bug in 11.5.0, gone here (12C at 25 MeV excitation: p + 11B and n + 11C missing in 11.5.0, present here; alpha + alpha from the 8Be 18.150 MeV 1+ level allowed in 11.5.0, excluded here; unknown-spin weight check fails in 11.5.0, passes here) |
| 44 | G4TaskRunManager: refuse to lower the number of threads after initialization (warning Run0133) | not reported | validated | bug in 11.5.0, gone here (shrinks 8 to 4 and 4 to 2 hang in 24 of 24 runs in 11.5.0, in 0 of 24 here; a request of 0 threads aborts the sub-event run manager in 3 of 3 runs in 11.5.0, in 0 of 3 here) |
| 45 | G4GeneralCerenkov: produce photons in every run mode and do not read past the list of volume names | not reported | validated | bug in 11.5.0, gone here (1 MeV electrons in liquid xenon: 0 photons in 11.5.0 sequential and multi-threaded, 5.03 +- 0.05 per event here, G4Cerenkov 4.97 +- 0.06; a crash in 11.5.0 when the first volume with optical properties is not named, none here) |
| 46 | G4IonPhysicsPHP: end ParticleHP for d, t, He3 and alpha at 200 MeV total kinetic energy, where its data end | not reported | validated | bug in 11.5.0, gone here (QGSP_BIC_AllHP in water, alphas at 300 to 700 MeV and d, t, He3 at 300 MeV: ParticleHP takes 100 % of interactions above 200 MeV in 11.5.0, 0 % here; alphas at 100 MeV unchanged) |
| 47 | G4ParticleHPThermalScattering: sample coherent elastic at the higher temperature from the higher-temperature list | not reported | validated | bug in 11.5.0, gone here (aluminium at 293.15 K, 100 meV neutrons: mean cosine of the first coherent scatter +0.131 in 11.5.0, the 80 K data value; +0.301 here, the data value at the correct temperature mix) |
| 48 | G4ParticleHPThermalScattering: set the temperature pair when incoherent elastic extrapolates above the highest table | not reported | validated | bug in 11.5.0, gone here (polyethylene at 450 K, tables at 293.6 and 350 K, 25.3 meV neutrons: mean cosine of the first scatter +0.474 in 11.5.0, the 293.6 K data value; +0.526 here, the 350 K value +0.523) |
| 49 | G4LightIonQMDParameters: optional scale factors from environment variables `G4LIGHTIONQMD_SCALE_<NAME>` (WL, DELT, MAXT, ENV applied after SetMassDependentParameters; RPN, RPP, RNN cluster radii; ALPHA_A, ALPHA_B), for tuning studies | not reported | optional feature, no bug | option off: output identical to this branch without the change (5 light-ion QMD cases, every secondary of every event); a set factor changes the output; a bad value stops with a fatal exception |
| 50 | G4OpBoundaryProcess: keep the sign of the in-plane polarization component at dielectric and coated boundaries | not reported | validated | bug in 11.5.0, gone here (polished LSO-air and glass-air, linear input at -45 deg from s: overlap with the Fresnel state 0.005 to 0.95 in reflection and 0.004 to 0.26 in refraction; with the fix 1.0000) |
| 51 | G4OpBoundaryProcess: after total internal reflection at a dielectric or coated boundary, set the polarization to the major axis of the Fresnel elliptical state (the old rule mirrored it as at a metal) | not reported | validated | bug in 11.5.0, gone here (polished LSO-air, linear input: overlap with the Fresnel state 0.0005 to 0.44 before, equal to the best a linear state can reach, 0.744 to 0.9996, after; limit: on coated surfaces the bare n1/n2 phases are used, not the film's, and the coated cases tested only a film of index n1) |
| 52 | G4LightIonQMDReaction: split a cold Be8 cluster into two alphas, as is done for a Be8 from the de-excitation | not reported | validated | bug in 11.5.0, gone here (C-12 on C at 95 MeV/u, model called directly, 20000 events: Be-8 secondaries per event 0.0519 +- 0.0016 in stock, 0 here; alphas per event up by 0.089 +- 0.014; summed momentum and kinetic energy unchanged within errors) |
| 53 | G4ParticleHPProduct: the multiplicity of a light product (and of every product in the BetweenInts setting) is the integer below the mean, plus one with probability equal to the remainder (11.2 to 11.5 round the mean to the nearest integer) | known to Geant4, partly fixed in 11.5.0 | validated | bug in 11.5.0, gone here (QGSP_BIC_AllHP, p + C, 20000 interactions: neutrons per interaction at 50, 60, 68, 80, 100 MeV 0.014, 0.013, 0.013, 1, 1 before and 0.300, 0.396, 0.465, 0.564, 0.729 after, TENDL means 0.296, 0.387, 0.456, 0.561, 0.720; 113 MeV p on thick carbon, 1000000 primaries, runs without a crash; changes results: neutron HP gamma yields shift where the data hold fractional means, Pb at 14 MeV 4.87 to 4.75 per interaction; Poisson setting untouched and still faults there) |

Review stage: `reproduced` = the bug is shown by a test program; `validated` = the fix is also shown to remove it;
`reviewed` = an independent review agreed; `filed` = reported to Geant4 (not yet answered unless stated).

Check on this build: for 36 changes the reproducer was built against stock 11.5.0 and against this
branch; the bug shows in stock and is gone here. For speed-ups 11, 21, 31 and 40 the comparison is this branch with and
without the change: identical output for rows 21, 31 and 40, statistically equal output for row 11. Speed-up 36 is compared
with stock 11.5.0, because no other change here touches that code. Row 37 is compared with stock 11.5.0 with its
option off and on. Known limits of row 37 with the option on: natural-uranium capture probably exceeds the table size
limit and then uses the sampling loop; after the option changes between two runs, each thread may return one
cached value of the previous setting; start-up costs minutes for large material lists. Row 34 is also compared on this
branch with and without the change, because the other QMD changes here alter the events. Limits of row 41: the
probability-table data sets of `G4URRNeutrons` keep a sampled cross section outside the data sets and are not
covered (not tested: the data are not installed); the change adds a virtual method to `G4VCrossSectionDataSet`, so
cross-section data sets compiled against stock 11.5.0 headers must be recompiled. Row 42 is compared on this branch with
its option off and on. Limits of row 42 with the option on: below 100 MeV/u it changes collisions strongly; against
measured 12C fragment data at 50 and 95 MeV/u it is not closer to measurement than the stock treatment (comparison not
independently reviewed); it restores momentum conservation and is not supported by data as an improvement; not run
multi-threaded. Limits of row 45: runs with G4GeneralCerenkov now emit photons and take 58 to 80 times longer than with
G4Cerenkov (measured in the bug report's tests, not here); custom Cherenkov models and setups with two standard models keep
the 11.5.0 result (no photons) with a warning. Limit of row 46: deuterons on hydrogen at 200 to 300 MeV now go to
Binary Cascade, although the TENDL data for that target reach 300 MeV.
