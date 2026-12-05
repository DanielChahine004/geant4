#!/usr/bin/env python3
"""Copy QMD model classes from a Geant4 11.5.0 source tree, apply patches, rename the classes.

usage: make_copy.py <G4ROOT> <outdir> <prefix> <set> [patch ...]
  G4ROOT  Geant4 source root (the folder that contains source/)
  set     meanfield : G4LightIonQMDMeanField, G4QMDMeanField  -> <prefix>LightIonQMDMeanField, <prefix>QMDMeanField
          groundstate : G4LightIonQMDGroundStateNucleus, G4QMDGroundStateNucleus (renamed alike)
          reaction  : G4LightIonQMD{Reaction,MeanField,Collision,GroundStateNucleus,Nucleus} and G4QMDSystem
                      (as <prefix>LightIonQMD*, <prefix>QMDSystem), so the copy runs next to the library
  patch   unified diffs with paths relative to G4ROOT (git diff style, applied with -p1)
Patches are applied to the copied files before renaming."""
import pathlib, re, shutil, subprocess, sys, tempfile

root, out, pre, which = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2]), sys.argv[3], sys.argv[4]
patches = [pathlib.Path(p).resolve() for p in sys.argv[5:]]
q = "source/processes/hadronic/models/qmd"
names = {
    "meanfield": ["G4LightIonQMDMeanField", "G4QMDMeanField"],
    "groundstate": ["G4LightIonQMDGroundStateNucleus", "G4QMDGroundStateNucleus"],
    "reaction": ["G4LightIonQMDReaction", "G4LightIonQMDMeanField", "G4LightIonQMDCollision",
                 "G4LightIonQMDGroundStateNucleus", "G4LightIonQMDNucleus", "G4QMDSystem"],
}[which]
out.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory() as t:
    t = pathlib.Path(t)
    (t / q / "src").mkdir(parents=True); (t / q / "include").mkdir(parents=True)
    for n in names:
        for d, e in (("src", "cc"), ("include", "hh")):
            shutil.copy(root / q / d / f"{n}.{e}", t / q / d / f"{n}.{e}")
    for p in patches:
        inc = [f"--include=*/{n}.cc" for n in names]   # only the files of this set
        subprocess.run(["git", "apply", "-p1", *inc, str(p)], cwd=t, check=True)
    for n in names:
        for d, e in (("src", "cc"), ("include", "hh")):
            s = (t / q / d / f"{n}.{e}").read_text()
            for m in names:
                s = re.sub(r"\b%s\b" % m, pre + m[2:], s)
                s = s.replace(m.upper() + "_HH", (pre + m[2:]).upper() + "_HH")   # header guards
                s = s.replace(m + "_hh", pre + m[2:] + "_hh")
            (out / f"{pre}{n[2:]}.{e}").write_text(s)
print("generated", out, pre, which)
