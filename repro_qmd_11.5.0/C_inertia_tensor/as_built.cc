// As-built test for bug C: total internal angular momentum |L| of ground-state nuclei exactly as the
// constructors return them (no momentum replacement), library class vs copy with fix.patch (Pc*, made by harness/make_copy.py).
// Mean internal |L| in hbar over n nuclei (default 500), and the share of nuclei with |L| > 0.5 hbar.
#include <cmath>
#include <cstdio>
#include "G4LightIonQMDGroundStateNucleus.hh"
#include "G4QMDGroundStateNucleus.hh"
#include "PcLightIonQMDGroundStateNucleus.hh"
#include "PcQMDGroundStateNucleus.hh"
#include "G4NuclearLevelData.hh"
#include "Randomize.hh"
namespace {
const double hbarc = 0.1973269804;
template <class N> double Lint(N* n) {
  const int A = n->GetMassNumber();
  G4ThreeVector pc(0, 0, 0), rc(0, 0, 0); double sm = 0;
  for (int i = 0; i < A; ++i) { pc += n->GetParticipant(i)->GetMomentum(); rc += n->GetParticipant(i)->GetPosition() * n->GetParticipant(i)->GetMass(); sm += n->GetParticipant(i)->GetMass(); }
  pc /= A; rc /= sm;
  G4ThreeVector L(0, 0, 0);
  for (int i = 0; i < A; ++i) L += (n->GetParticipant(i)->GetPosition() - rc).cross(n->GetParticipant(i)->GetMomentum() - pc);
  return L.mag() / hbarc;
}
template <class N> void study(const char* name, int Z, int A, int n) {
  G4Random::setTheEngine(new CLHEP::MixMaxRng(777));
  double s = 0, mx = 0; int big = 0;
  for (int k = 0; k < n; ++k) { N* nuc = new N(Z, A); double l = Lint(nuc); s += l; mx = std::max(mx, l); if (l > 0.5) ++big; delete nuc; }
  printf("%-40s A=%2d %d nuclei: mean |L| %.4g hbar, max %.4g, share with |L|>0.5 hbar %.3f\n", name, A, n, s / n, mx, double(big) / n);
  fflush(stdout);
}
}
int main(int argc, char** argv) {
  int n = argc > 1 ? atoi(argv[1]) : 500;
  G4NuclearLevelData::GetInstance();
  study<G4LightIonQMDGroundStateNucleus>("library G4LightIonQMDGroundStateNucleus", 6, 12, n);
  study<PcLightIonQMDGroundStateNucleus>("fixed   PcLightIonQMDGroundStateNucleus", 6, 12, n);
  study<G4LightIonQMDGroundStateNucleus>("library G4LightIonQMDGroundStateNucleus", 8, 16, n);
  study<PcLightIonQMDGroundStateNucleus>("fixed   PcLightIonQMDGroundStateNucleus", 8, 16, n);
  study<G4QMDGroundStateNucleus>("library G4QMDGroundStateNucleus", 6, 12, n);
  study<PcQMDGroundStateNucleus>("fixed   PcQMDGroundStateNucleus", 6, 12, n);
  study<G4QMDGroundStateNucleus>("library G4QMDGroundStateNucleus", 8, 16, n);
  study<PcQMDGroundStateNucleus>("fixed   PcQMDGroundStateNucleus", 8, 16, n);
  return 0;
}
