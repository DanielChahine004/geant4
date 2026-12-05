// Reproducer for suspect C: killCMMotionAndAngularM() builds the inertia tensor with two elements
// accumulated twice (rr[2][0], rr[2][1]) and two never filled (rr[0][2], rr[1][2]), so the angular
// momentum it is meant to remove is only partly removed.
// Uses the unmodified Geant4 11.5.0 library (private members reached with #define private public).
//
// For 1000 nuclei (C-12, then O-16) built by the library's ground-state constructor, the momenta
// are replaced by random momenta (|p| < 0.25 GeV/c), and then
//   (1) the library's killCMMotionAndAngularM() is called;
//   (2) the same function with the two lines corrected (rr[0][2], rr[1][2]) is applied to a copy.
// Printed: the total angular momentum |L| = |sum r x p| in units of hbar before and after.
// Compiled with -DPATCHED, (1) calls the copies of the two classes with fix.patch applied
// (PcLightIonQMDGroundStateNucleus, PcQMDGroundStateNucleus, made by harness/make_copy.py).
// Expected after the call: |L| = 0 to rounding. Measured: see the output.
#include <cmath>
#include <cstdio>
#include <vector>

#include "G4LightIonQMDMeanField.hh"
#include "G4QMDMeanField.hh"
#include "G4QMDSystem.hh"
#include "G4LightIonQMDNucleus.hh"
#include "G4QMDNucleus.hh"
#define private public
#ifdef PATCHED
#include "PcLightIonQMDGroundStateNucleus.hh"
#include "PcQMDGroundStateNucleus.hh"
#define PFX "Pc(fixed copy of G4)"
using LIGS = PcLightIonQMDGroundStateNucleus;
using QGS = PcQMDGroundStateNucleus;
#else
#include "G4LightIonQMDGroundStateNucleus.hh"
#include "G4QMDGroundStateNucleus.hh"
#define PFX "G4"
using LIGS = G4LightIonQMDGroundStateNucleus;
using QGS = G4QMDGroundStateNucleus;
#endif
#undef private
#include "G4NuclearLevelData.hh"
#include "Randomize.hh"

namespace {
const double hbarc = 0.1973269804;  // GeV fm

template <class N>
double Lmag(N* n) {
  G4ThreeVector L(0, 0, 0);
  for (int i = 0; i < n->GetMassNumber(); ++i) L += n->GetParticipant(i)->GetPosition().cross(n->GetParticipant(i)->GetMomentum());
  return L.mag() / hbarc;
}

// killCMMotionAndAngularM() with the inertia tensor corrected (rest unchanged)
template <class N>
void killFixed(N* n) {
  const int A = n->GetMassNumber();
  G4ThreeVector pcm(0.0), rcm(0.0);
  double sumMass = 0;
  for (int i = 0; i < A; ++i) { pcm += n->GetParticipant(i)->GetMomentum(); rcm += n->GetParticipant(i)->GetPosition() * n->GetParticipant(i)->GetMass(); sumMass += n->GetParticipant(i)->GetMass(); }
  pcm = pcm / A; rcm = rcm / sumMass;
  for (int i = 0; i < A; ++i) { n->GetParticipant(i)->SetMomentum(n->GetParticipant(i)->GetMomentum() - pcm); n->GetParticipant(i)->SetPosition(n->GetParticipant(i)->GetPosition() - rcm); }
  G4ThreeVector ll(0.0);
  for (int i = 0; i < A; ++i) ll += n->GetParticipant(i)->GetPosition().cross(n->GetParticipant(i)->GetMomentum());
  double rr[3][3] = {}, ss[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  for (int i = 0; i < A; ++i) {
    G4ThreeVector r = n->GetParticipant(i)->GetPosition();
    rr[0][0] += r.y() * r.y() + r.z() * r.z();
    rr[1][0] += -r.y() * r.x();
    rr[2][0] += -r.z() * r.x();
    rr[0][1] += -r.x() * r.y();
    rr[1][1] += r.z() * r.z() + r.x() * r.x();
    rr[2][1] += -r.z() * r.y();
    rr[0][2] += -r.x() * r.z();  // 11.5.0 wrote rr[2][0] here
    rr[1][2] += -r.y() * r.z();  // 11.5.0 wrote rr[2][1] here
    rr[2][2] += r.x() * r.x() + r.y() * r.y();
  }
  for (int i = 0; i < 3; ++i) {
    double x = rr[i][i];
    for (int j = 0; j < 3; ++j) { rr[i][j] /= x; ss[i][j] /= x; }
    for (int j = 0; j < 3; ++j)
      if (j != i) {
        double y = rr[j][i];
        for (int k = 0; k < 3; ++k) { rr[j][k] += -y * rr[i][k]; ss[j][k] += -y * ss[i][k]; }
      }
  }
  double opl[3] = {0, 0, 0}, rll[3] = {ll.x(), ll.y(), ll.z()};
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j) opl[i] += ss[i][j] * rll[j];
  G4ThreeVector o(opl[0], opl[1], opl[2]);
  for (int i = 0; i < A; ++i) n->GetParticipant(i)->SetMomentum(n->GetParticipant(i)->GetMomentum() + n->GetParticipant(i)->GetPosition().cross(o));
}

template <class N>
void study(const char* name, int Z, int A) {
  const int n = 1000;
  double sb = 0, sl = 0, sf = 0, mxl = 0, mxf = 0;
  for (int k = 0; k < n; ++k) {
    N* nuc = new N(Z, A);   // library ground state (positions used, momenta replaced below)
    std::vector<G4ThreeVector> p(A);
    for (int i = 0; i < A; ++i) {
      G4ThreeVector u;
      do { u = G4ThreeVector(2 * G4UniformRand() - 1, 2 * G4UniformRand() - 1, 2 * G4UniformRand() - 1); } while (u.mag2() > 1);
      p[i] = 0.25 * u;
      nuc->GetParticipant(i)->SetMomentum(p[i]);
    }
    std::vector<G4ThreeVector> r(A);
    for (int i = 0; i < A; ++i) r[i] = nuc->GetParticipant(i)->GetPosition();
    // center first so that "before" is the internal angular momentum the function should remove
    nuc->killCMMotionAndAngularM();
    const double lLib = Lmag(nuc);
    for (int i = 0; i < A; ++i) { nuc->GetParticipant(i)->SetMomentum(p[i]); nuc->GetParticipant(i)->SetPosition(r[i]); }
    killFixed(nuc);
    const double lFix = Lmag(nuc);
    // internal |L| before: centre momenta and positions only
    G4ThreeVector pc(0, 0, 0), rc(0, 0, 0);
    double sm = 0;
    for (int i = 0; i < A; ++i) { pc += p[i]; rc += r[i] * nuc->GetParticipant(i)->GetMass(); sm += nuc->GetParticipant(i)->GetMass(); }
    pc /= A; rc /= sm;
    G4ThreeVector L0(0, 0, 0);
    for (int i = 0; i < A; ++i) L0 += (r[i] - rc).cross(p[i] - pc);
    sb += L0.mag() / hbarc; sl += lLib; sf += lFix;
    mxl = std::max(mxl, lLib); mxf = std::max(mxf, lFix);
    delete nuc;
  }
  printf("%-34s %d nuclei: mean |L| before %.3f hbar | after kill: mean %.4g, max %.4g hbar | after corrected kill: mean %.2e, max %.2e hbar\n",
         name, n, sb / n, sl / n, mxl, sf / n, mxf);
}
}  // namespace

int main() {
  G4Random::setTheEngine(new CLHEP::MixMaxRng(12345));
  G4NuclearLevelData::GetInstance();
  study<LIGS>(PFX "LightIonQMDGroundStateNucleus C-12", 6, 12);
  study<LIGS>(PFX "LightIonQMDGroundStateNucleus O-16", 8, 16);
  study<QGS>(PFX "QMDGroundStateNucleus C-12", 6, 12);
  study<QGS>(PFX "QMDGroundStateNucleus O-16", 8, 16);
  return 0;
}
