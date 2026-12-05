// Direct test of the null path of the fix: G4KineticTrack::Decay() returns nullptr for a particle without
// decay channels, and the code at the one-product branch of CalFinalStateOfTheBinaryCollision falls through to
// `delete dec;` in that case. This test runs the patched idiom (daughters deleted only in the else branch)
// on both outcomes. It exercises the idiom, not the class: the class itself never meets this case in the
// replays (Decay() succeeds for every resonance it is given). Build with -fsanitize=address to check it.
#include <cstdio>
#include "G4IonConstructor.hh"
#include "G4KineticTrack.hh"
#include "G4KineticTrackVector.hh"
#include "G4BosonConstructor.hh"
#include "G4LeptonConstructor.hh"
#include "G4MesonConstructor.hh"
#include "G4BaryonConstructor.hh"
#include "G4ShortLivedConstructor.hh"
#include "G4Proton.hh"
#include "G4ParticleTable.hh"
#include "G4SystemOfUnits.hh"

static int visit(G4KineticTrackVector* dec) {
  int n = 0;
  if (dec == nullptr || dec->empty()) {
    // failure branch: nothing is added to the system
  } else {
    n = (int)dec->size();
    for (auto* daughter : *dec) delete daughter;   // the fix
  }
  delete dec;
  return n;
}

int main() {
  G4BosonConstructor().ConstructParticle(); G4LeptonConstructor().ConstructParticle();
  G4MesonConstructor().ConstructParticle(); G4BaryonConstructor().ConstructParticle();
  G4ShortLivedConstructor().ConstructParticle(); G4IonConstructor().ConstructParticle();
  // (a) a stable particle: Decay() returns nullptr
  G4KineticTrack kp(G4Proton::Proton(), 0.0, G4ThreeVector(), G4LorentzVector(0, 0, 0, 0.938272 * GeV));
  G4KineticTrackVector* d1 = kp.Decay();
  printf("proton Decay() returned %s\n", d1 == nullptr ? "nullptr" : "a vector");
  printf("daughters deleted in case (a): %d\n", visit(d1));
  // (b) a Delta++ at rest above threshold: Decay() returns two daughters
  G4KineticTrack kd(G4ParticleTable::GetParticleTable()->FindParticle("delta++"), 0.0, G4ThreeVector(), G4LorentzVector(0, 0, 0, 1.232 * GeV));
  G4KineticTrackVector* d2 = kd.Decay();
  printf("Delta++ Decay() returned %s\n", d2 == nullptr ? "nullptr" : "a vector");
  printf("daughters deleted in case (b): %d\n", visit(d2));
  return 0;
}
