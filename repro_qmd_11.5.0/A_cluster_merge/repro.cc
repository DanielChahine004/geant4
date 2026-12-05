// Reproducer for suspect A: DoClusterJudgment does not merge two linked clusters when the
// participant i of the linking pair (i<j) belongs to the cluster with the lower id.
// Uses the unmodified Geant4 11.5.0 library classes G4LightIonQMDMeanField and G4QMDMeanField.
// Compiled with -DPATCHED it uses copies of the two classes with fix.patch applied (PaLightIonQMDMeanField,
// PaQMDMeanField, made by harness/make_copy.py), to show the same test passes with the fix.
//
// Four nucleons at rest on the x axis, 3.5 fm apart (p, n, p, n). Neighbours are closer than the
// cluster radius (rclds = 4 fm) and have equal momenta, so the chain is one connected cluster
// (He-4). The same configuration is passed in two orders of the participant list:
//   order 1: index order follows the chain (x = 0, 3.5, 7, 10.5);
//   order 2: x = 0, 10.5, 3.5, 7 for indices 0..3. Pair (0,2) makes cluster 0 = {0,2}, pair (1,3)
//            makes cluster 1 = {1,3}, then the linking pair (2,3) has id_i = 0 < id_j = 1.
// Expected: one cluster (Z=2, A=4) for both orders. 11.5.0 gives two clusters for order 2.
#include <cstdio>
#include <vector>

#ifdef PATCHED
#include "PaLightIonQMDMeanField.hh"
#include "PaQMDMeanField.hh"
#define PFX "Pa(fixed copy of G4)"
using LIMF = PaLightIonQMDMeanField;
using QMF = PaQMDMeanField;
#else
#include "G4LightIonQMDMeanField.hh"
#include "G4QMDMeanField.hh"
#define PFX "G4"
using LIMF = G4LightIonQMDMeanField;
using QMF = G4QMDMeanField;
#endif
#include "G4IonConstructor.hh"
#include "G4Neutron.hh"
#include "G4Proton.hh"
#include "G4QMDParticipant.hh"
#include "G4QMDSystem.hh"

namespace {
struct Nuc { bool proton; double x; };

template <class MF>
void run(const char* model, const char* label, const std::vector<Nuc>& nucs) {
  auto* sys = new G4QMDSystem;
  for (const auto& n : nucs)
    sys->SetParticipant(new G4QMDParticipant(n.proton ? (G4ParticleDefinition*)G4Proton::Proton() : G4Neutron::Neutron(),
                                             G4ThreeVector(0, 0, 0), G4ThreeVector(n.x, 0, 0)));
  MF mf;
  mf.SetSystem(sys);
  auto clusters = mf.DoClusterJudgment();
  printf("%-44s %-40s -> %zu cluster(s):", model, label, clusters.size());
  for (auto* c : clusters) {
    printf("  (Z=%d, A=%d)", c->GetAtomicNumber(), c->GetMassNumber());
    delete c;
  }
  printf("   free participants left: %d\n", sys->GetTotalNumberOfParticipant());
}
}  // namespace

int main() {
  // 11.5.0 creates the cluster ions through G4IonTable, which needs the ion particles constructed first
  // (11.4.3 did not): without this the program aborts with "GenericIon is not ready".
  G4Proton::ProtonDefinition();
  G4Neutron::NeutronDefinition();
  G4IonConstructor::ConstructParticle();
  const std::vector<Nuc> order1 = {{true, 0.0}, {false, 3.5}, {true, 7.0}, {false, 10.5}};
  const std::vector<Nuc> order2 = {{true, 0.0}, {false, 10.5}, {false, 3.5}, {true, 7.0}};
  printf("Chain p(0) - n(3.5) - p(7) - n(10.5) fm, all at rest. Expected: 1 cluster (Z=2, A=4) in both orders.\n");
  run<LIMF>(PFX "LightIonQMDMeanField", "order 1 (index order along the chain)", order1);
  run<LIMF>(PFX "LightIonQMDMeanField", "order 2 (same nucleons, other indices)", order2);
  run<QMF>(PFX "QMDMeanField", "order 1 (index order along the chain)", order1);
  run<QMF>(PFX "QMDMeanField", "order 2 (same nucleons, other indices)", order2);
  return 0;
}
