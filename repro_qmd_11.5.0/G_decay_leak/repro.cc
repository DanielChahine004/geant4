// Reproducer for the memory leak in G4LightIonQMDCollision (Geant4 11.5.0): the G4KineticTrack objects
// returned by G4KineticTrack::Decay() for a resonance made in a binary collision are never deleted
// (only the vector is), at the three places of G4LightIonQMDCollision.cc where `delete dec;` follows the
// loop over the daughters (CalKinematicsOfBinaryCollisions and two in CalFinalStateOfTheBinaryCollision).
// usage: repro_G <projZ> <projA> <targZ> <targA> <MeV/u> <N> [seed]
// Runs the library model and the same code with fix.patch applied (LkLightIonQMD*, made by
// harness/make_copy.py) on identical random numbers. Checks that the secondaries are bitwise identical,
// and prints the growth of the allocated heap (mallinfo) per event for each model, in two rounds over
// the same events (round 2 runs with warm caches, and is the steady-state leak).
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

#include "LkLightIonQMDReaction.hh"
#include <malloc.h>
#include "G4Box.hh"
#include "G4DynamicParticle.hh"
#include "G4Event.hh"
#include "G4HadFinalState.hh"
#include "G4HadProjectile.hh"
#include "G4IonTable.hh"
#include "G4LightIonQMDReaction.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4NuclearLevelData.hh"
#include "G4Nucleus.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysListFactory.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4VModularPhysicsList.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "PhiloxEngine.hh"
#include "Randomize.hh"

namespace {
class Det : public G4VUserDetectorConstruction {
 public:
  G4VPhysicalVolume* Construct() override {
    auto* w = G4NistManager::Instance()->FindOrBuildMaterial("G4_WATER");
    auto* box = new G4Box("W", 0.5 * m, 0.5 * m, 0.5 * m);
    auto* lv = new G4LogicalVolume(box, w, "W");
    return new G4PVPlacement(nullptr, {}, lv, "W", nullptr, false, 0);
  }
};
class Gun : public G4VUserPrimaryGeneratorAction {
 public:
  G4ParticleGun g{1};
  void GeneratePrimaries(G4Event* e) override { g.GeneratePrimaryVertex(e); }
};
struct Sec {
  const G4ParticleDefinition* def;
  double v[4];
};
std::vector<Sec> collect(G4HadFinalState* fs) {
  std::vector<Sec> r;
  for (size_t i = 0; i < fs->GetNumberOfSecondaries(); ++i) {
    auto* d = fs->GetSecondary(i)->GetParticle();
    G4ThreeVector p = d->GetMomentum();
    r.push_back({d->GetDefinition(), {p.x(), p.y(), p.z(), d->GetKineticEnergy()}});
    delete d;
  }
  fs->Clear();
  return r;
}
bool same(const std::vector<Sec>& a, const std::vector<Sec>& b) {
  if (a.size() != b.size()) return false;
  for (size_t i = 0; i < a.size(); ++i)
    if (a[i].def != b[i].def || memcmp(a[i].v, b[i].v, sizeof a[i].v)) return false;
  return true;
}
int code(const G4ParticleDefinition* d) {
  if (d->GetParticleType() == "nucleus" && d->GetBaryonNumber() > 1)
    return int(d->GetPDGCharge() / eplus + 0.5) * 1000 + d->GetBaryonNumber();
  return d->GetPDGEncoding();
}
}  // namespace

namespace {
size_t heap() { return (size_t)(unsigned)mallinfo().uordblks; }
}
int main(int argc, char** argv) {
  if (argc < 7) { printf("usage: repro_G <projZ> <projA> <targZ> <targA> <MeV/u> <N> [seed]\n"); return 1; }
  const int pZ = atoi(argv[1]), pA = atoi(argv[2]), tZ = atoi(argv[3]), tA = atoi(argv[4]);
  const double epu = atof(argv[5]);
  const long N = atol(argv[6]);
  const unsigned long long seed = argc > 7 ? strtoull(argv[7], nullptr, 10) : 4242ULL;
  auto* rm = new G4RunManager();
  rm->SetUserInitialization(new Det());
  G4PhysListFactory fac;
  fac.SetVerbose(0);
  auto* pl = fac.GetReferencePhysList("QGSP_BIC");
  pl->SetVerboseLevel(0);
  rm->SetUserInitialization(pl);
  rm->SetUserAction(new Gun());
  rm->Initialize();
  G4NuclearLevelData::GetInstance();
  static PhiloxEngine eng(seed);
  G4Random::setTheEngine(&eng);
  const G4ParticleDefinition* pd = G4IonTable::GetIonTable()->GetIon(pZ, pA, 0.0);
  G4DynamicParticle dp(pd, G4ThreeVector(0, 0, 1), epu * pA * MeV);
  G4HadProjectile hp(dp);
  G4Nucleus targ(tA, tZ);
  G4HadronicInteraction* models[2] = {new G4LightIonQMDReaction(), new LkLightIonQMDReaction()};
  const char* names[2] = {"library 11.5.0", "with leak patch"};
  // Two rounds over the same events. Round 1 also fills Geant4's caches (ion table, level data),
  // which grow the heap whichever model meets a new nucleus first; round 2 replays the same events
  // with warm caches, so its growth is what the model itself does not free.
  std::vector<std::vector<Sec>> first(N);
  long diff = 0;
  for (int round = 1; round <= 2; ++round) {
    for (int m = 0; m < 2; ++m) {
      const size_t h0 = heap();
      for (long k = 0; k < N; ++k) {
        eng.setEvent(k);
        std::vector<Sec> s = collect(models[m]->ApplyYourself(hp, targ));
        if (round == 1 && m == 0) first[k] = s;
        else if (!same(first[k], s)) ++diff;
      }
      const double grow = double(heap()) - double(h0);
      printf("round %d %-16s (%d,%d) on (%d,%d) at %g MeV/u: heap grew by %.0f bytes over %ld events = %.1f bytes/event\n", round,
             names[m], pZ, pA, tZ, tA, epu, grow, N, grow / N);
    }
  }
  printf("RESULT events with different secondaries (library vs patched): %ld of %ld (3 replays)\n", diff, 3 * N);
  fflush(stdout);
  _exit(0);
}
