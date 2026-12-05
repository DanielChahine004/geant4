// Share of final states changed by the cluster-merge fix (bug A) on Geant4 11.5.0.
// usage: share_A <projZ> <projA> <targZ> <targA> <MeV/u> <N> [seed]
// Three models run on identical random numbers (per-event keyed Philox engine): the library
// G4LightIonQMDReaction, a renamed copy of it without changes (UnLightIonQMDReaction, must give 0 differing
// events), and a copy with fix.patch applied (PaLightIonQMDReaction). Prints how many events differ (any difference in
// the secondary list: count, species, order or any bit of momentum or kinetic energy) and, for each species,
// the change of the mean yield per event (average over all N events) with its standard error: the per-event
// difference (fixed minus library count) has mean m and variance v, error = sqrt(v/N), z = m/error.
#include <unistd.h>

#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

#include "G4LightIonQMDReaction.hh"
#include "UnLightIonQMDReaction.hh"
#include "PaLightIonQMDReaction.hh"
#include <map>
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


int main(int argc, char** argv) {
  if (argc < 7) { printf("usage: share_A <projZ> <projA> <targZ> <targA> <MeV/u> <N> [seed]\n"); return 1; }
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
  G4HadronicInteraction* models[3] = {new G4LightIonQMDReaction(), new UnLightIonQMDReaction(), new PaLightIonQMDReaction()};
  long diffUn = 0, diffPa = 0;
  std::map<int, double> sum, sum2;   // per species: sum and sum of squares of (fixed - library) count per event
  std::map<int, long> tot;
  for (long k = 0; k < N; ++k) {
    std::vector<Sec> s[3];
    for (int m = 0; m < 3; ++m) { eng.setEvent(k); s[m] = collect(models[m]->ApplyYourself(hp, targ)); }
    if (!same(s[0], s[1])) ++diffUn;
    if (!same(s[0], s[2])) ++diffPa;
    std::map<int, int> c0, c2;
    for (auto& x : s[0]) c0[code(x.def)]++;
    for (auto& x : s[2]) c2[code(x.def)]++;
    std::map<int, int> keys; for (auto& kv : c0) keys[kv.first]; for (auto& kv : c2) keys[kv.first];
    for (auto& kv : keys) { double d = c2[kv.first] - c0[kv.first]; sum[kv.first] += d; sum2[kv.first] += d * d; tot[kv.first] += c0[kv.first]; }
    if ((k + 1) % 1000 == 0) printf("PROGRESS %ld/%ld\n", k + 1, N), fflush(stdout);
  }
  printf("(%d,%d) on (%d,%d) at %g MeV/u, %ld events, seed %llu\n", pZ, pA, tZ, tA, epu, N, seed);
  printf("events differing, library vs unchanged renamed copy: %ld of %ld\n", diffUn, N);
  printf("events differing, library vs copy with fix: %ld of %ld = %.2f%%\n", diffPa, N, 100.0 * diffPa / N);
  printf("code | library yield per event | change with fix, %% of library | standard error, %% | z\n");
  for (auto& kv : tot) {
    double mean = sum[kv.first] / N, var = (sum2[kv.first] / N - mean * mean) / N, lib = double(kv.second) / N;
    if (kv.second < 20 && sum[kv.first] == 0) continue;
    double se = std::sqrt(var);
    printf("%8d %10.5f %+8.3f %7.3f %+6.1f\n", kv.first, lib, 100 * mean / lib, 100 * se / lib, se > 0 ? mean / se : 0.0);
  }
  fflush(stdout);
  _exit(0);
}
