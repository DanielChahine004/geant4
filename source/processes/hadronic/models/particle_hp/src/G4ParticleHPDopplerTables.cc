//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
//
// See G4ParticleHPDopplerTables.hh
//
#include "G4ParticleHPDopplerTables.hh"

#include "G4AutoLock.hh"
#include "G4Element.hh"
#include "G4Exception.hh"
#include "G4HadronicParameters.hh"
#include "G4Isotope.hh"
#include "G4Neutron.hh"
#include "G4PhysicalConstants.hh"
#include "G4PhysicsVector.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4UIcommandTree.hh"
#include "G4UImanager.hh"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <limits>
#include <set>
#include <thread>
#include <tuple>

namespace
{
G4Mutex dopplerTablesMutex = G4MUTEX_INITIALIZER;

constexpr G4double relTolerance = 2.e-4;  // interpolation error accepted when refining the grid
constexpr G4double absFloor = 1.e-12 * CLHEP::barn;  // absolute tolerance floor (thresholds, zeros)
constexpr std::size_t maxNodes = 1 << 20;  // nodes of one table; more means the refinement does not converge
constexpr G4double minEnergy = G4ParticleHPDopplerTables::MinEnergy();
constexpr G4double maxEnergy = G4ParticleHPDopplerTables::MaxEnergy();

// 5-point Gauss-Legendre on [-1, 1]
const G4double gaussX[5] = {-0.9061798459386640, -0.5384693101056831, 0.,
                            0.5384693101056831, 0.9061798459386640};
const G4double gaussW[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
                            0.4786286704993665, 0.2369268850561891};

G4double safeLog(G4double y)
{
  return y > 0. ? std::log(y) : -std::numeric_limits<G4double>::infinity();
}

G4double interpolate(G4double x, G4double x0, G4double x1, G4double y0, G4double y1, G4double l0,
                     G4double l1)
{
  const G4double t = (x - x0) / (x1 - x0);
  if (std::isfinite(l0) && std::isfinite(l1)) return std::exp(l0 + t * (l1 - l0));
  return y0 + t * (y1 - y0);
}

G4bool within(G4double y, G4double yInterpolated)
{
  return std::abs(yInterpolated - y) <= relTolerance * std::abs(y) + absFloor;
}

// Free-gas Doppler average of a 0 K cross section vector. Touches only plain data and the
// (read-only) vector, so that it can run on helper threads.
class Kernel
{
  public:

    Kernel(const G4PhysicsVector* vec, G4double ratio, G4double kT)
      : xs(vec), massRatio(ratio), kT(kT), m(G4Neutron::Neutron()->GetPDGMass())
    {
      speeds.resize(vec->GetVectorLength());
      for (std::size_t i = 0; i < speeds.size(); ++i)
      {
        const G4double e = vec->Energy(i);
        speeds[i] = std::sqrt(e * (e + 2. * m)) / m;
      }
    }

    // sigma_bar(w) = sqrt(a/pi)/w^2 Int_0^inf v^2 sigma0(E(v)) [exp(-a(v-w)^2) - exp(-a(v+w)^2)] dv,
    // a = M/(2 kT g^2), with v, w = p/m (units of c) and E(v) = m (sqrt(1+v^2) - 1): the
    // expectation of the stock per-sample value sigma0(E_rel) |v_n - v_t| / |v_n| for a
    // Maxwellian target momentum (variance kT M per component). In the stock Lorentz boost the
    // target velocity enters the relative momentum multiplied by g = E_total/m = 1 + E/m; the
    // factor g^2 on kT accounts for this (it matters only above about 1 MeV).
    G4double Average(G4double e) const
    {
      const G4double M = massRatio * m;
      const G4double g = 1. + e / m;
      const G4double s = std::sqrt(kT * g * g / M);
      const G4double a = 0.5 / (s * s);
      const G4double w = std::sqrt(e * (e + 2. * m)) / m;
      const G4double lo = std::max(0., w - 8. * s);
      const G4double hi = w + 8. * s;
      auto f = [&](G4double vv) {
        const G4double ev = m * vv * vv / (std::sqrt(1. + vv * vv) + 1.);
        const G4double d = vv - w;
        return vv * vv * xs->Value(ev) * std::exp(-a * d * d) * (-std::expm1(-4. * a * vv * w));
      };
      G4double sum = 0.;
      auto segment = [&](G4double x0, G4double x1) {
        if (x1 <= x0) return;
        const G4int n = std::max(1, (G4int)std::ceil((x1 - x0) / (0.5 * s)));
        const G4double h = (x1 - x0) / n;
        for (G4int i = 0; i < n; ++i)
        {
          const G4double c = x0 + (i + 0.5) * h;
          const G4double r = 0.5 * h;
          for (G4int k = 0; k < 5; ++k)
            sum += gaussW[k] * r * f(c + r * gaussX[k]);
        }
      };
      G4double prev = lo;
      for (auto it = std::upper_bound(speeds.begin(), speeds.end(), lo);
           it != speeds.end() && *it < hi; ++it)
      {
        segment(prev, *it);
        prev = *it;
      }
      segment(prev, hi);
      return std::sqrt(a / CLHEP::pi) / (w * w) * sum;
    }

    G4double Temperature() const { return kT; }
    G4double MassRatio() const { return massRatio; }
    const G4PhysicsVector* Vector() const { return xs; }
    G4double NeutronMass() const { return m; }

  private:

    const G4PhysicsVector* xs;
    G4double massRatio;
    G4double kT;  // MeV
    G4double m;  // neutron mass, read once so that helper threads call no Geant4 singleton
    std::vector<G4double> speeds;  // 0 K data energies as speeds p/m (units of c)
};

// Interval [x0, x1] (in log energy) with end values y0, y1 and midpoint value ym is accepted
// when interpolation is within tolerance at its 1/4, 1/2 and 3/4 points; otherwise it is
// halved. Interior nodes are appended in order.
// A non-finite value or more than maxNodes nodes sets `failed` and ends the refinement.
void refine(const Kernel& k, G4double x0, G4double y0, G4double x1, G4double y1, G4double ym,
            G4int depth, std::vector<G4double>& xs, std::vector<G4double>& ys, G4bool& failed)
{
  if (failed || depth > 40 || x1 - x0 < 1.e-10) return;
  if (!std::isfinite(ym) || xs.size() > maxNodes)
  {
    failed = true;
    return;
  }
  const G4double xm = 0.5 * (x0 + x1);
  const G4double xq1 = 0.5 * (x0 + xm);
  const G4double xq3 = 0.5 * (xm + x1);
  const G4double yq1 = k.Average(std::exp(xq1));
  const G4double yq3 = k.Average(std::exp(xq3));
  if (!std::isfinite(yq1) || !std::isfinite(yq3))
  {
    failed = true;
    return;
  }
  const G4double l0 = safeLog(y0);
  const G4double l1 = safeLog(y1);
  if (within(ym, interpolate(xm, x0, x1, y0, y1, l0, l1))
      && within(yq1, interpolate(xq1, x0, x1, y0, y1, l0, l1))
      && within(yq3, interpolate(xq3, x0, x1, y0, y1, l0, l1)))
    return;
  refine(k, x0, y0, xm, ym, yq1, depth + 1, xs, ys, failed);
  xs.push_back(xm);
  ys.push_back(ym);
  refine(k, xm, ym, x1, y1, yq3, depth + 1, xs, ys, failed);
}

// Nodes (log energy, value) of one table; false if a value is not finite or the table does not converge
G4bool makeNodes(const Kernel& k, std::vector<G4double>& lnE, std::vector<G4double>& val)
{
  const G4PhysicsVector* xs = k.Vector();
  // initial nodes: 20 per decade, plus every 0 K data energy in range
  std::vector<G4double> x0;
  const G4double l0 = std::log(minEnergy);
  const G4double l1 = std::log(maxEnergy);
  const G4int nLog = (G4int)std::ceil((l1 - l0) / std::log(10.) * 20);
  for (G4int i = 0; i <= nLog; ++i)
    x0.push_back(l0 + (l1 - l0) * i / nLog);
  // and, where 0 K data points are further apart than the Doppler width D = 2 sqrt(E kT/A),
  // nodes at +-D and +-3D around each data point, so that a broadened edge narrower than a
  // grid interval cannot hide between the test points of the refinement
  const std::size_t nd = xs->GetVectorLength();
  for (std::size_t i = 0; i < nd; ++i)
  {
    const G4double e = xs->Energy(i);
    if (e > minEnergy && e < maxEnergy) x0.push_back(std::log(e));
    const G4double d = 2. * std::sqrt(e * k.Temperature() / k.MassRatio());
    const G4double lo = i > 0 ? xs->Energy(i - 1) : 0.;
    const G4double hi = i + 1 < nd ? xs->Energy(i + 1) : 1.e300;
    for (G4double f : {-3., -1., 1., 3.})
    {
      const G4double ex = e + f * d;
      if (ex > lo && ex < hi && ex > minEnergy && ex < maxEnergy) x0.push_back(std::log(ex));
    }
  }
  std::sort(x0.begin(), x0.end());
  std::vector<G4double> xu;
  for (G4double x : x0)
    if (xu.empty() || x - xu.back() > 1.e-9) xu.push_back(x);
  if (xu.back() < l1) xu.back() = l1;
  std::vector<G4double> y0(xu.size());
  for (std::size_t i = 0; i < xu.size(); ++i)
  {
    y0[i] = k.Average(std::exp(xu[i]));
    if (!std::isfinite(y0[i])) return false;
  }
  G4bool failed = false;
  lnE.push_back(xu[0]);
  val.push_back(y0[0]);
  for (std::size_t i = 0; i + 1 < xu.size() && !failed; ++i)
  {
    refine(k, xu[i], y0[i], xu[i + 1], y0[i + 1], k.Average(std::exp(0.5 * (xu[i] + xu[i + 1]))),
           0, lnE, val, failed);
    lnE.push_back(xu[i + 1]);
    val.push_back(y0[i + 1]);
  }
  return !failed;
}

// Threads for building: the run's (/run/numberOfThreads: 0 or absent in a sequential
// application), else the number of cores (G4GetNumberOfCores honours G4FORCENUMBEROFTHREADS)
std::size_t buildThreads()
{
  auto* ui = G4UImanager::GetUIpointer();
  if (ui != nullptr && ui->GetTree() != nullptr
      && ui->GetTree()->FindPath("/run/numberOfThreads") != nullptr)
  {
    const G4int n = std::atoi(ui->GetCurrentValues("/run/numberOfThreads").c_str());
    if (n > 0) return (std::size_t)n;
  }
  return (std::size_t)std::max(1, G4Threading::G4GetNumberOfCores());
}

void warnFailed(G4int kind, const G4Element* element, const G4Isotope* isotope,
                G4double temperature, const char* where)
{
  G4ExceptionDescription ed;
  ed << "No Doppler table for " << (kind == G4ParticleHPDopplerTables::kElastic ? "elastic" : "capture")
     << " of " << element->GetName() << (isotope != nullptr ? " " + isotope->GetName() : G4String(""))
     << " at " << temperature / CLHEP::kelvin
     << " K: the average is not finite or does not converge; using the stock sampling loop.";
  G4Exception(where, "hadHPDopplerTables001", JustWarning, ed);
}
}  // namespace

// -------------------------------------------------------------------------- Table
void G4ParticleHPDopplerTables::Table::BuildIndex()
{
  const std::size_t n = nodes.size();
  const std::size_t nb = std::max<std::size_t>(1, 2 * n);
  bInv = (G4double)nb / (nodes.back().x - nodes.front().x);
  bucket.assign(nb, 0);
  std::size_t k = 0;
  for (std::size_t b = 0; b < nb; ++b)
  {
    const G4double edge = nodes.front().x + (G4double)b / bInv;
    while (k < n && nodes[k].x <= edge)
      ++k;
    bucket[b] = (std::uint32_t)k;
  }
}

std::size_t G4ParticleHPDopplerTables::Table::Bytes() const
{
  return nodes.capacity() * sizeof(Node) + bucket.capacity() * sizeof(std::uint32_t);
}

G4double G4ParticleHPDopplerTables::Table::Value(G4double eKin) const
{
  // log(e) is the same for the processes asked at one energy in a row: keep the last
  static G4ThreadLocal G4double lastE = -1.;
  static G4ThreadLocal G4double lastX = 0.;
  if (eKin != lastE)
  {
    lastX = std::log(eKin);
    lastE = eKin;
  }
  const G4double x = lastX;
  // index as std::upper_bound over the nodes: start from the bucket, step back if rounding
  // put the bucket edge above x, then forward
  const std::size_t n = nodes.size();
  const Node* nd = nodes.data();
  const G4double fb = (x - nd[0].x) * bInv;
  std::size_t i = bucket[fb <= 0. ? 0 : std::min((std::size_t)fb, bucket.size() - 1)];
  while (i > 0 && nd[i - 1].x > x)
    --i;
  while (i < n && nd[i].x <= x)
    ++i;
  i = std::min(std::max<std::size_t>(i, 1), n - 1) - 1;
  return interpolate(x, nd[i].x, nd[i + 1].x, nd[i].y, nd[i + 1].y, nd[i].ly, nd[i + 1].ly);
}

// -------------------------------------------------------------------------- tables
G4ParticleHPDopplerTables* G4ParticleHPDopplerTables::Instance()
{
  static auto* instance = new G4ParticleHPDopplerTables;
  return instance;
}

std::unique_ptr<G4ParticleHPDopplerTables::Table>
G4ParticleHPDopplerTables::MakeTable(G4double massRatio, const std::vector<G4double>& lnE,
                                     const std::vector<G4double>& val)
{
  auto table = std::make_unique<Table>();
  table->massRatio = massRatio;
  table->nodes.resize(lnE.size());
  for (std::size_t i = 0; i < lnE.size(); ++i)
    table->nodes[i] = {lnE[i], val[i], safeLog(val[i])};
  table->nodes.shrink_to_fit();
  table->BuildIndex();
  return table;
}

G4ParticleHPDopplerTables::Identity::Identity(const G4Element* element, const G4Isotope* isotope)
  : z(isotope != nullptr ? isotope->GetZ() : element->GetZ()),
    a(isotope != nullptr ? isotope->GetN() : element->GetN()),
    nIsotopes(isotope != nullptr ? 0 : (G4int)element->GetNumberOfIsotopes())
{}

G4bool G4ParticleHPDopplerTables::HasTemperature(G4double temperature)
{
  return std::isfinite(temperature) && temperature > 0.;
}

std::size_t G4ParticleHPDopplerTables::GetBytes() const
{
  std::size_t bytes = 0;
  for (const Entry* e = head.load(std::memory_order_acquire); e != nullptr; e = e->next)
    if (e->table) bytes += e->table->Bytes();
  return bytes;
}

std::size_t G4ParticleHPDopplerTables::GetNumberOfTables() const
{
  std::size_t n = 0;
  for (const Entry* e = head.load(std::memory_order_acquire); e != nullptr; e = e->next)
    if (e->table) ++n;
  return n;
}

G4bool G4ParticleHPDopplerTables::Find(G4int kind, const G4Element* element,
                                       const G4Isotope* isotope, G4double temperature,
                                       const Table*& table) const
{
  const Identity identity(element, isotope);
  for (const Entry* e = head.load(std::memory_order_acquire); e != nullptr; e = e->next)
  {
    if (e->element == element && e->isotope == isotope && e->temperature == temperature
        && e->kind == kind && e->identity == identity)
    {
      table = e->table.get();
      return true;
    }
  }
  return false;
}

void G4ParticleHPDopplerTables::ClearLocked(G4int kind)
{
  const Entry* keep = nullptr;
  const Entry* e = head.load(std::memory_order_acquire);
  std::vector<const Entry*> kept;
  while (e != nullptr)
  {
    const Entry* next = e->next;
    if (e->kind == kind) delete e;
    else kept.push_back(e);
    e = next;
  }
  for (auto it = kept.rbegin(); it != kept.rend(); ++it)
  {
    const_cast<Entry*>(*it)->next = keep;
    keep = *it;
  }
  head.store(keep, std::memory_order_release);
}

void G4ParticleHPDopplerTables::Clear(G4int kind)
{
  G4AutoLock lock(&dopplerTablesMutex);
  ClearLocked(kind);
}

void G4ParticleHPDopplerTables::Build(G4int kind, const std::vector<Request>& requests)
{
  G4AutoLock lock(&dopplerTablesMutex);
  const auto t0 = std::chrono::steady_clock::now();
  // drop the tables of this kind (no thread reads them: Build runs between runs)
  ClearLocked(kind);

  // The first request of each key is built; every Geant4 call is made here, on the calling thread
  struct Job
  {
      const Request* request;
      std::unique_ptr<Kernel> kernel;
      std::vector<G4double> lnE, val;
      G4bool ok = false;
  };
  std::vector<Job> jobs;
  std::set<std::tuple<const G4Element*, const G4Isotope*, G4double>> seen;
  for (const auto& r : requests)
  {
    if (r.vector == nullptr || r.vector->GetVectorLength() == 0 || !HasTemperature(r.temperature))
      continue;
    if (!seen.insert(std::make_tuple(r.element, r.isotope, r.temperature)).second) continue;
    jobs.push_back({&r, std::make_unique<Kernel>(r.vector, r.massRatio, CLHEP::k_Boltzmann * r.temperature), {}, {}, false});
  }

  // build on helper threads: they touch only the kernels and their own results
  const std::size_t nThreads = std::min(buildThreads(), jobs.size());
  std::atomic<std::size_t> next{0};
  auto worker = [&]() {
    for (std::size_t i; (i = next++) < jobs.size();)
      jobs[i].ok = makeNodes(*jobs[i].kernel, jobs[i].lnE, jobs[i].val);
  };
  std::vector<std::thread> pool;
  for (std::size_t i = 1; i < nThreads; ++i)
    pool.emplace_back(worker);
  worker();
  for (auto& th : pool)
    th.join();

  std::size_t points = 0, nBuilt = 0;
  for (auto& job : jobs)
  {
    const Request& r = *job.request;
    std::unique_ptr<Table> table;
    if (job.ok)
    {
      table = MakeTable(r.massRatio, job.lnE, job.val);
      points += job.lnE.size();
      ++nBuilt;
      ++built;
    }
    else
    {
      warnFailed(kind, r.element, r.isotope, r.temperature, "G4ParticleHPDopplerTables::Build");
    }
    head.store(new Entry{kind, r.element, r.isotope, r.temperature, Identity(r.element, r.isotope), std::move(table),
                         head.load(std::memory_order_relaxed)},
               std::memory_order_release);
  }
  const G4double seconds =
    std::chrono::duration<G4double>(std::chrono::steady_clock::now() - t0).count();
  buildSeconds += seconds;
  if (G4HadronicParameters::Instance()->GetVerboseLevel() > 0)
  {
    G4cout << "G4ParticleHPDopplerTables: " << (kind == kElastic ? "elastic" : "capture") << ": "
           << nBuilt << " tables, " << points << " points, " << seconds << " s" << G4endl;
  }
}

const G4ParticleHPDopplerTables::Table* G4ParticleHPDopplerTables::Create(G4int kind,
                                                                         const Request& r)
{
  G4AutoLock lock(&dopplerTablesMutex);
  const Table* known = nullptr;
  if (Find(kind, r.element, r.isotope, r.temperature, known)) return known;  // built meanwhile
  if (!HasTemperature(r.temperature)) return nullptr;
  if (r.vector == nullptr || r.vector->GetVectorLength() == 0)
  {
    // no 0 K data: remember that, so later calls find the entry and take no lock
    head.store(new Entry{kind, r.element, r.isotope, r.temperature,
                         Identity(r.element, r.isotope), nullptr,
                         head.load(std::memory_order_relaxed)},
               std::memory_order_release);
    return nullptr;
  }
  const auto t0 = std::chrono::steady_clock::now();
  Kernel kernel(r.vector, r.massRatio, CLHEP::k_Boltzmann * r.temperature);
  std::vector<G4double> lnE, val;
  std::unique_ptr<Table> table;
  if (makeNodes(kernel, lnE, val))
  {
    table = MakeTable(r.massRatio, lnE, val);
    ++built;
  }
  else
  {
    warnFailed(kind, r.element, r.isotope, r.temperature, "G4ParticleHPDopplerTables::Create");
  }
  const Table* result = table.get();
  head.store(new Entry{kind, r.element, r.isotope, r.temperature, Identity(r.element, r.isotope), std::move(table),
                       head.load(std::memory_order_relaxed)},
             std::memory_order_release);
  buildSeconds += std::chrono::duration<G4double>(std::chrono::steady_clock::now() - t0).count();
  return result;
}
