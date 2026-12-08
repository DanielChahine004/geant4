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
// Doppler-broadened elastic and capture cross sections of neutrons, tabulated once.
//
// The stock data sets G4ParticleHPElasticData, G4NeutronHPCaptureData average the 0 K
// cross section over sampled thermal-nucleus velocities at every call. With
// /process/had/particle_hp/use_Doppler_tables true, a table of the expectation of that
// average,
//   sigma_bar(E) = < sigma0(E_rel) |v_n - v_t| / |v_n| >,
// the target momentum being Maxwellian at the material temperature (free gas), is built
// by quadrature on an energy grid refined until log-log interpolation is within 2e-4.
// The data sets read the table in place of the sampling loop. The target mass of each
// stock data set (including its truncation of the mean mass number) is kept.
//
// Tables are built ahead in BuildPhysicsTable (master thread) when the switch is on then,
// else on first use: the first Lookup of a key builds that table under a mutex, other
// threads asking for it wait, then all threads read it. No table exists for a temperature
// that is not positive and finite, nor for a table whose average is not finite or does not
// converge (a warning, once, at the build); Lookup returns nullptr for these and the data
// sets use the stock loop.
//
// Thread safety: entries form a list that only grows, except in Build (which runs between
// runs); Find() and Table::Value() take no lock.
//
#ifndef G4PARTICLEHPDOPPLERTABLES_HH
#define G4PARTICLEHPDOPPLERTABLES_HH

#include "G4Types.hh"

#include <atomic>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

class G4Element;
class G4Isotope;
class G4PhysicsVector;

class G4ParticleHPDopplerTables
{
  public:

    enum Kind
    {
      kElastic = 0,
      kCapture = 1
    };

    // One table to build: element (and isotope, or nullptr for the element table),
    // the 0 K cross section vector, target mass / neutron mass and the temperature
    struct Request
    {
        const G4Element* element;
        const G4Isotope* isotope;
        const G4PhysicsVector* vector;
        G4double massRatio;
        G4double temperature;
    };

    class Table
    {
      public:

        G4double Value(G4double eKin) const;
        G4double MassRatio() const { return massRatio; }
        std::size_t Points() const { return nodes.size(); }
        std::size_t Bytes() const;

      private:

        friend class G4ParticleHPDopplerTables;
        struct Node
        {
            G4double x, y, ly;  // log(energy), value, log(value) or -infinity
        };
        G4double massRatio = 0.;
        std::vector<Node> nodes;
        std::vector<std::uint32_t> bucket;  // start of the node search, per slice of log(energy)
        G4double bInv = 0.;
        void BuildIndex();
    };

    static G4ParticleHPDopplerTables* Instance();

    // Drops all entries of this kind (tables and failed or empty markers). Called by the data
    // sets on every BuildPhysicsTable, switch on or off, so that no entry outlives its elements.
    // Runs on the master between runs: no worker holds an entry or table pointer then (workers
    // keep only values in their per-call caches), see the notes.
    void Clear(G4int kind);

    // Replaces all tables of this kind, built on helper threads (the run's thread count).
    // Several requests with the same key build one table. Requests at a temperature that is
    // not positive and finite are ignored; a table that fails is stored as empty, with a warning.
    void Build(G4int kind, const std::vector<Request>& requests);

    // The table of (kind, element, isotope, temperature) if it covers the energy, else
    // nullptr (stock loop). A missing table is built here on first use; `makeRequest` is
    // called only then and returns the Request of the key.
    template<class F>
    const Table* Lookup(G4int kind, const G4Element* element, const G4Isotope* isotope,
                        G4double temperature, G4double eKin, F&& makeRequest)
    {
      if (!(eKin >= MinEnergy() && eKin <= MaxEnergy()) || !HasTemperature(temperature))
        return nullptr;
      const Table* table = nullptr;
      if (Find(kind, element, isotope, temperature, table)) return table;
      return Create(kind, makeRequest());
    }

    // True for a temperature that gets a table: positive and finite
    static G4bool HasTemperature(G4double temperature);

    // True if the key is known (table may be nullptr: failed build)
    G4bool Find(G4int kind, const G4Element* element, const G4Isotope* isotope,
                G4double temperature, const Table*& table) const;

    // The table of the key, built if missing (under the mutex). An element or isotope without
    // 0 K data, or whose build fails, gets an entry with no table, so later calls do not lock.
    const Table* Create(G4int kind, const Request& request);

    G4double GetBuildSeconds() const { return buildSeconds; }
    std::size_t GetNumberOfTables() const;  // tables that exist
    std::size_t GetNumberOfBuilt() const { return built; }  // tables built so far, all calls
    std::size_t GetBytes() const;

    // Range of the tables; outside it the stock loop is used
    static constexpr G4double MinEnergy() { return 1.e-14; }  // MeV (1e-8 eV)
    static constexpr G4double MaxEnergy() { return 20.; }  // MeV

  private:

    G4ParticleHPDopplerTables() = default;
    void ClearLocked(G4int kind);  // the caller holds the mutex

    static std::unique_ptr<Table> MakeTable(G4double massRatio, const std::vector<G4double>& lnE,
                                            const std::vector<G4double>& val);

    // What identifies a table: the addresses and, so that an address reused by another
    // element never selects a table, Z, A (mean mass number of an element, mass number of an
    // isotope), the number of isotopes of the element and the temperature
    struct Identity
    {
        G4double z, a;
        G4int nIsotopes;
        Identity(const G4Element* element, const G4Isotope* isotope);
        G4bool operator==(const Identity& o) const
        {
          return z == o.z && a == o.a && nIsotopes == o.nIsotopes;
        }
    };

    struct Entry
    {
        G4int kind;
        const G4Element* element;
        const G4Isotope* isotope;
        G4double temperature;
        Identity identity;
        std::unique_ptr<Table> table;  // nullptr: the build failed
        const Entry* next;
    };
    std::atomic<const Entry*> head{nullptr};
    G4double buildSeconds = 0.;
    std::atomic<std::size_t> built{0};
};

#endif
