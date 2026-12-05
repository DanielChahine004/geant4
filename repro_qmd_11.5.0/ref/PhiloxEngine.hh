// CLHEP engine that returns the Philox4x32-10 stream of src/philox.hh, so that Geant4's
// G4UniformRand() reads the same numbers as the QMD kernel on CPU and GPU.
//   engine.setRunSeed(seed);  engine.setEvent(k);   -> draws() == 0, flat() gives draw 0, 1, 2, ...
//   G4Random::setTheEngine(&engine);                 (flat() is all the QMD and de-excitation code needs)
// setEvent() also clears CLHEP's cached Gaussian (RandGauss keeps a second value between calls), so
// an event does not depend on what the previous event drew.
// Only flat() and flatArray() produce random numbers; flatArray() calls flat() element by element,
// so it consumes the same draws as an equal number of flat() calls.
#ifndef QMD_PHILOX_ENGINE_HH
#define QMD_PHILOX_ENGINE_HH

#include <CLHEP/Random/RandGauss.h>
#include <CLHEP/Random/RandomEngine.h>

#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

#include "../src/philox.hh"

class PhiloxEngine : public CLHEP::HepRandomEngine {
 public:
  explicit PhiloxEngine(unsigned long long seed = 0, unsigned long long event = 0) : seed_(seed) { setEvent(event); }

  void setRunSeed(unsigned long long seed) { seed_ = seed; setEvent(event_); }
  // re-key to event `ev` of the current run seed and restart the draw counter
  void setEvent(unsigned long long ev) {
    event_ = ev;
    st_.reset(seed_, ev);
    CLHEP::RandGauss::setFlag(false);
  }
  unsigned long long draws() const { return st_.draw; }        // draws since the last setEvent()
  unsigned long long runSeed() const { return seed_; }
  unsigned long long event() const { return event_; }

  double flat() override { return st_.next(); }
  void flatArray(const int size, double* vect) override { for (int i = 0; i < size; ++i) vect[i] = st_.next(); }
  // CLHEP's seeding interface: the seed becomes the run seed, the event restarts at 0
  void setSeed(long seed, int) override { seed_ = (unsigned long long)seed; setEvent(0); }
  void setSeeds(const long* seeds, int) override {
    seed_ = (unsigned long long)seeds[0];
    if (seeds[1] != 0) seed_ |= (unsigned long long)seeds[1] << 32;
    setEvent(0);
  }
  void saveStatus(const char filename[] = "Config.conf") const override {
    if (FILE* f = fopen(filename, "w")) {
      fprintf(f, "PhiloxEngine %llu %llu %llu\n", seed_, event_, st_.draw);
      fclose(f);
    }
  }
  void restoreStatus(const char filename[] = "Config.conf") override {
    unsigned long long s = 0, e = 0, d = 0;
    if (FILE* f = fopen(filename, "r")) {
      if (fscanf(f, "PhiloxEngine %llu %llu %llu", &s, &e, &d) == 3) restore(s, e, d);
      fclose(f);
    }
  }
  void showStatus() const override {
    std::cout << "PhiloxEngine seed " << seed_ << " event " << event_ << " draws " << st_.draw << std::endl;
  }
  std::string name() const override { return "PhiloxEngine"; }
  std::ostream& put(std::ostream& os) const override {
    os << name() << " " << seed_ << " " << event_ << " " << st_.draw << "\n";
    return os;
  }
  std::istream& get(std::istream& is) override {
    std::string n; unsigned long long s = 0, e = 0, d = 0;
    if (is >> n >> s >> e >> d) restore(s, e, d);
    return is;
  }
  std::vector<unsigned long> put() const override { return {(unsigned long)seed_, (unsigned long)event_, (unsigned long)st_.draw}; }
  bool get(const std::vector<unsigned long>& v) override {
    if (v.size() != 3) return false;
    restore(v[0], v[1], v[2]);
    return true;
  }
  bool getState(const std::vector<unsigned long>& v) override { return get(v); }

 private:
  void restore(unsigned long long s, unsigned long long e, unsigned long long d) {
    seed_ = s; event_ = e; st_.reset(s, e); st_.seek(d);
  }
  qmd::PhiloxStream st_{};
  unsigned long long seed_, event_ = 0;
};

#endif
