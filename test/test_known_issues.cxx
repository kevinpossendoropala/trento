// Known issues: behaviour that looks wrong and was reported, not fixed. Each test
// states what upstream TRENTo does or what one would expect, and fails today. They
// carry the tag [known_issue] (CTest label "quarantine") and never block CI; once a
// decision is taken, a test either moves to the main suite or is deleted.
// The command-line ones are in test_cli.cxx.

#include <cstdlib>
#include <fstream>
#include <map>
#include <string>

#include <boost/filesystem/fstream.hpp>

#include "catch.hpp"
#include "util.h"

#include "../src/event.h"
#include "../src/nucleon.h"
#include "../src/nucleus.h"
#include "../src/output.h"
#include "../src/random.h"

using namespace trento;

namespace {

VarMap event_var_map(std::map<std::string, boost::any>&& changes = {}) {
  std::map<std::string, boost::any> args{
    {"ncoll", false},
    {"normalization", 1.},
    {"reduced-thickness", 0.},
    {"grid-max", 9.},
    {"grid-step", 0.3},
    {"fluctuation", 1.},
    {"cross-section", 6.4},
    {"nucleon-width", 0.5},
    {"constit-width", 0.5},
    {"constit-number", 1},
  };
  for (auto&& c : changes)
    args[c.first] = c.second;
  return make_var_map(std::move(args));
}

// Sets an environment variable for the lifetime of the object.
struct scoped_env {
  scoped_env(const std::string& name, const std::string& value) : name_(name) {
    if (const char* old = std::getenv(name.c_str())) {
      had_ = true;
      old_ = old;
    }
    setenv(name.c_str(), value.c_str(), 1);
  }
  ~scoped_env() {
    if (had_)
      setenv(name_.c_str(), old_.c_str(), 1);
    else
      unsetenv(name_.c_str());
  }
  std::string name_, old_;
  bool had_ = false;
};

}  // unnamed namespace

TEST_CASE( "text files are written with output alone", "[known_issue]" ) {
  // Upstream: --output DIR writes one text file per event. In this fork nothing is
  // written unless --output-format is also given (Output::Output); the run ends
  // normally, so the events are lost without a message.
  auto var_map = event_var_map();
  Event event{var_map};
  NucleonCommon nc{var_map};
  auto nucleusA = Nucleus::create("Pb");
  auto nucleusB = Nucleus::create("Pb");
  nucleusA->sample_nucleons(1.);
  nucleusB->sample_nucleons(-1.);
  for (auto&& A : *nucleusA)
    for (auto&& B : *nucleusB)
      nc.participate(A, B);
  event.compute(*nucleusA, *nucleusB, nc);

  temporary_path temp{};
  Output output{make_var_map({
    {"quiet", true},
    {"no-header", false},
    {"number-events", 50},
    {"output", temp.path},
  })};
  output(3, 2., 0, event);

  CHECK( fs::exists(temp.path/"03.dat") );
}

TEST_CASE( "a non-empty output directory is refused", "[known_issue]" ) {
  // Upstream refuses to write into a directory that is not empty, to avoid mixing
  // or overwriting events; this fork commented the check out (Output::Output).
  temporary_path temp{};
  fs::create_directories(temp.path);
  { fs::ofstream{temp.path / "0.dat"} << "an earlier event\n"; }

  CHECK_THROWS_AS( Output(make_var_map({
    {"quiet", true},
    {"no-header", false},
    {"number-events", 1},
    {"output", temp.path},
    {"output-format", true},
  })), std::runtime_error );
}

TEST_CASE( "an unknown fluctuation type throws an exception", "[known_issue]" ) {
  // random.cxx throws `new std::runtime_error`, a pointer: nothing catches it as
  // an exception and the program aborts (trento -K Nope: "terminate called after
  // throwing an instance of 'std::runtime_error*'").
  CHECK_THROWS_AS( random::DistributionWrapper("Nope", 1.), std::runtime_error );
}

TEST_CASE( "an unknown reduced-thickness form is refused", "[known_issue]" ) {
  // Event accepts any -F value; with an unknown one the reduced thickness is never
  // set and the first event stops with "bad_function_call".
  CHECK_THROWS( Event{event_var_map({{"reduced-thickness-form", std::string{"Nope"}}})} );
}

TEST_CASE( "the cross-section cache tells nucleon-width-probability apart", "[known_issue]" ) {
  // The partonic cross section is computed from nucleon-width-probability when it
  // is not zero, but cached under nucleon-width (nucleon.cxx). A run with -N 0.7
  // and one without, both with -w 0.5, share one cache entry: whichever runs second
  // uses the other's cross section. Each setting should get its own entry.
  temporary_path temp{};
  fs::create_directories(temp.path);
  scoped_env env{"XDG_DATA_HOME", temp.path.string()};

  NucleonCommon with_probability_width{
    event_var_map({{"cross-section", 5.123}, {"nucleon-width-probability", 0.7}})};
  NucleonCommon without{event_var_map({{"cross-section", 5.123}})};

  std::ifstream cache{(temp.path / "trento" / "cross_section.cache").string()};
  int entries = 0;
  std::string line;
  while (std::getline(cache, line))
    if (!line.empty())
      ++entries;
  CHECK( entries == 2 );
}
